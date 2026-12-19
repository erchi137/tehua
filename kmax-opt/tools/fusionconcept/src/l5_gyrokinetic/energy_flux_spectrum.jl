"""Physical energy-bin left edges. The last bin extends to infinite energy."""
function flux_energy_grid(edges)
    values=Float64.(collect(edges))
    length(values)>=2 && first(values)==0 && all(isfinite,values) && all(>(0),diff(values)) ||
        throw(ArgumentError("flux energy bins need increasing finite joule edges starting at zero"))
    values
end

function gk_shell_sampler(kin,scales,edges)
    edges_J=flux_energy_grid(edges)
    energy=kin.energy.*scales.energy_J
    atoms_J=sort!(unique(vec(energy)))
    ids=Dict(x=>i for (i,x) in enumerate(atoms_J))
    atom_index=map(x->ids[x],energy)
    bins=searchsortedlast.(Ref(edges_J),atoms_J)
    dims=(length(atoms_J),length(kin.species))
    (;edges_J,atoms_J,atom_index,bins,trial=zeros(dims),windows=zeros(dims...,2),starts=fill(Inf,2),stops=zeros(2))
end

# Fields and h belong to the RHS just evaluated. Conjugate modes have equal
# real transport. Only the active half has an independent field solution.
function accumulate_gk_shell_stage!(sampler,kin,coeff,cache,weight)
    for f in cache.active
        c=coeff[f]
        iszero(c.ky) && continue
        multiplicity=cache.partner[f]==f ? 1 : 2
        fields=cache.fields[f];h=cache.h[f]
        for I in CartesianIndices(h)
            j,k,_,p=Tuple(I)
            χ=fields[j,1]-kin.phase.v[k,p]*fields[j,2]
            flux=real(conj(-im*c.ky*χ)*h[I])*cache.radial[j]*c.flux_weight[I]/
                cache.root_B[j]*cache.flux_volume
            sampler.trial[sampler.atom_index[I],p]+=weight*multiplicity*flux
        end
    end
end

function directional_shell_moments(dims)
    (;particle_m2_s=zeros(dims),energy_W_m2=zeros(dims),second_energy_moment_J2_m2_s=zeros(dims))
end

function gk_shell_result(sampler,scales,exposures)
    all(>(0),exposures) || throw(ArgumentError("both flux-spectrum windows need positive exposure"))
    unit=scales.density_m3*scales.speed_m_s
    dims=(length(sampler.edges_J),size(sampler.windows,2),2)
    outward=directional_shell_moments(dims);inward=directional_shell_moments(dims)
    # Sum all modes, pitch cells and accepted stages at the same energy
    # before taking a sign. Opposite modal terms are not particle arrivals.
    for w in 1:2,p in axes(sampler.windows,2),a in eachindex(sampler.atoms_J)
        rate=unit*sampler.windows[a,p,w]/exposures[w]
        side=rate<0 ? inward : outward
        b=sampler.bins[a];energy=sampler.atoms_J[a]
        side.particle_m2_s[b,p,w]+=abs(rate)
        side.energy_W_m2[b,p,w]+=energy*abs(rate)
        side.second_energy_moment_J2_m2_s[b,p,w]+=energy^2*abs(rate)
    end
    clock=scales.gyroradius_m/scales.speed_m_s
    (;edges_J=sampler.edges_J,outward,inward,particle_m2_s=outward.particle_m2_s.-inward.particle_m2_s,
        energy_W_m2=outward.energy_W_m2.-inward.energy_W_m2,
        starts_s=clock.*sampler.starts,stops_s=clock.*sampler.stops,exposure_s=clock.*exposures,
        axes=("energy_bin","species","time_window"),overflow_bin=length(sampler.edges_J))
end

# Exact integer-shape Gamma probability integrated over [a,b]. Expanding the
# polynomial around a avoids subtraction of nearly equal survival functions.
function gamma_bin_mass(shape::Int,a,b;weight=1.)
    (isinf(a) || iszero(weight)) && return 0.
    width=b-a
    function cdf(k)
        isinf(width) && return 1.
        if width>=k
            return 1-sum(exp(-width+j*log(width))/factorial(j) for j in 0:k-1)
        end
        term=exp(-width)*width^k/factorial(k);total=term
        for j in k+1:k+100
            term*=width/j
            total+=term
            term<=eps()*total && break
        end
        total
    end
    iszero(a) && return weight*cdf(shape)
    a<600 && return weight*sum(exp(-a+j*log(a))/factorial(j)*cdf(shape-j) for j in 0:shape-1)
    # In the far tail the probability itself can underflow before the
    # dimensional density or flux scale restores a representable moment.
    sum(exp(log(weight)-a+j*log(a)+log(cdf(shape-j))-log(factorial(j))) for j in 0:shape-1)
end

"""Signed shell moments of the implemented Coulomb, leading-1/ν neoclassical response."""
function ambipolar_shell_fluxes(species,coefficient,neo,edges)
    edges_J=flux_energy_grid(edges)
    dims=(length(edges_J),length(species))
    outward=directional_shell_moments(dims);inward=directional_shell_moments(dims)
    for (p,s) in pairs(species)
        T=s.temperature_J
        L0,L1,L2=thermal_moments(s,coefficient,true)
        isapprox(L0,neo.particle_diffusivity_m2_s[p];rtol=1e-12) ||
            throw(ArgumentError("energy-resolved neoclassical flux requires the matching Coulomb response"))
        drive=s.density_gradient_m_inv-1.5s.temperature_gradient_m_inv-
            s.charge_number*GK_ELEMENTARY_CHARGE*neo.electric_field_V_m/T
        gradient=s.temperature_gradient_m_inv
        reversal=iszero(gradient) ? Inf : -drive/gradient
        for b in eachindex(edges_J)
            lo=edges_J[b]/T;hi=b==lastindex(edges_J) ? Inf : edges_J[b+1]/T
            cut=clamp(reversal,lo,hi)
            for (a,z) in ((lo,cut),(cut,hi))
                a<z || continue
                # The Coulomb kernel is a positive Gamma(5) density times
                # -(drive+gradient*x). Integrate each side of its exact zero.
                sign_drive=iszero(gradient) ? sign(drive) : (z<=reversal ? -sign(gradient) : sign(gradient))
                side=sign_drive>0 ? inward : outward
                m0=gamma_bin_mass(5,a,z;weight=s.density_m3*L0)
                m1=gamma_bin_mass(6,a,z;weight=s.density_m3*L1)
                m2=gamma_bin_mass(7,a,z;weight=s.density_m3*L2)
                m3=gamma_bin_mass(8,a,z;weight=7s.density_m3*L2)
                moment(x,y)=abs(drive*x+gradient*y)
                side.particle_m2_s[b,p]+=moment(m0,m1)
                side.energy_W_m2[b,p]+=T*moment(m1,m2)
                side.second_energy_moment_J2_m2_s[b,p]+=T^2*moment(m2,m3)
            end
        end
    end
    (;edges_J,outward,inward,particle_m2_s=outward.particle_m2_s.-inward.particle_m2_s,
        energy_W_m2=outward.energy_W_m2.-inward.energy_W_m2,axes=("energy_bin","species"),overflow_bin=length(edges_J))
end
