# Isotropic speed shells. Populations are shell integrals in units of 1e20/m³.
# The zero-speed node owns the innermost half-cell, including its finite volume.
const species_ids = (:D,:T,:He4,:electron,:W40,:W46,:W52)
const mass_numbers = (2,3,4,0,184,184,184)
const charge_numbers = (1,1,2,-1,40,46,52)
const masses = (3.3435837724e-27,5.0073567446e-27,6.6446573357e-27,
    SI.SI_ELECTRON_MASS_KG,183.84SI.SI_ATOMIC_MASS_KG,183.84SI.SI_ATOMIC_MASS_KG,
    183.84SI.SI_ATOMIC_MASS_KG)

struct BurnGrid
    energy::Vector{Float64}
    speed::Matrix{Float64}
    volumes::Matrix{Float64}
    face_geometry::Matrix{Float64}
    drag::Matrix{Float64}
    diffusion::Matrix{Float64}
    reaction::Matrix{Float64}
    alpha_extra::Matrix{Float64}
    fuel::FuelSpec
end

"""Bosch & Hale (1992), D–T cross section in m², centre-of-mass energy in keV."""
function dt_cross_section(E)
    E > 0 || return 0.0
    E <= 4700 || throw(DomainError(E,"D-T cross section above its tabulated range"))
    if E <= 550
        # Below 0.5 keV continue the endpoint S-factor with the Gamow factor.
        x = max(E,0.5)
        S = evalpoly(x,(6.927e4,7.454e8,2.050e6,5.2002e4)) /
            evalpoly(x,(1.0,6.38e1,-9.95e-1,6.981e-5,1.728e-4))
    else
        S = -1.4714e6/evalpoly(E,(1.0,-8.4127e-3,4.7983e-6,-1.0748e-9,8.5184e-14))
    end
    1e-31*S*exp(-34.3827/sqrt(E))/E
end

burn_energy_nodes_keV(n;maximum_energy_keV=360.)=maximum_energy_keV .* range(0,1;length=n).^2

# The same incoming-angle quadrature as the FP loss and alpha recoil.
# In the isotropic CM model E_lab is uniform between E0 ± 2√(Ecm Eboost).
# Integrate both count and energy exactly across each group intersection.
function neutron_group_kernel(n,breaks_eV)
    breaks_eV===nothing && return nothing
    breaks_eV isa AbstractVector && !isempty(breaks_eV) &&
        all(x->x isa Real && !(x isa Bool) && isfinite(x) && x>0,breaks_eV) &&
        all(>(0),diff(breaks_eV)) || throw(ArgumentError("expected increasing neutron group boundaries in eV"))
    edges=[0.;Float64.(breaks_eV)./1000;Inf]
    (;edges,counts=zeros(n,n,length(edges)-1),energies=zeros(n,n,length(edges)-1))
end

function score_neutron_groups!(kernel,i,j,value,Erel,Ecm)
    iszero(value) && return
    centre=Qneutron+0.8*Erel
    boost=0.2*Ecm
    boost>=0 || throw(DomainError(Ecm,"negative centre of mass energy"))
    mid=centre+boost
    half=2sqrt(centre*boost)
    lo,hi=mid-half,mid+half
    edges=kernel.edges
    for k in searchsortedlast(edges,lo):searchsortedlast(edges,hi)
        a,b=max(lo,edges[k]),min(hi,edges[k+1])
        part=hi==lo ? value : value*((b-a)/(hi-lo))
        kernel.counts[i,j,k]+=part
        kernel.energies[i,j,k]+=part*((a+b)/2)
    end
end

function neutron_group_births(kernel,pop,V,dt)
    d,t=view(pop,:,1),view(pop,:,2)
    scale=V*dt*density_unit^2
    groups=NamedTuple[]
    for j in axes(kernel.counts,3)
        n=scale*dot(d,view(kernel.counts,:,:,j),t)
        iszero(n) && continue
        E=scale*keV_J*dot(d,view(kernel.energies,:,:,j),t)
        isfinite(n) && isfinite(E) && min(n,E)>0 || throw(DomainError(n,"invalid neutron group"))
        push!(groups,(;group=j,neutron_count=n,neutron_energy_J=E))
    end
    groups
end

function burn_grid(n; angles=max(16,n÷2), maximum_energy_keV=360.0, coulomb_log=16.0,neutron_groups=nothing,
        fuel::FuelSpec=GK.MHD3D.M.DT_FUEL)
    n >= 12 && angles >= 8 && maximum_energy_keV > 0 && coulomb_log > 0 ||
        throw(ArgumentError("invalid burn quadrature"))
    np = length(masses)
    energy = burn_energy_nodes_keV(n;maximum_energy_keV)
    speed = [sqrt(2keV_J*E/m) for E in energy,m in masses]
    lo = max.(0.0,speed .- speed[2:2,:]./2)
    hi = speed .+ speed[2:2,:]./2
    volumes = (4π/3).*(hi.^3-lo.^3)
    faces = hi[1:end-1,:]
    fv = 4π.*faces.^2 ./ speed[2:2,:]
    drag = zeros((n-1)*np,n*np)
    diffusion = similar(drag)
    for a in 1:np, b in 1:np
        strength = 4π*density_unit*coulomb_log*
            (charge_numbers[a]*charge_numbers[b]*e_C^2/(4π*SI.SI_VACUUM_PERMITTIVITY_F_M*masses[a]))^2
        for k in 1:n, i in 1:n-1
            v = faces[i,a]
            left,right = lo[k,b],hi[k,b]
            split = clamp(v,left,right)
            shell = right^3-left^3
            below = (split^3-left^3)/shell
            below_v2 = (3/5)*(split^5-left^5)/shell
            above_inverse_v = (3/2)*(right^2-split^2)/shell
            row, col = i+(n-1)*(a-1), k+n*(b-1)
            drag[row,col] = strength*(masses[a]/masses[b])*below/v^2
            diffusion[row,col] = strength*(below_v2/v^3+above_inverse_v)/3
        end
    end
    k = 1:angles-1
    quad = eigen(SymTridiagonal(zeros(angles),k./sqrt.(4k.^2 .- 1)))
    reaction, extra = zeros(n,n),zeros(n,n)
    reduced = masses[1]*masses[2]/(masses[1]+masses[2])
    for j in 1:n, i in 1:n, (l,cosine) in pairs(quad.values)
        vd,vt = speed[i,1],speed[j,2]
        v = sqrt(max(0.0,vd^2+vt^2-2vd*vt*cosine))
        relative_energy = reduced*v^2/(2keV_J)
        value = abs2(quad.vectors[1,l])*dt_cross_section(relative_energy)*v
        reaction[i,j] += value
        cm_energy = energy[i]+energy[j]-relative_energy
        # Isotropic emission in the centre-of-mass frame.
        extra[i,j] += value*(0.2relative_energy + 0.8cm_energy)
        neutron_groups===nothing || score_neutron_groups!(neutron_groups,i,j,value,relative_energy,cm_energy)
    end
    BurnGrid(energy,speed,volumes,fv,drag,diffusion,reaction,extra,fuel)
end

function maxwell_population(g,s,density,temperature)
    real(temperature) > 0 || throw(DomainError(temperature,"nonpositive Maxwellian temperature"))
    probability = view(g.volumes,:,s).*exp.(-g.energy./temperature)
    probability .* (density/sum(probability))
end

energy_moment(g,pop) = sum(g.energy .* pop)
density_moment(pop) = vec(sum(pop;dims=1))

"""Withdraw two measured outward moments from a finite, energy-ordered shell inventory.

At fixed particle count, filling from the cold or hot end gives the exact
feasible energy interval. Interpolating between proportional sampling and the
required end of that interval specifies one unresolved outgoing spectrum.
The donor remains untouched until every species at the face is feasible.
"""
function outward_shell_withdrawal(energy,donor,count,work)
    all(x->isfinite(x)&&x>=0,donor) && isfinite(count) && 0<=count<=sum(donor) ||
        throw(DomainError((;count,available=sum(donor)),"outward particle demand exceeds discrete donor inventory"))
    isfinite(work) && work>=0 ||
        throw(DomainError(work,"net inward energy requires a resolved edge donor"))
    if iszero(count)
        iszero(work) || throw(DomainError(work,"energy flux without particles requires another boundary operator"))
        return zero(donor)
    end
    proportional=donor.*(count/sum(donor))
    baseline=dot(energy,proportional)
    work==baseline && return proportional
    order=work<baseline ? eachindex(donor) : reverse(eachindex(donor))
    extreme=zero(proportional)
    remaining=count
    for i in order
        taken=min(donor[i],remaining)
        extreme[i]=taken
        remaining-=taken
        iszero(remaining) && break
    end
    limit=dot(energy,extreme)
    lo,hi=minmax(baseline,limit)
    lo<=work<=hi || throw(DomainError((;count,work,baseline,limit),
        "outward energy demand lies outside the discrete donor inventory at the measured particle count"))
    weight=(work-baseline)/(limit-baseline)
    (1-weight).*proportional.+weight.*extreme
end

function equivalent_temperature(g,mean_energy)
    m=real(mean_energy)
    v=view(g.volumes,:,1)
    limit=dot(g.energy,v)/sum(v)
    first(g.energy)<m<limit || throw(DomainError(mean_energy,"mean energy outside discrete Maxwellian domain"))
    lo=0.0
    hi=max(1.5/m,1e-6)
    while true
        p=maxwell_population(g,1,1.0,inv(hi))
        sum(g.energy.*p)<=m && break
        hi*=2.0
        isfinite(hi) || throw(ErrorException("discrete Maxwellian moment inversion did not converge"))
    end
    β=0.5*(lo+hi)
    for _ in 1:64
        p=maxwell_population(g,1,1.0,inv(β))
        μ=sum(g.energy.*p)
        if μ>m
            lo=β
        else
            hi=β
        end
        variance=sum((g.energy.-μ).^2 .* p)
        next_β=variance>0 ? β+(μ-m)/variance : 0.5*(lo+hi)
        β=(lo<next_β<hi) ? next_β : 0.5*(lo+hi)
        abs(μ-m)<=1e-14*max(abs(m),1.0) && break
    end
    βc=one(mean_energy)*β
    for _ in 1:8
        T=one(mean_energy)/βc
        p=maxwell_population(g,1,one(T),T)
        μ=sum(g.energy.*p)
        variance=sum((g.energy.-μ).^2 .* p)
        δβ=(μ-mean_energy)/variance
        βc+=δβ
        (abs(δβ)<=2e-14*max(abs(real(βc)),1e-12) || abs(μ-mean_energy)<=1e-13*max(abs(m),1.0)) && return one(mean_energy)/βc
    end
    throw(ErrorException("discrete Maxwellian moment inversion did not converge"))
end

function bernoulli_cc(x)
    abs(real(x)) < 1e-3 && return 1-x/2+x^2/12-x^4/720+x^6/30240
    real(x)>40 ? x*exp(-x)/(-expm1(-x)) : x/expm1(x)
end

function bernoulli_cc_derivative(x)
    abs(real(x)) < 1e-3 && return -0.5+x/6-x^3/180+x^5/5040
    b = bernoulli_cc(x)
    b*(1-b-x)/x
end

struct FPWorkspace{T}
    equilibrium::Matrix{T}
    output::Matrix{T}
    density::Vector{T}
    peclet::Vector{T}
    diffusion::Vector{T}
    equilibrium_drag::Vector{T}
    equilibrium_diffusion::Vector{T}
    left::Vector{T}
    right::Vector{T}
    delta_energy::Vector{T}
    pivot::Vector{T}
    lower::Vector{T}
    upper::Vector{T}
    forward_derivative::Vector{T}
    backward_derivative::Vector{T}
    rhs::Vector{T}
    solution::Vector{T}
end

function FPWorkspace(::Type{T},n,np) where T
    face()=zeros(T,(n-1)*np)
    FPWorkspace(zeros(T,n,np),zeros(T,n,np),zeros(T,np),face(),face(),face(),face(),face(),face(),
        zeros(T,n-1),zeros(T,n),zeros(T,n-1),zeros(T,n-1),zeros(T,n-1),zeros(T,n-1),zeros(T,n),zeros(T,n))
end

function fp_energy(g,pop)
    total=zero(eltype(pop))
    for species in axes(pop,2), i in eachindex(g.energy)
        total+=g.energy[i]*pop[i,species]
    end
    total
end

function fp_temperature!(buffer,g,mean_energy)
    T=2mean_energy/3
    for _ in 1:24
        for i in eachindex(g.energy)
            buffer[i]=g.volumes[i,1]*exp(-g.energy[i]/T)
        end
        scale=inv(sum(buffer))
        mean_energy_i=zero(T)
        for i in eachindex(g.energy)
            mean_energy_i+=g.energy[i]*buffer[i]*scale
        end
        variance=zero(T)
        for i in eachindex(g.energy)
            variance+=(g.energy[i]-mean_energy_i)^2*buffer[i]*scale
        end
        delta=(mean_energy_i-mean_energy)*T^2/variance
        T-=delta
        abs(delta)<2e-14*real(T) && return T
    end
    error("discrete Maxwellian moment inversion did not converge")
end

function fp_backsolve!(y,lower,pivot,upper)
    for i in eachindex(lower)
        y[i+1]+=(lower[i]/pivot[i])*y[i]
    end
    y[end]/=pivot[end]
    for i in lastindex(lower):-1:1
        y[i]=(y[i]+upper[i]*y[i+1])/pivot[i]
    end
end

function fp_solve_faces!(result,g,pop,work,eta)
    n,np=size(pop)
    slope=zero(eta)
    for s in 1:np
        rest=one(eta)
        for i in 1:n-1
            f=i+(s-1)*(n-1)
            w=work.peclet[f]+eta*work.delta_energy[i]
            lp,rp=work.left[f],work.right[f]
            l=lp*bernoulli_cc(w)
            r=rp*bernoulli_cc(-w)
            work.lower[i]=l;work.upper[i]=r
            work.pivot[i]=rest+l
            rest=1+r*(rest/work.pivot[i])
            work.forward_derivative[i]=lp*bernoulli_cc_derivative(w)
            work.backward_derivative[i]=rp*bernoulli_cc_derivative(-w)
            work.solution[i]=pop[i,s]
        end
        work.solution[n]=pop[n,s]
        work.pivot[n]=rest
        y=work.solution
        fp_backsolve!(y,work.lower,work.pivot,work.upper)
        copyto!(view(result,:,s),y)
        rhs=work.rhs
        fill!(rhs,0)
        for i in 1:n-1
            flux=work.delta_energy[i]*(work.forward_derivative[i]*y[i]+work.backward_derivative[i]*y[i+1])
            rhs[i]-=flux
            rhs[i+1]+=flux
        end
        fp_backsolve!(rhs,work.lower,work.pivot,work.upper)
        for i in 1:n
            slope+=g.energy[i]*rhs[i]
        end
    end
    slope
end

function collide_fp!(result,g,pop,dt,work::FPWorkspace)
    real(dt)>0 && minimum(real,pop)>=0 || throw(DomainError(dt,"invalid FP input"))
    n,np=size(pop)
    size(result)==size(work.equilibrium)==size(pop) || throw(DimensionMismatch("FP collision workspace shape"))
    Base.mightalias(result,pop) && throw(ArgumentError("FP input and output must be separate"))
    for s in 1:np
        work.density[s]=sum(view(pop,:,s))
    end
    before=fp_energy(g,pop)
    T=fp_temperature!(work.rhs,g,before/sum(work.density))
    eq=work.equilibrium
    for s in 1:np
        column=view(eq,:,s)
        for i in 1:n
            column[i]=g.volumes[i,s]*exp(-g.energy[i]/T)
        end
        column .*= work.density[s]/sum(column)
    end
    mul!(work.peclet,g.drag,vec(pop))
    mul!(work.diffusion,g.diffusion,vec(pop))
    mul!(work.equilibrium_drag,g.drag,vec(eq))
    mul!(work.equilibrium_diffusion,g.diffusion,vec(eq))
    for i in 1:n-1
        work.delta_energy[i]=(g.energy[i+1]-g.energy[i])/T
    end
    for s in 1:np, i in 1:n-1
        f=i+(s-1)*(n-1)
        D=work.diffusion[f]
        work.peclet[f]=(work.peclet[f]/D-work.equilibrium_drag[f]/work.equilibrium_diffusion[f])*
            g.speed[2,s]+work.delta_energy[i]
        prefactor=dt*g.face_geometry[i,s]*D
        work.left[f]=prefactor/g.volumes[i,s]
        work.right[f]=prefactor/g.volumes[i+1,s]
    end
    eta=zero(eltype(work.equilibrium))
    lo,hi=-Inf,Inf
    for _ in 1:80
        slope=fp_solve_faces!(result,g,pop,work,eta)
        residual=fp_energy(g,result)-before
        if abs(residual)<=1e-14*real(before)
            if eltype(result)<:Complex && slope!=0
                fp_solve_faces!(result,g,pop,work,eta-residual/slope)
            end
            minimum(real,result)>=0 || throw(DomainError(minimum(real,result),"negative FP population"))
            return result
        end
        isfinite(residual) || error("nonfinite implicit collision energy")
        if real(residual)>0
            lo=real(eta)
        else
            hi=real(eta)
        end
        proposed=isfinite(slope) && real(slope)<0 ? eta-residual/slope : oftype(eta,Inf)
        if isfinite(proposed) && lo<real(proposed)<hi && abs(proposed-eta)<=4*(1+abs(eta))
            eta=proposed
        elseif isfinite(lo) && isfinite(hi)
            eta=oftype(eta,(lo+hi)/2)
        else
            eta+=sign(real(residual))*(1+abs(real(eta)))
        end
    end
    error("collision energy constraint did not converge")
end

function fp_workspace(pop,dt)
    T=promote_type(eltype(pop),typeof(dt))
    key=(FPWorkspace{T},size(pop))
    get!(task_local_storage(),key) do
        FPWorkspace(T,size(pop)...)
    end::FPWorkspace{T}
end

"""No-flux Chang–Cooper Landau/Rosenbluth update with a common energy multiplier."""
function collide_fp(g,pop,dt)
    work=fp_workspace(pop,dt)
    collide_fp!(similar(pop,eltype(work.output)),g,pop,dt,work)
end

function apply_fp_collisions!(g,pop,dt)
    work=fp_workspace(pop,dt)
    collide_fp!(work.output,g,pop,dt,work)
    copyto!(pop,work.output)
end

function reaction_moments(g,pop)
    d,t = view(pop,:,1),view(pop,:,2)
    loss_d = density_unit .* d .* (g.reaction*t)
    loss_t = density_unit .* t .* (transpose(g.reaction)*d)
    events = sum(loss_d)
    alpha_recoil = density_unit*sum(d .* (g.alpha_extra*t))
    (;events,loss_d,loss_t,alpha_recoil,reactivity=events/(density_unit*sum(d)*sum(t)))
end

function maxwell_comparison(g,pop)
    n = density_moment(pop)
    td = equivalent_temperature(g,sum(g.energy.*pop[:,1])/n[1])
    tt = equivalent_temperature(g,sum(g.energy.*pop[:,2])/n[2])
    d = maxwell_population(g,1,n[1],td)
    t = maxwell_population(g,2,n[2],tt)
    maxwell = sum(d .* (g.reaction*t))/(n[1]*n[2])
    nonthermal = reaction_moments(g,pop).reactivity
    (;deuterium_keV=td,tritium_keV=tt,maxwell_m3_s=maxwell,
        nonmaxwell_m3_s=nonthermal,relative_change=nonthermal/maxwell-1)
end

"""Evaluate local D-T products before spatial averaging, using the core step's recoil split."""
function shell_reaction_sources(g,populations,volumes)
    length(populations)==length(volumes)>0 || throw(DimensionMismatch("burn zones"))
    map(populations,volumes) do p,V
        isfinite(V) && V>0 && all(x->isfinite(x)&&x>=0,p) || throw(ArgumentError("invalid burn zone"))
        r=reaction_moments(g,p)
        scale=V*density_unit
        work=dot(g.energy,r.loss_d.+r.loss_t)
        (;volume_m3=V,particles=scale.*density_moment(p),thermal_J=scale*keV_J.*(p'*g.energy),
            neutron_s=scale*r.events,alpha_s=scale*r.events,
            alpha_W=scale*keV_J*(Qalpha*r.events+r.alpha_recoil),
            neutron_W=scale*keV_J*(Qneutron*r.events+work-r.alpha_recoil))
    end
end

"""Apply prescribed internal face spectra (atoms/s per energy node and species).
Both directions are positive. Incoming particles cannot fund simultaneous withdrawals.
No boundary flux or constitutive transport law is inferred from a mixed population.
"""
function exchange_shell_spectra(g,populations,volumes,outward,inward,dt)
    n=length(volumes)
    n==length(populations)==length(outward)+1==length(inward)+1 || throw(DimensionMismatch("internal faces"))
    isfinite(dt) && dt>0 || throw(ArgumentError("invalid exchange interval"))
    sent=zero.(populations)
    received=zero.(populations)
    faces=map(eachindex(outward)) do i
        for (flux,a,b) in ((outward[i],i,i+1),(inward[i],i+1,i))
            size(flux)==(length(g.energy),length(species_ids)) && all(x->isfinite(x)&&x>=0,flux) ||
                throw(ArgumentError("invalid directional spectrum"))
            sent[a].+=flux
            received[b].+=flux
        end
        net=outward[i].-inward[i]
        particles_s=vec(sum(net;dims=1))
        charge=particles_s.*collect(charge_numbers)
        # Subtracting equal opposite streams incurs roundoff on the gross
        # flux, even when the physical species flux is identically zero.
        gross=dot(vec(sum(outward[i].+inward[i];dims=1)),abs.(collect(charge_numbers)))
        rounding=2length(g.energy)*eps(Float64)*gross
        abs(sum(charge))<=1e-12sum(abs,charge)+rounding || throw(DomainError(charge,"nonambipolar internal face"))
        (;particles_s,power_W=keV_J.*(net'*g.energy))
    end
    updated=map(eachindex(volumes)) do i
        scale=dt/(volumes[i]*density_unit)
        remaining=populations[i].-scale.*sent[i]
        minimum(remaining)>=0 || throw(DomainError(i,"exhausted internal face donor"))
        remaining.+scale.*received[i]
    end
    (;populations=updated,faces,sources=shell_reaction_sources(g,updated,volumes))
end
