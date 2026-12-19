"""Gyrokinetic species in the normalization described by GKScales."""
struct GKSpecies
    mass::Float64
    charge::Float64
    density::Float64
    temperature::Float64
    density_gradient::Float64
    temperature_gradient::Float64
    collision_frequency::Float64

    function GKSpecies(mass, charge, density, temperature, dn, dT, ν)
        all(isfinite, (mass, charge, density, temperature, dn, dT, ν)) &&
            min(mass, density, temperature) > 0 && charge != 0 && ν >= 0 ||
            throw(ArgumentError("invalid gyrokinetic species parameters"))
        new(mass, charge, density, temperature, dn, dT, ν)
    end
end

"""
Lengths are in reference gyroradii, speeds in sqrt(T_ref/m_ref),
temperatures in T_ref, masses in m_ref, fields in B_ref and densities in n_ref.
The reference charge is e and time is in rho_ref/sqrt(T_ref/m_ref).
"""
struct GKScales
    field_T::Float64
    gyroradius_m::Float64
    energy_J::Float64
    speed_m_s::Float64
    density_m3::Float64

    function GKScales(field, gyroradius, energy, speed, density)
        all(x -> isfinite(x) && x > 0, (field, gyroradius, energy, speed, density)) ||
            throw(ArgumentError("gyrokinetic reference scales must be positive"))
        new(field, gyroradius, energy, speed, density)
    end
end

# Julia ships libopenlibm with the runtime. Its binary64 j0 routine avoids
# cancellation and the loss of accuracy of a global truncated Taylor series.
bessel_j0(x::Real) = ccall((:j0, Base.Math.libm), Cdouble, (Cdouble,), Float64(x))
bessel_j1(x::Real) = ccall((:j1, Base.Math.libm), Cdouble, (Cdouble,), Float64(x))

struct GKPhaseGrid
    shape::NTuple{4,Int}
    v::Matrix{Float64}
    μ::Matrix{Float64}
    μ_measure::Vector{Float64}
    v_measure::Vector{Float64}
    B::Vector{Float64}
    Bprime::Vector{Float64}
    metric::Matrix{Float64}
    curvature::Matrix{Float64}
    gradB::Matrix{Float64}
    ds::Float64
    periodic::Bool
    twist::Float64
end

function metric_seam(left,right)
    raw=norm(right-left)/norm(left)
    sigma=raw<=.02 ? 0. : right[2]/right[1]-left[2]/left[1]
    shifted=[right[1],right[2]-sigma*right[1],right[3]-2sigma*right[2]+sigma^2*right[1]]
    (;raw_metric_relative_error=raw,twist=sigma,metric_relative_error=norm(shifted-left)/norm(left))
end

function gk_phase_grid(tube, scales, species; parallel_cells=12, magnetic_moment_cells=5,
        velocity_extent=5.5, periodic=false, velocity_rule=:uniform)
    parallel_cells >= 4 && iseven(parallel_cells) && magnetic_moment_cells >= 2 &&
        velocity_extent > 0 && !isempty(species) ||
        throw(ArgumentError("invalid gyrokinetic phase grid"))
    last_s = length(tube.arc_m) - Int(periodic)
    s = 1:last_s
    fields = tube.strength_T ./ scales.field_T
    if periodic
        discrepancy = seam_distance(tube.position_m[:,1],tube.position_m[:,end],tube.seam_rotation_rad)
        seam = metric_seam(tube.contravariant_metric[:,1],tube.contravariant_metric[:,end])
        spacing = tube.arc_m[2] - tube.arc_m[1]
        discrepancy <= spacing && seam.metric_relative_error <= 0.02 &&
            abs(fields[1] - fields[end]) <= 0.02fields[1] ||
            throw(ArgumentError("periodic parallel boundary requires a closed trace and matching metric"))
    end
    velocities = Matrix{Float64}(undef, parallel_cells, length(species))
    moments = Matrix{Float64}(undef, magnetic_moment_cells, length(species))
    # μ is an invariant of the streaming/mirror step. Gauss–Laguerre
    # quadrature resolves the Maxwellian without a truncated uniform μ mesh.
    order = 1:magnetic_moment_cells
    rule = eigen(SymTridiagonal(Float64.(2order .- 1), Float64.(1:magnetic_moment_cells-1)))
    μ_measure = abs2.(rule.vectors[1, :]) .* exp.(rule.values)
    B_ref = sum(fields) / length(fields)
    # Finite-volume quadrature in a symmetric thermal coordinate.
    # sinh maps a thermal core and both tails without a velocity cutoff
    # change. Equal mirror partners and positive cell measures are essential
    # to the weighted skew-adjoint streaming / mirror pair.
    velocity_rule in (:uniform,:thermal) || throw(ArgumentError("unknown velocity quadrature"))
    faces=sinh.(range(-asinh(velocity_extent),asinh(velocity_extent);length=parallel_cells+1))
    v_measure=velocity_rule==:thermal ? diff(faces) : ones(parallel_cells)
    for (k, p) in pairs(species)
        vmax = velocity_extent * sqrt(p.temperature / p.mass)
        dv = 2vmax / parallel_cells
        velocities[:, k] .= range(-vmax + dv / 2; step=dv, length=parallel_cells)
        if velocity_rule==:thermal
            velocities[:,k] .= (faces[1:end-1].+faces[2:end]).*(sqrt(p.temperature/p.mass)/2)
        end
        moments[:, k] .= (p.temperature / B_ref) .* rule.values
    end
    GKPhaseGrid((last_s, parallel_cells, magnetic_moment_cells, length(species)), velocities, moments, μ_measure, v_measure,
        fields[s], tube.parallel_gradient_T_m[s] .* (scales.gyroradius_m / scales.field_T),
        tube.contravariant_metric[:, s],
        stack([tube.normal_curvature_m_inv[j], tube.geodesic_curvature_m_inv[j]] for j in s) .* scales.gyroradius_m,
        stack([tube.radial_log_strength_m_inv[j], tube.binormal_log_strength_m_inv[j]] for j in s) .* scales.gyroradius_m,
        (tube.arc_m[2] - tube.arc_m[1]) / scales.gyroradius_m, periodic, periodic ? seam.twist : 0.)
end

struct GKMode
    kx::Float64
    ky::Float64
    orbit_factor::Array{Float64,4}
    electromagnetic_factor::Array{Float64,4}
    potential_diagonal::Vector{Float64}
    ampere_diagonal::Vector{Float64}
    drift_frequency::Array{Float64,4}
    gradient_force::Array{Float64,4}
    flux_weight::Array{Float64,4}
    gyro_diffusion::Matrix{Float64}
end

# Entropy coordinates: δf = h sqrt(w/T). A pair exchanges equal and
# opposite physical moments. Each column d contributes -d*d' to C.
function gk_exchange_columns(phase,species,W,E,dW=nothing,dE=nothing)
    ns,nv,nμ,np=phase.shape
    pairs=[(p,q) for p in 1:np for q in p+1:np if min(species[p].collision_frequency,species[q].collision_frequency)>0]
    cols=zeros(ns,nv*nμ*np,2length(pairs)); tangent=similar(cols)
    function dual(j,p,heat)
        s=species[p]; w=vec(W[j,:,:,p])
        dw=dW===nothing ? zero(w) : vec(dW[j,:,:,p])
        x=heat ? vec(E[j,:,:,p]) : s.mass.*repeat(phase.v[:,p],nμ)
        dx=heat && dE!==nothing ? vec(dE[j,:,:,p]) : zero(w)
        x=x.-dot(w,x)/sum(w)
        dx=dx.-(dot(dw,x)+dot(w,dx))/sum(w)
        root=sqrt.(w./s.temperature)
        a=root.*x; da=root.*dx.+a.*dw./(2w)
        b=dot(a,a)
        a./b,(da.-a.*(2dot(a,da)/b))./b
    end
    for (i,(p,q)) in enumerate(pairs),heat in (false,true)
        a,b=species[p],species[q]
        light,heavy=a.mass<=b.mass ? (a,b) : (b,a)
        # Maxwellian moment relaxation closure, with collision partners
        # weighted by charge squared and thermal exchange by reduced mass.
        fraction=heavy.density*heavy.charge^2/sum(s.density*s.charge^2 for (idx,s) in enumerate(species) if idx!=(a.mass<=b.mass ? p : q))
        rate=light.collision_frequency*fraction*(heat ? 2a.mass*b.mass/(a.mass+b.mass)^2 : 1.)
        k=2i-1+Int(heat)
        for j in 1:ns
            v=view(cols,j,:,k);dv=view(tangent,j,:,k)
            for (r,sgn) in ((p,1.),(q,-1.))
                u,du=dual(j,r,heat)
                idx=((r-1)*nv*nμ+1):(r*nv*nμ)
                v[idx].=sgn.*u;dv[idx].=sgn.*du
            end
            factor=sqrt(rate/dot(v,v))
            dv.=(dv.-v.*(dot(v,dv)/dot(v,v))).*factor
            v.*=factor
        end
    end
    cols,tangent
end

function gk_exchange!(out,h,cols,dh=nothing,dcols=nothing)
    loss=0.
    ns=size(cols,1)
    @inbounds for k in axes(cols,3),j in 1:ns
        a=zero(eltype(h));da=zero(a)
        for i in axes(cols,2)
            l=j+(i-1)*ns
            a+=cols[j,i,k]*h[l]
            dh===nothing || (da+=cols[j,i,k]*dh[l]+dcols[j,i,k]*h[l])
        end
        loss+=abs2(a)
        for i in axes(cols,2)
            l=j+(i-1)*ns
            out[l]-=dh===nothing ? cols[j,i,k]*a : cols[j,i,k]*da+dcols[j,i,k]*a
        end
    end
    loss
end

# Reuse a mode-private column for the pair reductions, keeping the
# contiguous spatial index innermost on both passes.
function gk_exchange_slab!(out,h,cols,scratch)
    ns=size(cols,1);loss=0.
    @inbounds for k in axes(cols,3)
        fill!(scratch,0)
        for i in axes(cols,2)
            base=(i-1)*ns
            @simd for j in 1:ns
                scratch[j]+=cols[j,i,k]*h[base+j]
            end
        end
        for j in 1:ns
            loss+=abs2(scratch[j])
        end
        for i in axes(cols,2)
            base=(i-1)*ns
            @simd for j in 1:ns
                out[base+j]-=cols[j,i,k]*scratch[j]
            end
        end
    end
    loss
end

function gk_exchange_projection(cols,basis)
    ns,np=size(basis);n=size(basis[1],1)
    reduced=zeros(ns,3np,size(cols,3))
    for j in 1:ns,p in 1:np
        block=view(cols,j,(p-1)*n+1:p*n,:)
        reduced[j,3p-2:3p,:].=basis[j,p]'*block
    end
    reduced
end

struct GKKinetics
    phase::GKPhaseGrid
    species::Vector{GKSpecies}
    energy::Array{Float64,4}
    weight::Array{Float64,4}
    exchange_columns::Array{Float64,3}
    collision_basis::Matrix{Matrix{Float64}}
    mirror_faces::Array{Float64,4}
    electromagnetic::Float64
    debye_length::Float64
    boltzmann_response::Float64
end

function GKKinetics(phase::GKPhaseGrid, species; electromagnetic=0.0, debye_length=0.0,adiabatic_Te=nothing)
    ns, nv, nμ, np = phase.shape
    length(species) == np && isfinite(electromagnetic) && isfinite(debye_length) &&
        electromagnetic >= 0 && debye_length >= 0 ||
        throw(ArgumentError("invalid electromagnetic or Debye scale"))
    density_charge = sum(s -> s.charge * s.density, species)
    if adiabatic_Te===nothing
        abs(density_charge) <= 1e-12 * sum(s -> abs(s.charge) * s.density, species) ||
            throw(ArgumentError("gyrokinetic equilibrium must be quasineutral"))
    else
        isfinite(adiabatic_Te) && adiabatic_Te>0 && all(s->s.charge>0,species) && iszero(electromagnetic) ||
            throw(ArgumentError("Boltzmann electrons require positive ion species and electrostatic fields"))
    end
    energy, weight = zeros(phase.shape), zeros(phase.shape)
    basis = Matrix{Matrix{Float64}}(undef, ns, np)
    for (p, s) in pairs(species), j in 1:ns
        for m in 1:nμ, k in 1:nv
            energy[j, k, m, p] = s.mass * phase.v[k, p]^2 / 2 + phase.μ[m, p] * phase.B[j]
        end
        cell_weights = view(weight, j, :, :, p)
        cell_weights .= exp.(-view(energy, j, :, :, p) ./ s.temperature) .* transpose(phase.μ_measure) .* phase.v_measure
        # The flux-tube spatial Jacobian 1/B cancels the velocity
        # Jacobian B. Integrating this slice recovers n/B exactly.
        cell_weights .*= (s.density / phase.B[j]) / sum(cell_weights)
        density = sqrt.(vec(cell_weights))
        velocity = repeat(phase.v[:, p], nμ)
        moment_columns = hcat(density, density .* velocity,
            density .* vec(view(energy, j, :, :, p)))
        basis[j, p] = Matrix(qr(moment_columns).Q)[:, 1:3]
    end
    GKKinetics(phase, collect(species), energy, weight, first(gk_exchange_columns(phase,species,weight,energy)), basis, gk_mirror_faces(phase,weight),
        Float64(electromagnetic), Float64(debye_length),adiabatic_Te===nothing ? 0.0 : density_charge/adiabatic_Te)
end

function gyrokinetic_mode(kinetics, kx, ky)
    (; phase, species, energy, weight, electromagnetic, debye_length) = kinetics
    ns, nv, nμ, np = phase.shape
    coupling, induction = zeros(phase.shape), zeros(phase.shape)
    drift, drive, flux_weight = zeros(phase.shape), zeros(phase.shape), zeros(phase.shape)
    polarization, ampere = zeros(ns), zeros(ns)
    gyro_diffusion = zeros(ns,np)
    mean_mode = iszero(kx) && iszero(ky)
    for j in 1:ns
        gxx, gxy, gyy = phase.metric[:, j]
        kn = (gxx * kx + gxy * ky) / sqrt(gxx)
        kb = ky * sqrt(gyy - gxy^2 / gxx)
        kperp = hypot(kn, kb)
        B = phase.B[j]
        polarization[j] = debye_length^2 * kperp^2 / B
        # Modified Boltzmann response with the zonal component removed.
        iszero(ky) || (polarization[j]+=kinetics.boltzmann_response/B)
        ampere[j] = electromagnetic > 0 && !mean_mode ? kperp^2 / (electromagnetic * B) : 1.0
        for p in 1:np, m in 1:nμ, k in 1:nv
            s = species[p]
            v, μ = phase.v[k, p], phase.μ[m, p]
            # A velocity-space collision also displaces the guiding centre.
            # D_perp = nu*T/(m*Omega^2); the global k=0 invariants survive.
            gyro_diffusion[j,p] = s.collision_frequency * s.mass*s.temperature *
                kperp^2/(s.charge*B)^2
            I = CartesianIndex(j, k, m, p)
            ρ = sqrt(2μ * B * s.mass) / (abs(s.charge) * B)
            J0 = bessel_j0(kperp * ρ)
            flux_weight[I] = J0 * sqrt(weight[I] * B / s.temperature)
            coupling[I] = s.charge * J0 * sqrt(weight[I] / s.temperature)
            polarization[j] += s.charge^2 * weight[I] * max(0.0, 1 - J0^2) / s.temperature
            if electromagnetic > 0 && !mean_mode
                induction[I] = v * coupling[I]
                ampere[j] += induction[I]^2
            end
            κn, κb = phase.curvature[:, j]
            gn, gb = phase.gradB[:, j]
            drift[I] = (s.mass * v^2 * (kb * κn - kn * κb) +
                μ * B * (kb * gn - kn * gb)) / (s.charge * B)
            drive[I] = ky * (s.density_gradient +
                (energy[I] / s.temperature - 1.5) * s.temperature_gradient) *
                J0 * sqrt(s.temperature * weight[I])
        end
    end
    GKMode(kx, ky, coupling, induction, polarization, ampere, drift, drive, flux_weight, gyro_diffusion)
end

@inline function perpendicular_bracket(phase, j)
    gxx, gxy, gyy = phase.metric[:, j]
    sqrt(gxx * gyy - gxy^2) / phase.B[j]
end

# z = sqrt(T/F0) g in the discrete phase measure. h is the derivative
# of the positive free-energy quadratic with respect to z. The negative
# rank-one Ampère term eliminates the canonical parallel vector potential.
function gk_fields(z, mode)
    ns = size(z, 1)
    phi, A = zeros(ComplexF64, ns), zeros(ComplexF64, ns)
    h = copy(z)
    for j in 1:ns
        slice = view(z, j, :, :, :)
        u = view(mode.orbit_factor, j, :, :, :)
        a = view(mode.electromagnetic_factor, j, :, :, :)
        if mode.potential_diagonal[j] > 0
            phi[j] = dot(u, slice) / mode.potential_diagonal[j]
        end
        A[j] = dot(a, slice) / mode.ampere_diagonal[j]
        view(h, j, :, :, :) .+= u .* phi[j] .- a .* A[j]
    end
    (; h, phi, A)
end

# A discrete Maxwellian must stream along constant-energy characteristics.
# For f=sqrt(w), summing f_k S(f)_k up to velocity face k+1/2 gives
# c_k f_k f_{k+1} = sum_{l<=k} v_l f_l D_s f_l. The upper flux is zero
# by velocity symmetry. Opposite signs at each face preserve skew symmetry.
# Reflect f itself across the outer half cells, exactly as for h.
function gk_mirror_faces(phase,weight,dweight=nothing)
    ns,nv,nμ,np=phase.shape
    faces=zeros(ns,nv-1,nμ,np)
    for p=1:np,m=1:nμ,j=1:ns
        l=j>1 ? j-1 : phase.periodic ? ns : 1
        r=j<ns ? j+1 : phase.periodic ? 1 : ns
        flux=dflux=0.
        for k=1:nv÷2
            u=sqrt(weight[j,k,m,p])
            v=sqrt(weight[j,k+1,m,p])
            left=sqrt(weight[l,k,m,p])
            right=sqrt(weight[r,k,m,p])
            speed=phase.v[k,p]/(2phase.ds)
            flux+=speed*u*(right-left)
            c=flux/(u*v)
            if dweight!==nothing
                du=dweight[j,k,m,p]/(2u)
                dv=dweight[j,k+1,m,p]/(2v)
                dflux+=speed*(du*(right-left)+u*(dweight[r,k,m,p]/(2right)-dweight[l,k,m,p]/(2left)))
                c=dflux/(u*v)-c*(du/u+dv/v)
            end
            isfinite(c) || throw(DomainError(c,"unresolved equilibrium mirror flux"))
            faces[j,k,m,p]=faces[j,nv-k,m,p]=c
        end
    end
    faces
end

function mirror_flux!(out,h,faces)
    ns,nv,nμ,np=size(h)
    @inbounds for p=1:np,m=1:nμ,k=1:nv-1
        @simd for j=1:ns
            c=faces[j,k,m,p]
            out[j,k,m,p]+=c*h[j,k+1,m,p]
            out[j,k+1,m,p]-=c*h[j,k,m,p]
        end
    end
    out
end

function streaming_mirror!(out, h, phase, species, faces=GKKinetics(phase,species).mirror_faces)
    ns, nv, nμ, np = phase.shape
    @inbounds for p in 1:np, m in 1:nμ, k in 1:nv
        stream = phase.v[k, p] / (2phase.ds)
        out[1,k,m,p] -= stream*h[2,k,m,p]
        @simd for j in 2:ns-1
            out[j,k,m,p] = (out[j,k,m,p] + stream*h[j-1,k,m,p]) - stream*h[j+1,k,m,p]
        end
        out[ns,k,m,p] += stream*h[ns-1,k,m,p]
        if phase.periodic && iszero(phase.twist)
            out[ns,k,m,p] -= stream*h[1,k,m,p]
            out[1,k,m,p] += stream*h[ns,k,m,p]
        end
    end
    if !phase.periodic
        @inbounds for p in 1:np, m in 1:nμ, k in (nv ÷ 2 + 1):nv
            opposite = nv + 1 - k
            reflection = phase.v[k, p] / (2phase.ds)
            out[1, k, m, p] += reflection * h[1, opposite, m, p]
            out[1, opposite, m, p] -= reflection * h[1, k, m, p]
            out[ns, k, m, p] -= reflection * h[ns, opposite, m, p]
            out[ns, opposite, m, p] += reflection * h[ns, k, m, p]
        end
    end
    mirror_flux!(out,h,faces)
end

# S maps the first endpoint wavevector to the last. Scatter both
# skew-adjoint entries once per retained edge. Missing links have zero data.
function twist_streaming!(out,h,phase,modes)
    iszero(phase.twist) && return
    jump=round(Int,phase.twist*modes.ky/modes.kx)
    !iszero(jump) && isapprox(jump*modes.kx,phase.twist*modes.ky;rtol=1e-12) ||
        throw(ArgumentError("nonintegral parallel Fourier shift"))
    ns,nv,nmu,np=phase.shape
    cutoff=maximum(first,modes.indices)
    for (left,(m,n)) in pairs(modes.indices)
        partner=m-jump*n
        abs(partner)<=cutoff || continue
        right=(partner+cutoff)*(2cutoff+1)+n+cutoff+1
        for p in 1:np, mu in 1:nmu, k in 1:nv
            speed=phase.v[k,p]/(2phase.ds)
            out[right][ns,k,mu,p]-=speed*h[left][1,k,mu,p]
            out[left][1,k,mu,p]+=speed*h[right][ns,k,mu,p]
        end
    end
end

function gk_linear_terms(z, kinetics, mode)
    fields = gk_fields(z, mode)
    (; h, phi, A) = fields
    (; phase, species, collision_basis) = kinetics
    ns, nv, nμ, np = phase.shape
    conservative = -im .* mode.drift_frequency .* h
    streaming_mirror!(conservative, h, phase, species, kinetics.mirror_faces)
    drive, collision = zeros(ComplexF64, phase.shape), zeros(ComplexF64, phase.shape)
    for p in 1:np, j in 1:ns
        for m in 1:nμ, k in 1:nv
            χ = phi[j] - phase.v[k, p] * A[j]
            drive[j, k, m, p] = im * mode.gradient_force[j, k, m, p] *
                χ * perpendicular_bracket(phase, j)
        end
        s = species[p]
        if s.collision_frequency > 0
            y = vec(view(h, j, :, :, p))
            Q = collision_basis[j, p]
            view(collision, j, :, :, p) .= reshape(-s.collision_frequency .* (y - Q * (Q' * y)) .- mode.gyro_diffusion[j,p] .* y, nv, nμ)
        end
    end
    gk_exchange!(collision,h,kinetics.exchange_columns)
    (; fields, conservative, drive, collision)
end

function gk_linear_operator(kinetics, mode; matrix_free=false)
    if matrix_free
        !iszero(kinetics.phase.twist) && !iszero(mode.ky) &&
            throw(ArgumentError("twisted modes require the entire coupled radial chain"))
        return function (v)
            t=gk_linear_terms(reshape(v,kinetics.phase.shape),kinetics,mode)
            vec(t.conservative.+t.drive.+t.collision)
        end
    end
    n = prod(kinetics.phase.shape)
    operator = Matrix{ComplexF64}(undef, n, n)
    state = zeros(ComplexF64, kinetics.phase.shape)
    for k in 1:n
        state[k] = 1
        terms = gk_linear_terms(state, kinetics, mode)
        operator[:, k] .= vec(terms.conservative + terms.drive + terms.collision)
        state[k] = 0
    end
    operator
end

# Localized electrostatic eigenmodes on the unwrapped field line.
# z is the perturbed distribution in entropy coordinates, h=z+U*phi.
# Retain the field as an algebraic unknown rather than constructing a
# dense all-velocity coupling. Inflow is zero, outgoing flux determined
# by h at the boundary. No reflection or parallel periodic closure.
function ballooning_spectrum(kin,ky,ratio;dimension=42)
    ph=kin.phase
    ns,nv,nmu,np=ph.shape
    !ph.periodic && kin.boltzmann_response>0 && iszero(kin.electromagnetic) &&
        all(s->iszero(s.collision_frequency),kin.species) && ky>0 && ratio>0 && ns>=8 ||
        throw(ArgumentError("open collisionless electrostatic ballooning spectrum required"))
    mode=gyrokinetic_mode(kin,0.,ky)
    n=prod(ph.shape)
    idx=LinearIndices(ph.shape)
    rows=Int[]; cols=Int[]; vals=ComplexF64[]
    entry(i,j,v)=(push!(rows,i); push!(cols,j); push!(vals,v))
    field=repeat(collect(1:ns),nv*nmu*np)
    U=sparse(1:n,field,vec(mode.orbit_factor),n,ns)
    for p=1:np,m=1:nmu,k=1:nv,j=1:ns
        i=idx[j,k,m,p]
        a=ph.v[k,p]/(2ph.ds)
        entry(i,i,-im*mode.drift_frequency[i]-(j==1 || j==ns ? abs(a) : 0.))
        j>1 && entry(i,i-1,a)
        j<ns && entry(i,i+1,-a)
        k<nv && entry(i,i+ns,kin.mirror_faces[j,k,m,p])
        k>1 && entry(i,i-ns,-kin.mirror_faces[j,k-1,m,p])
    end
    L=sparse(rows,cols,vals,n,n)
    D=sparse(1:n,field,[im*mode.gradient_force[i]*perpendicular_bracket(ph,field[i]) for i in 1:n],n,ns)
    G=L*U+D
    pol=mode.potential_diagonal
    # Independent Maxwellian <J0^2>=exp(-b)I0(b), evaluated with the
    # bounded integral so large arguments near the ends cannot overflow.
    flr_error=0.
    for j=1:ns
        b=ph.metric[3,j]*ky^2/ph.B[j]^2
        analytic=kin.boltzmann_response+kin.debye_length^2*ph.metric[3,j]*ky^2
        for s in kin.species
            u=b*s.mass*s.temperature/s.charge^2
            analytic+=s.charge^2*s.density/s.temperature*
                sum(-expm1(-u*(1-cospi((l-.5)/128))) for l=1:128)/128
        end
        flr_error=max(flr_error,abs(ph.B[j]*pol[j]-analytic)/analytic)
    end
    # Shift-invert Arnoldi around ion diamagnetic frequencies. Accept
    # only converged eigenpairs of the original (unshifted) equation.
    omega=maximum(abs(s.density_gradient*s.temperature/s.charge) for s in kin.species)*ky
    scale=max(omega,ratio)
    best=nothing
    dim=min(n,dimension)
    V=zeros(ComplexF64,n,dim+1)
    for shift in (scale*(.25+.5im),scale*(.25+1im),scale*(.25+2im))
        M=lu([shift*I-L -G; -transpose(U) spdiagm(0=>pol)])
        H=zeros(ComplexF64,dim+1,dim)
        V[:,1]=normalize!(randn(MersenneTwister(1729),ComplexF64,n))
        for j=1:dim
            a=M\vcat(V[:,j],zeros(ComplexF64,ns))
            y=view(a,1:n)
            Q=view(V,:,1:j)
            for pass=1:2
                c=Q'*y
                H[1:j,j].+=c
                mul!(y,Q,c,-1.,1.)
            end
            H[j+1,j]=norm(y)
            iszero(H[j+1,j]) && throw(ErrorException("incomplete Krylov basis"))
            V[:,j+1].=y./H[j+1,j]
        end
        eig=eigen(H[1:dim,:])
        for l in eachindex(eig.values)
            lambda=shift-inv(eig.values[l])
            isfinite(lambda) && real(lambda)>0 && (best===nothing || real(lambda)>real(best.lambda)) || continue
            z=view(V,:,1:dim)*eig.vectors[:,l]
            phi=(transpose(U)*z)./pol
            residual=norm(L*z+G*phi-lambda*z)/(scale*norm(z))
            residual<1e-7 || continue
            end_fraction=norm(phi[[1,ns]])/norm(phi)
            best=(;lambda,residual,end_fraction,flr_error)
        end
    end
    best===nothing && throw(ErrorException("no resolved unstable ballooning mode"))
    best
end

function gyrokinetic_spectrum(kinetics, kx, ky)
    mode = gyrokinetic_mode(kinetics, kx, ky)
    eigenvalues = eigvals(gk_linear_operator(kinetics, mode))
    sort!(eigenvalues; by=real, rev=true)
    (; growth=real.(eigenvalues), angular_frequency=-imag.(eigenvalues))
end

function leading_gk_mode(kinetics, kx, ky)
    mode = gyrokinetic_mode(kinetics, kx, ky)
    operator = gk_linear_operator(kinetics, mode)
    solution = eigen(operator)
    i = argmax(real.(solution.values))
    unit = zeros(ComplexF64, length(solution.values))
    unit[i] = 1
    left = transpose(solution.vectors) \ unit
    right = reshape(solution.vectors[:, i], kinetics.phase.shape)
    value = solution.values[i]
    gap = minimum(abs(value - x) for (j, x) in pairs(solution.values) if j != i)
    gap > 64eps(Float64) * max(1.0, abs(value)) ||
        throw(DomainError(gap, "the selected gyrokinetic eigenvalue is multiple"))
    (; mode, value, left, right)
end

function gk_kinetic_geometry_direction(kinetics, scales, trace)
    (; phase, species, weight) = kinetics
    ns, nv, nμ, np = phase.shape
    δB = trace.samples[1, 1:ns] ./ scales.field_T
    δBprime = trace.samples[2, 1:ns] .* (scales.gyroradius_m / scales.field_T)
    δmetric = trace.samples[7:9, 1:ns]
    δκ = trace.samples[3:4, 1:ns] .* scales.gyroradius_m
    δg = trace.samples[5:6, 1:ns] .* scales.gyroradius_m
    δμ = -phase.μ .* (sum(trace.samples[1, :]) / sum(trace.geometry.strength_T))
    δenergy, δweight = zeros(phase.shape), zeros(phase.shape)
    δbracket = zeros(ns)
    for j in 1:ns
        B = phase.B[j]
        gxx, gxy, gyy = phase.metric[:, j]
        a, b, c = δmetric[:, j]
        δbracket[j] = perpendicular_bracket(phase, j) *
            ((a * gyy + gxx * c - 2gxy * b) / (2(gxx * gyy - gxy^2)) - δB[j] / B)
        for p in 1:np
            E = view(δenergy, j, :, :, p)
            w = view(weight, j, :, :, p)
            for m in 1:nμ
                E[:, m] .= δμ[m, p] * B + phase.μ[m, p] * δB[j]
            end
            average = sum(w .* E) / sum(w)
            view(δweight, j, :, :, p) .= w .* ((average .- E) ./ species[p].temperature .- δB[j] / B)
        end
    end
    (; δB, δBprime, δmetric, δκ, δg, δμ, δenergy, δweight, δbracket)
end

function gk_mode_geometry_direction(kinetics, mode, geometry)
    (; phase, species, energy, weight, electromagnetic, debye_length) = kinetics
    (; kx, ky) = mode
    (; δB, δmetric, δκ, δg, δμ, δenergy, δweight) = geometry
    ns, nv, nμ, np = phase.shape
    δcoupling, δinduction = zeros(phase.shape), zeros(phase.shape)
    δdrift, δdrive = zeros(phase.shape), zeros(phase.shape)
    δpolarization, δampere = zeros(ns), zeros(ns)
    δgyro_diffusion = zeros(ns,np)
    for j in 1:ns
        gxx, gxy, gyy = phase.metric[:, j]
        a, b, c = δmetric[:, j]
        kn = (gxx * kx + gxy * ky) / sqrt(gxx)
        kb = ky * sqrt(gyy - gxy^2 / gxx)
        δkn = (a * kx + b * ky) / sqrt(gxx) - kn * a / (2gxx)
        δkb = ky * (c - 2gxy * b / gxx + gxy^2 * a / gxx^2) / (2sqrt(gyy - gxy^2 / gxx))
        kperp2 = kn^2 + kb^2
        δkperp2 = 2(kn * δkn + kb * δkb)
        B = phase.B[j]
        δvacuum = (δkperp2 - kperp2 * δB[j] / B) / B
        δpolarization[j] = debye_length^2 * δvacuum
        iszero(ky) || (δpolarization[j]-=kinetics.boltzmann_response*δB[j]/B^2)
        δampere[j] = electromagnetic > 0 ? δvacuum / electromagnetic : 0.0
        κn, κb = phase.curvature[:, j]
        gn, gb = phase.gradB[:, j]
        δκn, δκb = δκ[:, j]
        δgn, δgb = δg[:, j]
        for p in 1:np, m in 1:nμ, k in 1:nv
            s = species[p]
            v, μ = phase.v[k, p], phase.μ[m, p]
            I = CartesianIndex(j, k, m, p)
            x = sqrt(kperp2 * 2μ * s.mass / B) / abs(s.charge)
            δgyro_diffusion[j,p] = mode.gyro_diffusion[j,p] * (δkperp2/kperp2 - 2δB[j]/B)
            dx = x / 2 * (δkperp2 / kperp2 + δμ[m, p] / μ - δB[j] / B)
            J0 = bessel_j0(x)
            δJ0 = -bessel_j1(x) * dx
            sqrt_weight_factor = δweight[I] / (2weight[I])
            δgyro = δJ0 + J0 * sqrt_weight_factor
            δcoupling[I] = s.charge * sqrt(weight[I] / s.temperature) * δgyro
            δpolarization[j] += s.charge^2 / s.temperature *
                (δweight[I] * (1 - J0^2) - 2weight[I] * J0 * δJ0)
            if electromagnetic > 0
                δinduction[I] = v * δcoupling[I]
                δampere[j] += 2mode.electromagnetic_factor[I] * δinduction[I]
            end
            drift_kn = δkb * κn + kb * δκn - δkn * κb - kn * δκb
            drift_gn = δkb * gn + kb * δgn - δkn * gb - kn * δgb
            δdrift[I] = (s.mass * v^2 * drift_kn + μ * B * drift_gn +
                (δμ[m, p] * B + μ * δB[j]) * (kb * gn - kn * gb)) /
                (s.charge * B) - mode.drift_frequency[I] * δB[j] / B
            drive = s.density_gradient + (energy[I] / s.temperature - 1.5) * s.temperature_gradient
            δdrive[I] = ky * sqrt(s.temperature * weight[I]) *
                (δgyro * drive + J0 * δenergy[I] / s.temperature * s.temperature_gradient)
        end
    end
    (; δcoupling, δinduction, δpolarization, δampere, δdrift, δdrive, δgyro_diffusion)
end

function gk_geometry_action(kinetics, scales, mode, z, trace)
    (; phase, species, weight, energy, collision_basis) = kinetics
    ns, nv, nμ, np = phase.shape
    iszero(mode.kx) && iszero(mode.ky) &&
        throw(ArgumentError("the mean gauge mode has no selected gyrokinetic eigenvalue"))
    geometry = gk_kinetic_geometry_direction(kinetics, scales, trace)
    δmode = gk_mode_geometry_direction(kinetics, mode, geometry)
    (; h, phi, A) = gk_fields(z, mode)
    δphi, δA = zeros(ComplexF64, ns), zeros(ComplexF64, ns)
    δh = zeros(ComplexF64, phase.shape)
    for j in 1:ns
        δu = view(δmode.δcoupling, j, :, :, :)
        δa = view(δmode.δinduction, j, :, :, :)
        slice = view(z, j, :, :, :)
        δphi[j] = (dot(δu, slice) - δmode.δpolarization[j] * phi[j]) / mode.potential_diagonal[j]
        δA[j] = (dot(δa, slice) - δmode.δampere[j] * A[j]) / mode.ampere_diagonal[j]
        view(δh, j, :, :, :) .= δu .* phi[j] .+ view(mode.orbit_factor, j, :, :, :) .* δphi[j] .-
            δa .* A[j] .- view(mode.electromagnetic_factor, j, :, :, :) .* δA[j]
    end
    δaction = -im .* (δmode.δdrift .* h .+ mode.drift_frequency .* δh)
    streaming_mirror!(δaction, δh, phase, species, kinetics.mirror_faces)
    mirror_flux!(δaction,h,gk_mirror_faces(phase,weight,geometry.δweight))
    for p in 1:np, j in 1:ns
        s = species[p]
        bracket = perpendicular_bracket(phase, j)
        for m in 1:nμ, k in 1:nv
            I = CartesianIndex(j, k, m, p)
            v = phase.v[k, p]
            χ, δχ = phi[j] - v * A[j], δphi[j] - v * δA[j]
            δaction[I] += im * ((δmode.δdrive[I] * χ + mode.gradient_force[I] * δχ) * bracket +
                mode.gradient_force[I] * χ * geometry.δbracket[j])
        end
        s.collision_frequency == 0 && continue
        Q = collision_basis[j, p]
        orthogonal(x) = x - Q * (Q' * x)
        y = vec(view(h, j, :, :, p))
        δy = vec(view(δh, j, :, :, p))
        w = sqrt.(vec(view(weight, j, :, :, p)))
        δw = vec(view(geometry.δweight, j, :, :, p)) ./ (2w)
        E = vec(view(energy, j, :, :, p)) ./ s.temperature
        δE = vec(view(geometry.δenergy, j, :, :, p)) ./ s.temperature
        v = repeat(phase.v[:, p], nμ) ./ sqrt(s.temperature / s.mass)
        X = hcat(w, w .* v, w .* E)
        δX = hcat(δw, δw .* v, δw .* E .+ w .* δE)
        δPy = orthogonal(δX * (X \ y)) + X * ((X' * X) \ (δX' * orthogonal(y)))
        view(δaction, j, :, :, p) .-= reshape(s.collision_frequency .* (orthogonal(δy) .- δPy) .+ mode.gyro_diffusion[j,p] .* δy .+ δmode.δgyro_diffusion[j,p] .* y, nv, nμ)
    end
    cols,dcols=gk_exchange_columns(phase,species,weight,energy,geometry.δweight,geometry.δenergy)
    gk_exchange!(δaction,h,cols,δh,dcols)
    (;δaction,δh,δphi,δA,δmode,geometry)
end

function gk_eigenvalue_direction(kinetics, scales, leading, trace)
    tangent = gk_geometry_action(kinetics,scales,leading.mode,leading.right,trace)
    sum(leading.left .* vec(tangent.δaction))
end

"""Derivative of the physical heat-flux moment at fixed entropy coordinates."""
function gk_heat_flux_direction(kin,scales,mode,state,trace)
    g = gk_geometry_action(kin,scales,mode,state,trace)
    fields = gk_fields(state,mode)
    phase = kin.phase
    V = sum(inv,phase.B)
    dV = -sum(g.geometry.δB ./ phase.B.^2)
    heat = zeros(length(kin.species))
    for I in CartesianIndices(phase.shape)
        j,k,m,p = Tuple(I)
        v = phase.v[k,p]
        χ = -im*mode.ky*(fields.phi[j]-v*fields.A[j])
        dχ = -im*mode.ky*(g.δphi[j]-v*g.δA[j])
        correlation = real(conj(χ)*fields.h[I])
        dcorrelation = real(conj(dχ)*fields.h[I]+conj(χ)*g.δh[I])
        b = perpendicular_bracket(phase,j)
        weight = mode.orbit_factor[I]/kin.species[p].charge
        dweight = g.δmode.δcoupling[I]/kin.species[p].charge
        E = kin.energy[I]
        heat[p] += ((dcorrelation*b + correlation*(g.geometry.δbracket[j]-b*dV/V))*weight*E +
            correlation*b*(dweight*E+weight*g.geometry.δenergy[I]))/V
    end
    heat .* (scales.density_m3*scales.energy_J*scales.speed_m_s)
end

struct PerpendicularModes
    indices::Vector{NTuple{2,Int}}
    kx::Float64
    ky::Float64
    transform::Matrix{ComplexF64}
    derivative_x::Matrix{ComplexF64}
    derivative_y::Matrix{ComplexF64}
end

"""Retain |m|,|n|≤ cutoff on a sufficiently padded periodic collocation grid."""
function PerpendicularModes(cutoff, kx, ky)
    cutoff >= 1 && isfinite(kx) && isfinite(ky) && min(kx, ky) > 0 ||
        throw(ArgumentError("invalid perpendicular Fourier mesh"))
    indices = [(i, j) for i in -cutoff:cutoff for j in -cutoff:cutoff]
    nodes = 3cutoff + 1
    grid = [(i, j) for i in 0:nodes-1 for j in 0:nodes-1]
    transform = [cis(2π * (i * k + j * l) / nodes) for (i, j) in grid, (k, l) in indices]
    derivative_x = transform .* transpose(im * kx .* first.(indices))
    derivative_y = transform .* transpose(im * ky .* last.(indices))
    PerpendicularModes(indices, Float64(kx), Float64(ky), transform, derivative_x, derivative_y)
end

function exb_terms!(rhs, kinetics, modes, coefficients, linear_terms)
    (; phase, species) = kinetics
    plane = modes.transform
    count = length(coefficients)
    indices = CartesianIndices(phase.shape)
    H = Matrix{ComplexF64}(undef, count, length(indices))
    X = similar(H)
    for f in 1:count
        (; h, phi, A) = linear_terms[f].fields
        for i in 1:length(indices)
            I = indices[i]
            j, k, _, p = Tuple(I)
            v = phase.v[k, p]
            state_weight = sqrt(kinetics.weight[I] / species[p].temperature)
            X[f, i] = (phi[j] - v * A[j]) * coefficients[f].orbit_factor[I] /
                (species[p].charge * state_weight)
            H[f, i] = h[I]
        end
    end
    dXdx, dXdy = modes.derivative_x * X, modes.derivative_y * X
    dHdx, dHdy = modes.derivative_x * H, modes.derivative_y * H
    bracket = plane' * (dXdx .* dHdy .- dXdy .* dHdx)
    factor = [perpendicular_bracket(phase, j) / size(plane, 1) for j in 1:phase.shape[1]]
    for f in 1:count, i in 1:length(indices)
        rhs[f][i] -= bracket[f, i] * factor[indices[i][1]]
    end
    rhs
end

function gyrokinetic_rhs(state, kinetics, modes, coefficients; nonlinear)
    sample = gk_linear_terms(first(state), kinetics, first(coefficients))
    terms = Vector{typeof(sample)}(undef, length(state))
    terms[1] = sample
    Base.Threads.@threads for f in 2:length(terms)
        terms[f] = gk_linear_terms(state[f], kinetics, coefficients[f])
    end
    if !iszero(kinetics.phase.twist)
        twist_streaming!([a.conservative for a in terms],[a.fields.h for a in terms],kinetics.phase,modes)
    end
    rhs = [a.conservative + a.drive + a.collision for a in terms]
    nonlinear && exb_terms!(rhs, kinetics, modes, coefficients, terms)
    (; rhs, terms)
end

function gk_free_energy(state, phase, coefficients)
    norm2 = 0.0
    ns,nv,nμ,np = phase.shape
    for (z,c) in zip(state,coefficients)
        norm2 += sum(abs2,z)
        @inbounds for j in 1:ns
            charge = current = 0.0im
            for p in 1:np, m in 1:nμ, k in 1:nv
                I = CartesianIndex(j,k,m,p)
                charge += c.orbit_factor[I]*z[I]
                current += c.electromagnetic_factor[I]*z[I]
            end
            c.potential_diagonal[j] > 0 && (norm2 += abs2(charge)/c.potential_diagonal[j])
            norm2 -= abs2(current)/c.ampere_diagonal[j]
        end
    end
    phase.ds * norm2/2
end

"""Implicit midpoint update, with rejected steps leaving state and ledger untouched."""
function gk_midpoint(state, step, kinetics, modes, coefficients; nonlinear)
    middle = state
    residual = Inf
    terms = nothing
    tolerance = 8eps(Float64)^0.8
    for _ in 1:40
        evaluation = gyrokinetic_rhs(middle, kinetics, modes, coefficients; nonlinear)
        trial = state + (step / 2) * evaluation.rhs
        scale = max(maximum(norm, trial), maximum(norm, middle), floatmin(Float64))
        residual = maximum(norm, trial - middle) / scale
        if residual < tolerance
            terms = evaluation.terms
            break
        end
        middle = trial
    end
    terms === nothing && return nothing
    after = 2middle - state
    ds = kinetics.phase.ds
    power(term) = ds * sum(real(dot(entry.fields.h, getproperty(entry, term))) for entry in terms)
    (; state=after, terms, gradient_power=power(:drive), collision_power=power(:collision),
        midpoint_residual=residual)
end

function gyrokinetic_fluxes(kinetics, terms, coefficients)
    ns, nv, nμ, np = kinetics.phase.shape
    heat, particles = zeros(np), zeros(np)
    inverse_flux_volume = inv(sum(inv, kinetics.phase.B))
    for (result, mode) in zip(terms, coefficients), p in 1:np
        iszero(mode.ky) && continue
        (; phi, A, h) = result.fields
        for m in 1:nμ, k in 1:nv, j in 1:ns
            χ = phi[j] - kinetics.phase.v[k, p] * A[j]
            radial_velocity = -im * mode.ky * χ * perpendicular_bracket(kinetics.phase, j)
            transport = real(conj(radial_velocity) * h[j, k, m, p]) *
                mode.flux_weight[j, k, m, p] / sqrt(kinetics.phase.B[j]) * inverse_flux_volume
            particles[p] += transport
            heat[p] += transport * kinetics.energy[j, k, m, p]
        end
    end
    (; particles, heat)
end

const GK_PERTURBATION_SEED = 57219

function gk_seed(kinetics, modes; seed=GK_PERTURBATION_SEED, amplitude=1e-6,parallel_phase=nothing)
    isfinite(amplitude) && amplitude > 0 || throw(ArgumentError("GK seed amplitude must be positive"))
    rng = MersenneTwister(seed)
    phase = kinetics.phase
    ns,nv,nμ,np = phase.shape
    angles = isnothing(parallel_phase) ? [2π*(l-1)/(ns-Int(!phase.periodic)) for l in 1:ns] : parallel_phase
    length(angles)==ns && all(isfinite,angles) || throw(ArgumentError("invalid GK parallel seed coordinates"))
    state = [zeros(ComplexF64, phase.shape) for _ in modes.indices]
    # Sample the same smooth, real-valued initial condition on both grids.
    # All smaller perpendicular scales must be populated by the dynamics.
    for (f, (i,j)) in pairs(modes.indices)
        (i > 0 || (i == 0 && j > 0)) && max(abs(i),abs(j)) <= 1 || continue
        partner = findfirst(==((-i,-j)), modes.indices)
        for (p,s) in pairs(kinetics.species)
            a,b,c = (cis(2π*rand(rng)) for _ in 1:3)
            for m in 1:nμ, k in 1:nv, l in 1:ns
                θ = angles[l]
                I = CartesianIndex(l,k,m,p)
                profile = a*cos(θ) + b*sin(θ)*phase.v[k,p]/sqrt(s.temperature/s.mass) +
                    c*(kinetics.energy[I]/s.temperature-1.5)
                state[f][I] = amplitude*sqrt(kinetics.weight[I]*s.temperature)*profile
            end
        end
        state[partner] .= conj.(state[f])
    end
    state
end

# A mode-wise periodic seed is discontinuous on a sheared tube. Project
# both traces onto the same chain value, with a C1 blend to the unmodified
# interior. Absent partners are the zero inflow of a truncated chain.
function match_twisted_seed!(state,phase,modes,coefficients)
    iszero(phase.twist) && return state
    original=copy.(state)
    energy=gk_free_energy(original,phase,coefficients)
    jump=round(Int,phase.twist*modes.ky/modes.kx)
    indices=Dict(mode=>i for (i,mode) in pairs(modes.indices))
    ns=phase.shape[1]
    for (i,(m,n)) in pairs(modes.indices)
        (iszero(n) || max(abs(m),abs(n))>1) && continue
        for l in 1:ns
            u=(l-1)/ns
            neighbour=m+(u<.5 ? -jump : jump)*n
            partner=abs(neighbour)<=1 ? get(indices,(neighbour,n),0) : 0
            weight=cospi(u)^2
            dest=selectdim(state[i],1,l)
            if iszero(partner)
                dest.*=1-weight
            else
                other=selectdim(original[partner],1,l)
                dest.+=weight/2 .* (other.-dest)
            end
        end
    end
    # Keep the declared perturbation energy, including field energy.
    matched=gk_free_energy(state,phase,coefficients)
    matched>0 || throw(DomainError(matched,"degenerate twisted seed"))
    factor=sqrt(energy/matched)
    for mode in state
        mode.*=factor
    end
    state
end

function kinetic_balance(initial, final, contributions, unit; tolerance=1e-6)
    F = FusionConceptStage01
    T = F.Types.TypedPhysicalType(F.Types.parse_si_unit(unit), F.Types.FieldShape())
    typed(x) = F.TypedPhysicalValue(x, T)
    terms = Dict(name => typed(value) for (name, value) in contributions)
    scale = max(abs(initial), abs(final), sum(abs, values(contributions)), floatmin(Float64))
    F.independent_balance(typed(initial), typed(final), terms;
        required=collect(keys(contributions)), scale, tolerance)
end

# A real physical perturbation only needs one member of each Fourier pair.
# Contracting the padded collocation transform on plane waves gives the
# triads below exactly: no retained product can wrap around a 3K+1 grid.
function gk_step_cache(kin, modes, coeff)
    shape = kin.phase.shape
    indices = modes.indices
    active = findall(x -> x[1] > 0 || (x[1] == 0 && x[2] >= 0), indices)
    partner = [findfirst(==((-a,-b)), indices) for (a,b) in indices]
    radial = [perpendicular_bracket(kin.phase,j) for j in 1:shape[1]]
    gyro = [map((u,w) -> u / sqrt(w), c.orbit_factor, kin.weight) for c in coeff]
    for arr in gyro, (p,s) in pairs(kin.species)
        view(arr,:,:,:,p) .*= sqrt(s.temperature) / s.charge
    end
    triads = map(indices) do f
        list = Tuple{Int,Int,Float64}[]
        for (a,k) in pairs(indices)
            b = findfirst(==((f[1]-k[1],f[2]-k[2])), indices)
            isnothing(b) && continue
            cross_k = k[1]*indices[b][2] - k[2]*indices[b][1]
            iszero(cross_k) || push!(list,(a,b,cross_k*modes.kx*modes.ky))
        end
        list
    end
    nonlinear_order = sort(active;by=f->-length(triads[f]))
    ns,nv,nμ,np = shape
    projection = zeros(ns,nv,nμ,np,3)
    for p in 1:np, j in 1:ns
        projection[j,:,:,p,:] .= reshape(kin.collision_basis[j,p],nv,nμ,3)
    end
    arrays() = [zeros(ComplexF64,shape) for _ in indices]
    fields = [zeros(ComplexF64,ns,3+6np) for _ in indices]
    exchange=gk_exchange_projection(kin.exchange_columns,kin.collision_basis)
    cells = prod(shape)
    tile_size = 128
    packed_h,packed_potential,packed_rhs = if cells>=4096
        tiles = cld(cells,tile_size)
        (zeros(tile_size,2,length(indices),tiles),zeros(tile_size,2,length(indices),tiles),zeros(tile_size,2,tiles))
    else
        planes() = [zeros(cells,2) for _ in indices]
        (planes(),planes(),planes())
    end
    free_energy = [zeros(ComplexF64,ns,2) for _ in indices]
    moments = [zeros(Float64,ns,np,5) for _ in indices]
    electrostatic = Val(all(c->all(iszero,c.electromagnetic_factor),coeff))
    (;active,nonlinear_order,partner,triads,radial,gyro,projection,exchange,h=arrays(),potential=arrays(),fields,moments,free_energy,
        electrostatic,mode_norms=zeros(length(indices)),
        packed_h,packed_potential,packed_rhs,tile_size,
        rk_dots=zeros(length(indices)),
        root_B=sqrt.(kin.phase.B),powers=zeros(2,length(indices)), flux=zeros(np,2,length(indices)),
        transport=zeros(np,2),flux_volume=inv(sum(inv,kin.phase.B)))
end

gk_parallel_rhs(state,cache,enabled) =
    enabled && Threads.nthreads()>1 && length(cache.active)>1 && length(first(state))>=1024

function gk_mode_loop(f,modes,parallel)
    if parallel
        # The caller owns one chunk. Only spawn workers that have a mode to run.
        workers = min(length(modes),Threads.nthreads())
        @sync begin
            for worker in 2:workers
                Threads.@spawn for i in worker:workers:length(modes)
                    f(modes[i])
                end
            end
            for i in 1:workers:length(modes)
                f(modes[i])
            end
        end
    else
        foreach(f,modes)
    end
    nothing
end

function gk_energy_mode!(scratch,norms,mode,state,coefficients,shape,electrostatic)
    ns,nv,nμ,np = shape
    charge_current,z,c = scratch[mode],state[mode],coefficients[mode]
    fill!(charge_current,0)
    norms[mode] = sum(abs2,z)
    @inbounds for p in 1:np, m in 1:nμ, k in 1:nv
        @simd for j in 1:ns
            charge_current[j,1] += c.orbit_factor[j,k,m,p]*z[j,k,m,p]
            if !(electrostatic isa Val{true})
                charge_current[j,2] += c.electromagnetic_factor[j,k,m,p]*z[j,k,m,p]
            end
        end
    end
    nothing
end

function gk_sum_mode_energy(state,phase,coefficients,cache)
    # Preserve the scalar energy ledger's original addition order.
    norm2 = 0.0
    @inbounds for i in eachindex(state)
        c = coefficients[i]
        norm2 += cache.mode_norms[i]
        fields = cache.free_energy[i]
        for j in axes(fields,1)
            c.potential_diagonal[j] > 0 && (norm2 += abs2(fields[j,1])/c.potential_diagonal[j])
            norm2 -= abs2(fields[j,2])/c.ampere_diagonal[j]
        end
    end
    phase.ds*norm2/2
end

function gk_cached_free_energy(state,kin,coeff,cache;parallel)
    gk_mode_loop(eachindex(state),parallel) do i
        gk_energy_mode!(cache.free_energy,cache.mode_norms,i,state,coeff,kin.phase.shape,cache.electrostatic)
    end
    gk_sum_mode_energy(state,kin.phase,coeff,cache)
end

# In-place version of the same field, streaming, mirror, drive and conserving
# collision operators used in the eigensolve. Each column owns its reductions.
# Batch adjacent triads to reuse both sum planes while retaining the
# original accumulation order for each phase-space cell.
function gk_accumulate_slab!(s, potential, h, triads, tile, count)
    @inbounds for k in 2:2:length(triads)
        a,b,w = triads[k-1]
        c,d,v = triads[k]
        @simd ivdep for i in 1:count
            xr,xi = w*potential[i,1,a,tile],w*potential[i,2,a,tile]
            gr,gi = h[i,1,b,tile],h[i,2,b,tile]
            yr,yi = v*potential[i,1,c,tile],v*potential[i,2,c,tile]
            fr,fi = h[i,1,d,tile],h[i,2,d,tile]
            s[i,1,tile] = (s[i,1,tile] + (xr*gr-xi*gi)) + (yr*fr-yi*fi)
            s[i,2,tile] = (s[i,2,tile] + (xr*gi+xi*gr)) + (yr*fi+yi*fr)
        end
    end
    if isodd(length(triads))
        a,b,w = last(triads)
        @inbounds @simd ivdep for i in 1:count
            xr,xi = w*potential[i,1,a,tile],w*potential[i,2,a,tile]
            gr,gi = h[i,1,b,tile],h[i,2,b,tile]
            s[i,1,tile] += xr*gr-xi*gi
            s[i,2,tile] += xr*gi+xi*gr
        end
    end
    nothing
end

function gk_rhs!(rhs, state, kin, modes, coeff, cache; nonlinear, flux, rhs_parallel=true, finish_mode=nothing,split=:full)
    phase = kin.phase
    ns,nv,nμ,np = phase.shape
    fill!(cache.powers,0)
    flux && fill!(cache.flux,0)
    function advance_mode(f)
        @inbounds begin
        z, dz, h, potential = state[f], rhs[f], cache.h[f], cache.potential[f]
        c, gyro = coeff[f], cache.gyro[f]
        fields,stats = cache.fields[f],cache.moments[f]
        electrostatic = cache.electrostatic isa Val{true}
        fill!(fields,0)
        fill!(stats,0)
        # The reduction order at each field-line point is unchanged. Walking
        # those points together makes every read of a mode contiguous.
        for p in 1:np, m in 1:nμ, k in 1:nv
            @simd for j in 1:ns
                I = CartesianIndex(j,k,m,p)
                fields[j,1] += c.orbit_factor[I]*z[I]
                electrostatic || (fields[j,2] += c.electromagnetic_factor[I]*z[I])
            end
        end
        @simd for j in 1:ns
            fields[j,1] = c.potential_diagonal[j] > 0 ? fields[j,1]/c.potential_diagonal[j] : 0.0im
            electrostatic || (fields[j,2] /= c.ampere_diagonal[j])
        end
        for p in 1:np
            col=3p-1
            for m in 1:nμ, k in 1:nv
                velocity = phase.v[k,p]
                @simd for j in 1:ns
                    I = CartesianIndex(j,k,m,p)
                    phi,avec = fields[j,1],fields[j,2]
                    hi = z[I] + c.orbit_factor[I]*phi
                    electrostatic || (hi -= c.electromagnetic_factor[I]*avec)
                    h[I] = hi
                    χ = electrostatic ? phi : phi - velocity*avec
                    potential[I] = gyro[I]*χ*cache.radial[j]
                    injection = split===:stiff ? 0im : im*c.gradient_force[I]*χ*cache.radial[j]
                    stats[j,p,1] += real(conj(hi)*injection)
                    dz[I] = split===:stiff ? 0im : -im*c.drift_frequency[I]*hi + injection
                    fields[j,col+1] += cache.projection[I,1]*hi
                    fields[j,col+2] += cache.projection[I,2]*hi
                    fields[j,col+3] += cache.projection[I,3]*hi
                    if flux
                        transport = real(conj(-im*c.ky*χ)*hi)*cache.radial[j]*
                            c.flux_weight[I]/cache.root_B[j]*cache.flux_volume
                        stats[j,p,4] += transport
                        stats[j,p,5] += transport*kin.energy[I]
                    end
                end
            end
        end
        if split!==:explicit
        moments=view(fields,:,3:2+3np)
        exchange=view(fields,:,3+3np:2+6np)
        cache.powers[2,f]-=gk_exchange_slab!(exchange,moments,cache.exchange,view(fields,:,3+6np))
        for p in 1:np
            frequency=kin.species[p].collision_frequency
            col=3p-3
            for m in 1:nμ, k in 1:nv
                @simd for j in 1:ns
                    I = CartesianIndex(j,k,m,p)
                    a=cache.projection[I,1];b=cache.projection[I,2];d=cache.projection[I,3]
                    residual=h[I]-(a*moments[j,col+1]+b*moments[j,col+2]+d*moments[j,col+3])
                    dz[I]+=a*exchange[j,col+1]+b*exchange[j,col+2]+d*exchange[j,col+3]
                    dz[I] -= frequency*residual + c.gyro_diffusion[j,p]*h[I]
                    stats[j,p,2] += abs2(residual)
                    stats[j,p,3] += abs2(h[I])
                end
            end
        end
        end
        for j in 1:ns, p in 1:np
            cache.powers[1,f] += stats[j,p,1]
            cache.powers[2,f] -= kin.species[p].collision_frequency*stats[j,p,2] +
                c.gyro_diffusion[j,p]*stats[j,p,3]
            if flux
                cache.flux[p,1,f] += stats[j,p,4]
                cache.flux[p,2,f] += stats[j,p,5]
            end
        end
        split===:explicit || streaming_mirror!(dz,h,phase,kin.species,kin.mirror_faces)
        other = cache.partner[f]
        if other != f
            cache.h[other] .= conj.(h)
            cache.potential[other] .= conj.(potential)
            view(cache.powers,:,other) .= view(cache.powers,:,f)
            flux && (view(cache.flux,:,:,other) .= view(cache.flux,:,:,f))
        end
        if nonlinear && !(cache.packed_h isa Array{Float64,4})
            packed_h,packed_x=cache.packed_h[f],cache.packed_potential[f]
            paired_h,paired_x=cache.packed_h[other],cache.packed_potential[other]
            @simd for i in eachindex(h)
                hv,xv=h[i],potential[i]
                packed_h[i,1]=real(hv)
                packed_h[i,2]=imag(hv)
                packed_x[i,1]=real(xv)
                packed_x[i,2]=imag(xv)
                if other!=f
                    paired_h[i,1]=real(hv)
                    paired_h[i,2]=-imag(hv)
                    paired_x[i,1]=real(xv)
                    paired_x[i,2]=-imag(xv)
                end
            end
        end
        end
    end
    cells = length(first(state))
    parallel = gk_parallel_rhs(state,cache,rhs_parallel)
    gk_mode_loop(advance_mode,cache.active,parallel)
    split===:explicit || twist_streaming!(rhs,cache.h,phase,modes)
    if split===:stiff
        for f in cache.active
            other=cache.partner[f]
            other==f || (rhs[other].=conj.(rhs[f]))
        end
        return nothing
    end
    function convolution_tile!(f,lo,hi)
        @inbounds begin
        dest=rhs[f]
        if nonlinear && !isempty(cache.triads[f])
            packed=cache.packed_rhs[f]
            @simd for i in lo:hi
                packed[i,1]=real(dest[i])
                packed[i,2]=imag(dest[i])
            end
            for (a,b,weight) in cache.triads[f]
                x,g=cache.packed_potential[a],cache.packed_h[b]
                @simd for i in lo:hi
                    xr,xi=weight*x[i,1],weight*x[i,2]
                    gr,gi=g[i,1],g[i,2]
                    packed[i,1]+=xr*gr-xi*gi
                    packed[i,2]+=xr*gi+xi*gr
                end
            end
            @simd for i in lo:hi
                dest[i]=ComplexF64(packed[i,1],packed[i,2])
            end
        end
        other=cache.partner[f]
        if other!=f
            conjugate=rhs[other]
            @simd for i in lo:hi
                conjugate[i]=conj(dest[i])
            end
        end
        end
        nothing
    end
    # For a short triad list packing both quadratures costs more memory
    # traffic than the products. Each destination owns its entire reduction.
    if finish_mode!==nothing && cache.packed_h isa Array{Float64,4} && maximum(length,cache.triads)<=8
        gk_mode_loop(cache.nonlinear_order,parallel) do f
            dest=rhs[f]
            if nonlinear
                for (a,b,w) in cache.triads[f]
                    x=cache.potential[a];y=cache.h[b]
                    @inbounds @simd for i in eachindex(dest)
                        dest[i]+=(w*x[i])*y[i]
                    end
                end
            end
            finish_mode(f)
        end
    elseif nonlinear && cache.packed_h isa Array{Float64,4}
        # Keep every mode needed by this slab in adjacent pages. A worker reuses
        # one pair of accumulation planes for all of the slab's output modes.
        block_potential,block_h,block_sum=cache.packed_potential,cache.packed_h,cache.packed_rhs
        gk_mode_loop(axes(block_potential,4),parallel) do tile
            offset=(tile-1)*cache.tile_size
            count=min(cache.tile_size,cells-offset)
            @inbounds for f in eachindex(rhs)
                source_h,source_potential=cache.h[f],cache.potential[f]
                @simd ivdep for i in 1:count
                    hv,pv=source_h[offset+i],source_potential[offset+i]
                    block_h[i,1,f,tile]=real(hv)
                    block_h[i,2,f,tile]=imag(hv)
                    block_potential[i,1,f,tile]=real(pv)
                    block_potential[i,2,f,tile]=imag(pv)
                end
            end
            @inbounds for f in cache.nonlinear_order
                dest=rhs[f]
                triads=cache.triads[f]
                if !isempty(triads)
                    @simd ivdep for i in 1:count
                        block_sum[i,1,tile]=real(dest[offset+i])
                        block_sum[i,2,tile]=imag(dest[offset+i])
                    end
                    gk_accumulate_slab!(block_sum,block_potential,block_h,triads,tile,count)
                    @simd ivdep for i in 1:count
                        dest[offset+i]=ComplexF64(block_sum[i,1,tile],block_sum[i,2,tile])
                    end
                end
                other=cache.partner[f]
                if other!=f
                    conjugate=rhs[other]
                    @simd ivdep for i in 1:count
                        conjugate[offset+i]=conj(dest[offset+i])
                    end
                end
            end
        end
        finish_mode===nothing || gk_mode_loop(finish_mode,cache.active,parallel)
    else
        # On small phase grids, finish the RK update with the output mode so
        # it needs no separate parallel pass.
        gk_mode_loop(cache.nonlinear_order,parallel) do f
            for lo in 1:256:cells
                convolution_tile!(f,lo,min(lo+255,cells))
            end
            if finish_mode!==nothing
                finish_mode(f)
            end
        end
    end
    nothing
end

# Sparse descriptor for (I - τ A) z = b. Auxiliary potential and
# three moments/species keep the streaming stencil sparse in h = z + u φ.
function gk_stiff_block(kin,c,τ,projection,periodic)
    ph=kin.phase
    ns,nv,nm,np=ph.shape;n=prod(ph.shape)
    idx=LinearIndices(ph.shape);f(j)=n+j;q(j,p,r)=n+ns+(j-1)*3np+3(p-1)+r
    rows=Int[];cols=Int[];vals=Float64[]
    function put(i,j,a)
        iszero(a) && return
        push!(rows,i);push!(cols,j);push!(vals,a)
    end
    d=projection
    for j in 1:ns
        U=view(c.orbit_factor,j,:,:,:)
        gauge=c.potential_diagonal[j]==0
        put(f(j),f(j),gauge ? 1. : c.potential_diagonal[j]+sum(abs2,U))
        R=d[j,:,:]*d[j,:,:]'
        for p in 1:np
            ν=kin.species[p].collision_frequency
            for r in 1:3
                put(q(j,p,r),q(j,p,r),1.)
            end
            for m in 1:nm,k in 1:nv
                i=idx[j,k,m,p];u=c.orbit_factor[i]
                put(i,i,1+τ*(ν+c.gyro_diffusion[j,p]))
                gauge || put(f(j),i,-u)
                put(i,f(j),-u)
                speed=-τ*ph.v[k,p]/(2ph.ds)
                (periodic || j>1) && put(i,idx[mod1(j-1,ns),k,m,p],speed)
                (periodic || j<ns) && put(i,idx[mod1(j+1,ns),k,m,p],-speed)
                k<nv && put(i,idx[j,k+1,m,p],-τ*kin.mirror_faces[j,k,m,p])
                k>1 && put(i,idx[j,k-1,m,p],τ*kin.mirror_faces[j,k-1,m,p])
                for r in 1:3
                    v=kin.collision_basis[j,p][(m-1)*nv+k,r]
                    put(q(j,p,r),i,-v);put(i,q(j,p,r),-τ*ν*v)
                    for a in 1:np,b in 1:3
                        put(i,q(j,a,b),τ*v*R[3p-3+r,3a-3+b])
                    end
                end
            end
        end
    end
    N=q(ns,np,3)
    sparse(rows,cols,vals,N,N)
end

# A shift by jump*n partitions the retained radial modes into open paths.
# Solve positive ky paths once and reconstruct their conjugate partners.
function gk_stiff_chains(phase,modes,active)
    jump=round(Int,phase.twist*modes.ky/modes.kx)
    isapprox(jump*modes.kx,phase.twist*modes.ky;rtol=1e-12) ||
        throw(ArgumentError("nonintegral stiff chain shift"))
    lookup=Dict(idx=>i for (i,idx) in pairs(modes.indices))
    groups=Vector{Int}[]
    for (i,(m,n)) in pairs(modes.indices)
        step=jump*n
        if iszero(step)
            i in active && push!(groups,[i])
        elseif n>0 && !haskey(lookup,(m+step,n))
            path=Int[]
            k=m
            while haskey(lookup,(k,n))
                push!(path,lookup[(k,n)])
                k-=step
            end
            push!(groups,path)
        end
    end
    groups
end

function gk_stiff_factor(kin,coeff,τ,projection,path,modes)
    ph=kin.phase
    periodic=iszero(ph.twist) || iszero(last(modes.indices[first(path)]))
    blocks=[gk_stiff_block(kin,coeff[f],τ,projection,periodic) for f in path]
    stride=size(first(blocks),1)
    matrix=blockdiag(blocks...)
    ns,nv,nm,np=ph.shape
    # I - τ A, with the exact opposite signs of twist_streaming!.
    for a in 1:length(path)-1, p in 1:np, m in 1:nm, k in 1:nv
        left=(a-1)*stride+LinearIndices(ph.shape)[1,k,m,p]
        right=left+stride+ns-1
        coupling=τ*ph.v[k,p]/(2ph.ds)
        matrix[left,right]=-coupling
        matrix[right,left]=coupling
    end
    # UMFPACK's complex RHS overload on a real factor allocates scratch.
    # Each independent chain owns both quadratures and all auxiliary rows.
    b=zeros(size(matrix,1),2)
    (;factor=lu(matrix),stride,b,y=similar(b))
end

function gk_stiff_solve!(out,rhs,coeff,entry,path)
    (;factor,stride,b,y)=entry
    @inbounds for (a,f) in pairs(path)
        offset=(a-1)*stride
        x=rhs[f]
        for i in eachindex(x)
            b[offset+i,1]=real(x[i])
            b[offset+i,2]=imag(x[i])
        end
    end
    ldiv!(y,factor,b)
    @inbounds for (a,f) in pairs(path)
        offset=(a-1)*stride
        z=out[f];u=coeff[f].orbit_factor
        ns=size(z,1);n=length(z)
        for i in eachindex(z)
            j=offset+n+mod1(i,ns)
            z[i]=complex(y[offset+i,1]-u[i]*y[j,1],y[offset+i,2]-u[i]*y[j,2])
        end
    end
end

# Implicit midpoint for the streaming, mirror and collision generator A.
# Solve (I-dt A/2) m = z in the real conjugate Fourier subspace. The
# midpoint entropy production is evaluated independently of the state norm.
function gk_midpoint_stiff!(z,dt,kin,modes,coeff,cache,buffers,parallel,factors)
    mid,r,shadow,p,v,s,t,action=buffers
    inner(x,y)=sum(i->real(dot(x[i],y[i])),eachindex(x))
    function apply!(y,x)
        gk_rhs!(action,x,kin,modes,coeff,cache;nonlinear=false,flux=false,rhs_parallel=parallel,split=:stiff)
        for i in eachindex(x)
            @. y[i]=x[i]-(dt/2)*action[i]
        end
    end
    limit=(16eps(Float64))^2*inner(z,z)
    if factors!==nothing
        # A fixed Strang half-step reuses the exact same LU. Check the
        # original operator and allow one residual refinement for roundoff.
        function correction(a)
            path=factors.paths[a]
            τ=dt/2
            entry=factors.entries[a]
            if entry===nothing || entry.τ!=τ
                entry=(;τ,lu=gk_stiff_factor(kin,coeff,τ,cache.exchange,path,modes))
                factors.entries[a]=entry
            end
            gk_stiff_solve!(s,r,coeff,entry.lu,path)
            for f in path
                mid[f].+=s[f]
                other=cache.partner[f]
                other==f || (mid[other].=conj.(mid[f]))
            end
        end
        for i in eachindex(z)
            fill!(mid[i],0);copyto!(r[i],z[i])
        end
        for iter in 1:2
            gk_mode_loop(correction,eachindex(factors.paths),parallel)
            apply!(v,mid)
            for i in eachindex(z)
                @. r[i]=z[i]-v[i]
            end
            if inner(r,r)<=4limit
                for i in eachindex(z)
                    @. z[i]+=dt*action[i]
                end
                return sum(view(cache.powers,2,:))*kin.phase.ds
            end
        end
        # Do not admit a stale factor after an unsuccessful solve.
        fill!(factors.entries,nothing)
        !iszero(kin.phase.twist) && return nothing
    end
    apply!(v,z)
    for i in eachindex(z)
        copyto!(mid[i],z[i])
        @. r[i]=z[i]-v[i]
        copyto!(shadow[i],r[i]);copyto!(p[i],r[i])
    end
    ρ=inner(r,r)
    for iter in 1:64
        inner(r,r)<=limit && break
        apply!(v,p)
        α=ρ/inner(shadow,v)
        isfinite(α) || return nothing
        for i in eachindex(z)
            @. mid[i]+=α*p[i]
            @. s[i]=r[i]-α*v[i]
        end
        inner(s,s)<=limit && break
        apply!(t,s)
        ω=inner(t,s)/inner(t,t)
        isfinite(ω) && !iszero(ω) || return nothing
        for i in eachindex(z)
            @. mid[i]+=ω*s[i]
            @. r[i]=s[i]-ω*t[i]
        end
        next=inner(shadow,r)
        β=(next/ρ)*(α/ω)
        isfinite(β) || return nothing
        for i in eachindex(z)
            @. p[i]=r[i]+β*(p[i]-ω*v[i])
        end
        ρ=next
    end
    apply!(v,mid)
    for i in eachindex(z)
        @. r[i]=z[i]-v[i]
    end
    inner(r,r)<=4limit || return nothing
    power=sum(view(cache.powers,2,:))*kin.phase.ds
    for i in eachindex(z)
        @. z[i]+=dt*action[i]
    end
    power
end

# Third-order relaxation RK. For the quadratic GK free energy the scalar
# relaxation coefficient is analytic. Both the physical clock and the
# independent drive/collision integrals advance by the relaxed step.
function gk_relax_step!(trial, state, dt, kin, modes, coeff, cache, work; nonlinear, flux, rhs_parallel=true,
        shell_sampler=nothing,mode_sampler=nothing,split=:full)
    k, stage, increment, h0 = work
    drive = collision = numerator = 0.0
    transport = cache.transport
    fill!(transport,0)
    shell_sampler===nothing || fill!(shell_sampler.trial,0)
    mode_sampler===nothing || fill!(mode_sampler.trial,0)
    for stage_index in 1:3
        y = stage_index == 1 ? state : stage
        weight = stage_index == 3 ? 2/3 : 1/6
        function finish_mode(i)
            if stage_index == 1
                copyto!(h0[i],cache.h[i])
                @. stage[i] = state[i] + dt*k[i]
                @. increment[i] = weight*k[i]
            else
                dot_product = 0.0
                h, initial_h, slope = cache.h[i], h0[i], k[i]
                @inbounds @simd for j in eachindex(h)
                    dot_product += real(conj(h[j]-initial_h[j])*slope[j])
                end
                # The opposite Fourier mode is the exact conjugate. It has
                # identical real work and energy and is never read as a stage.
                partner=cache.partner[i]
                cache.rk_dots[i]=cache.rk_dots[partner]=dot_product
                if stage_index == 2
                    @. stage[i] = state[i] + (dt/4)*(6increment[i] + k[i])
                end
                @. increment[i] += weight*k[i]
                if stage_index == 3
                    gk_energy_mode!(cache.free_energy,cache.mode_norms,i,increment,coeff,kin.phase.shape,cache.electrostatic)
                    if partner!=i
                        cache.mode_norms[partner]=cache.mode_norms[i]
                        cache.free_energy[partner].=conj.(cache.free_energy[i])
                    end
                end
            end
            nothing
        end
        gk_rhs!(k,y,kin,modes,coeff,cache;nonlinear,flux,rhs_parallel,finish_mode,split)
        drive += weight*sum(view(cache.powers,1,:))
        collision += weight*sum(view(cache.powers,2,:))
        if flux
            if mode_sampler!==nothing
                @inbounds for i in eachindex(cache.flux)
                    mode_sampler.trial[i]+=weight*cache.flux[i]
                end
            end
            shell_sampler===nothing || accumulate_gk_shell_stage!(shell_sampler,kin,coeff,cache,weight)
            for j in axes(transport,2), p in axes(transport,1)
                transport[p,j]+=weight*sum(view(cache.flux,p,j,:))
            end
        end
        if stage_index != 1
            for dot_product in cache.rk_dots
                numerator += weight*dot_product
            end
        end
    end
    denominator = 2gk_sum_mode_energy(increment,kin.phase,coeff,cache)/kin.phase.ds
    τ = iszero(denominator) ? dt : 2numerator/denominator
    isfinite(τ) && 0.85dt <= τ <= 1.15dt || return nothing
    for i in cache.active
        @. trial[i] = state[i] + τ*increment[i]
        other=cache.partner[i]
        other==i || (trial[other].=conj.(trial[i]))
    end
    (;dt=τ,drive=drive*kin.phase.ds,collision=collision*kin.phase.ds,transport)
end

function gk_shear_remap!(state,scratch,phase,modes,coefficients,ticks,time,shear,indices)
    for j in keys(ticks)
        iszero(j) && continue
        shift=trunc(Int,-shear*j*modes.ky*time/modes.kx)
        ticks[j]=(ticks[j][2],shift)
    end
    all(a->a[1]==a[2],values(ticks)) && return 0.0
    foreach(z->fill!(z,0),scratch)
    loss=0.0
    for (i,(kx,ky)) in pairs(modes.indices)
        previous,current=ticks[ky]
        target=get(indices,(kx+current-previous,ky),0)
        if target==i
            copyto!(scratch[i],state[i])
        else
            before=gk_free_energy((state[i],),phase,(coefficients[i],))
            if iszero(target)
                loss+=before
            elseif before>0
                # Transport the amplitude in the free-energy norm. The field
                # response metric changes with kx through gyroaveraging.
                after=gk_free_energy((state[i],),phase,(coefficients[target],))
                after>0 || throw(DomainError(after,"nonpositive destination GK free-energy norm"))
                @. scratch[target]=sqrt(before/after)*state[i]
            end
        end
    end
    foreach(copyto!,state,scratch)
    loss
end

# Signed fluxes can nearly cancel across many thousands of relaxed steps.
@inline function gk_accumulate_flux!(total,correction,p,j,x)
    a=total[p,j]
    b=a+x
    correction[p,j]+=abs(a)>=abs(x) ? (a-b)+x : (x-b)+a
    total[p,j]=b
end

# Keep the two signed Fourier entries through RK accumulation. Each
# canonical pair is reported once, already summed, including the singleton DC.
function gk_mode_windows(sampler,modes,cache,scales,sampled,particles,heat)
    all(>(0),sampled) || return (;status="incomplete_window",sampled)
    np=size(cache.flux,1)
    integrated=reshape(sampler.total.+sampler.low,np,2,length(modes.indices),2)
    units=(scales.density_m3*scales.speed_m_s,scales.density_m3*scales.energy_J*scales.speed_m_s)
    rows=map(cache.active) do f
        m,n=modes.indices[f]
        other=cache.partner[f]
        function component(k)
            [[(integrated[p,k,f,j]+(other==f ? 0. : integrated[p,k,other,j]))/sampled[j]*units[k]
                for p in 1:np] for j in 1:2]
        end
        (;m,n,multiplicity=other==f ? 1 : 2,particles_m2_s=component(1),heat_W_m2=component(2))
    end
    # Roundoff is measured against transported magnitude, including temporal
    # cancellation. This is a reconstruction check, not a convergence gate.
    residual=zeros(np,2,2)
    magnitude=reshape(sampler.magnitude,np,2,length(modes.indices),2)
    for j in 1:2, k in 1:2, p in 1:np
        key=k==1 ? :particles_m2_s : :heat_W_m2
        reconstructed=sum(r->getproperty(r,key)[j][p],rows)
        target=(k==1 ? particles : heat)[p,j]
        scale=sum(view(magnitude,p,k,:,j))/sampled[j]*units[k]
        residual[p,k,j]=abs(reconstructed-target)/max(scale,abs(target),floatmin(Float64))
    end
    maximum(residual)<=1e-12 || error("GK Fourier flux reconstruction failed")
    (;status="computed",kx=modes.kx,ky=modes.ky,sampled,rows,
        particle_relative_residual=collect.(eachcol(residual[:,1,:])),
        heat_relative_residual=collect.(eachcol(residual[:,2,:])))
end

"""
Evolve the dealiased perpendicular modes on a declared normalized time window.
Compare both terminal averaging windows before interpreting the flux as saturated.
`flow_shear` is the signed shear rate in units of reference speed over gyroradius.
"""
function evolve_gyrokinetic(kinetics, scales, modes; duration, maximum_step, guard_shells::Int=0, hyper_rate::Real=0.,
        seed=GK_PERTURBATION_SEED, amplitude=1e-6, seed_parallel_phase=nothing, nonlinear=true, maximum_delta_f=Inf, extend_until_stationary=false,
        max_windows::Int=8,max_horizon::Real=16duration,deadline_ns::Union{Nothing,Integer}=nothing,
        rhs_parallel::Bool=true,on_progress=nothing,progress_stride::Int=4096,flow_shear::Real=0.0,flux_energy_edges_J=nothing,
        mode_fluxes::Bool=false,settling_duration::Real=0.,imex::Bool=false,imex_phase_limit=nothing,window_state=nothing)
    all(x -> isfinite(x) && x > 0, (duration, maximum_step)) ||
        throw(ArgumentError("GK integration window and step must be finite and positive"))
    progress_stride>0 || throw(ArgumentError("positive GK progress stride required"))
    max_windows>=1 && isfinite(max_horizon) && max_horizon>=duration ||
        throw(ArgumentError("invalid GK window or horizon cap"))
    isfinite(settling_duration) && settling_duration>=0 &&
        (iszero(settling_duration) || !extend_until_stationary || kinetics.phase.periodic) ||
        throw(ArgumentError("a shared settling interval requires fixed observation windows"))
    isfinite(flow_shear) || throw(ArgumentError("finite normalized GK flow shear required"))
    if !iszero(kinetics.phase.twist)
        modes=PerpendicularModes(maximum(first,modes.indices),abs(kinetics.phase.twist)*modes.ky,modes.ky)
    end
    guard_shells>=0 || throw(ArgumentError("negative Galerkin extension"))
    if guard_shells>0
        # Advance the extra triads in all RK stages. They take part in
        # both fields and transport and are never discarded at sampling.
        modes=PerpendicularModes(maximum(first,modes.indices)+guard_shells,modes.kx,modes.ky)
    end
    isfinite(hyper_rate) && hyper_rate>=0 && (iszero(hyper_rate) || window_state===nothing) ||
        throw(ArgumentError("invalid spectral dissipation or unsupported restart"))
    hyper_loss=0.
    # Optional controlled k^4 dissipation. Keep its work out of collisions.
    k2=[(i*modes.kx)^2+(j*modes.ky)^2 for (i,j) in modes.indices]
    hyper=hyper_rate.*(k2./maximum(k2)).^2
    sheared=!iszero(flow_shear)
    shear_loss=0.0
    if sheared
        indices=Dict(mode=>i for (i,mode) in pairs(modes.indices))
        ticks=Dict(j=>(0,0) for (_,j) in modes.indices)
        shift_rate=abs(flow_shear)*maximum(abs,keys(ticks))*modes.ky/modes.kx
        remap_span=shift_rate*(max_horizon+settling_duration)
        isfinite(remap_span) && remap_span<typemax(Int)÷4 ||
            throw(ArgumentError("GK shear remap exceeds the supported time/wavenumber resolution"))
        maximum_step=min(maximum_step,0.25/shift_rate)
    end
    coefficients = [gyrokinetic_mode(kinetics, modes.kx * i, modes.ky * j) for (i, j) in modes.indices]
    if imex
        # Resolve the thermal drift phase to the card's angular increment.
        # Also keep every represented tail drift inside one radian/step.
        worst=maximum(c->maximum(abs,c.drift_frequency),coefficients)
        thermal=maximum(coefficients) do c
            maximum(axes(kinetics.weight,4)) do p
                w=view(kinetics.weight,:,:,:,p)
                d=view(c.drift_frequency,:,:,:,p)
                sqrt(sum(i->w[i]*abs2(d[i]),eachindex(w))/sum(w))
            end
        end
        if imex_phase_limit!==nothing
            maximum_step=min(maximum_step,imex_phase_limit/thermal,inv(worst))
        end
    end
    state = gk_seed(kinetics, modes; seed, amplitude,parallel_phase=seed_parallel_phase)
    match_twisted_seed!(state,kinetics.phase,modes,coefficients)
    initial = gk_free_energy(state, kinetics.phase, coefficients)
    trial_state = similar.(state)
    cache = gk_step_cache(kinetics,modes,coefficients)
    shell_sampler=flux_energy_edges_J===nothing ? nothing : gk_shell_sampler(kinetics,scales,flux_energy_edges_J)
    mode_sampler=if mode_fluxes
        n=length(cache.flux)
        (;trial=zeros(n),total=zeros(n,2),low=zeros(n,2),magnitude=zeros(n,2))
    end
    work = ntuple(_ -> similar.(state),4)
    stiff_factors=if imex && !sheared && kinetics.phase.periodic && iszero(kinetics.electromagnetic)
        paths=gk_stiff_chains(kinetics.phase,modes,cache.active)
        (;paths,entries=Any[nothing for _ in paths])
    end
    half_state=imex ? similar.(state) : nothing
    stiff_work=imex ? ntuple(_->similar.(state),8) : nothing
    drive, collision = 0.0, 0.0
    particles, heat = zeros(length(kinetics.species), 2), zeros(length(kinetics.species), 2)
    particle_low, heat_low = similar(particles), similar(heat)
    mean_energy, sampled_time = zeros(2), zeros(2)
    equilibrium_norm = sqrt(sum(sum(view(kinetics.weight, :, :, :, p)) * s.temperature
        for (p, s) in pairs(kinetics.species)))
    delta_f = sqrt(sum(sum(abs2, entry) for entry in state)) / equilibrium_norm
    time, step, rejected, accepted = 0.0, Float64(maximum_step), 0, 0
    # Align the initial fixed step to both measurement windows. After
    # rejection only halve it, so subsequent steps retain the same factors.
    imex && (step=(duration/4)/ceil(Int,(duration/4)/step))
    clock_error=0.0
    horizon = Float64(duration)
    relative_change(x,y) = norm(x-y)/max(norm(x),norm(y),floatmin(Float64))
    flux_change = energy_change = Inf
    measurement_windows = 0
    carry=nothing
    # Private to a single launch on one frozen equilibrium. Each doubling
    # starts sampling at the preceding endpoint, never at an earlier time.
    if window_state!==nothing
        imex && !sheared && !extend_until_stationary && !mode_fluxes && shell_sampler!==nothing ||
            throw(ArgumentError("window continuation requires fixed IMEX spectral windows"))
        previous=window_state[]
        if previous!==nothing
            2previous.horizon==horizon && previous.settling_duration==settling_duration &&
                previous.initial==initial && previous.maximum_step==maximum_step &&
                previous.edges==shell_sampler.edges_J && previous.kx==modes.kx && previous.ky==modes.ky ||
                throw(ArgumentError("inconsistent IMEX window continuation"))
            if stiff_factors!==nothing
                previous.factors.paths==stiff_factors.paths || throw(ArgumentError("IMEX chains changed"))
                copyto!(stiff_factors.entries,previous.factors.entries)
            end
            for (a,b) in zip(state,previous.state)
                copyto!(a,b)
            end
            time,step,clock_error,drive,collision,delta_f,accepted,rejected=previous.clock::Tuple{Float64,Float64,Float64,Float64,Float64,Float64,Int,Int}
            carry=previous.carry
            carry===nothing || copyto!(shell_sampler.trial,carry.shell)
        end
    end
    capped=false
    deadline_reached=false
    while true
        fill!(particle_low,0); fill!(heat_low,0)
        fill!(particles,0); fill!(heat,0); fill!(mean_energy,0); fill!(sampled_time,0)
        if shell_sampler!==nothing
            fill!(shell_sampler.windows,0);fill!(shell_sampler.starts,Inf);fill!(shell_sampler.stops,0)
        end
        if mode_sampler!==nothing
            fill!(mode_sampler.total,0);fill!(mode_sampler.low,0);fill!(mode_sampler.magnitude,0)
        end
        windows = (settling_duration+horizon/2, settling_duration+3horizon/4, settling_duration+horizon)
        # A doubled horizon starts measuring exactly at the last limit.
        # Retain the unused part of the relaxed RK step straddling it.
        if carry!==nothing
            δ=time-windows[1]
            0<=δ<=carry.dt || throw(ArgumentError("uncovered interval in extended GK spectrum"))
            sampled_time[1]=δ
            particles[:,1].=δ.*carry.transport[:,1]
            heat[:,1].=δ.*carry.transport[:,2]
            mean_energy[1]=δ*carry.energy
            shell_sampler.starts[1]=windows[1];shell_sampler.stops[1]=time
            shell_sampler.windows[:,:,1].=δ.*shell_sampler.trial
            if mode_sampler!==nothing
                mode_sampler.total[:,1].=δ.*mode_sampler.trial
                mode_sampler.magnitude[:,1].=δ.*abs.(mode_sampler.trial)
            end
            carry=nothing
        end
        clip=!extend_until_stationary || shell_sampler!==nothing
        for (index, limit) in pairs(windows)
            window = index - 1
            while time < limit && delta_f <= maximum_delta_f
                if deadline_ns!==nothing && time_ns()>=deadline_ns
                    deadline_reached=true
                    break
                end
                # A relaxed step can cross a sampling boundary. Record its actual
                # physical duration; never take a roundoff-sized residual step.
                dt = imex ? step : min(step, max(limit - time, min(maximum_step, duration/8)/2))
                time + dt > time || throw(ErrorException("gyrokinetic timestep lost floating-point resolution"))
                # The relaxation method accepts at most 1.15 times the proposed
                # step. Include the first step touching a fixed sample window.
                monitor_step = on_progress !== nothing && iszero((accepted+1)%progress_stride)
                sample_flux = monitor_step || window>0 || (clip && time+1.15dt>=windows[1])
                first_loss=0.
                if imex
                    for i in eachindex(state)
                        copyto!(half_state[i],state[i])
                    end
                    first_loss=gk_midpoint_stiff!(half_state,dt/2,kinetics,modes,coefficients,
                        cache,stiff_work,rhs_parallel,stiff_factors)
                end
                trial = first_loss===nothing ? nothing : gk_relax_step!(trial_state,
                    imex ? half_state : state,dt,kinetics,modes,coefficients,
                    cache,work; nonlinear,flux=sample_flux,rhs_parallel,shell_sampler,mode_sampler,
                    split=imex ? :explicit : :full)
                if imex && trial!==nothing
                    last_loss=gk_midpoint_stiff!(trial_state,dt/2,kinetics,modes,coefficients,
                        cache,stiff_work,rhs_parallel,stiff_factors)
                    # Relaxation RK3 has τ=dt+O(dt^3). Use its actual
                    # quadrature weight on the fixed Strang clock for both
                    # drive and differential fluxes. Neither half advances
                    # the clock separately. Rejection discards all stages.
                    weight=trial.dt/dt
                    if sample_flux
                        trial.transport .*= weight
                        shell_sampler===nothing || (shell_sampler.trial .*= weight)
                        mode_sampler===nothing || (mode_sampler.trial .*= weight)
                    end
                    trial=last_loss===nothing ? nothing : (;dt,drive=weight*trial.drive,
                        collision=(first_loss+last_loss)/2,trial.transport)
                end
                if trial === nothing
                    dt>eps(Float64)*maximum_step || throw(ErrorException("GK time step exhausted"))
                    rejected += 1
                    step = dt / 2
                    continue
                end
                state, trial_state = trial_state, state
                dt = trial.dt
                if !iszero(hyper_rate)
                    before=gk_cached_free_energy(state,kinetics,coefficients,cache;parallel=false)
                    for i in eachindex(state)
                        state[i].*=exp(-dt*hyper[i])
                    end
                    hyper_loss+=before-gk_cached_free_energy(state,kinetics,coefficients,cache;parallel=false)
                end
                if sheared
                    shear_loss+=gk_shear_remap!(state,work[2],kinetics.phase,modes,coefficients,
                        ticks,time+dt,flow_shear,indices)
                end
                delta_f = sqrt(sum(sum(abs2, entry) for entry in state)) / equilibrium_norm
                drive += dt * trial.drive
                collision += dt * trial.collision
                if sample_flux
                    energy = gk_cached_free_energy(state,kinetics,coefficients,cache;
                        parallel=gk_parallel_rhs(state,cache,rhs_parallel))
                    if (extend_until_stationary || window_state!==nothing) && shell_sampler!==nothing && time+dt>windows[3]
                        carry=(;dt,energy,transport=copy(trial.transport),shell=copy(shell_sampler.trial))
                    end
                    for j in 1:2
                        # Fixed-window convergence integrates the RK step-average
                        # flux only over the portion inside each requested window.
                        exposure = !clip ? (j==window ? dt : 0.0) :
                            max(0.0,min(time+dt,windows[j+1])-max(time,windows[j]))
                        exposure>0 || continue
                        if mode_sampler!==nothing
                            @inbounds for i in eachindex(mode_sampler.trial)
                                x=exposure*mode_sampler.trial[i]
                                gk_accumulate_flux!(mode_sampler.total,mode_sampler.low,i,j,x)
                                mode_sampler.magnitude[i,j]+=abs(x)
                            end
                        end
                        if shell_sampler!==nothing
                            lo=!clip ? time : max(time,windows[j])
                            hi=!clip ? time+dt : min(time+dt,windows[j+1])
                            shell_sampler.starts[j]=min(shell_sampler.starts[j],lo)
                            shell_sampler.stops[j]=max(shell_sampler.stops[j],hi)
                            @views shell_sampler.windows[:,:,j].+=exposure.*shell_sampler.trial
                        end
                        for p in axes(particles,1)
                            gk_accumulate_flux!(particles,particle_low,p,j,exposure*trial.transport[p,1])
                            gk_accumulate_flux!(heat,heat_low,p,j,exposure*trial.transport[p,2])
                        end
                        mean_energy[j] += exposure * energy
                        sampled_time[j] += exposure
                    end
                end
                # Compensation keeps a long uniform run from advancing an
                # extra step at a window edge due to summed clock roundoff.
                increment=dt-clock_error
                next_time=time+increment
                clock_error=imex ? (next_time-time)-increment : 0.
                time=next_time
                if abs(time-limit) <= 32eps(Float64)*max(limit,1.0)
                    time=limit
                    clock_error=0.
                end
                accepted += 1
                if monitor_step
                    flux_scale = scales.density_m3 * scales.speed_m_s
                    on_progress((;accepted,rejected,normalized_step=dt,normalized_time=time,normalized_horizon=horizon,delta_f,
                        free_energy_J=energy*scales.density_m3*scales.energy_J*scales.gyroradius_m^3,
                        heat_W_m2=trial.transport[:,2].*(flux_scale*scales.energy_J),
                        particles_m2_s=trial.transport[:,1].*flux_scale))
                end
                imex || (step = min(maximum_step, dt * 1.2))
            end
            deadline_reached && break
        end
        particles .+= particle_low
        heat .+= heat_low
        measurement_windows += 1
        if all(>(0),sampled_time)
            flux_change = relative_change(heat[:,1]/sampled_time[1],heat[:,2]/sampled_time[2])
            energy_change = relative_change(mean_energy[1]/sampled_time[1],mean_energy[2]/sampled_time[2])
        end
        (deadline_reached || !extend_until_stationary || delta_f > maximum_delta_f ||
            (flux_change < 0.1 && energy_change < 0.1) ||
            gk_free_energy(state,kinetics.phase,coefficients) < 1e-12initial) && break
        if measurement_windows>=max_windows || horizon>=max_horizon || (shell_sampler!==nothing && 2horizon>max_horizon)
            capped=true
            break
        end
        horizon=min(2horizon,Float64(max_horizon))
    end
    particle_average = particles ./ transpose(sampled_time)
    heat_average = heat ./ transpose(sampled_time)
    final = gk_free_energy(state, kinetics.phase, coefficients)
    unit_energy = scales.density_m3 * scales.energy_J * scales.gyroradius_m^3
    contributions=Dict("background_gradient_drive"=>drive * unit_energy,
        "collision_dissipation"=>collision * unit_energy)
    sheared && (contributions["shear_cascade_dissipation_J"]=-shear_loss*unit_energy)
    iszero(hyper_rate) || (contributions["hyperdiffusion_J"]=-hyper_loss*unit_energy)
    balance = kinetic_balance(initial * unit_energy, final * unit_energy, contributions, "J")
    imex && !(balance.relative_defect<1e-12) &&
        throw(DomainError(balance.relative_defect,"IMEX independent free-energy balance failed"))
    heat_W_m2 = heat_average .* (scales.density_m3 * scales.energy_J * scales.speed_m_s)
    particle_m2_s = particle_average .* (scales.density_m3 * scales.speed_m_s)
    diffusivities = [iszero(s.temperature_gradient) ? missing :
        -heat_average[p, 2] * scales.speed_m_s * scales.gyroradius_m /
            (s.density * s.temperature * s.temperature_gradient) for (p, s) in pairs(kinetics.species)]
    result=(; state, balance, imex, guard_shells, hyper_loss_J=hyper_loss*unit_energy, heat_W_m2, particle_m2_s, heat_diffusivity_m2_s=diffusivities,
        free_energy_J=unit_energy .* [initial, final],
        window_free_energy_J=unit_energy .* (mean_energy ./ sampled_time),
        flux_window_change=flux_change, energy_window_change=energy_change,
        measurement_windows, averaging_window_duration=sampled_time,
        gradient_drive_J=drive*unit_energy, collision_loss_J=-collision*unit_energy,
        quasi_stationary=!deadline_reached && !capped && time >= settling_duration+horizon && final >= 1e-12initial && delta_f <= maximum_delta_f &&
            flux_change < 0.1 && energy_change < 0.1,
        bound_status=deadline_reached ? "deadline_reached" : capped ? "non_stationary_horizon_capped" : "window_evaluated",
        normalized_duration=time,spectrum_horizon=settling_duration+horizon, entropy_weighted_delta_f=delta_f,
        numerical_floor_injection_J=0.0, accepted, rejected)
    if shell_sampler!==nothing
        all(>(0),sampled_time) || throw(DomainError((;normalized_time=time,delta_f,maximum_delta_f,sampled_time),
            "gyrokinetic trajectory stopped before both declared spectral windows"))
        result=merge(result,(;energy_spectrum=gk_shell_result(shell_sampler,scales,sampled_time)))
    end
    if mode_sampler!==nothing
        mode_windows=gk_mode_windows(mode_sampler,modes,cache,scales,sampled_time,particle_m2_s,heat_W_m2)
        result=merge(result,(;mode_windows))
    end
    if window_state!==nothing && !deadline_reached && time>=settling_duration+horizon
        window_state[]=(;state,factors=stiff_factors,horizon,settling_duration,initial,maximum_step,edges=shell_sampler.edges_J,
            kx=modes.kx,ky=modes.ky,clock=(time,step,clock_error,drive,collision,delta_f,accepted,rejected),
            carry=time>settling_duration+horizon ? carry : nothing)
    end
    sheared ? merge(result,(;shear_cascade_dissipation_J=shear_loss*unit_energy)) : result
end
