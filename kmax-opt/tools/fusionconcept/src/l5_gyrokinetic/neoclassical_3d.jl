const GK_ELEMENTARY_CHARGE = FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C

"""Local Maxwellian parameters. Gradients are signed outward log derivatives."""
struct NeoclassicalSpecies
    mass_kg::Float64
    charge_number::Int
    density_m3::Float64
    temperature_J::Float64
    density_gradient_m_inv::Float64
    temperature_gradient_m_inv::Float64
    thermal_scattering_s_inv::Float64

    function NeoclassicalSpecies(mass, charge, density, temperature, dn, dT, ν)
        all(isfinite, (mass, density, temperature, dn, dT, ν)) &&
            min(mass, density, temperature, ν) > 0 && charge isa Integer && charge != 0 ||
            throw(ArgumentError("invalid charged Maxwellian species or collision frequency"))
        new(mass, charge, density, temperature, dn, dT, ν)
    end
end

# Bounce-integrated unit-speed radial drift and Lorentz conductance. Panel
# quadrature uses q = sqrt(1-λB) so the turning-point 1/q cancels analytically.
# The drift ordinate excludes the signed factor m*v^2/(Z*e).
function bounce_panel(B, curvature, gradB, radial_metric, ds, j, λ)
    t0, t1 = zero(λ), one(λ)
    x0, x1 = 1 - λ * B[j], 1 - λ * B[j+1]
    if real(x0) <= 0
        t0 = x0 / (x0 - x1)
        x0 = zero(x0)
    elseif real(x1) <= 0
        t1 = x0 / (x0 - x1)
        x1 = zero(x1)
    end
    q0, q1 = sqrt(x0), sqrt(x1)
    bounce_weight = 2ds * (t1 - t0) / (q0 + q1)
    drift, lorentz = zero(λ), zero(λ)
    for u in ((1 - inv(sqrt(3))) / 2, (1 + inv(sqrt(3))) / 2)
        q = (1 - u) * q0 + u * q1
        t = t0 + u * (q0 + q) / (q0 + q1) * (t1 - t0)
        b = (1 - t) * B[j] + t * B[j+1]
        κ = (1 - t) * curvature[j] + t * curvature[j+1]
        g = (1 - t) * gradB[j] + t * gradB[j+1]
        ∇r = sqrt((1 - t) * radial_metric[j] + t * radial_metric[j+1])
        drift -= (q^2 * κ + (1 - q^2) * g / 2) * ∇r / b
        lorentz += 2λ * q^2 / b
    end
    (bounce_weight * drift / 2, bounce_weight * lorentz / 2)
end

struct BounceCell{T}
    first::Int
    last::Int
    source::T
    conductance::T
end

function bounce_cells(B, curvature, gradB, radial_metric, ds, λ, Δλ)
    result = BounceCell{typeof(λ)}[]
    first = 0
    for j in eachindex(B)
        if real(λ * B[j]) < 1
            iszero(first) && (first = j)
        elseif first > 0
            if first > 1
                drift, lorentz = zero(λ), zero(λ)
                for k in first-1:j-1
                    a, b = bounce_panel(B, curvature, gradB, radial_metric, ds, k, λ)
                    drift += a
                    lorentz += b
                end
                push!(result, BounceCell(first, j-1, drift * Δλ, lorentz / Δλ))
            end
            first = 0
        end
    end
    result
end

# Split the pitch mesh at all changes of connectivity. The cell-centred
# collision flux on a merged branch is the sum of all incoming child fluxes.
# Deeply trapped tips have zero flux. An open orbit terminates the trapped
# branch in the passing reservoir (zero leading-order passing correction).
function pitch_diffusion(arc, B, curvature, gradB, radial_metric, pitch_cells)
    pitch_cells >= 4 || throw(ArgumentError("need at least four pitch cells"))
    extrema = [1; [j for j in 2:length(B)-1
        if (real(B[j]) - real(B[j-1])) * (real(B[j+1]) - real(B[j])) <= 0];
        length(B)]
    breaks = unique(sort(inv.(B[extrema]); by=real))
    N = typeof(first(breaks))
    diffusion = zero(N)
    closed_cells = 0
    previous = BounceCell{N}[]
    incoming = N[]
    ds = arc[2] - arc[1]
    span = real(last(breaks) - first(breaks))
    for n in length(breaks):-1:2
        high, low = breaks[n], breaks[n-1]
        real(high) > real(low) || continue
        cells = max(2, ceil(Int, pitch_cells * real(high - low) / span))
        Δλ = (high - low) / cells
        for k in 1:cells
            λ = high - (k - 0.5) * Δλ
            current = bounce_cells(B, curvature, gradB, radial_metric, ds, λ, Δλ)
            outgoing = zeros(N, length(current))
            for (i, orbit) in pairs(current)
                flux = sum((incoming[j] for (j, child) in pairs(previous)
                    if orbit.first <= child.first <= orbit.last); init=zero(N))
                center_flux = flux + orbit.source / 2
                diffusion += center_flux^2 / orbit.conductance
                outgoing[i] = flux + orbit.source
            end
            closed_cells += length(current)
            previous, incoming = current, outgoing
        end
    end
    # Both signs of v_parallel are included in the bounce measure. The
    # isotropic pitch average adds 1/2 to the λ integral along one leg.
    volume_m_T_inv = ds * (sum(inv, B) - (inv(first(B)) + inv(last(B))) / 2)
    (; coefficient=diffusion / (2volume_m_T_inv), closed_cells)
end

# Single-main-ion, zero-shift Chang-Hinton thermal conduction. The pitch
# diffusion below describes a different (non-omnigenous 1/nu) mechanism:
# in an axisymmetric torus the orbit-averaged radial drift can vanish even
# though collisions scatter ions between finite-width banana orbits.
# nu_ii is the inverse Braginskii ion collision time from the shell model.
# rho uses sqrt(T/m), bounce transit uses sqrt(2T/m), T is in joules.
function banana_plateau_transport(mass,T,omega,nu_ii,q,R,epsilon)
    all(x->isfinite(x) && x>0,(mass,T,omega,q,R,epsilon)) &&
        isfinite(nu_ii) && nu_ii>=0 && epsilon<1 ||
        throw(DomainError((q,R,epsilon,nu_ii),"invalid nested circular surface"))
    v=sqrt(T/mass)
    rho=v/omega
    star=q*R*nu_ii/(sqrt(2)*v*epsilon^1.5)
    g=1+1.5epsilon^2
    banana=g*(.66+1.88sqrt(epsilon)-1.54epsilon)/(1+1.03sqrt(star)+.31star)
    ps=.58star*epsilon/(1+.74star*epsilon^1.5)*(g-sqrt(1-epsilon^2))
    scale=2nu_ii*(q*rho)^2/epsilon^1.5
    chi=scale*(banana+ps)
    isfinite(chi) && chi>=0 || throw(DomainError(chi,"invalid trapped-ion heat transport"))
    (;chi,star,banana_m2_s=scale*banana,pfirsch_schlueter_m2_s=scale*ps)
end

function monoenergetic_transport(tube::FluxTubeGeometry; pitch_cells=64, reference_radius_m)
    isfinite(reference_radius_m) && reference_radius_m > 0 ||
        throw(ArgumentError("the ripple normalization radius must be positive"))
    B = tube.strength_T
    result = pitch_diffusion(tube.arc_m, B, tube.geodesic_curvature_m_inv,
        tube.binormal_log_strength_m_inv, view(tube.contravariant_metric, 1, :), pitch_cells)
    reference_B = sum(B) / length(B)
    # Convention: D_11(v) = 2*sqrt(2)/(9π) * ε_eff^(3/2) *
    # (v ρ / Rref)^2/ν, calibrated to the classical ripple normalization.
    normalization = 9π / (2sqrt(2)) * (reference_B * reference_radius_m)^2
    (; result..., ripple_3_2=normalization * result.coefficient,
        reference_field_T=reference_B, reference_radius_m=Float64(reference_radius_m))
end

"""
Differentiate the smooth, discrete pitch solve along the coil tangent.
Seed or pitch topology changes are nonsmooth and require one-sided checks.
"""
function monoenergetic_direction(trace; pitch_cells=64, reference_radius_m)
    tube = trace.geometry
    h = 1e-26
    vary(x, j) = complex.(x, h .* view(trace.samples, j, :))
    B = vary(tube.strength_T, 1)
    result = pitch_diffusion(tube.arc_m, B, vary(tube.geodesic_curvature_m_inv, 4),
        vary(tube.binormal_log_strength_m_inv, 6),
        vary(view(tube.contravariant_metric, 1, :), 7), pitch_cells)
    normalization = 9π / (2sqrt(2)) * (sum(B) / length(B) * reference_radius_m)^2
    (; coefficient=imag(result.coefficient) / h,
        ripple_3_2=imag(normalization * result.coefficient) / h)
end

# With constant ν, the Maxwellian moments of v^4 are Γ(7/2+k)/Γ(3/2)
# for x^k, x=m v²/(2T). Coulomb test-particle scaling ν(v)∝v⁻³ raises
# the gamma argument by 3/2. Callers choose the collision law explicitly.
function thermal_moments(species, coefficient, coulomb_speed_scaling)
    (; mass_kg, charge_number, temperature_J, thermal_scattering_s_inv) = species
    base = coefficient * (2temperature_J / (charge_number * GK_ELEMENTARY_CHARGE))^2 /
        thermal_scattering_s_inv
    shift = coulomb_speed_scaling ? 5.0 : 3.5
    moment = base * (coulomb_speed_scaling ? 48 / sqrt(π) : 15 / 4)
    moment, shift * moment, shift * (shift + 1) * moment
end

"""Solve the affine ambipolar flux equation within the leading 1/ν ordering."""
function ambipolar_transport(species, coefficient; coulomb_speed_scaling=true, electric_field_V_m=nothing)
    length(species) >= 2 && any(s -> s.charge_number < 0, species) &&
        any(s -> s.charge_number > 0, species) ||
        throw(ArgumentError("ambipolar transport requires positive and negative species"))
    isfinite(coefficient) && coefficient > 0 ||
        throw(DomainError(coefficient, "zero or invalid radial diffusion leaves the ambipolar root undetermined"))
    moments = [thermal_moments(s, coefficient, coulomb_speed_scaling) for s in species]
    forces = [s.density_gradient_m_inv - 1.5s.temperature_gradient_m_inv for s in species]
    charges = [s.charge_number for s in species]
    offsets = [-s.density_m3 * (m[1] * force + m[2] * s.temperature_gradient_m_inv)
        for (s, m, force) in zip(species, moments, forces)]
    slopes = [s.density_m3 * m[1] * s.charge_number * GK_ELEMENTARY_CHARGE / s.temperature_J
        for (s, m) in zip(species, moments)]
    Er = electric_field_V_m === nothing ? -dot(charges, offsets) / dot(charges, slopes) : electric_field_V_m
    isfinite(Er) || throw(ArgumentError("finite radial electric field required"))
    particle_flux = offsets + Er * slopes
    heat_flux = [-s.density_m3 * s.temperature_J *
        (m[2] * (force - s.charge_number * GK_ELEMENTARY_CHARGE * Er / s.temperature_J) +
         m[3] * s.temperature_gradient_m_inv)
        for (s, m, force) in zip(species, moments, forces)]
    conductive_chi = [m[3] - m[2]^2 / m[1] for m in moments]
    charge_flux = charges .* particle_flux
    (; electric_field_V_m=Er, particle_flux_m2_s=particle_flux, energy_flux_W_m2=heat_flux,
        heat_diffusivity_m2_s=conductive_chi, particle_diffusivity_m2_s=first.(moments),
        ambipolar_residual=abs(sum(charge_flux)) / max(maximum(abs, charge_flux), eps()),
         particle_field_response_m2_s_per_V_m=slopes, bootstrap_current_A_m2=missing)
end

"""Linearized Maxwellian first-moment collision step for the section flow.

`rates[a,b]` is a symmetric friction coefficient in kg m⁻³ s⁻¹. The common
flow is a null mode. Advance the relative flows in the mass metric, including
the slow ion mode even when electron friction is stiff.
"""
function parallel_momentum_evolution(species, spectrum, energy_ratio, probability, duration_s, coulomb_log;
        start_s=0.,background_m_s=zeros(length(species)))
    all(x->isfinite(x)&&x>0,(duration_s,coulomb_log)) ||
        throw(ArgumentError("positive momentum evolution time and Coulomb logarithm required"))
    n=getproperty.(species,:density_m3)
    m=getproperty.(species,:mass_kg)
    T=getproperty.(species,:temperature_J)
    Z=getproperty.(species,:charge_number)
    ρ=n.*m
    isfinite(start_s) && start_s>=0 && length(background_m_s)==length(n) && all(isfinite,background_m_s) ||
        throw(ArgumentError("invalid incoming parallel momentum state"))
    raw=vec(sum(spectrum;dims=1))./n
    initial=raw.+background_m_s
    rates=zeros(length(n),length(n))
    for a in eachindex(n),b in 1:a-1
        μ=m[a]*m[b]/(m[a]+m[b])
        κ=Z[a]*Z[b]*GK_ELEMENTARY_CHARGE^2/(4π*8.8541878128e-12)
        rates[a,b]=rates[b,a]=4sqrt(2π)/3*n[a]*n[b]*κ^2*coulomb_log/(μ*(T[a]/m[a]+T[b]/m[b])^1.5)
    end
    L=Diagonal(vec(sum(rates;dims=2)))-rates
    w=sqrt.(ρ)
    modes=eigen(Symmetric(L./(w*w')))
    λ=max.(0.,modes.values)
    λ[1]=0. # The exact common-flow null mode.
    vectors=modes.vectors
    common_flow=dot(ρ,initial)/sum(ρ)
    modes_at_start=exp.(-start_s.*λ).*(vectors'*(w.*(initial.-common_flow)))
    modes_at_start[1]=0.
    start_flow=common_flow .+ (vectors*modes_at_start)./w
    transfer=w.*(vectors*(expm1.(-duration_s.*λ).*modes_at_start))
    # Reconstruct the transfer from each pair's time-integrated force.
    # expm1(x)/x stays close to one for a slow mode.
    average=[iszero(x) ? 1. : -expm1(-x)/x for x in duration_s.*λ]
    mean_relative_flow=(vectors*(average.*modes_at_start))./w
    pair_impulse=duration_s.*rates.*(mean_relative_flow'.-mean_relative_flow)
    received=vec(sum(pair_impulse;dims=2))
    scale=max(sum(abs,pair_impulse),sum(abs,ρ.*initial),floatmin(Float64))
    residual=max(abs(sum(received)),norm(received-transfer,1))/scale
    final=start_flow.+received./ρ
    # Linearized shifted Maxwellian. Normalization uses the actual energy
    # quadrature so the applied spectrum carries the measured first moment.
    shape=probability.*energy_ratio
    shape./=sum(shape)
    corrected=spectrum.+shape*transpose(n.*(common_flow.+mean_relative_flow.-raw))
    dissipated_J_m3=-dot(received,(start_flow.+final)./2)
    linearization=maximum(abs.(final)./sqrt.(T./m))
    (;particle_m2_s=corrected,initial_m_s=start_flow,final_m_s=final,background_m_s,start_s,duration_s,coulomb_log,
        background_feedback="evolved_parallel_first_moment",final_background_m_s=final.-raw,
        pair_impulse_kg_m2_s=collect.(eachcol(pair_impulse)),residual,dissipated_J_m3,linearization,
        qualified=residual<1e-12 && isfinite(linearization) && linearization<0.3)
end

"""
Local monoenergetic parallel response with the charge of the field species
held in a prescribed background. Use a compatible periodic trace; the odd
pitch moment is lost if only the bounce-averaged trapped equation is solved.
"""
function monoenergetic_parallel_response(tube, species, energy_ratio, electric_field,
        pitch_count; coulomb_speed_scaling,section=nothing,collision_model=:lorentz,parallel_field=nothing)
    collision_model in (:lorentz,:kim_linearized) || throw(ArgumentError("unsupported parallel collision operator"))
    restore=collision_model===:kim_linearized
    s_count = length(tube.arc_m) - 1
    n = s_count * pitch_count
    ds = tube.arc_m[2] - tube.arc_m[1]
    B = tube.strength_T
    metric = view(tube.contravariant_metric, 1, :)
    v = sqrt(2species.temperature_J * energy_ratio / species.mass_kg)
    ν = species.thermal_scattering_s_inv / (coulomb_speed_scaling ? energy_ratio^1.5 : 1.0)
    q = species.charge_number * GK_ELEMENTARY_CHARGE
    force = species.density_gradient_m_inv +
        (energy_ratio - 1.5) * species.temperature_gradient_m_inv - q * electric_field / species.temperature_J
    Δξ = 2 / pitch_count
    ξ = range(-1 + Δξ / 2; step=Δξ, length=pitch_count)
    weights = repeat(inv.(B[1:s_count]), pitch_count)
    argument(j, k) = j + (k - 1) * s_count
    face = [(inv(B[j]) + inv(B[mod1(j+1, s_count)])) / 2 for j in 1:s_count]
    row, col, values = Int[], Int[], Float64[]
    function entry(a, b, coefficient)
        push!(row, a)
        push!(col, b)
        push!(values, coefficient)
    end
    function centered_flux(a, b, coefficient)
        entry(a, a, coefficient / 2)
        entry(a, b, coefficient / 2)
        entry(b, a, -coefficient / 2)
        entry(b, b, -coefficient / 2)
    end
    function diffusion_flux(a, b, coefficient)
        entry(a, a, coefficient)
        entry(b, b, coefficient)
        entry(a, b, -coefficient)
        entry(b, a, -coefficient)
    end
    # Comparison only: linearize the monoenergetic field-particle term of
    # Kim et al. (2012), II.B, around 1+g. Keep the actual discrete <ξ²>.
    # Each spatial cell gets its own unknown u=<ξg>/<ξ²>. No interspecies
    # exchange or energy diffusion is represented by this projection.
    rows=n+1+(restore ? s_count : 0)
    source=zeros(rows)
    ξ²=sum(abs2,ξ)
    if restore
        section!==nothing && pitch_count>=3 && isfinite(ν) && ν>0 ||
            throw(ArgumentError("comparison requires a resolved collisional section"))
        maximum(face)-minimum(face)>64eps(maximum(face)) ||
            throw(ArgumentError("uniform face field leaves the parallel flow unconstrained"))
    end
    for k in 1:pitch_count, j in 1:s_count
        a = argument(j, k)
        jnext = mod1(j + 1, s_count)
        stream = v * ξ[k] * face[j] / ds
        centered_flux(a, argument(jnext, k), stream)
        diffusion_flux(a, argument(jnext, k), abs(stream) / 2)
        if k < pitch_count
            b = argument(j, k+1)
            pitch_face = -1 + k * Δξ
            width = (1 - pitch_face^2) / 2
            centered_flux(a, b, width * v * (face[j] - face[mod1(j-1, s_count)]) / (ds * Δξ))
            scatter = weights[a] * ν * width / Δξ^2
            diffusion_flux(a, b, scatter)
        end
        curvature = tube.geodesic_curvature_m_inv[j]
        gradB = tube.binormal_log_strength_m_inv[j]
        drift = -(ξ[k]^2 * curvature + (1 - ξ[k]^2) * gradB / 2) *
            sqrt(metric[j]) / B[j] * (species.mass_kg * v^2 / q)
        electric_drive=parallel_field===nothing ? 0. : q*parallel_field[j]*v*ξ[k]/species.temperature_J
        source[a] = weights[a] * (-drift * force+electric_drive)
        entry(a, n + 1, weights[a])
        entry(n + 1, a, weights[a])
        if restore
            index=n+1+j
            entry(a,index,-weights[a]*ν*ξ[k])
            entry(index,a,-weights[a]*ν*ξ[k])
            k==1 && entry(index,index,weights[a]*ν*ξ²)
        end
    end
    operator = sparse(row, col, values, rows, rows)
    solution = operator \ source
    if restore
        all(isfinite,solution) && all(1:s_count) do j
            terms=[ξ[k]*solution[argument(j,k)] for k in eachindex(ξ)]
            abs(ξ²*solution[n+1+j]-sum(terms))<=1e-10*max(sum(abs,terms),floatmin(Float64))
        end || throw(ArgumentError("unresolved monoenergetic flow constraint"))
    end
    current = q * species.density_m3 * v *
        dot(weights .* repeat(ξ; inner=s_count), view(solution, 1:n)) / sum(weights)
    local_flux=section===nothing ? nothing : species.density_m3*v*
        sum(ξ[k]*solution[argument(section,k)] for k in 1:pitch_count)/pitch_count
    # Integrate the pitch equation on the original cell, without using
    # operator*solution. Interior mirror and scattering fluxes telescope.
    # Report both face currents per unit cross section at the cell centre.
    cell=if section!==nothing
        j=section
        prev=mod1(j-1,s_count)
        pitch(i)=[solution[argument(i,k)] for k in 1:pitch_count]
        left,center,right=pitch(prev),pitch(j),pitch(mod1(j+1,s_count))
        scale=species.density_m3*v*B[j]/pitch_count
        upwind(a,b)=sum(ξ[k]*(ξ[k]>0 ? a[k] : b[k]) for k in eachindex(ξ))
        incoming=scale*face[prev]*upwind(left,center)
        outgoing=scale*face[j]*upwind(center,right)
        drive=species.density_m3*B[j]*sum(source[argument(j,k)] for k in eachindex(ξ))/pitch_count
        # The multiplier is on the left of the augmented equation.
        compensation=-species.density_m3*solution[n+1]
        flow=restore ? solution[n+1+j] : 0.
        # Momentum in the +B direction. Pressures use the same centre
        # reference area as the upwind particle fluxes. Positive collision
        # loss is momentum given to the prescribed background, not fed back.
        mv=species.mass_kg*v
        stress(a,b)=scale*mv*sum(ξ[k]^2*(ξ[k]>0 ? a[k] : b[k]) for k in eachindex(ξ))
        left_Pa=face[prev]*stress(left,center)
        right_Pa=face[j]*stress(center,right)
        mirror_N_m3=-scale*mv*(face[j]-face[prev])/ds*
            sum((1-(-1+k*Δξ)^2)*(center[k]+center[k+1])/4 for k in 1:pitch_count-1)
        lorentz_N_m3=mv*ν*local_flux/v
        restoring_N_m3=-mv*species.density_m3*ν*flow*ξ²/pitch_count
        momentum=(;left_Pa,right_Pa,divergence_N_m3=(right_Pa-left_Pa)/ds,mirror_N_m3,
            lorentz_N_m3,restoring_N_m3,background_transfer_N_m3=lorentz_N_m3+restoring_N_m3)
        (;left,center,right,incoming,outgoing,drive,compensation,flow,momentum,
            divergence=(outgoing-incoming)/ds)
    end
    absolute_residual=norm(operator * solution - source)
    source_norm=norm(source)
    (; current, local_flux, cell, collision_model, source_projection=solution[n+1],source_norm,absolute_residual,
        residual=absolute_residual / max(source_norm, floatmin(Float64)))
end

"""Gauss-Laguerre for the normalized Maxwell energy measure 2√u exp(-u)/√π, u=E/kT."""
function maxwell_energy_quadrature(n::Integer)
    n>=8 || throw(ArgumentError("at least eight Maxwell energy nodes required"))
    diagonal=[2i+1.5 for i in 0:n-1]
    off=[sqrt(i*(i+0.5)) for i in 1:n-1]
    nodes=eigvals(SymTridiagonal(diagonal,off))
    # Small first components of LAPACK eigenvectors may be returned as
    # exact zeros. Christoffel weights use the same orthonormal recurrence
    # starting at P0=1, without truncating the Maxwell tail.
    weights=map(nodes) do u
        previous,current,normP=0.,1.,1.
        for j in eachindex(off)
            lower=j==1 ? 0. : off[j-1]*previous
            previous,current=current,((u-diagonal[j])*current-lower)/off[j]
            normP=hypot(normP,current)
        end
        inv(normP)^2
    end
    all(x->isfinite(x)&&x>0,nodes) && all(>(0),diff(nodes)) &&
        all(x->isfinite(x)&&x>0,weights) &&
        all(isapprox(sum(weights.*nodes.^j),expected;rtol=1e-12,atol=0.)
            for (j,expected) in ((0,1.),(1,1.5),(2,3.75))) ||
        throw(ArgumentError("unresolved Maxwell quadrature nodes, weights or moments"))
    (;rule="generalized_gauss_laguerre_alpha_half",energy_cells=n,energy_ratio=nodes,probability=weights)
end

function bootstrap_response(tube, species, electric_field; pitch_cells=24, energy_cells=32,
        coulomb_speed_scaling=true,section_spectrum=false,collision_model=:lorentz,parallel_potential_V=nothing)
    collision_model in (:lorentz,:kim_linearized) && !isempty(species) ||
        throw(ArgumentError("invalid closed-tube collision model or empty species"))
    collision_model===:kim_linearized && !(section_spectrum && coulomb_speed_scaling) &&
        throw(ArgumentError("the comparison requires a replayable Coulomb section"))
    pitch_cells >= 8 && energy_cells >= 8 && isfinite(electric_field) ||
        throw(ArgumentError("invalid bootstrap response quadrature"))
    spacing = tube.arc_m[2] - tube.arc_m[1]
    n=length(tube.arc_m)-1
    parallel_field=if parallel_potential_V!==nothing
        length(parallel_potential_V)==n && all(isfinite,parallel_potential_V) ||
            throw(ArgumentError("periodic electrostatic potential must cover the unique parallel cells"))
        [(parallel_potential_V[mod1(i-1,n)]-parallel_potential_V[mod1(i+1,n)])/(2spacing) for i in 1:n]
    end
    discrepancy = seam_distance(tube.position_m[:,1],tube.position_m[:,end],tube.seam_rotation_rad)
    magnetic_seam = abs(tube.strength_T[end] - tube.strength_T[1]) / tube.strength_T[1]
    discrepancy <= spacing && magnetic_seam <= 0.02 ||
        throw(ArgumentError("the bootstrap response needs a closed parallel trace with matching end fields"))
    quadrature=maxwell_energy_quadrature(energy_cells)
    energies=quadrature.energy_ratio
    thermal_weight=quadrature.probability
    currents = zeros(length(species))
    section=section_spectrum ? argmin(abs.(view(tube.arc_m,1:length(tube.arc_m)-1))) : nothing
    samples=section_spectrum ? zeros(energy_cells,length(species)) : nothing
    residual = 0.0
    max_source_projection = 0.0
    cells=NamedTuple[]
    for (p, s) in pairs(species), (k, energy) in pairs(energies)
        response = monoenergetic_parallel_response(tube, s, energy, electric_field,
            pitch_cells; coulomb_speed_scaling,section,collision_model,parallel_field)
        currents[p] += thermal_weight[k] * response.current
        if section_spectrum
            w=thermal_weight[k]
            samples[k,p]=w*response.local_flux
            c=response.cell
            E=energy*s.temperature_J
            q=s.charge_number*GK_ELEMENTARY_CHARGE
            flux(x)=(;particles_m2_s=w*x,energy_W_m2=E*(w*x),current_A_m2=q*(w*x))
            rate(x)=(;particles_m3_s=w*x,energy_W_m3=E*(w*x),charge_C_m3_s=q*(w*x))
            momentum=map(x->w*x,c.momentum)
            push!(cells,(;species=p,bin=k,c.left,c.center,c.right,c.flow,momentum,response.source_norm,response.absolute_residual,
                multiplier_s_inv=response.source_projection,center_flux=flux(response.local_flux),
                left_flux=flux(c.incoming),right_flux=flux(c.outgoing),
                divergence=rate(c.divergence),drive=rate(c.drive),compensation=rate(c.compensation)))
        end
        residual = max(residual, response.residual)
        max_source_projection = max(max_source_projection, abs(response.source_projection))
    end
    continuity=if section_spectrum
        j=section
        ids=[mod1(j-1,length(tube.arc_m)-1),j,mod1(j+1,length(tube.arc_m)-1)]
        inputs=[(;s.mass_kg,s.charge_number,s.density_m3,s.temperature_J,s.density_gradient_m_inv,
            s.temperature_gradient_m_inv,s.thermal_scattering_s_inv) for s in species]
        add(rows)=map(k->sum(r->getproperty(r,k),rows),keys(first(cells).momentum))
        totals(rows)=NamedTuple{keys(first(cells).momentum)}(add(rows))
        by_species=[totals([c.momentum for c in cells if c.species==p]) for p in eachindex(species)]
        electric=parallel_field===nothing ? (;) : (;parallel_potential_V,parallel_section_field_V_m=parallel_field[j])
        parallel_momentum=(;collision_model=String(collision_model),by_species,total=totals(by_species),
            background_feedback="not_evolved",source_first_moment=parallel_field===nothing ?
            "even_drive_and_scalar_projection" : "periodic_electrostatic_force")
        (;parallel_momentum,electric...,spacing_m=spacing,strength_T=tube.strength_T[ids],metric=tube.contravariant_metric[1,j],
            curvature_m_inv=tube.geodesic_curvature_m_inv[j],gradB_m_inv=tube.binormal_log_strength_m_inv[j],
            electric_field_V_m=electric_field,pitch_cells,energy_cells,coulomb_speed_scaling,quadrature,inputs,cells)
    end
    local_measure=section_spectrum ? (;section_spectrum=(;continuity,energy_J=energies.*transpose(getproperty.(species,:temperature_J)),
        particle_m2_s=samples,position_m=tube.position_m[:,section])) : (;)
    (; local_measure...,quadrature,current_A_m2=sum(currents), species_current_A_m2=currents,
        linear_residual=residual, source_projection_s_inv=max_source_projection,
        collision_model=String(collision_model),
        model=collision_model===:lorentz ? "local test-particle Lorentz response on a closed trace" :
            "diagnostic only: linearized monoenergetic parallel flow restoration within each species")
end

"""Evaluate the affine periodic DKE at the surface-current root.

Both responses use the same transport operator and geometry. The zero-field
solution supplies the physical gradients, and the unit solution supplies only
the electric force. The triangle inequalities bound the combined residual.
"""
function periodic_electric_response(base,unit,field)
    a=base.section_spectrum;b=unit.section_spectrum
    add(x,y)=x.+field.*y
    cells=map(a.continuity.cells,b.continuity.cells) do x,y
        rows(k)=map(add,x[k],y[k])
        (;x.species,x.bin,left=add(x.left,y.left),center=add(x.center,y.center),right=add(x.right,y.right),
            flow=add(x.flow,y.flow),multiplier_s_inv=add(x.multiplier_s_inv,y.multiplier_s_inv),
            momentum=rows(:momentum),center_flux=rows(:center_flux),left_flux=rows(:left_flux),right_flux=rows(:right_flux),
            divergence=rows(:divergence),drive=rows(:drive),compensation=rows(:compensation))
    end
    residual=maximum(zip(a.continuity.cells,b.continuity.cells)) do (x,y)
        (x.absolute_residual+abs(field)*y.absolute_residual)/
            max(abs(x.source_norm-abs(field)*y.source_norm),floatmin(Float64))
    end
    m=a.continuity.parallel_momentum;n=b.continuity.parallel_momentum
    parallel_momentum=merge(m,(;by_species=map((x,y)->map(add,x,y),m.by_species,n.by_species),
        total=map(add,m.total,n.total),source_first_moment=n.source_first_moment))
    continuity=merge(a.continuity,(;parallel_momentum,cells,
        electric_field_V_m=field*b.continuity.electric_field_V_m,
        parallel_potential_V=field.*b.continuity.parallel_potential_V,
        parallel_section_field_V_m=field*b.continuity.parallel_section_field_V_m))
    section_spectrum=merge(a,(;continuity,particle_m2_s=add(a.particle_m2_s,b.particle_m2_s)))
    (;section_spectrum,base.quadrature,linear_residual=residual)
end

# Local monoenergetic comparison on a periodic magnetic surface. The
# incompressible E×B trajectories (Landreman et al., Phys. Plasmas 2014,
# Eq. 18) omit tangential magnetic drift, energy scattering and momentum
# restoration. Report these moments separately from qualified transport.
function drift_surface_geometry(points,n,mean_gradient)
    n>=5 && length(points)==n^2 && isfinite(mean_gradient) && mean_gradient>0 ||
        throw(ArgumentError("incomplete magnetic surface grid"))
    site(i,j)=mod1(i,n)+n*(mod1(j,n)-1)
    index(k,axis,r)=axis==1 ? site(mod1(k,n)+r,cld(k,n)) : site(mod1(k,n),cld(k,n)+r)
    position(k)=points[k].position_m
    function tangent(k,axis)
        x(d)=position(index(k,axis,d))
        (x(-2).-8 .*x(-1).+8 .*x(1).-x(2))./12
    end
    nodes=map(eachindex(points)) do k
        p=points[k]
        u,v=tangent(k,1),tangent(k,2)
        area=norm(cross(u,v))
        normal=p.normal
        B=p.B_T
        g=p.scale
        H=p.gradient_T_m
        all(isfinite,[u;v;normal;B;g;vec(H)]) && size(H)==(3,3) && g>0 && area>0 &&
            norm(B)>0 && isapprox(norm(normal),1.;rtol=1e-10) ||
            throw(ArgumentError("invalid magnetic surface sample"))
        b=B/norm(B)
        abs(dot(normal,b))<=1e-10 || throw(ArgumentError("normal not on magnetic surface"))
        # Use the supplied differential on the field, H[i,j] = d_i B_j.
        grad=H*b/norm(B)
        curvature=(H'*b)/norm(B).-dot(b,grad).*b
        K=dot(normal,cross(b,curvature))
        G=dot(normal,cross(b,grad))
        weight=area/g
        dual=hcat(u,v)
        J=weight.*((dual'*dual)\dual')
        (;weight,mag=norm(B),K,G,ratio=g/mean_gradient,
            tangent_error=abs(dot(b,cross(u,v)))/area,
            magnetic=J*B,electric=J*cross(normal,B).*(g/mean_gradient))
    end
    weights=getproperty.(nodes,:weight)
    mag=getproperty.(nodes,:mag)
    mean_B2=dot(weights,mag.^2)/sum(weights)
    links=[(i,index(i,d,1),d) for i in eachindex(points) for d=1:2]
    left=first.(links);right=getindex.(links,2)
    incidence=sparse([left;right],repeat(1:length(links),2),
        [ones(length(links));-ones(length(links))],n^2,length(links))
    # Projection onto divergence-free face fluxes with unchanged harmonic
    # circulations. The correction is a measured geometric error.
    reduced=incidence[2:end,:]
    laplace=cholesky(Symmetric(reduced*reduced'))
    function conservative(field)
        raw=[(getproperty(nodes[i],field)[d]+getproperty(nodes[j],field)[d])/2 for (i,j,d) in links]
        correction=reduced'*(laplace\(reduced*raw))
        flux=raw.-correction
        defect=norm(incidence*flux)/max(norm(raw),floatmin(Float64))
        defect<1e-10 || throw(DomainError(defect,"magnetic surface projection"))
        (;flux,defect,relative=norm(correction)/max(norm(raw),floatmin(Float64)))
    end
    B=conservative(:magnetic);E=conservative(:electric)
    along=B.flux.*((inv.(mag[left]).+inv.(mag[right]))./2)
    (;n,nodes,weights,links,mag,along,transverse=E.flux./mean_B2,divergence=incidence*along,
        magnetic_correction=B.relative,electric_correction=E.relative,
        maximum_tangent_error=maximum(x.tangent_error for x in nodes),mean_B2)
end

function drift_surface_operator(surface,pitch_cells)
    pitch_cells>=8 && iseven(pitch_cells) || throw(ArgumentError("even pitch mesh required"))
    m=length(surface.nodes)
    width=2/pitch_cells
    pitch=[-1+(k-.5)*width for k=1:pitch_cells]
    weights=repeat(surface.weights,pitch_cells)
    size=length(weights)
    i=Int[];j=Int[];stream=Float64[];crossing=Float64[];diffusion=Float64[]
    function pair(a,b,x,y,d)
        push!(i,a);push!(j,b)
        push!(stream,x/2);push!(crossing,y/2);push!(diffusion,d)
    end
    for (k,xi) in pairs(pitch)
        offset=m*(k-1)
        for (l,(a,b,_)) in pairs(surface.links)
            pair(a+offset,b+offset,xi*surface.along[l],surface.transverse[l],0.)
        end
        k==pitch_cells && continue
        factor=(1-(-1+k*width)^2)/2
        for a in 1:m
            pair(a+offset,a+m+offset,factor*surface.divergence[a]/width,0.,
                factor*surface.weights[a]/width^2)
        end
    end
    skew(x)=sparse([i;j],[j;i],[x;-x],size,size)
    S=skew(stream);X=skew(crossing)
    C=sparse([i;j;i;j],[i;j;j;i],[diffusion;diffusion;-diffusion;-diffusion],size,size)
    dropzeros!(C);dropzeros!(S);dropzeros!(X)
    defect=maximum(norm(A*ones(size),Inf)/max(opnorm(A,Inf),floatmin(Float64)) for A in (S,X,C))
    defect<1e-10 || throw(DomainError(defect,"surface phase flow is not conservative"))
    geometric=[(xi^2*p.K+(1-xi^2)*p.G/2)*p.ratio/p.mag for xi in pitch for p in surface.nodes]
    (;S,X,C,defect,weights,pitch,geometric)
end

function drift_surface_response(op,species,energy_ratio,field)
    isfinite(energy_ratio) && energy_ratio>0 && isfinite(field) ||
        throw(ArgumentError("invalid surface energy or radial field"))
    T=species.temperature_J
    q=species.charge_number*GK_ELEMENTARY_CHARGE
    speed=sqrt(2energy_ratio*T/species.mass_kg)
    nu=species.thermal_scattering_s_inv/energy_ratio^1.5
    nu>0 || throw(ArgumentError("surface comparison needs pitch scattering"))
    velocity=op.geometric.*(2energy_ratio*T/q)
    w=op.weights
    mean_drift=dot(w,velocity)/sum(w)
    source=-w.*(velocity.-mean_drift)
    A=speed.*op.S.+field.*op.X.+nu.*op.C
    # Fix only the additive constant, then restore zero mean. Check the
    # full, unpinned system including the dropped equation.
    factor=lu(A[2:end,2:end])
    f=[0.;factor\source[2:end]]
    f.-=dot(w,f)/sum(w)
    defect=source-A*f
    scale=max(norm(source),floatmin(Float64))
    initial_residual=norm(defect)/scale
    baseline=copy(f)
    # Constant gauge leaves one compatibility condition. Project only the
    # correction RHS, never the measured residual or the thermodynamic drive.
    for _ in 1:2
        rhs=defect.-(sum(defect)/sum(w)).*w
        trial=copy(f)
        trial[2:end].+=factor\rhs[2:end]
        trial.-=dot(w,trial)/sum(w)
        error=source-A*trial
        norm(error)<norm(defect) || break
        f,defect=trial,error
    end
    residual=norm(defect)/scale
    relative_update=norm(f-baseline)/max(norm(f),floatmin(Float64))
    backward_error=norm(defect,Inf)/max(opnorm(A,Inf)*norm(f,Inf)+norm(source,Inf),floatmin(Float64))
    force=species.density_gradient_m_inv+(energy_ratio-1.5)*species.temperature_gradient_m_inv-q*field/T
    deficit=sum(w[i]*max(0.,-1-force*f[i]) for i in eachindex(f))/sum(w)
    diffusion=dot(source,f)/sum(w)
    dissipation=nu*dot(f,op.C*f)/sum(w)
    entropy_error=abs(diffusion-dissipation)/max(abs(diffusion),abs(dissipation),floatmin(Float64))
    shape=reshape(f,:,length(op.pitch))
    parallel=speed.*(shape*op.pitch)./length(op.pitch)
    rms=sqrt(dot(w,velocity.^2)/sum(w))
    (;diffusion_m2_s=diffusion,dissipation_m2_s=dissipation,parallel_m2_s=parallel,
        mean_drift_m_s=mean_drift,projected_fraction=abs(mean_drift)/max(rms,floatmin(Float64)),
        residual,initial_residual,relative_update,backward_error,deficit,entropy_error,maximum_response_m=maximum(abs,f),response_min_m=minimum(f),response_max_m=maximum(f))
end

# Finite-horizon IVP for the same local monoenergetic phase flow.
# State g is delta f / f_M at fixed energy, not the response per unit
# force. Retain g across changes of the radial electric field; a new
# Maxwellian, energy basis or surface requires a conservative remap.
function advance_surface_bin(op,species,energy_ratio,field,duration_s,initial)
    isfinite(energy_ratio) && energy_ratio>0 && isfinite(field) &&
        isfinite(duration_s) && duration_s>0 &&
        length(initial)==length(op.weights) && all(isfinite,initial) ||
        throw(ArgumentError("invalid surface evolution input"))
    T=species.temperature_J
    charge=species.charge_number*GK_ELEMENTARY_CHARGE
    speed=sqrt(2energy_ratio*T/species.mass_kg)
    nu=species.thermal_scattering_s_inv/energy_ratio^1.5
    w=op.weights
    velocity=op.geometric.*(2energy_ratio*T/charge)
    radial=velocity.-dot(w,velocity)/sum(w)
    force=species.density_gradient_m_inv+(energy_ratio-1.5)*species.temperature_gradient_m_inv-charge*field/T
    A=speed.*op.S.+field.*op.X.+nu.*op.C
    generator=Diagonal(-1 ./w)*A
    drive=(-force).*radial
    # Simultaneous phi1 and phi2 series for the endpoint and integral.
    # Keep each local operator argument <=1 for a geometric tail bound.
    scale=duration_s*opnorm(generator,Inf)
    isfinite(scale) && scale<=4096 || throw(DomainError(scale,"resolve the changing surface over shorter substeps"))
    count=max(1,ceil(Int,scale))
    h=duration_s/count
    state=copy(initial)
    mean_state=zeros(length(w))
    min_ratio=1+minimum(state)
    tail=0.
    for k=1:count
        term=h.*(generator*state+drive)
        next=state+term
        avg=state+term/2
        work=similar(term)
        change=norm(term,Inf)
        for j=2:32
            mul!(work,generator,term)
            work.*=h/j
            term,work=work,term
            next.+=term
            avg.+=term./(j+1)
            size=norm(term,Inf)
            change+=size
            omitted=(scale/count)*size/j
            if omitted<=eps(Float64)*change
                tail+=omitted
                break
            end
            j==32 && throw(ArgumentError("surface time series unresolved"))
        end
        # Lower enclosure for every time inside the piece, not only its end.
        min_ratio=min(min_ratio,1+minimum(state)-change-tail,1+minimum(next))
        state=next
        mean_state.+=avg./count
    end
    mixed=generator*mean_state
    residual=norm(state-initial-duration_s.*(drive+mixed),Inf)
    measure=max(norm(state-initial,Inf),duration_s*norm(drive,Inf),duration_s*norm(mixed,Inf),floatmin(Float64))
    shape=reshape(mean_state,:,length(op.pitch))
    parallel=speed.*(shape*op.pitch)./length(op.pitch)
    (;state,mean_state,parallel_m_s=parallel,force,nu,speed,substeps=count,
        normal_m_s=dot(w,radial.*mean_state)/sum(w),
        rms_departure=sqrt(dot(w,state.^2)/sum(w)),
        minimum_endpoint_ratio=1+minimum(state),minimum_ratio_lower=min_ratio,
        relative_defect=residual/measure,absolute_tail_sum=tail,
        mean_drift_error=dot(w,state-initial)/sum(w),radial_peak_m_s=maximum(abs,radial))
end

function advance_surface_history(op,species,windows,initial;energy_cells=8,threaded=false)
    grid=maxwell_energy_quadrature(energy_cells)
    indices=CartesianIndices((energy_cells,length(species)))
    size(initial)==size(indices) && !isempty(windows) ||
        throw(ArgumentError("missing spectral initial conditions or observation intervals"))
    state=initial
    stop=first(windows).start_s
    records=NamedTuple[]
    for window in windows
        field=window.field_V_m
        dt=window.end_s-window.start_s
        window.start_s==stop && stop>=0 && dt>0 ||
            throw(ArgumentError("surface response clock discontinuity"))
        result=Matrix{Any}(undef,size(indices))
        function solve(i)
            k,j=Tuple(i)
            result[i]=advance_surface_bin(op,species[j],grid.energy_ratio[k],field,dt,state[i])
        end
        if threaded
            Threads.@threads :dynamic for i in eachindex(indices)
                solve(indices[i])
            end
        else
            foreach(solve,eachindex(indices))
        end
        moments=map(eachindex(species)) do j
            s=species[j]
            bins=map(1:energy_cells) do k
                r=result[k,j]
                w=grid.probability[k]
                E=grid.energy_ratio[k]*s.temperature_J
                particles=w*s.density_m3*r.normal_m_s
                (;probability=w,energy_J=E,particles_m2_s=particles,energy_W_m2=particles*E,
                    r.force,r.nu,r.speed,r.relative_defect,r.absolute_tail_sum,r.substeps,
                    r.rms_departure,r.minimum_endpoint_ratio,r.minimum_ratio_lower,r.mean_drift_error,r.radial_peak_m_s)
            end
            parallel=sum(grid.probability[k].*result[k,j].parallel_m_s for k=1:energy_cells)
            (;bins,parallel_m_s=parallel,maximum_parallel_ratio=maximum(abs,parallel)/sqrt(s.temperature_J/s.mass_kg),
                particles_m2_s=sum(x.particles_m2_s for x in bins),energy_W_m2=sum(x.energy_W_m2 for x in bins))
        end
        currents=[s.charge_number*GK_ELEMENTARY_CHARGE*r.particles_m2_s for (s,r) in zip(species,moments)]
        push!(records,(;window.start_s,window.end_s,window.field_V_m,moments,current_A_m2=sum(currents),
            absolute_current_A_m2=sum(abs,currents),minimum_ratio_lower=minimum(x.minimum_ratio_lower for x in result),
            maximum_residual=maximum(x.relative_defect for x in result)))
        state=map(x->x.state,result)
        stop=window.end_s
    end
    (;state,records,scope="finite initial-value drift kinetics; fixed surface and Maxwellian; no stationary or sub-gyroperiod qualification")
end

# Surface means use rho as the common radial coordinate, scaled so
# its area-mean gradient is one. Local rates remain resolved in energy.
function drift_surface_transport(op,species,field;energy_cells=8,threaded=false)
    grid=maxwell_energy_quadrature(energy_cells)
    indices=CartesianIndices((energy_cells,length(species)))
    values=Matrix{Any}(undef,size(indices))
    function solve(i)
        k,j=Tuple(i)
        values[i]=drift_surface_response(op,species[j],grid.energy_ratio[k],field)
    end
    if threaded
        Threads.@threads :dynamic for i in eachindex(indices)
            solve(indices[i])
        end
    else
        foreach(solve,indices)
    end
    moments=map(eachindex(species)) do j
        s=species[j]
        terms=map(1:energy_cells) do k
            r=values[k,j]
            x=grid.energy_ratio[k]
            force=s.density_gradient_m_inv+(x-1.5)*s.temperature_gradient_m_inv-
                s.charge_number*GK_ELEMENTARY_CHARGE*field/s.temperature_J
            weight=grid.probability[k]
            particles=-s.density_m3*weight*r.diffusion_m2_s*force
            (;energy_ratio=x,weight,force,particles,heat_W_m2=particles*x*s.temperature_J,
                parallel_m_s=weight*force.*r.parallel_m2_s,r.diffusion_m2_s,r.dissipation_m2_s,
                r.projected_fraction,r.residual,r.initial_residual,r.relative_update,r.backward_error,r.deficit,r.entropy_error,
                minimum_f_ratio=1+min(r.response_min_m*force,r.response_max_m*force))
        end
        v=sum(t.parallel_m_s for t in terms)
        (;atoms_m2_s=sum(t.particles for t in terms),energy_W_m2=sum(t.heat_W_m2 for t in terms),
            maximum_parallel_ratio=maximum(abs,v)/sqrt(s.temperature_J/s.mass_kg),
            negative_mass_fraction=sum(t.weight*t.deficit for t in terms),
            parallel_m_s=v,minimum_f_ratio=minimum(t.minimum_f_ratio for t in terms),
            bins=[(;t.energy_ratio,t.weight,t.force,t.particles,t.heat_W_m2,t.diffusion_m2_s,
                t.dissipation_m2_s,t.projected_fraction,t.residual,t.initial_residual,t.relative_update,
                t.backward_error,t.deficit,t.entropy_error,t.minimum_f_ratio) for t in terms])
    end
    currents=[s.charge_number*r.atoms_m2_s*GK_ELEMENTARY_CHARGE for (s,r) in zip(species,moments)]
    (;field_V_m=field,moments,current_A_m2=sum(currents),absolute_current_A_m2=sum(abs,currents),
        maximum_residual=maximum(t.residual for m in moments for t in m.bins),
        maximum_entropy_error=maximum(t.entropy_error for m in moments for t in m.bins))
end
