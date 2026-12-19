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
    B::Vector{Float64}
    Bprime::Vector{Float64}
    metric::Matrix{Float64}
    curvature::Matrix{Float64}
    gradB::Matrix{Float64}
    ds::Float64
    periodic::Bool
end

function gk_phase_grid(tube, scales, species; parallel_cells=12, magnetic_moment_cells=5,
        velocity_extent=5.5, periodic=false)
    parallel_cells >= 4 && iseven(parallel_cells) && magnetic_moment_cells >= 2 &&
        velocity_extent > 0 && !isempty(species) ||
        throw(ArgumentError("invalid gyrokinetic phase grid"))
    last_s = length(tube.arc_m) - Int(periodic)
    s = 1:last_s
    fields = tube.strength_T ./ scales.field_T
    if periodic
        discrepancy = maximum(abs, tube.position_m[:, 1] - tube.position_m[:, end])
        metric_error = norm(tube.contravariant_metric[:, 1] - tube.contravariant_metric[:, end])
        spacing = tube.arc_m[2] - tube.arc_m[1]
        discrepancy <= spacing && metric_error <= 0.02 * norm(tube.contravariant_metric[:, 1]) &&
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
    for (k, p) in pairs(species)
        vmax = velocity_extent * sqrt(p.temperature / p.mass)
        dv = 2vmax / parallel_cells
        velocities[:, k] .= range(-vmax + dv / 2; step=dv, length=parallel_cells)
        moments[:, k] .= (p.temperature / B_ref) .* rule.values
    end
    GKPhaseGrid((last_s, parallel_cells, magnetic_moment_cells, length(species)), velocities, moments, μ_measure,
        fields[s], tube.parallel_gradient_T_m[s] .* (scales.gyroradius_m / scales.field_T),
        tube.contravariant_metric[:, s],
        stack([tube.normal_curvature_m_inv[j], tube.geodesic_curvature_m_inv[j]] for j in s) .* scales.gyroradius_m,
        stack([tube.radial_log_strength_m_inv[j], tube.binormal_log_strength_m_inv[j]] for j in s) .* scales.gyroradius_m,
        (tube.arc_m[2] - tube.arc_m[1]) / scales.gyroradius_m, periodic)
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

struct GKKinetics
    phase::GKPhaseGrid
    species::Vector{GKSpecies}
    energy::Array{Float64,4}
    weight::Array{Float64,4}
    collision_basis::Matrix{Matrix{Float64}}
    electromagnetic::Float64
    debye_length::Float64
end

function GKKinetics(phase::GKPhaseGrid, species; electromagnetic=0.0, debye_length=0.0)
    ns, nv, nμ, np = phase.shape
    length(species) == np && isfinite(electromagnetic) && isfinite(debye_length) &&
        electromagnetic >= 0 && debye_length >= 0 ||
        throw(ArgumentError("invalid electromagnetic or Debye scale"))
    density_charge = sum(s -> s.charge * s.density, species)
    abs(density_charge) <= 1e-12 * sum(s -> abs(s.charge) * s.density, species) ||
        throw(ArgumentError("gyrokinetic equilibrium must be quasineutral"))
    energy, weight = zeros(phase.shape), zeros(phase.shape)
    basis = Matrix{Matrix{Float64}}(undef, ns, np)
    for (p, s) in pairs(species), j in 1:ns
        for m in 1:nμ, k in 1:nv
            energy[j, k, m, p] = s.mass * phase.v[k, p]^2 / 2 + phase.μ[m, p] * phase.B[j]
        end
        cell_weights = view(weight, j, :, :, p)
        cell_weights .= exp.(-view(energy, j, :, :, p) ./ s.temperature) .* transpose(phase.μ_measure)
        # The flux-tube spatial Jacobian 1/B cancels the velocity
        # Jacobian B. Integrating this slice recovers n/B exactly.
        cell_weights .*= (s.density / phase.B[j]) / sum(cell_weights)
        density = sqrt.(vec(cell_weights))
        velocity = repeat(phase.v[:, p], nμ)
        moment_columns = hcat(density, density .* velocity,
            density .* vec(view(energy, j, :, :, p)))
        basis[j, p] = Matrix(qr(moment_columns).Q)[:, 1:3]
    end
    GKKinetics(phase, collect(species), energy, weight, basis,
        Float64(electromagnetic), Float64(debye_length))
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

function streaming_mirror!(out, h, phase, species)
    ns, nv, nμ, np = phase.shape
    @inbounds for p in 1:np, m in 1:nμ, k in 1:nv
        stream = phase.v[k, p] / (2phase.ds)
        out[1,k,m,p] -= stream*h[2,k,m,p]
        @simd for j in 2:ns-1
            out[j,k,m,p] = (out[j,k,m,p] + stream*h[j-1,k,m,p]) - stream*h[j+1,k,m,p]
        end
        out[ns,k,m,p] += stream*h[ns-1,k,m,p]
        if phase.periodic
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
    @inbounds for p in 1:np, m in 1:nμ
        dv = phase.v[2, p] - phase.v[1, p]
        denom = 2species[p].mass * dv
        μ = phase.μ[m,p]
        @simd for j in 1:ns
            mirror = μ*phase.Bprime[j]/denom
            out[j,1,m,p] += mirror*h[j,2,m,p]
            out[j,nv,m,p] -= mirror*h[j,nv-1,m,p]
        end
        for k in 2:nv-1
            @simd for j in 1:ns
                mirror = μ*phase.Bprime[j]/denom
                out[j,k,m,p] = (out[j,k,m,p] - mirror*h[j,k-1,m,p]) + mirror*h[j,k+1,m,p]
            end
        end
    end
    out
end

function gk_linear_terms(z, kinetics, mode)
    fields = gk_fields(z, mode)
    (; h, phi, A) = fields
    (; phase, species, collision_basis) = kinetics
    ns, nv, nμ, np = phase.shape
    conservative = -im .* mode.drift_frequency .* h
    streaming_mirror!(conservative, h, phase, species)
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
    (; fields, conservative, drive, collision)
end

function gk_linear_operator(kinetics, mode)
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
    streaming_mirror!(δaction, δh, phase, species)
    for p in 1:np, m in 1:nμ
        dv = phase.v[2, p] - phase.v[1, p]
        for k in 1:nv-1, j in 1:ns
            δmirror = (geometry.δμ[m, p] * phase.Bprime[j] +
                phase.μ[m, p] * geometry.δBprime[j]) / (2species[p].mass * dv)
            δaction[j, k, m, p] += δmirror * h[j, k+1, m, p]
            δaction[j, k+1, m, p] -= δmirror * h[j, k, m, p]
        end
    end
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

function gk_seed(kinetics, modes; seed=57219, amplitude=1e-6)
    isfinite(amplitude) && amplitude > 0 || throw(ArgumentError("GK seed amplitude must be positive"))
    rng = MersenneTwister(seed)
    phase = kinetics.phase
    ns,nv,nμ,np = phase.shape
    state = [zeros(ComplexF64, phase.shape) for _ in modes.indices]
    # Sample the same smooth, real-valued initial condition on both grids.
    # All smaller perpendicular scales must be populated by the dynamics.
    for (f, (i,j)) in pairs(modes.indices)
        (i > 0 || (i == 0 && j > 0)) && max(abs(i),abs(j)) <= 1 || continue
        partner = findfirst(==((-i,-j)), modes.indices)
        for (p,s) in pairs(kinetics.species)
            a,b,c = (cis(2π*rand(rng)) for _ in 1:3)
            for m in 1:nμ, k in 1:nv, l in 1:ns
                θ = 2π*(l-1)/(ns-Int(!phase.periodic))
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
    fields = [zeros(ComplexF64,ns,5) for _ in indices]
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
    (;active,nonlinear_order,partner,triads,radial,gyro,projection,h=arrays(),potential=arrays(),fields,moments,free_energy,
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
function gk_rhs!(rhs, state, kin, modes, coeff, cache; nonlinear, flux, rhs_parallel=true, finish_mode=nothing)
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
            fill!(view(fields,:,3:5),0)
            frequency = kin.species[p].collision_frequency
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
                    injection = im*c.gradient_force[I]*χ*cache.radial[j]
                    stats[j,p,1] += real(conj(hi)*injection)
                    dz[I] = -im*c.drift_frequency[I]*hi + injection
                    fields[j,3] += cache.projection[I,1]*hi
                    fields[j,4] += cache.projection[I,2]*hi
                    fields[j,5] += cache.projection[I,3]*hi
                    if flux
                        transport = real(conj(-im*c.ky*χ)*hi)*cache.radial[j]*
                            c.flux_weight[I]/cache.root_B[j]*cache.flux_volume
                        stats[j,p,4] += transport
                        stats[j,p,5] += transport*kin.energy[I]
                    end
                end
            end
            for m in 1:nμ, k in 1:nv
                @simd for j in 1:ns
                    I = CartesianIndex(j,k,m,p)
                    residual = h[I] - (cache.projection[I,1]*fields[j,3] +
                        cache.projection[I,2]*fields[j,4] + cache.projection[I,3]*fields[j,5])
                    dz[I] -= frequency*residual + c.gyro_diffusion[j,p]*h[I]
                    stats[j,p,2] += abs2(residual)
                    stats[j,p,3] += abs2(h[I])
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
        streaming_mirror!(dz,h,phase,kin.species)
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
    if nonlinear && cache.packed_h isa Array{Float64,4}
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
                    for (a,b,weight) in triads
                        @simd ivdep for i in 1:count
                            xr,xi=weight*block_potential[i,1,a,tile],weight*block_potential[i,2,a,tile]
                            gr,gi=block_h[i,1,b,tile],block_h[i,2,b,tile]
                            block_sum[i,1,tile]+=xr*gr-xi*gi
                            block_sum[i,2,tile]+=xr*gi+xi*gr
                        end
                    end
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
        finish_mode===nothing || gk_mode_loop(finish_mode,eachindex(rhs),parallel)
    else
        # On small phase grids, finish the RK update with the output mode so
        # it needs no separate parallel pass.
        gk_mode_loop(cache.nonlinear_order,parallel) do f
            for lo in 1:256:cells
                convolution_tile!(f,lo,min(lo+255,cells))
            end
            if finish_mode!==nothing
                finish_mode(f)
                other=cache.partner[f]
                other==f || finish_mode(other)
            end
        end
    end
    nothing
end

# Third-order relaxation RK. For the quadratic GK free energy the scalar
# relaxation coefficient is analytic. Both the physical clock and the
# independent drive/collision integrals advance by the relaxed step.
function gk_relax_step!(trial, state, dt, kin, modes, coeff, cache, work; nonlinear, flux, rhs_parallel=true)
    k, stage, increment, h0 = work
    drive = collision = numerator = 0.0
    transport = cache.transport
    fill!(transport,0)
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
                cache.rk_dots[i] = dot_product
                if stage_index == 2
                    @. stage[i] = state[i] + (dt/4)*(6increment[i] + k[i])
                end
                @. increment[i] += weight*k[i]
                if stage_index == 3
                    gk_energy_mode!(cache.free_energy,cache.mode_norms,i,increment,coeff,kin.phase.shape,cache.electrostatic)
                end
            end
            nothing
        end
        gk_rhs!(k,y,kin,modes,coeff,cache;nonlinear,flux,rhs_parallel,finish_mode)
        drive += weight*sum(view(cache.powers,1,:))
        collision += weight*sum(view(cache.powers,2,:))
        if flux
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
    for i in eachindex(state)
        @. trial[i] = state[i] + τ*increment[i]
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

"""
Evolve the dealiased perpendicular modes on a declared normalized time window.
Compare both terminal averaging windows before interpreting the flux as saturated.
`flow_shear` is the signed shear rate in units of reference speed over gyroradius.
"""
function evolve_gyrokinetic(kinetics, scales, modes; duration, maximum_step,
        seed=57219, amplitude=1e-6, nonlinear=true, maximum_delta_f=Inf, extend_until_stationary=false,
        max_windows::Int=8,max_horizon::Real=16duration,deadline_ns::Union{Nothing,Integer}=nothing,
        rhs_parallel::Bool=true,on_progress=nothing,flow_shear::Real=0.0)
    all(x -> isfinite(x) && x > 0, (duration, maximum_step)) ||
        throw(ArgumentError("GK integration window and step must be finite and positive"))
    max_windows>=1 && isfinite(max_horizon) && max_horizon>=duration ||
        throw(ArgumentError("invalid GK window or horizon cap"))
    isfinite(flow_shear) || throw(ArgumentError("finite normalized GK flow shear required"))
    sheared=!iszero(flow_shear)
    shear_loss=0.0
    if sheared
        indices=Dict(mode=>i for (i,mode) in pairs(modes.indices))
        ticks=Dict(j=>(0,0) for (_,j) in modes.indices)
        shift_rate=abs(flow_shear)*maximum(abs,keys(ticks))*modes.ky/modes.kx
        isfinite(shift_rate*max_horizon) && shift_rate*max_horizon<typemax(Int)÷4 ||
            throw(ArgumentError("GK shear remap exceeds the supported time/wavenumber resolution"))
        maximum_step=min(maximum_step,0.25/shift_rate)
    end
    coefficients = [gyrokinetic_mode(kinetics, modes.kx * i, modes.ky * j) for (i, j) in modes.indices]
    state = gk_seed(kinetics, modes; seed, amplitude)
    initial = gk_free_energy(state, kinetics.phase, coefficients)
    trial_state = similar.(state)
    cache = gk_step_cache(kinetics,modes,coefficients)
    work = ntuple(_ -> similar.(state),4)
    drive, collision = 0.0, 0.0
    particles, heat = zeros(length(kinetics.species), 2), zeros(length(kinetics.species), 2)
    mean_energy, sampled_time = zeros(2), zeros(2)
    equilibrium_norm = sqrt(sum(sum(view(kinetics.weight, :, :, :, p)) * s.temperature
        for (p, s) in pairs(kinetics.species)))
    delta_f = sqrt(sum(sum(abs2, entry) for entry in state)) / equilibrium_norm
    time, step, rejected, accepted = 0.0, Float64(maximum_step), 0, 0
    horizon = Float64(duration)
    relative_change(x,y) = norm(x-y)/max(norm(x),norm(y),floatmin(Float64))
    flux_change = energy_change = Inf
    measurement_windows = 0
    capped=false
    deadline_reached=false
    while true
        fill!(particles,0); fill!(heat,0); fill!(mean_energy,0); fill!(sampled_time,0)
        windows = (horizon/2, 3horizon/4, horizon)
        for (index, limit) in pairs(windows)
            window = index - 1
            while time < limit && delta_f <= maximum_delta_f
                if deadline_ns!==nothing && time_ns()>=deadline_ns
                    deadline_reached=true
                    break
                end
                # A relaxed step can cross a sampling boundary. Record its actual
                # physical duration; never take a roundoff-sized residual step.
                dt = min(step, max(limit - time, min(maximum_step, duration/8)/2))
                time + dt > time || throw(ErrorException("gyrokinetic timestep lost floating-point resolution"))
                trial = gk_relax_step!(trial_state,state,dt,kinetics,modes,coefficients,
                    cache,work; nonlinear,flux=window>0,rhs_parallel)
                if trial === nothing
                    rejected += 1
                    step = dt / 2
                    continue
                end
                state, trial_state = trial_state, state
                dt = trial.dt
                if sheared
                    shear_loss+=gk_shear_remap!(state,work[2],kinetics.phase,modes,coefficients,
                        ticks,time+dt,flow_shear,indices)
                end
                delta_f = sqrt(sum(sum(abs2, entry) for entry in state)) / equilibrium_norm
                drive += dt * trial.drive
                collision += dt * trial.collision
                if window > 0
                    particles[:, window] .+= dt .* view(trial.transport,:,1)
                    heat[:, window] .+= dt .* view(trial.transport,:,2)
                    mean_energy[window] += dt * gk_cached_free_energy(state,kinetics,coefficients,cache;
                        parallel=gk_parallel_rhs(state,cache,rhs_parallel))
                    sampled_time[window] += dt
                end
                time += dt
                abs(time-limit) <= 32eps(Float64)*max(limit,1.0) && (time=limit)
                accepted += 1
                if on_progress!==nothing && iszero(accepted%4096)
                    on_progress((;accepted,rejected,normalized_time=time,normalized_horizon=horizon,delta_f))
                end
                step = min(maximum_step, dt * 1.2)
            end
            deadline_reached && break
        end
        measurement_windows += 1
        if all(>(0),sampled_time)
            flux_change = relative_change(heat[:,1]/sampled_time[1],heat[:,2]/sampled_time[2])
            energy_change = relative_change(mean_energy[1]/sampled_time[1],mean_energy[2]/sampled_time[2])
        end
        (deadline_reached || !extend_until_stationary || delta_f > maximum_delta_f ||
            (flux_change < 0.1 && energy_change < 0.1) ||
            gk_free_energy(state,kinetics.phase,coefficients) < 1e-12initial) && break
        if measurement_windows>=max_windows || horizon>=max_horizon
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
    balance = kinetic_balance(initial * unit_energy, final * unit_energy, contributions, "J")
    heat_W_m2 = heat_average .* (scales.density_m3 * scales.energy_J * scales.speed_m_s)
    particle_m2_s = particle_average .* (scales.density_m3 * scales.speed_m_s)
    diffusivities = [iszero(s.temperature_gradient) ? missing :
        -heat_average[p, 2] * scales.speed_m_s * scales.gyroradius_m /
            (s.density * s.temperature * s.temperature_gradient) for (p, s) in pairs(kinetics.species)]
    result=(; state, balance, heat_W_m2, particle_m2_s, heat_diffusivity_m2_s=diffusivities,
        free_energy_J=unit_energy .* [initial, final],
        flux_window_change=flux_change, energy_window_change=energy_change,
        measurement_windows, averaging_window_duration=sampled_time,
        gradient_drive_J=drive*unit_energy, collision_loss_J=-collision*unit_energy,
        quasi_stationary=!deadline_reached && !capped && time >= horizon && final >= 1e-12initial && delta_f <= maximum_delta_f &&
            flux_change < 0.1 && energy_change < 0.1,
        bound_status=deadline_reached ? "deadline_reached" : capped ? "non_stationary_horizon_capped" : "window_evaluated",
        normalized_duration=time, entropy_weighted_delta_f=delta_f,
        numerical_floor_injection_J=0.0, accepted, rejected)
    sheared ? merge(result,(;shear_cascade_dissipation_J=shear_loss*unit_energy)) : result
end
