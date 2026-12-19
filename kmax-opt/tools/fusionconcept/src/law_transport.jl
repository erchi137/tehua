"""Classical collisional anisotropic heat-transport kernels.

Temperatures are in K, number densities in m⁻³, magnetic field in T, ion
charges are positive integers, masses are kg, and Coulomb logarithms are
dimensionless. Conductivities are returned in W m⁻¹ K⁻¹. The collision rates
use the NRL cgs fit coefficients after explicit conversion of density and
temperature; the heat flux uses a single-relaxation-time kinetic closure. This
is a low-order classical collisional model, not the full Braginskii tensor.
"""

const LAW_TRANSPORT_KB = SI_BOLTZMANN_J_K       # J K⁻¹
const LAW_TRANSPORT_QE = SI_ELEMENTARY_CHARGE_C   # C
const LAW_TRANSPORT_ME = SI_ELECTRON_MASS_KG # kg
const LAW_TRANSPORT_MP = SI_PROTON_MASS_KG # kg
const LAW_TRANSPORT_C = SI_LIGHT_SPEED_M_S        # m s⁻¹

function _law_transport_cell_vector(name::AbstractString, value, ncell::Int;
                                     strictly_positive::Bool=false,
                                     nonnegative::Bool=false)
    v = Float64.(vec(value isa Number ? fill(value, ncell) : value))
    length(v) == ncell || throw(DimensionMismatch("$name needs one value per cell ($ncell)"))
    all(isfinite, v) || throw(ArgumentError("$name must be finite"))
    strictly_positive && !all(>(0), v) &&
        throw(ArgumentError("$name must be strictly positive"))
    nonnegative && !all(>=(0), v) &&
        throw(ArgumentError("$name must be nonnegative"))
    v
end

"""Compute classical electron and ion parallel/perpendicular conductivities.

`temperature_e_K`, `temperature_i_K`, `electron_density_m3`, and the columns
of `magnetic_field_T` have one entry per cell. `ion_density_m3` is
species × cell; `ion_charge_numbers` and `ion_masses_kg` have one value per
ion species. `coulomb_logarithm` is a positive scalar or one value per cell.

The supplied Coulomb logarithm is used without fitting. Electron-ion collision
frequency uses `ν_ei = 2.91e-6 n_e[cm⁻³] Z_eff lnΛ / T_e[eV]^(3/2)`, where
`Z_eff = Σ n_i Z_i²/n_e`. Ion conductivity is evaluated per species using its
self-collision fit `ν_ii = 4.80e-8 n_i[cm⁻³] Z_i⁴ lnΛ /
(sqrt(A_i) T_i[eV]^(3/2))`; unlike-ion collision exchange is not represented.
The parallel coefficients follow the NRL Plasma Formulary 2023 transport
table: `κ_e∥ = 3.2 n_e k_B² T_e τ_e/m_e` and
`κ_i∥ = 3.9 n_i k_B² T_i τ_i/m_i`. The perpendicular coefficient uses the
continuous rational bridge `κ⊥/κ∥ = 1/[1+(C∥/C⊥)(ω_c τ)²]`, with
`(C∥, C⊥)=(3.2,4.7)` for electrons and `(3.9,2.0)` for ions. It is isotropic
at B=0 and has the NRL high-field asymptotes, while its intermediate-field
shape is a low-order interpolation, not the full Braginskii tensor. Hall/cross
heat flow, thermoelectric terms, turbulence, and device confinement are
omitted.

The formula is restricted to a fully ionized, weakly coupled, nonrelativistic
plasma. To keep the nonrelativistic electron closure explicit, states with
`k_B T_e ≥ 0.1 m_e c²` are rejected. The caller must supply a Coulomb logarithm
valid for its state; the function does not infer missing composition or set a
default value.
"""
function classical_magnetized_conductivity(temperature_e_K,
                                           temperature_i_K,
                                           electron_density_m3,
                                           ion_density_m3,
                                           ion_charge_numbers,
                                           ion_masses_kg,
                                           magnetic_field_T,
                                           coulomb_logarithm)
    te = Float64.(vec(temperature_e_K))
    nc = length(te)
    nc > 0 || throw(ArgumentError("temperature fields must contain at least one cell"))
    ti = _law_transport_cell_vector("ion temperature", temperature_i_K, nc; strictly_positive=true)
    ne = _law_transport_cell_vector("electron density", electron_density_m3, nc; strictly_positive=true)
    all(isfinite, te) && all(>(0), te) || throw(ArgumentError("electron temperature must be finite and positive"))
    ni = Matrix{Float64}(ion_density_m3)
    size(ni, 2) == nc && size(ni, 1) > 0 ||
        throw(DimensionMismatch("ion density must be species × cell with at least one species"))
    all(isfinite, ni) && all(>(0), ni) || throw(ArgumentError("ion densities must be finite and positive"))
    z = Float64.(vec(ion_charge_numbers)); mass = Float64.(vec(ion_masses_kg))
    length(z) == size(ni, 1) == length(mass) ||
        throw(DimensionMismatch("ion charge and mass vectors must match ion-density species count"))
    all(isfinite, z) && all(>(0), z) || throw(ArgumentError("ion charge numbers must be finite and positive"))
    all(isfinite, mass) && all(>(0), mass) || throw(ArgumentError("ion masses must be finite and positive"))
    B = Matrix{Float64}(magnetic_field_T)
    size(B) == (3, nc) || throw(DimensionMismatch("magnetic field must have shape 3 × cell in tesla"))
    all(isfinite, B) || throw(ArgumentError("magnetic field must be finite"))
    lnΛ = _law_transport_cell_vector("Coulomb logarithm", coulomb_logarithm, nc; strictly_positive=true)

    te_eV = LAW_TRANSPORT_KB .* te ./ LAW_TRANSPORT_QE
    ti_eV = LAW_TRANSPORT_KB .* ti ./ LAW_TRANSPORT_QE
    e_rest_J = LAW_TRANSPORT_ME * LAW_TRANSPORT_C^2
    maximum(LAW_TRANSPORT_KB .* te) < 0.1 * e_rest_J ||
        throw(ArgumentError("electron temperature is outside the declared nonrelativistic closure (kBT_e < 0.1 m_e c²)"))
    all(maximum(LAW_TRANSPORT_KB .* ti) < 0.1 * mass[s] * LAW_TRANSPORT_C^2 for s in eachindex(mass)) ||
        throw(ArgumentError("ion temperature is outside the declared nonrelativistic closure for at least one species"))

    # Convert SI number density to cm⁻³ only at the NRL collision-fit boundary.
    ne_cm3 = ne .* 1e-6
    ni_cm3 = ni .* 1e-6
    zeff = vec(sum(ni .* reshape(z .^ 2, :, 1); dims=1)) ./ ne
    nu_ei = 2.91e-6 .* ne_cm3 .* zeff .* lnΛ ./ (te_eV .^ 1.5)
    all(isfinite, nu_ei) && all(>(0), nu_ei) ||
        throw(ArgumentError("electron-ion collision frequency is not finite and positive"))

    omega_e = (LAW_TRANSPORT_QE / LAW_TRANSPORT_ME) .* sqrt.(vec(sum(abs2, B; dims=1)))
    tau_e = 1.0 ./ nu_ei
    chi_e = omega_e .* tau_e
    k_e_parallel = 3.2 .* ne .* (LAW_TRANSPORT_KB^2) .* te .* tau_e ./ LAW_TRANSPORT_ME
    k_e_perpendicular = k_e_parallel ./ (1 .+ (3.2 / 4.7) .* chi_e .^ 2)

    ns = size(ni, 1)
    nu_ii = zeros(Float64, ns, nc)
    chi_i = zeros(Float64, ns, nc)
    k_i_parallel = zeros(Float64, ns, nc)
    k_i_perpendicular = zeros(Float64, ns, nc)
    bmag = sqrt.(vec(sum(abs2, B; dims=1)))
    for s in 1:ns
        A = mass[s] / LAW_TRANSPORT_MP
        nu_ii[s, :] .= 4.80e-8 .* ni_cm3[s, :] .* z[s]^4 .* lnΛ ./
                        (sqrt(A) .* ti_eV .^ 1.5)
        all(isfinite, view(nu_ii, s, :)) && all(>(0), view(nu_ii, s, :)) ||
            throw(ArgumentError("ion self-collision frequency is not finite and positive for species $s"))
        omega_i = z[s] * LAW_TRANSPORT_QE / mass[s] .* bmag
        tau_i = 1.0 ./ view(nu_ii, s, :)
        chi_i[s, :] .= omega_i .* tau_i
        k_i_parallel[s, :] .= 3.9 .* ni[s, :] .* (LAW_TRANSPORT_KB^2) .* ti .* tau_i ./ mass[s]
        k_i_perpendicular[s, :] .= view(k_i_parallel, s, :) ./
            (1 .+ (3.9 / 2.0) .* view(chi_i, s, :) .^ 2)
    end

    all(isfinite, k_e_parallel) && all(isfinite, k_e_perpendicular) &&
        all(isfinite, k_i_parallel) && all(isfinite, k_i_perpendicular) ||
        throw(ArgumentError("classical conductivity closure produced non-finite values"))
    (electron_parallel_W_mK=k_e_parallel,
     electron_perpendicular_W_mK=k_e_perpendicular,
     ion_parallel_W_mK=k_i_parallel,
     ion_perpendicular_W_mK=k_i_perpendicular,
     electron_collision_frequency_s1=nu_ei,
     ion_self_collision_frequency_s1=nu_ii,
     electron_magnetization=chi_e,
     ion_magnetization=chi_i,
     effective_charge=zeff,
     electron_temperature_eV=te_eV,
     ion_temperature_eV=ti_eV)
end

"""Return outward integrated conductive heat flux on each oriented face.

`face_gradient_K_m` and `face_magnetic_field_T` are 3 × face arrays;
`face_area_vectors_m2` is the actual oriented area vector from the common
`SimplexMeshGeometry` (outward from `face_owner`). Conductivities are one value
per face in W m⁻¹ K⁻¹. The result is an owner-oriented face integral in W,
ready for conservative application as `+F` to the owner residual and `-F` to
its neighbor. Boundary faces use the owner outward orientation. Boundary
conditions and cell-to-face interpolation remain the caller's responsibility.
"""
function classical_conductive_heat_face_flux(face_gradient_K_m,
                                             face_magnetic_field_T,
                                             kappa_parallel_W_mK,
                                             kappa_perpendicular_W_mK,
                                             face_area_vectors_m2)
    grad = Matrix{Float64}(face_gradient_K_m)
    B = Matrix{Float64}(face_magnetic_field_T)
    area_vectors = Matrix{Float64}(face_area_vectors_m2)
    size(grad, 1) == 3 || throw(DimensionMismatch("face temperature gradients must have 3 components"))
    size(B) == size(grad) || throw(DimensionMismatch("face magnetic field and temperature gradient shapes differ"))
    size(area_vectors) == size(grad) || throw(DimensionMismatch("face area vectors and field arrays must have matching 3 × face shapes"))
    nf = size(grad, 2)
    kpar = _law_transport_cell_vector("face parallel conductivity", kappa_parallel_W_mK, nf; strictly_positive=true)
    kperp = _law_transport_cell_vector("face perpendicular conductivity", kappa_perpendicular_W_mK, nf; strictly_positive=true)
    all(isfinite, grad) && all(isfinite, B) && all(isfinite, area_vectors) ||
        throw(ArgumentError("face heat-flux inputs must be finite"))

    q_normal_W_m2 = zeros(Float64, nf)
    integrated_W = zeros(Float64, nf)
    for f in 1:nf
        area_vec = view(area_vectors, :, f)
        area = norm(area_vec)
        area > 0 || throw(ArgumentError("face $f has zero area"))
        normal = area_vec ./ area
        bvec = view(B, :, f)
        bnorm = norm(bvec)
        normal_gradient = dot(view(grad, :, f), normal)
        if bnorm == 0.0
            # Exactly zero field has no preferred direction; κ⊥=κ∥ at B=0.
            abs(kpar[f] - kperp[f]) <= 64eps(max(kpar[f], kperp[f])) ||
                throw(ArgumentError("zero-field face $f must have isotropic conductivity (κ⊥=κ∥)"))
            q_normal_W_m2[f] = -kpar[f] * normal_gradient
        else
            b = bvec ./ bnorm
            q_normal_W_m2[f] = -kperp[f] * normal_gradient -
                (kpar[f] - kperp[f]) * dot(b, view(grad, :, f)) * dot(b, normal)
        end
        integrated_W[f] = q_normal_W_m2[f] * area
    end
    (normal_heat_flux_W_m2=q_normal_W_m2,
     integrated_face_heat_rate_W=integrated_W)
end

"""Return conservative cell heat sources from a classical anisotropic closure.

Cell temperatures and magnetic field are interpolated to each real face after
the shared least-squares temperature gradient is reconstructed. The returned
`source_W_m3` is `-div(q)` for insertion as an energy source in
`spatial_balance`; each internal or paired-periodic face is accumulated once
with equal and opposite owner/neighbor signs. `boundary_kinds` and
`periodic_pairs` use the same face indices and shifts as the common spatial
operators. Walls carry zero normal heat flux. Open faces use the reconstructed
owner-cell gradient with any supplied open-boundary temperature traces.
"""
function _law_transport_temperature_gradient(mesh::SimplexMeshGeometry,
                                            temperature_K::Vector{Float64};
                                            boundary_temperature_K=nothing,
                                            periodic_pairs=NamedTuple[])
    nc, nf = length(mesh.cell_measures), length(mesh.face_owner)
    boundary_traces = boundary_temperature_K === nothing ?
        Union{Nothing,Float64}[nothing for _ in 1:nf] :
        _boundary_trace_values(mesh, boundary_temperature_K)
    periodic_faces = falses(nf)
    periodic_neighbors = [Tuple{Int,Vector{Float64}}[] for _ in 1:nc]
    for pair in periodic_pairs
        fa, fb = Int(pair.face_a), Int(pair.face_b)
        1 <= fa <= nf && 1 <= fb <= nf && fa != fb ||
            throw(ArgumentError("invalid periodic heat face pair ($fa,$fb)"))
        mesh.face_neighbor[fa] == 0 && mesh.face_neighbor[fb] == 0 ||
            throw(ArgumentError("periodic heat pair must use boundary faces"))
        (!periodic_faces[fa] && !periodic_faces[fb]) ||
            throw(ArgumentError("periodic heat face appears in more than one pair"))
        a, b = mesh.face_owner[fa], mesh.face_owner[fb]
        shift = Float64.(pair.shift)
        length(shift) == mesh.dimension || throw(DimensionMismatch("periodic heat shift has the wrong dimension"))
        # `shift` maps face_b and its owner cell into face_a's image.
        dx_ab = mesh.cell_centers[:, b] .+ shift .- mesh.cell_centers[:, a]
        push!(periodic_neighbors[a], (b, dx_ab))
        push!(periodic_neighbors[b], (a, -dx_ab))
        periodic_faces[fa] = periodic_faces[fb] = true
    end

    gradients = zeros(Float64, mesh.dimension, nc)
    for c in 1:nc
        dx = Vector{Vector{Float64}}()
        dq = Float64[]
        for n in mesh.cell_neighbors[c]
            push!(dx, mesh.cell_centers[:, n] - mesh.cell_centers[:, c])
            push!(dq, temperature_K[n] - temperature_K[c])
        end
        for (n, displacement) in periodic_neighbors[c]
            push!(dx, displacement)
            push!(dq, temperature_K[n] - temperature_K[c])
        end
        for f in 1:nf
            if mesh.face_owner[f] == c && mesh.face_neighbor[f] == 0 &&
               !periodic_faces[f] && boundary_traces[f] !== nothing
                push!(dx, mesh.face_centers[:, f] - mesh.cell_centers[:, c])
                push!(dq, boundary_traces[f] - temperature_K[c])
            end
        end
        isempty(dx) && continue
        A = hcat(dx...)
        weights = [inv(max(norm(view(A, :, j)), eps(Float64))) for j in axes(A, 2)]
        gradients[:, c] .= pinv(transpose(A) .* reshape(weights, :, 1)) * (dq .* weights)
    end
    gradients, periodic_faces
end

function classical_conductive_heat_source_density(mesh::SimplexMeshGeometry,
                                                   temperature_K,
                                                   magnetic_field_T,
                                                   kappa_parallel_W_mK,
                                                   kappa_perpendicular_W_mK;
                                                   boundary_temperature_K=nothing,
                                                   boundary_kinds=fill(:wall, length(mesh.face_owner)),
                                                   periodic_pairs=NamedTuple[])
    T = Float64.(vec(temperature_K))
    B = Matrix{Float64}(magnetic_field_T)
    nc, nf = length(mesh.cell_measures), length(mesh.face_owner)
    length(T) == nc || throw(DimensionMismatch("temperature needs one value per mesh cell"))
    size(B) == (3, nc) || throw(DimensionMismatch("magnetic field needs shape 3×cell"))
    all(isfinite, T) && all(>(0.0), T) && all(isfinite, B) ||
        throw(ArgumentError("heat-transport state must be finite with positive temperature"))
    kpar = _law_transport_cell_vector("cell parallel conductivity", kappa_parallel_W_mK,
                                      nc; strictly_positive=true)
    kperp = _law_transport_cell_vector("cell perpendicular conductivity", kappa_perpendicular_W_mK,
                                       nc; strictly_positive=true)
    boundary = boundary_temperature_K === nothing ? nothing :
        _law_transport_cell_vector("boundary temperature", boundary_temperature_K, nf;
                                   strictly_positive=true)
    length(boundary_kinds) == nf || throw(DimensionMismatch("heat boundary kinds need one entry per face"))
    all(kind -> kind in (:open, :wall, :periodic), boundary_kinds) ||
        throw(ArgumentError("heat boundary kinds must be :open, :wall, or :periodic"))
    if boundary !== nothing
        boundary = [boundary_kinds[f] == :open ? boundary[f] : nothing for f in 1:nf]
    end
    grad, periodic_faces = _law_transport_temperature_gradient(mesh, T;
        boundary_temperature_K=boundary, periodic_pairs)
    all(f -> (boundary_kinds[f] == :periodic) == periodic_faces[f], 1:nf) ||
        throw(ArgumentError("periodic heat faces and the declared boundary-kind table must match"))
    grad_face = zeros(Float64, 3, nf)
    B_face = zeros(Float64, 3, nf)
    kp_face = zeros(Float64, nf)
    kt_face = zeros(Float64, nf)
    for f in 1:nf
        owner, neighbor = mesh.face_owner[f], mesh.face_neighbor[f]
        if neighbor == 0
            grad_face[:, f] .= grad[:, owner]
            B_face[:, f] .= B[:, owner]
            kp_face[f], kt_face[f] = kpar[owner], kperp[owner]
        else
            grad_face[:, f] .= (grad[:, owner] .+ grad[:, neighbor]) ./ 2
            B_face[:, f] .= (B[:, owner] .+ B[:, neighbor]) ./ 2
            kp_face[f] = (kpar[owner] + kpar[neighbor]) / 2
            kt_face[f] = (kperp[owner] + kperp[neighbor]) / 2
        end
    end
    periodic_cancellation_W = 0.0
    for pair in periodic_pairs
        fa, fb = Int(pair.face_a), Int(pair.face_b)
        a, b = mesh.face_owner[fa], mesh.face_owner[fb]
        shared_gradient = (view(grad, :, a) .+ view(grad, :, b)) ./ 2
        shared_field = (view(B, :, a) .+ view(B, :, b)) ./ 2
        shared_kpar = (kpar[a] + kpar[b]) / 2
        shared_kperp = (kperp[a] + kperp[b]) / 2
        grad_face[:, fa] .= shared_gradient
        grad_face[:, fb] .= shared_gradient
        B_face[:, fa] .= shared_field
        B_face[:, fb] .= shared_field
        kp_face[fa] = kp_face[fb] = shared_kpar
        kt_face[fa] = kt_face[fb] = shared_kperp
        abs(mesh.face_measures[fa] - mesh.face_measures[fb]) <=
            1e-8 * max(1.0, mesh.face_measures[fa]) ||
            throw(ArgumentError("periodic heat faces must have equal areas"))
        dot(mesh.face_area_vectors[:, fa], mesh.face_area_vectors[:, fb]) < 0 ||
            throw(ArgumentError("periodic heat face normals must oppose"))
        norm(mesh.face_area_vectors[:, fa] .+ mesh.face_area_vectors[:, fb]) <=
            1e-8 * max(1.0, mesh.face_measures[fa]) ||
            throw(ArgumentError("periodic heat area vectors must be equal and opposite"))
    end
    flux = classical_conductive_heat_face_flux(grad_face, B_face, kp_face,
                                                kt_face, mesh.face_area_vectors)
    net_outward_W = zeros(Float64, nc)
    processed = falses(nf)
    for pair in periodic_pairs
        fa, fb = Int(pair.face_a), Int(pair.face_b)
        a, b = mesh.face_owner[fa], mesh.face_owner[fb]
        face_rate_a = flux.integrated_face_heat_rate_W[fa]
        # One periodic interface is counted once; enforce the exact mate with
        # the opposite sign after the common face tensor projection.
        flux.integrated_face_heat_rate_W[fb] = -face_rate_a
        flux.normal_heat_flux_W_m2[fb] = -face_rate_a / mesh.face_measures[fb]
        net_outward_W[a] += face_rate_a
        net_outward_W[b] -= face_rate_a
        periodic_cancellation_W += face_rate_a + flux.integrated_face_heat_rate_W[fb]
        processed[fa] = processed[fb] = true
    end
    for f in 1:nf
        processed[f] && continue
        owner, neighbor = mesh.face_owner[f], mesh.face_neighbor[f]
        if neighbor == 0 && boundary_kinds[f] == :wall
            flux.integrated_face_heat_rate_W[f] = 0.0
            flux.normal_heat_flux_W_m2[f] = 0.0
            continue
        end
        net_outward_W[owner] += flux.integrated_face_heat_rate_W[f]
        neighbor == 0 || (net_outward_W[neighbor] -= flux.integrated_face_heat_rate_W[f])
    end
    source = -net_outward_W ./ mesh.cell_measures
    all(isfinite, source) || throw(ArgumentError("conductive heat source is nonfinite"))
    (source_W_m3=source,
     face_heat_flux_W_m2=flux.normal_heat_flux_W_m2,
     integrated_face_heat_rate_W=flux.integrated_face_heat_rate_W,
     cell_net_outward_heat_rate_W=net_outward_W,
     boundary_face_mask=(mesh.face_neighbor .== 0) .& .!periodic_faces,
     periodic_face_cancellation_W=periodic_cancellation_W,
     internal_face_cancellation_W=sum(net_outward_W) -
         sum(flux.integrated_face_heat_rate_W[f] for f in 1:nf if
             mesh.face_neighbor[f] == 0 && !periodic_faces[f]),
     temperature_gradient_K_m=grad)
end
