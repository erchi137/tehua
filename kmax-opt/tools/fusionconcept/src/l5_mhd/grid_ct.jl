"""Uniform cylindrical mesh with exact cell volumes and face measures.

Index order is (radial, axial, azimuthal), with vector components also stored in
that order. Only one copy of each periodic azimuthal interface is stored.
"""
struct CylindricalGrid
    cells::NTuple{3,Int}
    r::Vector{Float64}
    rf::Vector{Float64}
    z::Vector{Float64}
    zf::Vector{Float64}
    dr::Float64
    dz::Float64
    dφ::Float64
    volume::Vector{Float64}
    area_r::Vector{Float64}
    area_z::Vector{Float64}
    area_φ::Float64
    length_φ::Vector{Float64}
    periodic_z::Bool
end

function CylindricalGrid(nr::Int, nz::Int, nφ::Int; rmin=0.0, rmax=1.0,
                         zmin=-0.5, zmax=0.5, periodic_z=false)
    min(nr, nz, nφ) > 0 || throw(ArgumentError("mesh dimensions must be positive"))
    all(isfinite, (rmin, rmax, zmin, zmax)) && 0 <= rmin < rmax && zmin < zmax ||
        throw(ArgumentError("invalid cylindrical mesh bounds"))
    r_faces = range(Float64(rmin), Float64(rmax); length=nr+1)
    z_faces = range(Float64(zmin), Float64(zmax); length=nz+1)
    dr, dz, dφ = step(r_faces), step(z_faces), 2π/nφ
    rf, zf = collect(r_faces), collect(z_faces)
    r = [(rf[i] + rf[i+1])/2 for i in 1:nr]
    z = [(zf[j] + zf[j+1])/2 for j in 1:nz]
    area_z = r .* (dr*dφ)
    CylindricalGrid((nr, nz, nφ), r, rf, z, zf, dr, dz, dφ,
        area_z .* dz, rf .* (dz*dφ), area_z, dr*dz, rf .* dφ, periodic_z)
end

@inline next_periodic(i, n) = ifelse(i == n, 1, i + 1)
@inline prev_periodic(i, n) = ifelse(i == 1, n, i - 1)

"""Oriented face fluxes (Wb), positive along each increasing coordinate."""
struct FaceFluxes{T}
    r::Array{T,3}
    z::Array{T,3}
    φ::Array{T,3}
end

function FaceFluxes(g::CylindricalGrid, ::Type{T}=Float64) where {T}
    nr, nz, nφ = g.cells
    FaceFluxes(zeros(T, nr+1, nz, nφ), zeros(T, nr, nz+1, nφ), zeros(T, g.cells))
end

"""Oriented edge line integrals of the electric field (V)."""
struct EdgeVoltages{T}
    r::Array{T,3}
    z::Array{T,3}
    φ::Array{T,3}
end

function EdgeVoltages(g::CylindricalGrid, ::Type{T}=Float64) where {T}
    nr, nz, nφ = g.cells
    EdgeVoltages(zeros(T, nr, nz+1, nφ), zeros(T, nr+1, nz, nφ),
                 zeros(T, nr+1, nz+1, nφ))
end

@inline face_arrays(f::FaceFluxes) = (f.r, f.z, f.φ)

"""Apply the negative oriented edge circulation to each face (discrete Faraday)."""
function faraday!(out::FaceFluxes, e::EdgeVoltages, g::CylindricalGrid)
    nr, nz, nφ = g.cells
    @inbounds for k in 1:nφ
        kp = next_periodic(k, nφ)
        for j in 1:nz, i in 1:nr+1
            out.r[i,j,k] = (e.φ[i,j+1,k] - e.φ[i,j,k]) - (e.z[i,j,kp] - e.z[i,j,k])
        end
        for j in 1:nz+1, i in 1:nr
            out.z[i,j,k] = (e.r[i,j,kp] - e.r[i,j,k]) - (e.φ[i+1,j,k] - e.φ[i,j,k])
        end
        for j in 1:nz, i in 1:nr
            out.φ[i,j,k] = (e.z[i+1,j,k] - e.z[i,j,k]) - (e.r[i,j+1,k] - e.r[i,j,k])
        end
    end
    out
end

@inline function divergence(f::FaceFluxes, g::CylindricalGrid, i, j, k)
    kp = next_periodic(k, g.cells[3])
    ((f.r[i+1,j,k] - f.r[i,j,k]) + (f.z[i,j+1,k] - f.z[i,j,k]) +
        (f.φ[i,j,kp] - f.φ[i,j,k])) / g.volume[i]
end

function max_divergence(f::FaceFluxes, g::CylindricalGrid)
    nr, nz, nφ = g.cells
    value = 0.0
    @inbounds for k in 1:nφ, j in 1:nz, i in 1:nr
        value = max(value, abs(divergence(f, g, i, j, k)))
    end
    value
end

@inline function radial_field(f, g, i, j, k)
    # The zero-area axis face carries no radial flux.
    area = g.area_r[i]
    area == 0 ? zero(eltype(f.r)) : f.r[i,j,k] / area
end

@inline axial_field(f, g, i, j, k) = f.z[i,j,k] / g.area_z[i]
@inline azimuthal_field(f, g, i, j, k) = f.φ[i,j,k] / g.area_φ

@inline function cell_field(f, g::CylindricalGrid, i, j, k)
    kp = next_periodic(k, g.cells[3])
    ((radial_field(f, g, i, j, k) + radial_field(f, g, i+1, j, k))/2,
     (axial_field(f, g, i, j, k) + axial_field(f, g, i, j+1, k))/2,
     (azimuthal_field(f, g, i, j, k) + azimuthal_field(f, g, i, j, kp))/2)
end

"""Magnetic energy in S.I. from shared dual volumes of the CT faces.

Each face contributes half its dual volume to each adjoining cell. Radial
weights sum to the exact annular cell volume, including at the axis.
"""
@inline function magnetic_energy_density(f, g::CylindricalGrid, i, j, k)
    kp = next_periodic(k, g.cells[3])
    rl = radial_field(f, g, i, j, k)
    rr = radial_field(f, g, i+1, j, k)
    zl = axial_field(f, g, i, j, k)
    zr = axial_field(f, g, i, j+1, k)
    pl = azimuthal_field(f, g, i, j, k)
    pr = azimuthal_field(f, g, i, j, kp)
    radial = (g.rf[i]*rl^2 + g.rf[i+1]*rr^2)/g.r[i]
    (radial + zl^2 + zr^2 + pl^2 + pr^2)/(4μ₀)
end
