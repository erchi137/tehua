"""Cylindrical mesh metrics stored in Float64 on the owning CUDA device."""
struct GPUGrid{V<:AbstractVector{Float64}}
    cells::NTuple{3,Int}
    r::V
    rf::V
    z::V
    zf::V
    dr::Float64
    dz::Float64
    dφ::Float64
    arc_average::Float64
    cos_half_angle::Float64
    volume::V
    area_r::V
    area_z::V
    area_φ::Float64
    length_φ::V
    periodic_z::Bool
    at_axis::Bool
end

grid_at_axis(g::MHD.CylindricalGrid) = iszero(first(g.rf))
grid_at_axis(g::GPUGrid) = g.at_axis

grid_arc_metrics(g::MHD.CylindricalGrid) = (CPU3D.arc_average(g),cos(g.dφ/2))
grid_arc_metrics(g::GPUGrid) = (g.arc_average,g.cos_half_angle)

function map_grid(f, g)
    arc,coshalf = grid_arc_metrics(g)
    GPUGrid(g.cells, f(g.r), f(g.rf), f(g.z), f(g.zf), g.dr, g.dz, g.dφ,arc,coshalf,
        f(g.volume), f(g.area_r), f(g.area_z), g.area_φ, f(g.length_φ), g.periodic_z,
        grid_at_axis(g))
end

GPUGrid(g::MHD.CylindricalGrid) = map_grid(CuArray, g)
CUDA.cudaconvert(g::GPUGrid) = map_grid(CUDA.cudaconvert, g)

struct GPUFaceFluxes{A<:AbstractArray{Float64,3}}
    r::A
    z::A
    φ::A
end

struct GPUEdgeVoltages{A<:AbstractArray{Float64,3}}
    r::A
    z::A
    φ::A
end

function GPUFaceFluxes(g::GPUGrid)
    nr, nz, nφ = g.cells
    GPUFaceFluxes(CUDA.zeros(Float64, nr+1, nz, nφ),
        CUDA.zeros(Float64, nr, nz+1, nφ), CUDA.zeros(Float64, g.cells))
end

function GPUEdgeVoltages(g::GPUGrid)
    nr, nz, nφ = g.cells
    GPUEdgeVoltages(CUDA.zeros(Float64, nr, nz+1, nφ),
        CUDA.zeros(Float64, nr+1, nz, nφ), CUDA.zeros(Float64, nr+1, nz+1, nφ))
end

@inline MHD.face_arrays(f::GPUFaceFluxes) = (f.r, f.z, f.φ)
@inline MHD.edge_arrays(e::GPUEdgeVoltages) = (e.r, e.z, e.φ)

upload_faces(f::MHD.FaceFluxes{Float64}) = GPUFaceFluxes(map(CuArray, MHD.face_arrays(f))...)
upload_edges(e::MHD.EdgeVoltages{Float64}) = GPUEdgeVoltages(map(CuArray, MHD.edge_arrays(e))...)
CUDA.cudaconvert(f::GPUFaceFluxes) = GPUFaceFluxes(map(CUDA.cudaconvert, MHD.face_arrays(f))...)
CUDA.cudaconvert(e::GPUEdgeVoltages) = GPUEdgeVoltages(map(CUDA.cudaconvert, MHD.edge_arrays(e))...)

"""Six cell-centered densities and three oriented magnetic face fluxes."""
struct GPUState{A<:AbstractArray{Float64,3}}
    mass::A
    radial_momentum::A
    axial_momentum::A
    angular_momentum::A
    energy::A
    ion_energy::A
    field::GPUFaceFluxes{A}
end

GPUState(g::GPUGrid) = GPUState(ntuple(_ -> CUDA.zeros(Float64, g.cells), Val(6))...,
    GPUFaceFluxes(g))

@inline MHD.fluid_arrays(s::GPUState) = (s.mass, s.radial_momentum, s.axial_momentum,
    s.angular_momentum, s.energy, s.ion_energy)
@inline MHD.state_arrays(s::GPUState) = (MHD.fluid_arrays(s)..., MHD.face_arrays(s.field)...)

upload_state(s::MHD.MHDState{Float64}) =
    GPUState(map(CuArray, MHD.fluid_arrays(s))..., upload_faces(s.field))
download_state(s::GPUState) =
    MHD.MHDState(map(Array, MHD.fluid_arrays(s))..., MHD.FaceFluxes(map(Array, MHD.face_arrays(s.field))...))
CUDA.cudaconvert(s::GPUState) =
    GPUState(map(CUDA.cudaconvert, MHD.fluid_arrays(s))..., CUDA.cudaconvert(s.field))

"""Resident storage for one forward integrator and its independent trial state."""
struct GPUForwardWorkspace{G,F,E,A,S,B,R}
    grid::G
    background_flux::F
    background::NTuple{3,A}
    flux::NTuple{6,F}
    speed::F
    emf::E
    poynting::F
    wall_heat::F
    primitives::NTuple{9,A}
    magnetic_covector::F
    raw_current::E
    current::E
    dual_volume::E
    projected::E
    edge_resistance::E
    edge_work::E
    electric::NTuple{3,A}
    resistivity::A
    reduction::NTuple{5,A}
    validity::A
    wall_reduction::NTuple{3,A}
    boundary_reduction::NTuple{5,B}
    response::R
    slope::S
    first::S
    second::S
    ideal_origin::S
    working::S
    measure_wall::Bool
end

function GPUForwardWorkspace(grid::MHD.CylindricalGrid, background::MHD.FaceFluxes{Float64};
                             measure_wall=false)
    g = GPUGrid(grid)
    nr, nz, nφ = g.cells
    expected = ((nr+1,nz,nφ), (nr,nz+1,nφ), (nr,nz,nφ))
    map(size, MHD.face_arrays(background)) == expected ||
        throw(DimensionMismatch("background flux does not match the grid"))
    flux = upload_faces(background)
    cell() = CUDA.zeros(Float64, g.cells)
    wall() = CUDA.zeros(Float64, nz, nφ, 1)
    workspace = GPUForwardWorkspace(g, flux, ntuple(_ -> cell(), Val(3)),
        ntuple(_ -> GPUFaceFluxes(g), Val(6)), GPUFaceFluxes(g), GPUEdgeVoltages(g),
        GPUFaceFluxes(g), GPUFaceFluxes(g), ntuple(_ -> cell(), Val(9)),
        GPUFaceFluxes(g), GPUEdgeVoltages(g), GPUEdgeVoltages(g),
        upload_edges(CPU3D.dual_volumes(grid)), GPUEdgeVoltages(g), GPUEdgeVoltages(g),
        GPUEdgeVoltages(g), ntuple(_ -> cell(), Val(3)), cell(), ntuple(_ -> cell(), Val(5)), cell(),
        ntuple(_ -> wall(), Val(3)), ntuple(_ -> CUDA.zeros(Float64,max(nr,nz),nφ),Val(5)),
        CUDA.zeros(ComplexF64, length(CPU3D.WALL_MODES_3D)),
        ntuple(_ -> GPUState(g), Val(5))..., measure_wall)
    refresh_background!(workspace)
    workspace
end

"""Device-backed Fourier wall measurements and actuators with Float64 gains."""
struct GPUWallFeedback{D,A}
    design::D
    radial_observation::A
    azimuthal_observation::A
    axial_observation::A
    axial_actuator::A
    azimuthal_actuator::A
end

function upload_drive(d::CPU3D.BoundWallFeedback3D)
    design = (; gains=CuArray(d.design.gains), electric_limit_V_m=d.design.electric_limit_V_m)
    GPUWallFeedback(design, CuArray(d.radial_observation), CuArray(d.azimuthal_observation),
        CuArray(d.axial_observation), CuArray(d.axial_actuator), CuArray(d.azimuthal_actuator))
end

function upload_drive(d::MHD.BoundaryDrive)
    if d.coefficients isa Array{Float64}
        return MHD.BoundaryDrive(d.basis, CuArray(d.coefficients))
    end
    isbits(d) || throw(ArgumentError("boundary coefficients must be isbits or a Float64 array"))
    d
end

upload_drive(d) = isbits(d) ? d : throw(ArgumentError("wall drive is not GPU compatible"))

function CUDA.cudaconvert(d::GPUWallFeedback)
    design = (; gains=CUDA.cudaconvert(d.design.gains), electric_limit_V_m=d.design.electric_limit_V_m)
    GPUWallFeedback(design, CUDA.cudaconvert(d.radial_observation),
        CUDA.cudaconvert(d.azimuthal_observation), CUDA.cudaconvert(d.axial_observation),
        CUDA.cudaconvert(d.axial_actuator), CUDA.cudaconvert(d.azimuthal_actuator))
end

CUDA.cudaconvert(d::MHD.BoundaryDrive{F,A}) where {F,A<:CuArray} =
    MHD.BoundaryDrive(d.basis, CUDA.cudaconvert(d.coefficients))
