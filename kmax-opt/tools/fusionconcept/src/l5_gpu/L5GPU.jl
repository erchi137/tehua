module L5GPU

using CUDA

# The CPU oracle is read from the parent project without installing it
# into the CUDA environment or modifying either dependency graph.
const CPU_ROOT = dirname(dirname(@__DIR__))
push!(LOAD_PATH, CPU_ROOT)
try
    include(joinpath(CPU_ROOT, "src", "l5_3d", "L5MHD3D.jl"))
finally
    pop!(LOAD_PATH)
end

const CPU3D = L5MHD3D
const MHD = CPU3D.L5MHD

function __init__()
    CUDA.allowscalar(false)
    if CUDA.functional()
        # Match the CPU's intermediate rounding before the first kernel is compiled.
        # Otherwise a few ULPs in transport enter the nearly flat ideal reconstruction
        # stencils and change the gradient of a trajectory run independently on CUDA.
        CUDA.LLVM.clopts("-nvptx-fma-level=0")
    end
    return nothing
end

include("state_gpu.jl")
include("kernels_forward.jl")
include("experiments_v100.jl")
include("dual_v100.jl")
include("kernels_adjoint.jl")

export GPUGrid, GPUFaceFluxes, GPUEdgeVoltages, GPUState,
    GPUForwardWorkspace, upload_faces, upload_edges, upload_state, download_state,
    upload_drive, faraday_gpu!, divergence_gpu!, max_divergence_gpu, step_gpu!,
    trajectory_adjoint_gpu, coil_trajectory_adjoint_gpu

end
