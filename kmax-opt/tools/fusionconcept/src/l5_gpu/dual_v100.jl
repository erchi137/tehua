function on_v100(f,device)
    CUDA.device!(device)
    result = f()
    CUDA.synchronize()
    return result
end

function run_v100_pair(c,d,devices)
    if length(devices) == 1
        return on_v100(c,only(devices)),on_v100(d,only(devices))
    end
    length(devices) == 2 || throw(ArgumentError("Expected one or two allocated V100s"))
    local first,second
    @sync begin
        first = Threads.@spawn on_v100(c,devices[1])
        second = Threads.@spawn on_v100(d,devices[2])
    end
    return fetch(first),fetch(second)
end

"""Time two identical short MHD trajectories on one card and then on two."""
function benchmark_v100_pair(devices)
    length(devices) == 1 && return (;gpus_used=1,dual_gpu_speedup="unmeasured_single_gpu")
    case = benchmark_d_case_v100()
    specimen = merge(case,(;steps=4,duration=4case.duration/case.steps))
    sample() = benchmark_d_trajectory_v100(specimen;trace_intermediate=false).core_retention
    for device in devices
        on_v100(sample,device)
    end
    serial_s = @elapsed serial = run_v100_pair(sample,sample,devices[1:1])
    parallel_s = @elapsed parallel = run_v100_pair(sample,sample,devices)
    serial == parallel || error("Single and dual-card hardware samples disagree")
    return (;gpus_used=2,dual_gpu_speedup=serial_s/parallel_s,serial_s,parallel_s,
        workload="two independent four-step D trajectories",cells=specimen.cells,steps=specimen.steps)
end
