using LinearAlgebra
using TOML
using SHA

root=dirname(@__DIR__)
include(joinpath(root,"src","l5_plant_3d","L5Plant3D.jl"))
using .L5Plant3D

haskey(ENV,"LSB_JOBID") || error("the FEA refinement sequence belongs on an allocated CPU node")
BLAS.set_num_threads(1)
cases=[(:beam,32,2,8),(:beam,64,2,16),(:beam,128,2,32),
       (:lame,16,16,1),(:lame,32,24,1),(:lame,64,32,1)]
records=Vector{Dict{String,Any}}(undef,length(cases))
Threads.@threads for i in eachindex(cases)
    kind,a,b,c=cases[i];started=time_ns()
    result=kind==:beam ? cantilever_benchmark(nx=a,ny=b,nz=c) :
        lame_cylinder_benchmark(nr=a,ntheta=b,nz=c)
    record=Dict{String,Any}(string(k)=>v for (k,v) in pairs(result))
    record["benchmark"]=string(kind);record["elapsed_s"]=(time_ns()-started)*1e-9
    records[i]=record
end
beam=records[3];lame=records[6]
passed=beam["euler_bernoulli_relative_error"]<0.02 &&
    beam["bending_stress_relative_error"]<0.02 &&
    lame["radial_stress_relative_error"]<0.01 && lame["hoop_stress_relative_error"]<0.01
files=["src/l5_plant_3d/L5Plant3D.jl","src/l5_plant_3d/fea_3d.jl",
    "src/l5_plant_3d/experiments_plant.jl","scripts/validate_l5_fea_convergence.jl"]
receipt=Dict("schema"=>"l5_hex8_convergence_v1","benchmarks"=>records,
    "julia_version"=>string(VERSION),"threads"=>Threads.nthreads(),
    "job_id"=>ENV["LSB_JOBID"],"all_analytic_stress_gates_passed"=>passed,
    "source_sha256"=>Dict(p=>bytes2hex(sha256(read(joinpath(root,p)))) for p in files),
    "whole_gamma2_validated"=>false,"reactor_fea_validated"=>false,
    "l5_full_all_physics_pillars_closed"=>false,"full_physics_verified_net_gain"=>false)
output=joinpath(root,"runs","l5-gamma2-validation");mkpath(output)
open(joinpath(output,"fea_convergence.toml"),"w") do io
    TOML.print(io,receipt;sorted=true)
end
for row in records
    println(row["benchmark"]," elements=",row["elements"]," elapsed_s=",row["elapsed_s"],
        " equilibrium=",row["equilibrium_residual"])
end
println("all_analytic_stress_gates_passed=",passed)
passed || error("FEA stress convergence gates are not met; inspect the retained receipt")
