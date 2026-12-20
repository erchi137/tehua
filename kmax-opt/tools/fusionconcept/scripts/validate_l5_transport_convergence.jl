using LinearAlgebra,Random,TOML,SHA
root=dirname(@__DIR__)
include(joinpath(root,"src","l5_neutronics","L5Neutronics.jl"))
using .L5Neutronics

haskey(ENV,"LSB_JOBID") || error("the high-history convergence sequence requires an allocated CPU node")
BLAS.set_num_threads(1)
library=load_processed_library()
composition=Dict("Li6"=>3e28,"Li7"=>1e28)
material=TransportMaterial("lithium",composition,library;
    displacement_threshold_eV=Dict("Li6"=>25.,"Li7"=>25.),
    number_density_directions=Dict("enrichment"=>Dict("Li6"=>4e28,"Li7"=>-4e28)))
solid=box_solid((-0.2,-0.2,-0.2),(0.2,0.2,0.2));world=box_solid((-0.3,-0.3,-0.3),(0.3,0.3,0.3))
geometry=TransportGeometry3([solid,world],[MaterialRegion3("blanket","lithium",1,Int[])];world=2)
source=rng->TransportParticle((0.,0.,0.),(0.,0.,1.),14.1e6,:neutron,true)
cross=L5Neutronics.transport_cross_sections(material,:neutron,14.1e6)
expected=exp(-0.2cross.total);expected_gradient=-0.2only(cross.direction)*expected
counts=[3200,12800,51200,204800];records=Dict{String,Any}[]
for (level,histories) in enumerate(counts)
    started=time_ns()
    result=run_neutron_photon_transport(geometry,Dict("lithium"=>material),source;
        histories,seed=401947+level,batch_size=128,voxel_index=point->1,heat_response_weights=ones(1,1))
    index=findfirst(==(:source_uncollided),result.global_observables)
    error=abs(result.mean[index]-expected);derivative=result.score_derivatives[index,1]
    derivative_error=result.score_derivative_standard_error[index,1]
    record=Dict{String,Any}("histories"=>histories,"seed"=>result.seed,
        "random_stream_scheme"=>result.random_stream_scheme,
        "elapsed_s"=>(time_ns()-started)*1e-9,"collisions"=>result.collisions,
        "uncollided"=>result.mean[index],"uncollided_standard_error"=>result.standard_error[index],
        "uncollided_exact"=>expected,"uncollided_relative_error"=>error/expected,
        "uncollided_z_score"=>error/result.standard_error[index],
        "enrichment_derivative"=>derivative,"enrichment_derivative_standard_error"=>derivative_error,
        "enrichment_exact_derivative"=>expected_gradient,
        "enrichment_derivative_z_score"=>abs(derivative-expected_gradient)/derivative_error,
        "TBR"=>result.mean[7],"TBR_standard_error"=>result.standard_error[7],
        "raw_energy_defect_eV"=>result.known_energy_mean_defect_eV,
        "raw_energy_standard_error_eV"=>result.known_energy_standard_error_eV,
        "raw_energy_z_score"=>result.known_energy_mean_defect_eV/result.known_energy_standard_error_eV,
        "nuclear_Q_complete"=>result.nuclear_Q_complete,"limitations"=>result.limitations,
        "primary_photon_relative_defect"=>result.primary_photon_relative_defect,
        "elastic_relative_defect"=>result.elastic_relative_defect,
        "neutron_number_defect"=>result.neutron_count_defect,
        "observables"=>collect(String.(result.global_observables)),"raw_means"=>result.mean,
        "raw_standard_errors"=>result.standard_error)
    push!(records,record)
    println("histories=",histories," elapsed_s=",record["elapsed_s"],
        " attenuation_z=",record["uncollided_z_score"]," energy_z=",record["raw_energy_z_score"])
    flush(stdout)
end
scaled=[r["uncollided_standard_error"]*sqrt(r["histories"]) for r in records]
scaling_error=maximum(abs.(scaled./sqrt(expected*(1-expected)).-1))
passed=all(r->r["uncollided_z_score"]<5 && r["enrichment_derivative_z_score"]<5 &&
    r["nuclear_Q_complete"] && abs(r["raw_energy_z_score"])<5 &&
    r["primary_photon_relative_defect"]<1e-12 && r["elastic_relative_defect"]<1e-12 &&
    r["neutron_number_defect"]==0,records) &&
    last(records)["uncollided_relative_error"]<0.01 && scaling_error<0.05
files=[relpath(joinpath(dir,file),root) for (dir,_,names) in walkdir(joinpath(root,"src","l5_neutronics"))
    for file in names]
push!(files,relpath(@__FILE__,root))
hashes=Dict(replace(p,'\\'=>'/')=>bytes2hex(sha256(read(joinpath(root,p)))) for p in files)
receipt=Dict("schema"=>"l5_evaluated_transport_kernel_convergence_v1","levels"=>records,
    "source_sha256"=>hashes,"inverse_sqrt_N_relative_scaling_error"=>scaling_error,
    "julia_version"=>string(VERSION),"threads"=>Threads.nthreads(),"job_id"=>ENV["LSB_JOBID"],
    "all_kernel_convergence_gates_passed"=>passed,"whole_gamma1_validated"=>false,
    "reactor_neutronics_validated"=>false,"l5_full_all_physics_pillars_closed"=>false,
    "full_physics_verified_net_gain"=>false,"verification_contract"=>neutron_verification_contract())
output=joinpath(root,"runs","l5-gamma1-validation");mkpath(output)
body=sprint(io->TOML.print(io,receipt;sorted=true))
temporary,handle=mktemp(output)
try
    write(handle,body);close(handle)
    Base.Filesystem.rename(temporary,joinpath(output,"transport_kernel_convergence.toml"))
finally
    isopen(handle) && close(handle)
    isfile(temporary) && rm(temporary)
end
println("all_kernel_convergence_gates_passed=",passed)
passed || error("raw evaluated transport failed a kernel gate; retained receipt describes the discrepancy")
