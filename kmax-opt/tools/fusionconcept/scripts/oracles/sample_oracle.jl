using SHA: sha256
using TOML
using FusionConceptStage01

include("sol_1d_fluid_neutral.jl")
include("shear_transport_quench_reference.jl")

const REGISTERED_ORACLES=Dict{String,Any}(m.ID=>m for m in (SOLFluidNeutralOracle,ShearTransportOracle))
const DEFAULT_STAGE10_ORACLE=Dict(m.TARGET=>m.ID for m in values(REGISTERED_ORACLES))
const STAGE10_ORACLES=Dict(target=>REGISTERED_ORACLES[id] for (target,id) in DEFAULT_STAGE10_ORACLE)
for id in ("l5_alpha_orbits","l5_mhd3d_equilibrium_stability","l5_hybrid_alpha_heating","l5_gyrokinetic_transport",
        "l5_edge_burn_sol","l5_neutronics_mc","l5_plant_3d_fea_bop")
    REGISTERED_ORACLES[id]=nothing
end
const ORACLE_VERSION="1.0.0"
const ORACLE_RESIDUAL_LIMIT=1e-6

oracle_code_digest(m)=bytes2hex(sha256(replace(read(joinpath(@__DIR__,m.ID*".jl"),String),"\r\n"=>"\n")))
oracle_sources(m)=m===ShearTransportOracle ? [m.KINSEY,m.WALTZ,m.CHANG_HINTON_BANANA,m.CHANG_HINTON] :
    [m.CONDUCTION,m.REINKE,m.POST,m.FLUID_BALANCE,m.CHARGE_EXCHANGE]

function oracle_record(m)
    Dict("id"=>m.ID,"version"=>ORACLE_VERSION,"code_sha256"=>oracle_code_digest(m),
        "physics_basis"=>m.PHYSICS,"benchmark_sources"=>oracle_sources(m),"benchmark_summary"=>m.SUMMARY)
end

oracle_steps(m,holdout)=m===ShearTransportOracle ? (holdout ? 4096 : 2048) : (holdout ? 512 : 256)

function oracle_sample(m,x;steps=nothing)
    r=steps===nothing ? m.solve(x) : m.solve(x;steps)
    isfinite(r.residual) && 0<=r.residual<ORACLE_RESIDUAL_LIMIT ||
        throw(DomainError(r.residual,"oracle sample has an unresolved numerical defect"))
    row=Dict("inputs"=>x,"expected"=>r.value,"solver_residual"=>r.residual)
    if m===SOLFluidNeutralOracle && r.target_K!==nothing
        merge!(row,Dict("target_eV"=>r.target_K*m.KB/m.EV,"target_W"=>r.target_W,
            "radiation_W"=>r.radiation_W,"relative_energy_defect"=>r.energy_defect,
            "momentum_ratio"=>r.momentum_ratio))
    end
    row
end

function oracle_sampling_cases(request)
    cases=get(request,"sampling_cases",[])
    length(cases)>=1 || throw(ArgumentError("request needs a typed SI sampling_cases snapshot from host bindings"))
    all(x->haskey(x,"inputs"),cases) || throw(ArgumentError("sampling cases require complete typed input values"))
    [x["inputs"] for x in cases]
end

function sol_sampling_input(x)
    x=copy(x)
    reported=pop!(x,"sol_upstream_electron_density",nothing)
    upstream=x["ne"] isa Real ? x["ne"] : last(x["ne"])
    reported===nothing || reported==upstream ||
        throw(ArgumentError("SOL context density disagrees with the outer shell"))
    x
end

function shear_sampling_input(x,shear_factor,pitch_factor,curvature)
    sample=merge(x,Dict("shear"=>x["shear"].*shear_factor))
    haskey(x,"inverse_aspect_ratio") || return sample
    radius2=(x["inverse_aspect_ratio"]./maximum(x["inverse_aspect_ratio"])).^2
    # Tilt the q profile smoothly while preserving the axis limit. The
    # logarithmic derivative of the tilt gives the change in magnetic shear.
    sample["safety_factor"]=pitch_factor .* x["safety_factor"] .* ((1 .+ radius2)./2).^curvature
    sample["magnetic_shear"]=x["magnetic_shear"] .+ 2curvature.*radius2./(1 .+ radius2)
    sample
end

function sol_dynamic_levels(holdout)
    # Independent powers and edge densities test the interior and extremes.
    # Seeding separates shared corner coordinates for a single frozen host.
    # Low-power/high-density combinations can leave the warm sonic branch.
    # Cover the density upper limit at converged positive powers, not by
    # turning a below-limit BVP state into calibration data.
    holdout ? ((0.0,0.55,1.0),(0.25,0.55,0.91),(0.39,0.66,1.08),(0.64,1.09,0.93),
        (0.90,0.90,1.07),(1.23,1.37,0.94),(1.60,0.76,1.11),(2.21,1.28,0.92),
        (2.5,0.55,0.96),(2.5,1.6,1.04)) :
        ((0.0,1.0,1.0),(0.25,0.55,1.0),(0.5,0.8,1.0),(0.75,1.25,1.0),(1.0,1.0,1.0),
        (1.35,1.6,1.0),(1.8,0.8,1.0),(2.5,0.55,1.0),(2.5,1.0,1.0),(2.5,1.6,1.0))
end

function sol_dynamic_input(x,level)
    power,edge_density,seeding=level
    # The boundary supplies the reference BVP. Perturb the whole declared
    # field as well so independently witnessed vector extents include the
    # interior densities traversed by a Newton step.
    ne=x["ne"].*edge_density
    merge(x,Dict("ne"=>ne,"power"=>x["power"]*power,"fz"=>x["fz"]*seeding))
end

function oracle_samples(m,cases,seen,holdout;failures=nothing,dynamic_sol=false)
    if m===ShearTransportOracle
        levels=holdout ? ((0.23,0.93,0.65),(0.89,1.07,-0.75),(1.29,1.12,0.9),(1.71,0.86,-1.05)) :
            ((0.0,1.0,0.0),(0.73,0.75,1.5),(1.0,1.0,0.0),(1.11,1.25,-1.5),(1.50,1.25,1.5))
        inputs=((i,shear_sampling_input(x,level...)) for (i,x) in enumerate(cases) for level in levels)
    elseif dynamic_sol
        levels=sol_dynamic_levels(holdout)
        inputs=((i,sol_dynamic_input(x,level)) for (i,x) in enumerate(sol_sampling_input.(cases)) for level in levels)
    else
        # Use off-grid powers and varying seeding for reference points. The
        # fitter sees only the independently computed calibration rows.
        levels=holdout ? ((0.73,0.9),(0.94,1.07),(1.11,0.93),(1.28,1.12)) :
            ((0.0,1.0),(0.65,1.0),(0.85,1.0),(1.0,1.0),(1.18,1.0),(1.4,1.0))
        inputs=((i,merge(x,Dict("power"=>x["power"]*p,"fz"=>x["fz"]*f)))
            for (i,x) in enumerate(sol_sampling_input.(cases)) for (p,f) in levels)
    end
    rows=Dict{String,Any}[]
    steps=oracle_steps(m,holdout)
    for (case_index,x) in inputs
        key=bytes2hex(sha256(sprint(io->TOML.print(io,x;sorted=true))))
        key in seen && continue
        push!(seen,key)
        try
            push!(rows,oracle_sample(m,x;steps))
        catch err
            failures!==nothing && err isa DomainError || rethrow()
            push!(failures,Dict("case_index"=>case_index,"split"=>holdout ? "holdout" : "calibration",
                "power_W"=>x["power"],"edge_density_m3"=>x["ne"] isa Real ? x["ne"] : last(x["ne"]),
                "impurity_fraction"=>x["fz"],"reason"=>sprint(showerror,err)))
        end
    end
    rows
end

function generate_oracle_dataset(request)
    id=get(request,"oracle_id",get(DEFAULT_STAGE10_ORACLE,request["target"],""))
    haskey(REGISTERED_ORACLES,id) || throw(ArgumentError("no registered oracle for the requested identity"))
    m=REGISTERED_ORACLES[id]
    if m===nothing
        FusionConceptStage01.ensure_l5_backend!()
        return FusionConceptStage01.run_hifi_backend("l5_full","sample_oracle",request)
    end
    m.TARGET==request["target"] || throw(ArgumentError("registered oracle does not own the requested target"))
    get(request,"replenishment_route","")=="card_replaceable" || throw(ArgumentError("target is not card replaceable"))
    started=time_ns()
    benchmark=m.self_benchmark()
    dataset=Dict{String,Any}("schema"=>"fusionconcept_oracle_truth_v1","target"=>m.TARGET,
        "benchmark"=>benchmark,"oracle_id"=>m.ID)
    if benchmark["status"]!="passed"
        merge!(dataset,Dict("status"=>"benchmark_not_passed","seconds"=>(time_ns()-started)/1e9))
        return dataset
    end
    cases=oracle_sampling_cases(request)
    seen=Set{String}()
    failures=m===SOLFluidNeutralOracle ? Dict{String,Any}[] : nothing
    dynamic_sol=m===SOLFluidNeutralOracle && get(request,"sampling_profile","")=="sol_dynamic_v2"
    dynamic_sol && (dataset["sampling_profile"]="sol_dynamic_v2")
    calibration=oracle_samples(m,cases,seen,false;failures,dynamic_sol)
    holdout=oracle_samples(m,cases,seen,true;failures,dynamic_sol)
    if failures!==nothing && !isempty(failures)
        for row in failures
            sample=request["sampling_cases"][row["case_index"]]
            haskey(sample,"candidate") && (row["candidate"]=sample["candidate"])
        end
        return merge!(dataset,Dict("status"=>"sampling_incomplete","sampling_failures"=>failures,
            "computed_calibration_count"=>length(calibration),"computed_holdout_count"=>length(holdout),
            "seconds"=>(time_ns()-started)/1e9))
    end
    dataset["calibration"]=calibration
    dataset["holdout"]=holdout
    failures===nothing || (dataset["sampling_failures"]=failures)
    if m===ShearTransportOracle
        x_knots=[1-u^2 for u in range(1.0,0.0;length=41)]
        dataset["kernel_calibration"]=Dict("x"=>x_knots,"y"=>[m.growth_weight(v,8192) for v in x_knots])
    end
    dataset["oracle"]=oracle_record(m)
    dataset["status"]="computed"
    dataset["seconds"]=(time_ns()-started)/1e9
    dataset
end

function oracle_write(path,row)
    open(io->TOML.print(io,row;sorted=true),path,"w")
    path
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    length(ARGS)==2 || error("usage: sample_oracle.jl request_target.toml truth_dataset.toml")
    dataset=generate_oracle_dataset(TOML.parsefile(ARGS[1]))
    oracle_write(ARGS[2],dataset)
    exit(dataset["status"]=="computed" ? 0 : 1)
end
