const H_ORACLE_SCHEMA = "fusionconcept_l5_beta3_edge_burn_oracle_v1"
const SUPPORT_SCHEMA = "fusionconcept_open_mirror_transport_v1"
const EQUATION_SCHEMA_VERSION = "fp_7sp_v1"
const LEGACY_H_EQUATIONS = (
    "3d42ae4b211d3ed242e1a095bf7d50806acd7bc8d793b77039bc8df35915611b",
    "7fc6efc3741ee137b52e4f065d301f4366db6269ddfa753bd4c80f9edb7ab2ee")

named_record(d::AbstractDict) = (;(Symbol(k)=>named_record(v) for (k,v) in d)...)
named_record(a::AbstractVector) = map(named_record,a)
named_record(x) = x

function signed_write(path,payload)
    # A second local reader must see either the previous complete receipt or
    # the new one, including on Windows where the temporary handle must close.
    tmp,io=mktemp(dirname(path))
    close(io)
    try
        Receipts.write_mhd_receipt(tmp,(;payload,sha256=Receipts.payload_sha256(payload)))
        Base.Filesystem.rename(tmp,path)
    finally
        isfile(tmp) && rm(tmp)
    end
    path
end

function read_signed(path,schema)
    r=TOML.parsefile(path)
    p=r["payload"]
    p["schema"]==schema && Receipts.payload_sha256(p)==r["sha256"] ||
        throw(ArgumentError("kinetic receipt schema or SHA-256 mismatch"))
    p
end

function prepare_support(output,upstream;force=false)
    mkpath(output)
    paths=[joinpath(output,"mirror_kinetic_"*level*".toml") for level in ("coarse","refined")]
    existing=map(paths) do path
        !force && isfile(path) || return nothing
        p=read_signed(path,SUPPORT_SCHEMA)
        p["record"]["upstream_sha"]==upstream["sha256"] || throw(ArgumentError("upstream receipt changed"))
        named_record(p["record"])
    end
    needed=findall(isnothing,existing)
    records=Vector{Any}(existing)
    if !isempty(needed)
        field=burn_field()
        Threads.@threads for j in eachindex(needed)
            i=needed[j]
            began=time_ns()
            r=support_record(field,upstream;fine=i==2)
            payload=(;schema=SUPPORT_SCHEMA,record=r,elapsed_seconds=(time_ns()-began)*1e-9)
            signed_write(paths[i],payload)
            records[i]=r
            println("Mirror transport refined=",r.fine," transits=",r.transport.observed_transits,
                " alpha retention=",last(r.orbit.rows).retention)
            flush(stdout)
        end
    end
    records
end

function h_equations_hash()
    names=("multispecies_fp_burn.jl","kinetic_edge_sheath.jl","experiments_edge_burn.jl","../law_sol_two_zone.jl")
    Receipts.payload_sha256(Dict(n=>replace(read(joinpath(@__DIR__,n),String),"\r\n"=>"\n") for n in names))
end

function h_equations_compatible(recorded;equation_schema_version=nothing)
    (equation_schema_version===nothing || equation_schema_version==EQUATION_SCHEMA_VERSION) &&
        (recorded in LEGACY_H_EQUATIONS || recorded==h_equations_hash())
end

function h_training_matches(record,source,support)
    get(record,"support",nothing)==support && get(record,"source",nothing)==source &&
        get(record,"equation_schema_version",EQUATION_SCHEMA_VERSION)==EQUATION_SCHEMA_VERSION
end

function prepare_h_training(output,coarse)
    path=joinpath(output,"benchmark_h_training.toml")
    schema="fusionconcept_l5_beta3_control_search_v1"
    source=h_equations_hash()
    support=Receipts.payload_sha256(coarse)
    if isfile(path)
        saved=read_signed(path,schema)
        if h_training_matches(saved,source,support)
            return named_record(saved["training"])
        end
    end
    began=time_ns()
    result=train_benchmark_h(burn_support(coarse))
    training=(;result...,elapsed_seconds=(time_ns()-began)*1e-9)
    signed_write(path,(;schema,source,support,training,equation_schema_version=EQUATION_SCHEMA_VERSION))
    training
end

function h_observations(row)
    m=row.metrics
    c=row.comparison
    (;m.fusion_MW,m.q_target_MW_m2,m.target_eV,m.sputtered_s,m.yield,m.ash_fraction,
        m.impurity_fraction,m.pollution,m.efficiency,m.auxiliary_MW,m.alpha_e_MW,m.alpha_i_MW,
        m.thermalized_He4_s,m.neutron_MW,m.line_and_brems_MW,c.maxwell_m3_s,c.nonmaxwell_m3_s,
        c.maxwell_power_MW,c.power_difference_MW,row.stability,row.balance.independent_balance,
        row.balance.numerical_floor_injection_J)
end

function export_h_oracle(path,benchmark,records)
    benchmark.passed || error("an edge-burn oracle requires a qualified Benchmark H")
    rows=map(benchmark.pareto) do i
        v=benchmark.rows[i]
        a,b=h_observations(v.coarse),h_observations(v.refined)
        (;v.controls,refined=b,error_band=Dict(string(k)=>abs(b[k]-a[k]) for k in keys(b)))
    end
    support=last(records)
    payload=(;schema=H_ORACLE_SCHEMA,julia_version=string(VERSION),equations_sha256=h_equations_hash(),
        equation_schema_version=EQUATION_SCHEMA_VERSION,
        upstream_gk_sha256=support.upstream_sha,refined_mirror_support=support,
        benchmark.duration,initial_controls=benchmark.initial_controls,rows,
        full_physics_verified_net_gain=false,
        scope="Finite-duration local kinetic control volumes with a uniform tube footprint, a fixed surface transport response and grouped coronal tungsten ions",
        parallel_boundaries="Reflecting ends for the local radial gyrokinetic response. Passing-particle orbit losses, the open bootstrap response and SOL sheaths are accounted for separately",
        open_engineering=["3D neutron transport","tritium breeding ratio","blanket thermal hydraulics",
            "balance of plant","long-time orbit loss and spatial target peak verification"])
    signed_write(path,payload)
end

function replay_h_oracle(path)
    p=read_signed(path,H_ORACLE_SCHEMA)
    p["julia_version"]==string(VERSION) && h_equations_compatible(p["equations_sha256"];
        equation_schema_version=get(p,"equation_schema_version",nothing)) &&
        p["full_physics_verified_net_gain"]===false || throw(ArgumentError("incompatible edge-burn oracle"))
    support=named_record(p["refined_mirror_support"])
    support.upstream_sha==p["upstream_gk_sha256"] && support.fine || error("upstream response mismatch")
    s=burn_support(support)
    baseline=h_assessment(s,Float64.(p["initial_controls"]);duration=p["duration"])
    rows=Vector{NamedTuple}(undef,length(p["rows"]))
    Threads.@threads for i in eachindex(rows)
        row=p["rows"][i]
        reference,band=row["refined"],row["error_band"]
        keys(reference)==keys(band) && all(v->isfinite(v) && v>=0,values(band)) ||
            throw(ArgumentError("invalid coarse/fine difference record"))
        solved=h_assessment(s,Float64.(row["controls"]);duration=p["duration"])
        metrics=h_observations(solved)
        diffs=Dict(string(k)=>abs(v-reference[string(k)]) for (k,v) in pairs(metrics))
        matches=all(pairs(metrics)) do (k,v)
            id=string(k)
            tol=k==:independent_balance || k==:stability ? 1e-12 : 1e-8*abs(reference[id])
            isfinite(v) && diffs[id]<=tol
        end
        rows[i]=(;passed=matches && h_qualified(solved,baseline),difference=diffs)
    end
    (;passed=length(rows)>=2 && all(r->r.passed,rows),rows,sha256=TOML.parsefile(path)["sha256"])
end
