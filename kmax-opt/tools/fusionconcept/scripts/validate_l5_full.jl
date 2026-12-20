include(joinpath(@__DIR__,"run_l5_full.jl"))

function validate_benchmark_k(path;source_root=FULL_ROOT)
    p=L5Full.Neutronics.read_experiment_receipt(path,K_SCHEMA;root=source_root)
    if source_root===nothing
        staged=p["staged_source_sha256"]
        sources=p["source_sha256"]
        !isempty(sources) && all(get(staged,name,nothing)==digest for (name,digest) in sources) ||
            error("Benchmark K source hashes differ from the production stage manifest")
    end
    p["objectives"]==collect(L5Full.L5_FULL_OBJECTIVES) || error("Benchmark K objective order differs")
    rows=p["records"]
    !isempty(rows) || error("Benchmark K has no candidate records")
    for row in rows
        get(row,"all_eight_objectives_computed",false) || continue
        L5Full.full_candidate_conservation_passed(row) || error("Benchmark K candidate conservation evidence differs")
        mesh=get(row,"warm_plant_discretization",Dict())
        cold=get(mesh,"cold_boundary",nothing)
        key="L5_BENCHMARK_K_REFRIGERATOR"
        if get(get(p,"inputs_sha256",Dict()),key,nothing)==bytes2hex(sha256("magnet_rated_v1"))
            cold!==nothing && cold["refrigerator"]=="magnet_rated_v1" ||
                error("rated K result lacks a matching refrigerator")
        end
        if cold!==nothing && get(cold,"refrigerator","explicit")!="explicit"
            mode=cold["refrigerator"]
            mode in ("legacy_295","magnet_rated_v1") &&
                p["inputs_sha256"]["L5_BENCHMARK_K_REFRIGERATOR"]==bytes2hex(sha256(mode)) &&
                isapprox(cold["mainline_refrigeration_W"],cold["plant_refrigeration_W"];rtol=1e-12,atol=0.) ||
                error("K cold boundary differs from selected design")
        end
        measurements=row["measurements"]
        values=[measurements[key] for key in L5Full.L5_FULL_OBJECTIVES]
        all(isfinite,values) && values==row["objectives"] || error("Benchmark K measured objectives differ")
    end
    highest=p["requested_final_fidelity"]
    audits=findall(r->r["fidelity"]==highest,rows)
    joint=haskey(p,"engineering_front_indices")
    expected,engineering=joint ? L5Full.benchmark_k_review_indices(rows,audits) :
        (audits[full_pareto_indices(rows[audits])],Int[])
    expected==p["front_indices"] || error("Benchmark K Pareto archive differs on replay")
    joint && engineering!=p["engineering_front_indices"] && error("Benchmark K engineering front differs on replay")
    represented=sort!(unique([rows[i]["family"] for i in expected]))
    hifi_required=get(p,"requires_same_case_hifi",false)
    staged=occursin(r"^[0-9a-f]{40}$",get(p,"source_tree",""))
    qualified=joint ? (staged && hifi_required && L5Full.benchmark_k_joint_production_pass(rows,expected,engineering)) :
        length(expected)>=4 && length(represented)>=2 &&
        (!hifi_required || (L5Full.benchmark_k_topologies_pass(rows[expected]) &&
            all(i->L5Full.benchmark_k_hifi_ready(rows[i]),expected)))
    represented==p["represented_families"] && p["production_search_qualified"]==qualified ||
        error("Benchmark K audit eligibility differs")
    witness=L5Full.benchmark_k_gain_witness(rows,engineering,qualified)
    L5Full.benchmark_k_gain_matches(p,witness) || error("Benchmark K net gain or candidate witness differs")
    p
end

function read_benchmark_k_warm_field(path)
    field=Dict{String,Vector}()
    value_types=Dict("warm_cell_indices"=>Int,"warm_cell_heat_W"=>Float64,"warm_cell_standard_error_W"=>Float64)
    for line in eachline(path)
        key,values=split(line," = ";limit=2)
        haskey(value_types,key) && !haskey(field,key) && startswith(values,"[") && endswith(values,"]") ||
            error("invalid warm cell field array")
        value_type=value_types[key]
        entries=SubString(values,2,prevind(values,lastindex(values)))
        # Parse one short numeric literal at a time rather than feeding a
        # multi-megabyte line to Julia's TOML float parser.
        field[key]=[parse(value_type,String(value)) for value in eachsplit(entries,", ";keepempty=false)]
    end
    field
end

function validate_benchmark_k_open_spatial_heat(path)
    p=L5Full.Neutronics.read_experiment_receipt(path,"l5_benchmark_k_open_spatial_heat_v1")
    p["spatial_heat_transfer_passed"]===true || error("open spatial heat coverage is incomplete")
    folder=dirname(abspath(path))
    field=p
    if haskey(p,"warm_cell_field_file")
        name=p["warm_cell_field_file"]
        name==basename(name) && endswith(name,"_field.toml") || error("non-portable warm cell field reference")
        field_path=joinpath(folder,name)
        bytes2hex(open(sha256,field_path))==p["warm_cell_field_sha256"] || error("warm cell field digest mismatch")
        field=read_benchmark_k_warm_field(field_path)
    end
    ids=field["warm_cell_indices"];heat=field["warm_cell_heat_W"];band=field["warm_cell_standard_error_W"]
    count=get(p,"warm_cell_count_with_heat",length(ids))
    length(ids)==length(heat)==length(band)==count>0 && issorted(ids) && allunique(ids) &&
        all(i->i isa Integer && !(i isa Bool) && 1<=i<=p["warm_cells"],ids) &&
        all(x->isfinite(x) && x>0,heat) && all(x->isfinite(x) && x>=0,band) ||
        error("invalid sparse warm deposition field")
    warm=sum(heat); cold=p["cold_winding_heat_W"]; total=p["total_transport_heat_W"]
    cold>=0 && isapprox(warm,p["warm_heat_W"];rtol=1e-12,atol=0) &&
        isapprox(warm+cold,total;rtol=1e-12,atol=0) && p["coverage_relative_defect"]<1e-12 ||
        error("warm deposition field and cold winding total do not close")
    for (name,key) in (("benchmark_k_open_burn_sol.toml","burn_file_sha256"),
        ("benchmark_k_terminal_state_cylindrical.toml","state_file_sha256"),
        ("benchmark_k_open_neutron_mainline_bridge.toml","mainline_neutron_file_sha256"))
        bytes2hex(open(sha256,joinpath(folder,name)))==p[key] ||
            error("open spatial heat and its measured input differ: "*name)
    end
    p
end

function validate_l5_full(path; benchmark_k=nothing, hifi=nothing, require_production=false)
    manifest=validate_l5_full_oracle_manifest(path)
    if require_production
        gates=manifest["production_attachment_gates"]
        pending=sort!([name for (name,passed) in gates if passed!==true])
        isempty(pending) || error("L5-Full production evidence is incomplete: "*join(pending,", "))
        root=dirname(abspath(path))
        attachment=get(manifest["attachments"],"benchmark_k",nothing)
        benchmark_k===nothing && attachment!==nothing && (benchmark_k=joinpath(root,attachment["file"]))
        benchmark_k!==nothing && (attachment===nothing || bytes2hex(open(sha256,benchmark_k))!=attachment["file_sha256"]) &&
            error("Benchmark K receipt differs from the portable manifest attachment")
        bundle_path=joinpath(root,"l5_full_hifi_verification.toml")
        hifi===nothing && isfile(bundle_path) && (hifi=bundle_path)
    end
    k=benchmark_k===nothing ? nothing : validate_benchmark_k(benchmark_k;source_root=require_production ? nothing : FULL_ROOT)
    bundle=hifi===nothing ? nothing : TOML.parsefile(hifi)
    if bundle!==nothing
        get(bundle,"missing_inputs",nothing)==[] || error("mainline verification input is incomplete")
        bundle["l5_full_oracle_manifest_sha256"]==bytes2hex(open(sha256,path)) || error("mainline and seven-oracle manifests differ")
    end
    if require_production
        manifest["l5_full_all_physics_pillars_closed"] && k!==nothing && k["production_search_qualified"] &&
            get(k,"requires_same_case_hifi",false) && bundle!==nothing ||
            error("L5-Full production evidence is incomplete")
        haskey(k,"engineering_front_indices") &&
            isequal(bundle,L5Full.l5_full_frontier_review(k,manifest,path)) ||
            error("the exported HiFi bundle differs from the signed Benchmark K engineering frontier")
    end
    println("L5-Full replay: oracles=",length(manifest["oracles"]),", digest_difference=0, production_required=",require_production)
    manifest
end

if abspath(PROGRAM_FILE)==@__FILE__
    if length(ARGS)==2 && first(ARGS)=="--benchmark-k"
        receipt=validate_benchmark_k(last(ARGS))
        haskey(receipt,"engineering_front_indices") && receipt["production_search_qualified"] && get(receipt,"requires_same_case_hifi",false) ||
            error("Benchmark K production front is incomplete")
        println("Benchmark K replay: difference=0, production_qualified=true")
    elseif length(ARGS)==2 && first(ARGS)=="--production"
        validate_l5_full(last(ARGS);require_production=true)
    elseif length(ARGS)==2 && first(ARGS)=="--open-spatial-heat"
        p=validate_benchmark_k_open_spatial_heat(last(ARGS))
        println("Open spatial heat: digest_difference=0, relative_coverage_defect=",p["coverage_relative_defect"])
    elseif length(ARGS)==1
        validate_l5_full(only(ARGS))
    elseif length(ARGS)==3
        validate_l5_full(ARGS[1];benchmark_k=ARGS[2],hifi=ARGS[3],require_production=true)
    else
        error("usage: validate_l5_full.jl MANIFEST [BENCHMARK_K HIFI_BUNDLE] | --production MANIFEST | --open-spatial-heat RECEIPT")
    end
end
