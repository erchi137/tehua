#!/usr/bin/env julia

const RUN_PROCESS_START_UNIX = time()
const RUN_PROCESS_START_MONO_NS = time_ns()

using FusionConceptStage01
using TOML
using SHA
include("law_native_trajectory_guess.jl")

const ROOT = normpath(joinpath(@__DIR__, ".."))
include(joinpath(@__DIR__, "r04_legacy_saved_compat.jl"))

function reference_system_task(contract)
    path=joinpath(ROOT,String(contract["reference_graph"]))
    raw=TOML.parsefile(path)
    task=get(get(raw,"semantic",Dict()),"physical_task",nothing)
    if task===nothing
        task=FusionConceptStage01.IR.native_system_energy_contract(load_candidate(path))
    end
    task isa AbstractDict || error("frozen reference graph requires a declared shared physical task")
    task
end

function native_requires_balance_prefix(candidate)
    task=FusionConceptStage01.IR.native_system_energy_contract(candidate)
    task isa AbstractDict && get(task,"fixed_resource_contract",nothing) isa AbstractDict
end

"""Build search-only projections verified against the actual common balance records."""
function native_balance_search_projection(candidate,previous,current,spatial,pointwise)
    dt=Float64(current.time-previous.time)
    isfinite(dt) && dt>0 || return nothing
    plan=FusionConceptStage01.build_execution_plan(candidate)
    ranges=Dict{String,UnitRange{Int}}();offset=0
    for id in plan.equation_ids
        value=current.residual_by_equation[id];n=value isa Number ? 1 : length(vec(value))
        ranges[id]=offset+1:offset+n;offset+=n
    end
    projections=Vector{Vector{Float64}}();worst=0.0
    for (kind,report) in ((:spatial,spatial),(:pointwise,pointwise)), (id,record) in get(report,"equations",Dict())
        haskey(ranges,id) || continue
        points=get(record,kind==:spatial ? "components" : "points",Any[])
        isempty(points) && return nothing
        count=length(points);ran=ranges[id]
        length(ran)%count==0 || return nothing
        cells=div(length(ran),count)
        kind==:pointwise && cells!=1 && return nothing
        for (j,item) in enumerate(points)
            all(k->haskey(item,k),("initial","final","gross_scale","defect","status")) || return nothing
            scale=max(abs(Float64(item["final"])-Float64(item["initial"])),Float64(item["gross_scale"]),1e-12)
            tol=kind==:spatial ? Float64(item["tolerance"]) : 1e-2
            row=zeros(length(current.residual))
            for cell in 1:cells
                i=first(ran)+(cell-1)*count+j-1
                row[i]=dt/scale/tol
            end
            actual=Float64(item["defect"])/scale/tol
            predicted=sum(row.*current.residual)
            abs(actual-predicted)<=1e-6*max(abs(actual),abs(predicted),1e-6) || return nothing
            push!(projections,row)
            # The common pointwise checker explicitly admits a zero-source
            # update within its calculated floating-point roundoff bound.
            quality=get(item,"status","")=="within_tolerance" ? min(abs(actual),1.0) : abs(actual)
            worst=max(worst,quality)
        end
    end
    isempty(projections) && return nothing
    (matrix=reduce(vcat,permutedims.(projections)),worst=worst)
end

"""Actual signed derived inventory defects as search residuals.

The same declared additive equation, endpoint inventories and gross process
scale as the production account are used. Chain, ownership and boundary
validation remain final-account requirements, never inferred by this helper.
"""
function native_derived_balance_search(candidate,previous,current)
    F=FusionConceptStage01;dt=Float64(current.time-previous.time)
    declarations=F.Accounting.native_derived_energy_inventory_declarations(candidate)
    required=sort!([id for (id,d) in declarations if d isa AbstractDict && haskey(d,"balance_equation")])
    isempty(required) && return (values=Float64[],scales=Dict{String,Float64}(),corrections=Dict{String,Any}())
    derived=F.Accounting.native_derived_energy_inventory_report(candidate,Evaluation[previous,current],declarations)
    plan=F.build_execution_plan(candidate);values=Float64[];scales=Dict{String,Float64}();corrections=Dict{String,Any}()
    for id in required
        d=declarations[id];inventory=get(get(derived,"inventories",Dict()),id,nothing)
        inventory isa AbstractDict && get(inventory,"status","")=="computed" ||
            throw(ArgumentError("derived search inventory $id unavailable"))
        eqid=String(d["balance_equation"]);op=candidate.operators[eqid]
        leaves=F.IR.equation_source_leaves(candidate,op,String(op.root))
        storage=filter(l->l.trail==d["storage_lineage"] && l.reference==d["storage_reference"],leaves)
        length(storage)==1 && only(storage).coefficient==1.0 ||
            throw(ArgumentError("derived search storage is ambiguous"))
        other=filter(l->l.id!=only(storage).id,leaves)
        terms=Float64[only(F.Accounting.sample_source_matrix(candidate,op,current,l,1,1,F.Types.parse_si_unit("W"))) for l in other]
        change=Float64(inventory["delta_J"]);gross=dt*sum(abs,terms)
        defect=change+dt*sum(terms);scale=max(abs(change),gross,1e-12)
        push!(values,defect/(0.01*scale))
        raw=get(current.residual_by_equation,eqid,nothing)
        if raw isa Real && isfinite(raw) && !iszero(raw) && !iszero(defect)
            scales[eqid]=abs(Float64(raw))*scale/abs(defect)
        end
        # One scalar source state admits a generic local inventory correction;
        # this is only a trial direction and is independently re-evaluated.
        sourceid=String(inventory["source_operator"]);source=candidate.operators[sourceid]
        deps=source.kind==:state ? [(sourceid,"value")] : F.IR.operator_state_sources(candidate,plan,sourceid)
        stateids=unique([sid for (sid,port) in deps if port=="value"])
        if abs(defect)>0.01*scale && length(stateids)==1 && haskey(plan.state_blocks_by_id,only(stateids))
            block=plan.state_blocks_by_id[only(stateids)]
            if length(block.value_range)==1
                i=first(block.value_range);x=current.y[i];h=cbrt(eps(Float64))*max(abs(x),only(block.reference_scale))
                leaf=(kind=:port,source_operator=sourceid,source_port=String(inventory["source_port"]),coefficient=1.0)
                function energy_at(v)
                    y=copy(current.y);y[i]=v
                    ev=assemble_residual(candidate,current.ydot,y,current.time;plan=plan,residual_trial=true)
                    only(F.Accounting.sample_source_matrix(candidate,source,ev,leaf,1,1,F.Types.parse_si_unit("J")))
                end
                function trial_energy(v)
                    try
                        energy_at(v)
                    catch err
                        F.IR.is_physical_input_error(err) || rethrow()
                        @debug "Derived inventory trial is outside its declared domain" inventory=id exception=(err,catch_backtrace())
                        nothing
                    end
                end
                plus,minus=trial_energy(x+h),trial_energy(x-h)
                gradient=plus===nothing || minus===nothing ? NaN : (plus-minus)/(2h)
                if isfinite(gradient) && !iszero(gradient)
                    corrections["derived:"*id]=(state=only(stateids),indices=[i],delta=[-defect/gradient])
                end
            end
        end
    end
    (values=values,scales=scales,corrections=corrections)
end

"""Use the existing production balance as a search hint, never an extra acceptance gate."""
function native_balance_search_refined(candidate,previous,current)
    previous===nothing && return true
    try
        spatial=FusionConceptStage01.Accounting.native_spatial_balance_report(candidate,[previous,current])
        pointwise=FusionConceptStage01.Accounting.native_pointwise_balance_report(candidate,[previous,current])
        issues=[get(spatial,"issues",String[]);get(pointwise,"issues",String[])]
        scales=Dict{String,Float64}();worst=0.0
        for report in (spatial,pointwise), (id,record) in get(report,"equations",Dict())
            get(record,"status","")=="incomplete" || continue
            components=get(record,"components",get(record,"points",Any[]))
            defects=Float64[get(v,"relative_defect",0.0) for v in components if get(v,"relative_defect",nothing) isa Real && isfinite(v["relative_defect"])]
            isempty(defects) && continue
            defect=maximum(abs,defects);worst=max(worst,defect)
            raw=get(current.residual_by_equation,id,nothing);raw===nothing && continue
            magnitude=raw isa Number ? abs(Float64(raw)) : maximum(abs,Float64.(raw);init=0.0)
            if isfinite(magnitude) && magnitude>0 && defect>0
                scales[String(id)]=magnitude/defect
            end
        end
        resolved=!any(s->occursin("local balance exceeds its tolerance",s) ||
                occursin("pointwise balance exceeds tolerance",s),issues)
        # A declared aggregate's state/transport mismatch is an existing
        # system-evaluation defect. Ask the solver to improve it as a search
        # hint; unsupported declarations remain the evaluator's incomplete
        # result and never become a new solver acceptance condition.
        aggregate_issues=String[]
        if any(op->haskey(op.metadata,"native_material_aggregate_view"),values(candidate.operators))
            try
                samples=Evaluation[previous,current]
                material=FusionConceptStage01.Accounting.native_rebuild_material_account(candidate,samples)
                aggregate=FusionConceptStage01.Accounting.native_material_aggregate_view_report(candidate,samples,material)
                get(aggregate,"status","") in ("partial","not_applicable") || push!(aggregate_issues,"material aggregate incomplete")
                for view in values(get(aggregate,"views",Dict()))
                    if get(view,"status","")=="incomplete" &&
                            occursin("aggregate view differs from its declared components",String(get(view,"reason","")))
                        resolved=false
                        defect=get(view,"maximum_relative_difference",nothing)
                        defect isa Real && isfinite(defect) && (worst=max(worst,Float64(defect)))
                    end
                end
            catch err
                err isa InterruptException && rethrow()
                @debug "Material aggregate search could not be evaluated" exception=(err,catch_backtrace())
                push!(aggregate_issues,"material aggregate incomplete")
                # The existing production evaluator retains missing evidence.
            end
        end
        resolved &= isempty(aggregate_issues)
        # Component inventories and power integrals can have a time-discrete
        # defect even when the equation projection vanishes. Include each
        # actual declared component in the joint search when its independent
        # report can be formed; final ownership and boundary checks stay in
        # native_required_prefix_check.
        extra=Float64[]; component_issues=String[]
        declarations=FusionConceptStage01.Accounting.native_component_energy_declarations(candidate)
        if !isempty(declarations)
            component=try
                FusionConceptStage01.Accounting.native_component_energy_report(candidate,Evaluation[previous,current],declarations)
            catch err
                push!(component_issues,"component account unavailable: "*sprint(showerror,err)); nothing
            end
            if component!==nothing
                records=get(component,"components",Dict())
                for id in sort!(collect(keys(declarations)))
                    item=get(records,id,Dict())
                    defect=get(item,"defect_J",nothing);delta=get(item,"delta_J",nothing)
                    terms=get(item,"signed_processes_J",nothing)
                    if !(defect isa Real && isfinite(defect) && delta isa Real && isfinite(delta) && terms isa AbstractDict && all(x->x isa Real && isfinite(x),values(terms)))
                        push!(component_issues,"component account $id has no valid signed balance");continue
                    end
                    scale=max(abs(Float64(delta)),sum(abs,Float64.(collect(values(terms)))),1e-12)*1e-2
                    push!(extra,Float64(defect)/scale)
                end
            end
        end
        derived_search=try native_derived_balance_search(candidate,previous,current) catch err
            push!(component_issues,"derived balance search unavailable: "*sprint(showerror,err)); nothing
        end
        if derived_search!==nothing
            append!(extra,derived_search.values)
            for (id,value) in derived_search.scales
                scales[id]=min(get(scales,id,Inf),value)
            end
        end
        append!(issues,component_issues)
        resolved &= isempty(component_issues) && all(x->abs(x)<=1,extra)
        isempty(extra) || (worst=max(worst,maximum(abs,extra)*1e-2))
        projection=nothing
        if isempty(component_issues)
            try
                projection=native_balance_search_projection(candidate,previous,current,spatial,pointwise)
            catch err
                FusionConceptStage01.IR.is_physical_input_error(err) || rethrow()
                @debug "Conservative search projection is unavailable for these inputs" exception=(err,catch_backtrace())
            end
        end
        if projection===nothing && isempty(component_issues) &&
                get(spatial,"status","")=="partial" && get(pointwise,"status","")=="partial" &&
                isempty(get(spatial,"issues",String[])) && isempty(get(pointwise,"issues",String[]))
            # Local accounts are already computed; keep an empty projection so
            # remaining component or derived defects can still be optimized.
            projection=(matrix=zeros(0,length(current.residual)),worst=0.0)
        end
        fixed_cells=try
            native_fixed_cell_corrections(candidate,previous,current)
        catch err
            FusionConceptStage01.IR.is_physical_input_error(err) || rethrow()
            @debug "Fixed-cell search corrections are unavailable for these inputs" exception=(err,catch_backtrace())
            Dict{String,Any}()
        end
        # A structurally verified pointwise rate-minus-source account supplies
        # its actual signed state defect directly, in the state unit.
        claimed=Set(i for map in values(fixed_cells) for i in map.indices)
        plan=FusionConceptStage01.build_execution_plan(candidate)
        for (id,record) in get(pointwise,"equations",Dict())
            sid=get(record,"state_operator",nothing);points=get(record,"points",nothing)
            sid isa AbstractString && points isa AbstractVector && haskey(plan.state_blocks_by_id,sid) || continue
            block=plan.state_blocks_by_id[sid];length(points)==length(block.value_range) || continue
            any(i->i in claimed,block.value_range) && continue
            all(v->get(v,"defect",nothing) isa Real && isfinite(v["defect"]),points) || continue
            fixed_cells[String(id)]=(state=String(sid),indices=collect(block.value_range),
                delta=Float64[-v["defect"] for v in points])
            union!(claimed,block.value_range)
        end
        derived_search===nothing || merge!(fixed_cells,derived_search.corrections)
        balance_scores=Dict{String,Float64}()
        for report in (spatial,pointwise), (id,record) in get(report,"equations",Dict())
            items=get(record,"components",get(record,"points",Any[]))
            ratios=Float64[abs(Float64(v["relative_defect"]))/Float64(get(v,"tolerance",0.01)) for v in items
                if get(v,"relative_defect",nothing) isa Real && isfinite(v["relative_defect"])]
            isempty(ratios) || (balance_scores[String(id)]=maximum(ratios))
        end
        if derived_search!==nothing
            derived_ids=sort!([id for (id,d) in FusionConceptStage01.Accounting.native_derived_energy_inventory_declarations(candidate) if d isa AbstractDict && haskey(d,"balance_equation")])
            for (id,value) in zip(derived_ids,derived_search.values);balance_scores["derived:"*id]=abs(value);end
        end
        (refined=resolved,scales=scales,balance_defect=worst,balance_extra=extra,
         balance_projection=projection,fixed_cell_corrections=fixed_cells,balance_scores=balance_scores,
         issues=sort!(unique!(String.([issues;aggregate_issues]))))
    catch err
        FusionConceptStage01.IR.is_physical_input_error(err) || rethrow()
        @debug "Optional conservative search projection could not be evaluated" exception=(err,catch_backtrace())
        # Missing declarations or unsupported reports remain for the normal
        # evaluator to report; they are not new solve rejection conditions.
        true
    end
end

"""Construct actual fixed-cell conservation corrections from declared equations.

This is a search mapping only. It applies to a direct, unscaled spatial-balance
root whose value and rate ports identify the same differential state, whose
actual cell measures are fixed, and whose units convert to inventory/time.
Unsupported equations are skipped, never reinterpreted.
"""
function native_fixed_cell_corrections(candidate,previous,current)
    dt=Float64(current.time-previous.time)
    dt>0 && isfinite(dt) || throw(ArgumentError("invalid conservation interval"))
    F=FusionConceptStage01; plan=F.build_execution_plan(candidate)
    corrections=Dict{String,Any}();claimed=Set{Int}()
    for id in plan.equation_ids
        op=candidate.operators[id]
        haskey(op.ast,op.root) || continue
        node=op.ast[op.root]
        node.op==:spatial_balance && node.factor==1 && length(node.args) in (9,10) || continue
        all(x->startswith(x,"\$"),node.args[1:3]) || continue
        getref(arg)=get(plan.incoming,(id,arg[2:end]),nothing)
        field=getref(node.args[1]);rate=getref(node.args[2]);coord=getref(node.args[3])
        field===nothing && continue;rate===nothing && continue;coord===nothing && continue
        field.operator==rate.operator && field.port=="value" && rate.port=="rate" || continue
        haskey(plan.state_blocks_by_id,field.operator) || continue
        block=plan.state_blocks_by_id[field.operator];block.role==:differential || continue
        st=candidate.operators[field.operator]
        shape=st.outputs["value"].type.physical.shape
        shape.location==:cells && length(shape.component_extents)<=1 || continue
        coordinate_shape=op.inputs[node.args[3][2:end]].physical.shape
        coordinate_shape.location==:vertices && length(coordinate_shape.component_extents)==1 || continue
        dim=only(coordinate_shape.component_extents);dim in (2,3) || continue
        ncomp=isempty(shape.component_extents) ? 1 : only(shape.component_extents)
        prior=get(previous.equation_traces,id,nothing);now=get(current.equation_traces,id,nothing)
        prior isa AbstractDict && now isa AbstractDict || continue
        key=String(op.root)*".cell_measures";ratekey=String(op.root)*".cell_measure_rate"
        all(t->haskey(t,key)&&haskey(t,ratekey),(prior,now)) || continue
        v=Float64.(vec(now[key]));vp=Float64.(vec(prior[key]));dv=Float64.(vec(now[ratekey]))
        length(v)==length(vp)==length(dv) && all(x->isfinite(x)&&x>0,v) && all(iszero,dv) && v==vp || continue
        length(block.value_range)==ncomp*length(v) || continue
        any(in(claimed),block.value_range) && continue
        unit=F.Types.unit_divide(F.Types.unit_multiply(st.outputs["value"].type.physical.unit,
             F.Types.unit_power(F.Types.parse_si_unit("m"),dim)),F.Types.parse_si_unit("s"))
        residual_unit=op.outputs["residual"].type.physical.unit
        F.Types.unit_compatible(residual_unit,unit) || continue
        factor=F.Types.unit_conversion_factor(residual_unit,unit)
        residual=Float64.(vec(current.residual_by_equation[id]));length(residual)==length(block.value_range) || continue
        delta=[-dt*factor*residual[(c-1)*ncomp+j]/v[c] for c in eachindex(v) for j in 1:ncomp]
        all(isfinite,delta) || continue
        union!(claimed,block.value_range)
        corrections[id]=(state=field.operator,indices=collect(block.value_range),delta=delta,
                         volumes=v,components=ncomp,unit_factor=factor)
    end
    corrections
end

"""Check the existing declared interval accounts before making a prefix resumable."""
function native_required_prefix_check(candidate,previous,step)
    previous isa Evaluation || return (passed=false,reason="required interval lacks its previous evaluation")
    account=native_spatial_account_for_trajectory(candidate,previous,[step];compute_stability=false)
    issues=String.(get(account,"issues",["spatial account unavailable"]))
    pointwise=get(account,"pointwise_state_account",Dict())
    append!(issues,String.(get(pointwise,"issues",["pointwise account unavailable"])))
    # Check the already-declared interval inventories and boundary reports
    # when present. Their "partial" status means the specific shared account
    # was computed, not that the whole-system assessment is complete.
    for name in ("spatial_energy_inventories","spatial_energy_face_partition",
                 "pointwise_energy_inventories","declared_inventory_account",
                 "declared_reaction_account","material_face_partitions","energy_boundary_account",
                 "component_energy_account","energy_boundary_inventory_links")
        item=get(account,name,nothing)
        item===nothing && continue
        item isa AbstractDict && get(item,"status","") in ("partial","computed") ||
            push!(issues,"required interval account $name is incomplete")
    end
    derived=get(get(account,"derived_energy_balances",Dict()),"balances",Dict())
    declarations=FusionConceptStage01.Accounting.native_derived_energy_inventory_declarations(candidate)
    for (id,d) in declarations
        d isa AbstractDict && haskey(d,"balance_equation") || continue
        haskey(derived,id) && get(derived[id],"status","")=="computed" ||
            push!(issues,"required derived energy balance $id is incomplete")
    end
    if any(op->haskey(op.metadata,"native_material_aggregate_view"),values(candidate.operators))
        aggregate=try
            samples=Evaluation[previous,step.evaluation]
            material=FusionConceptStage01.Accounting.native_rebuild_material_account(candidate,samples)
            FusionConceptStage01.Accounting.native_material_aggregate_view_report(candidate,samples,material)
        catch err
            Dict{String,Any}("status"=>"incomplete","reason"=>sprint(showerror,err))
        end
        get(aggregate,"status","")=="partial" || push!(issues,"declared material aggregate: "*string(get(aggregate,"reason",get(aggregate,"issues","incomplete"))))
    end
    (passed=isempty(issues),reason=join(issues,"; "))
end

"""Check all declared discrete inputs against the actual shared step."""
validate_temporal_step_contract(candidate,dt::Real) = FusionConceptStage01.IR.validate_numerical_step_contract(candidate,dt)

"""Temporarily set declared numerical temporal-exchange inputs for one step.

Only connected input-data ports explicitly declared as implicit-Euler temporal
couplings are changed. The candidate's persisted base protocol is restored in
all exit paths; the actual Evaluation records the input used at each sample.
"""
function with_actual_temporal_step(f::Function,candidate,dt::Real)
    isfinite(dt) && dt>0 || error("actual temporal step must be positive")
    F=FusionConceptStage01;changes=Tuple[];seen=Set{Tuple{String,String}}()
    try
        for (id,contract) in F.IR.numerical_step_contracts(candidate)
            contract isa AbstractDict && get(contract,"scheme","")=="implicit_euler" || error("unsupported temporal exchange")
            port=String(get(contract,"step_port","dt"))
            edges=filter(e->e.target.operator==id && e.target.port==port,candidate.connections)
            length(edges)==1 || error("temporal step has no unique connected source")
            ref=only(edges).source; source=candidate.operators[ref.operator]
            source.kind==:input_data && haskey(source.outputs,ref.port) || error("temporal step is not connected input data")
            key=(ref.operator,ref.port);push!(seen,key); output=source.outputs[ref.port]
            factor=F.Types.unit_conversion_factor(output.type.physical.unit,F.Types.parse_si_unit("s"))
            oldvalue=output.value;oldmeta=get(contract,"dt_s",nothing)
            push!(changes,(output,oldvalue,contract,oldmeta))
            output.value=Float64(dt)/factor;contract["dt_s"]=Float64(dt)
        end
        validate_temporal_step_contract(candidate,dt)
        f()
    finally
        for (output,oldvalue,contract,oldmeta) in reverse(changes)
            output.value=oldvalue
            if oldmeta===nothing;delete!(contract,"dt_s");else;contract["dt_s"]=oldmeta;end
        end
    end
end

function parse_cli(args)
    options = Dict{String,String}()
    trace = false
    i = 1
    while i <= length(args)
        key = args[i]
        if key == "--adaptive"
            options[key] = "true"
            i += 1
            continue
        end
        if key == "--trace"
            trace = true
            i += 1
            continue
        end
        key in ("--config", "--semantic-input", "--semantic-oracle", "--semantic-probes",
                "--run-dir", "--model-library", "--y", "--ydot", "--time", "--step",
                "--solve", "--dt", "--end-time", "--step-error-tol", "--resume-dt", "--search-initial-failure", "--steps", "--prefix-steps", "--tol", "--trajectory-tol", "--max-iterations",
                "--linear-solver", "--initialization-solver", "--re-evaluate-saved", "--resume-trajectory", "--semantic-import-conserved", "--evaluation-source-config", "--refine-semantic-initial-rate",
                "--warm-start-trajectory", "--warm-start-sha256",
                "--prepared-state", "--steady-guess", "--construct-initial-current-continuity-compatible",
                "--phase065-resource-contract", "--phase065-stage-timing", "--phase07-model") ||
            error("unknown option '$key'; usage: scripts/run.jl (--config FILE | --semantic-input FILE [--semantic-oracle FILE] [--semantic-probes MANIFEST]) --run-dir DIR [--solve implicit --dt SECONDS (--steps N | --adaptive --end-time SECONDS)] [--trace]")
        i < length(args) || error("option '$key' requires a value")
        options[key] = args[i + 1]
        i += 2
    end
    has_config=haskey(options,"--config")
    has_semantic=haskey(options,"--semantic-input")
    has_config != has_semantic || error("provide exactly one of --config FILE and --semantic-input FILE")
    haskey(options,"--semantic-oracle") && !has_semantic && error("--semantic-oracle requires --semantic-input")
    haskey(options,"--semantic-probes") && !has_semantic && error("--semantic-probes requires --semantic-input")
    haskey(options, "--run-dir") || error("missing required --run-dir DIR")
    haskey(options,"--adaptive") && (get(options,"--solve","")!="implicit" ||
        any(key->haskey(options,key),("--resume-trajectory","--re-evaluate-saved","--warm-start-trajectory","--phase065-resource-contract"))) &&
        error("--adaptive requires a new implicit trajectory without a frozen grid contract")
    !haskey(options,"--adaptive") && any(key->haskey(options,key),("--end-time","--step-error-tol")) &&
        error("--end-time and --step-error-tol require --adaptive")
    options, trace
end

"""Allow saved replay across evaluation declarations only, never physics changes."""
function native_evaluation_graph_equal(source::Candidate,target::Candidate;initialized_state_ports=Set{Tuple{String,String}}())
    allowed=Set(("native_system_energy_contract","native_spatial_energy_inventory","native_energy_boundaries",
        "native_objective_task","native_required_engineering_constraints","native_engineering_constraints",
        "native_stability_task","native_inventory","native_spatial_material_inventory","native_pointwise_energy_inventory","native_material_face_partitions","native_material_aggregate_view","native_cell_integrals","native_material_specific_energy_views",
        "native_derived_energy_inventories","native_component_energy","native_reaction",
        "native_alpha_collision_exchange","native_driver_energy_exchange","native_magnetic_energy",
        "native_wall_converter","native_pressure_exchange","native_kinetic_mixing_exchange","native_kinetic_identity",
        "driver_resource_account"))
    function physical(candidate)
        graph=deepcopy(FusionConceptStage01.IR.candidate_dict(candidate))
        # Candidate names, IDs and lineage identify records, not physical
        # equations. The typed operators and connections below remain exact.
        delete!(graph,"candidate")
        # Construction may solve algebraic initial values and differential
        # rates in place. Only explicitly recorded constructed state ports
        # may differ here; independent differential values, inputs, equations,
        # types and connections remain part of the physical comparison.
        for (id,port) in initialized_state_ports
            op=get(graph["hypergraph"]["operators"],id,nothing)
            op isa AbstractDict && get(op,"kind","")=="state" || return nothing
            output=get(get(op,"outputs",Dict()),port,nothing)
            output isa AbstractDict || return nothing
            delete!(output,"value")
        end
        for op in values(graph["hypergraph"]["operators"])
            metadata=get(op,"metadata",nothing);metadata isa AbstractDict || continue
            for key in allowed;delete!(metadata,key);end
            # Historical constraint links are evaluation/diagnostic metadata,
            # not residual equations. Preserve actual energy links and all
            # declared engineering constraints on the candidate itself.
            links=get(metadata,"contribution_links",nothing)
            links isa AbstractDict && delete!(links,"constraints")
            portlinks=get(metadata,"port_contribution_links",nothing)
            if portlinks isa AbstractDict
                for declarations in values(portlinks)
                    declarations isa AbstractDict && delete!(declarations,"constraints")
                end
            end
            # Classification of already-declared unknowns changes evaluation
            # only. Formula, conditions, runtime checks and physical graph must
            # still match the actual saved source.
            for contract in get(metadata,"semantic_closure_contracts",Any[])
                contract isa AbstractDict || continue
                for key in ("unquantified_model_errors","unquantified_model_errors_basis","required_unknown_conditions")
                    delete!(contract,key)
                end
            end
            isempty(metadata) && delete!(op,"metadata")
        end
        graph
    end
    a=physical(source);b=physical(target)
    a!==nothing && b!==nothing && a==b
end

"""Ports whose saved values are explicitly known to be construction results."""
function saved_constructed_state_ports(saved::AbstractDict,candidate::Candidate)
    solver=get(saved,"solver",nothing);construction=get(saved,"construction",nothing)
    solver isa AbstractDict && construction isa AbstractDict || return Set{Tuple{String,String}}()
    # Ordinary implicit runs also perform consistent initialization: the
    # saved graph then contains solved rates (and algebraic values), while a
    # fresh lowering contains the declared guesses. Only the ports explicitly
    # identified by that converged initialization may differ. The saved state,
    # rates and residuals are independently checked by the replay below.
    get(solver,"trajectory_initial_rate_known",false)===true &&
        all(k->haskey(solver,k), ("trajectory_initial_state","trajectory_initial_rate","trajectory_initial_time_s")) ||
        return Set{Tuple{String,String}}()
    if get(solver,"kind","")=="steady_plus_implicit_window"
        get(solver,"equilibrium_status","")=="converged" || return Set{Tuple{String,String}}()
    end
    init=get(construction,"consistent_initialization",nothing)
    init isa AbstractDict && get(init,"status","")=="converged" || return Set{Tuple{String,String}}()
    blocks=Dict(b.operator_id=>b for b in state_index(candidate).blocks)
    ports=Set{Tuple{String,String}}()
    for (key,role,port) in (("algebraic_state_values_solved",:algebraic,"value"),
                            ("differential_state_values_held_fixed",:differential,"rate"))
        ids=get(init,key,Any[]);ids isa AbstractVector || return Set{Tuple{String,String}}()
        for raw in ids
            id=String(raw);haskey(blocks,id) && blocks[id].role==role || return Set{Tuple{String,String}}()
            haskey(candidate.operators[id].outputs,port) || return Set{Tuple{String,String}}()
            push!(ports,(id,port))
        end
    end
    ports
end

"""Recheck saved evaluation-only configuration provenance at consumption."""
function native_replay_candidate(path::AbstractString)
    raw=TOML.parsefile(path)
    if haskey(raw,"hypergraph")
        return FusionConceptStage01.IR.candidate_from_dict(raw)
    elseif haskey(raw,"semantic_graph")
        return FusionConceptStage01.load_semantic_candidate(path).candidate
    end
    lower_semantic_model(raw).candidate
end

function native_replay_config_compatible(source_config::AbstractString,target_config::AbstractString,replay::AbstractDict)
    (isempty(source_config) || isempty(target_config)) && return false
    normpath(abspath(source_config))==normpath(abspath(target_config)) && return true
    isfile(source_config) && isfile(target_config) || return false
    try
        native_evaluation_graph_equal(native_replay_candidate(source_config),native_replay_candidate(target_config))
    catch err
        err isa InterruptException && rethrow()
        @debug "Replay candidate compatibility could not be established" exception=(err,catch_backtrace())
        false
    end
end

function parse_vector(text::AbstractString, option::String)
    values = tryparse.(Float64, strip.(split(text, ',')))
    any(isnothing, values) && error("$option must be a comma-separated list of finite numbers")
    result = Float64[something(value) for value in values]
    all(isfinite, result) || error("$option values must be finite")
    result
end

display_value(value) = value isa Real ? round(value; sigdigits=8) :
    value isa AbstractArray ? map(display_value, value) : value

function record_numerical_failure!(summary::AbstractDict)
    summary["computation_status"]="failed"
    summary["candidate_result"]="not_evaluated"
    summary["failure_kind"]="numerical_failure"
    summary["failure_classes"]=["numerical_failure"]
    summary
end

"""An explicit start state/time cannot inherit an unrelated constructed rate."""
function trajectory_initial_rate_is_known(options,construction,y,time)
    haskey(options,"--ydot") && return true
    get(construction.summary,"initial_rate_available",true)===true || return false
    time==get(construction.summary,"initial_time_s",0.0) && y==construction.initial_state
end

function toml_array_safe(value::AbstractArray, indices::Tuple=())
    dimension = length(indices) + 1
    dimension > ndims(value) && return toml_safe(value[indices...])
    [toml_array_safe(value, (indices..., i)) for i in axes(value, dimension)]
end

function toml_safe(value)
    if value isa AbstractArray
        return toml_array_safe(value)
    elseif value isa Tuple
        return [toml_safe(item) for item in value]
    elseif value isa NamedTuple
        return Dict(string(key) => toml_safe(item) for (key,item) in pairs(value))
    elseif value isa AbstractDict
        return Dict(string(key) => toml_safe(item) for (key, item) in value)
    elseif value isa Symbol
        return String(value)
    end
    value
end

"""Keep actual accepted states and traces when a later trajectory step fails."""
function accepted_step_records(trajectory)
    [Dict{String,Any}("time_s"=>step.time,"iterations"=>step.iterations,
        "scaled_residual_norm"=>step.residual_norm,"y"=>step.y,"ydot"=>step.ydot,
        "residual"=>step.residual,"solver_trace"=>toml_safe(step.trace),"equations"=>toml_safe(step.evaluation.residual_by_equation),
        "equation_traces"=>toml_safe(step.evaluation.equation_traces),
        "operator_traces"=>toml_safe(step.evaluation.operator_traces))
     for step in trajectory if step.status==:converged && step.evaluation!==nothing]
end

"""Persist an actual implicit linearization and its coordinate/scaling provenance."""
function save_implicit_step_linearization(output_dir,step,step_time,J,z,r,work,rows,previous,columns,basis; suffix::Bool=false)
    mkpath(output_dir)
    path=joinpath(output_dir,"implicit_step_jacobian.csv");temporary=path*".tmp"
    open(temporary,"w") do io;for row in eachrow(J);println(io,join(row,','));end;end
    mv(temporary,path;force=true)
    metadata=Dict((suffix ? "suffix_step" : "step")=>step,"time_s"=>step_time,"scaled_state"=>z,"scaled_residual"=>r,
        "search_row_scales"=>work,"original_row_scales"=>rows,"previous_state"=>previous,
        "state_scales"=>columns,"direction_indices"=>[b.indices for b in basis],
        "direction_weights"=>[b.weights for b in basis])
    path=joinpath(output_dir,"implicit_step_linearization.toml");temporary=path*".tmp"
    open(temporary,"w") do io;TOML.print(io,toml_safe(metadata));end
    mv(temporary,path;force=true)
end

"""Reconstruct a failed implicit trial's rate from its actual accepted predecessor."""
failed_implicit_step_rate(index,failed_state,last_accepted_state,dt)=
    FusionConceptStage01.Solvers.backward_euler_rate(index,failed_state,last_accepted_state,dt)

function save_result(path, config, candidate, result; step_result=nothing,
                     step_size=nothing, spatial_update=nothing,
                     solve_summary=nothing, trajectory=nothing,
                     motion_updates=nothing,
                     saved_trajectory_reevaluation=nothing,
                     trajectory_checkpoint_recovery=nothing,
                     construction=nothing, semantic_compilation=nothing,
                     semantic_reference=nothing, semantic_probes=nothing,
                     native_spatial_account=nothing)
    states = Dict{String,Any}()
    for block in result.state_index.blocks
        values = result.y[block.value_range]
        states[block.operator_id] = Dict{String,Any}(
            "indices" => collect(block.value_range),
            "role" => String(block.role),
            "unit" => block.unit,
            "physical_domain" => String(block.physical_domain),
            "reference_scale" => block.reference_scale,
            "value" => length(values) == 1 ? only(values) : values,
        )
        block.rate_range === nothing || (states[block.operator_id]["rate_indices"] = collect(block.rate_range))
    end
    report = Dict{String,Any}(
        "run" => Dict{String,Any}(
            "candidate_id" => candidate.id,
            "input_snapshot_version" => 1,
            "candidate_name" => candidate.name,
            "config_path" => config,
            "time_s" => result.time,
            "unknown_count" => result.state_index.unknown_count,
            "differential_count" => result.state_index.differential_count,
            "equation_count" => length(result.residual_by_equation),
            "residual_count" => length(result.residual),
            "y" => result.y,
            "ydot" => result.ydot,
            "residual" => result.residual,
        ),
        "states" => states,
        "equations" => toml_safe(result.residual_by_equation),
        "equation_traces" => toml_safe(result.equation_traces),
        "operator_traces" => toml_safe(result.operator_traces),
        # The actual candidate graph is part of the result, so a later edit of
        # its input file cannot silently make a different design look reusable.
        "candidate_graph" => toml_safe(FusionConceptStage01.IR.candidate_dict(candidate)),
    )
    # Preserve the declaration as well as its lowered graph for later
    # comparison against a possibly edited input file.
    isfile(config) && (report["input_declaration_snapshot"] = toml_safe(TOML.parsefile(config)))
    if step_result !== nothing
        report["explicit_euler_step"] = Dict{String,Any}(
            "dt_s" => Float64(step_size),
            "time_s" => step_result.time,
            "y" => step_result.y,
            "ydot" => step_result.ydot,
            "residual" => step_result.residual,
            "equations" => toml_safe(step_result.residual_by_equation),
            "equation_traces" => toml_safe(step_result.equation_traces),
            "operator_traces" => toml_safe(step_result.operator_traces),
        )
    end
    if spatial_update !== nothing
        report["spatial_motion_update"] = Dict{String,Any}(
            "old_cell_measures" => spatial_update.old_measures,
            "new_cell_measures" => spatial_update.new_measures,
            "finite_difference_measure_rate" => spatial_update.finite_measure_rate,
            "swept_face_measure_rate" => spatial_update.swept_measure_rate,
            "face_sweep_rate" => spatial_update.face_sweep_rate,
            "geometric_conservation_error" => spatial_update.gcl_error,
        )
    end
    solve_summary === nothing || (report["solver"] = solve_summary)
    construction === nothing || (report["construction"] = toml_safe(construction))
    saved_trajectory_reevaluation === nothing ||
        (report["saved_trajectory_reevaluation"] = toml_safe(saved_trajectory_reevaluation))
    trajectory_checkpoint_recovery === nothing ||
        (report["trajectory_checkpoint_recovery"] = toml_safe(trajectory_checkpoint_recovery))
    semantic_compilation === nothing ||
        (report["semantic_compilation"] = toml_safe(semantic_compilation))
    if semantic_compilation !== nothing && haskey(semantic_compilation,"input_dependency_sha256")
        report["input_dependency_sha256"] = semantic_compilation["input_dependency_sha256"]
    end
    semantic_reference === nothing ||
        (report["semantic_reference"] = toml_safe(semantic_reference))
    semantic_probes === nothing ||
        (report["semantic_probes"] = toml_safe(semantic_probes))
    native_spatial_account === nothing ||
        (report["native_spatial_account"] = toml_safe(native_spatial_account))
    if trajectory !== nothing
        report["implicit_trajectory"] = [Dict{String,Any}(
            "time_s" => step.time,
            "iterations" => step.iterations,
            "scaled_residual_norm" => step.residual_norm,
            "y" => step.y,
            "ydot" => step.ydot,
            "residual" => step.residual,
            "solver_trace" => toml_safe(step.trace),
            "equations" => toml_safe(step.evaluation.residual_by_equation),
            "equation_traces" => toml_safe(step.evaluation.equation_traces),
            "operator_traces" => toml_safe(step.evaluation.operator_traces),
            "motion_update" => motion_updates === nothing ? Dict{String,Any}() : toml_safe(motion_updates[i]),
        ) for (i, step) in enumerate(trajectory)]
    end
    mkpath(dirname(path))
    # Finish encoding before opening the destination: a serialization error
    # must not leave a parseable but truncated result file.
    encoded = IOBuffer()
    TOML.print(encoded, report)
    open(path, "w") do io
        write(io, take!(encoded))
    end
    path
end

function _normalized_path(path::AbstractString)
    lowercase(replace(normpath(abspath(path)), '\\' => '/'))
end

function _saved_values(value, name::String)
    values = value isa Number ? Float64[value] : Float64.(vec(value))
    all(isfinite, values) || error("saved $name contains nonfinite values")
    values
end

function _saved_match(actual, expected; rtol=2e-12, atol=2e-12)
    if actual isa Bool || expected isa Bool
        return actual isa Bool && expected isa Bool && actual == expected
    elseif actual isa Real && expected isa Real
        a, b = Float64(actual), Float64(expected)
        isnan(a) || isnan(b) ? (isnan(a) && isnan(b)) :
            isinf(a) || isinf(b) ? (a == b) : abs(a-b) <= atol + rtol*max(abs(a),abs(b))
    elseif actual isa AbstractString || expected isa AbstractString
        return actual isa AbstractString && expected isa AbstractString && actual == expected
    elseif actual isa AbstractDict || expected isa AbstractDict
        actual isa AbstractDict && expected isa AbstractDict || return false
        Set(string.(keys(actual))) == Set(string.(keys(expected))) || return false
        all(_saved_match(actual[key], expected[string(key)]; rtol, atol) for key in keys(actual))
    elseif actual isa AbstractVector || expected isa AbstractVector
        actual isa AbstractVector && expected isa AbstractVector || return false
        length(actual) == length(expected) || return false
        all(_saved_match(actual[i], expected[i]; rtol, atol) for i in eachindex(actual))
    else
        isequal(actual, expected)
    end
end

function _require_saved_match(actual, expected, label::String; rtol=2e-12, atol=2e-12)
    _saved_match(actual, expected; rtol, atol) ||
        error("saved $label differs from the current candidate reconstruction")
end

function _saved_equations_match(saved_equations, saved_residual, equation_ids, label::String)
    Set(string.(keys(saved_equations))) == Set(equation_ids) ||
        error("saved $label equation ids differ from the current candidate")
    # These are two stored representations of the same residual, so compare
    # them as an identity. The separately rebuilt residual is checked against
    # the candidate's scaled numerical tolerance at each accepted step.
    parts=Float64[]
    for id in equation_ids
        append!(parts,FusionConceptStage01.Accounting.saved_trace_vector(saved_equations[id]))
    end
    _require_saved_match(parts,saved_residual,"$label stored equation/residual identity")
end

function _require_trace_roots_match(candidate, actual_traces, saved_traces,
                                    label::String, kind::Symbol)
    expected_ids = Set(id for (id, op) in candidate.operators if op.kind == kind)
    input_ids = kind==:ast ? Set(id for (id,op) in candidate.operators if op.kind==:input_data) : Set{String}()
    actual_ids=Set(keys(actual_traces));saved_ids=Set(keys(saved_traces))
    actual_ids==union(expected_ids,input_ids) ||
        error("rebuilt $label operator ids differ from candidate-declared $kind and input operators")
    (saved_ids==expected_ids || saved_ids==union(expected_ids,input_ids)) ||
        error("saved $label has missing, partial or unexpected input/operator traces")
    for operator_id in expected_ids
        root = candidate.operators[operator_id].root
        isempty(root) && error("candidate $kind operator $operator_id has an empty AST root")
        haskey(actual_traces[operator_id], root) || error("rebuilt $label is missing $operator_id root $root")
        haskey(saved_traces[operator_id], root) || error("saved $label is missing $operator_id root $root")
    end
    if kind==:ast && saved_ids==union(expected_ids,input_ids)
        for id in input_ids
            actual=get(actual_traces[id],"input_values",nothing);saved=get(saved_traces[id],"input_values",nothing)
            actual isa AbstractDict && saved isa AbstractDict || error("saved $label input snapshot missing for $id")
            expected_ports=Set(keys(candidate.operators[id].outputs))
            Set(keys(actual))==expected_ports && Set(keys(saved))==expected_ports ||
                error("saved $label input snapshot has missing or extra ports for $id")
            _require_saved_match(toml_safe(actual),saved,"$label input snapshot $id";rtol=1e-10,atol=0.0)
        end
    end
    true
end

"""Recover a saved initial rate only when it belongs to this initial state."""
function saved_trajectory_initial_rate(index,previous,start_time,saved_construction,saved_solver=nothing)
    fallback=(rate=zeros(index.differential_count),known=false,source="unknown")
    if saved_solver isa AbstractDict && get(saved_solver,"trajectory_initial_rate_known",false)===true &&
       all(k->haskey(saved_solver,k),("trajectory_initial_rate","trajectory_initial_state","trajectory_initial_time_s"))
        rate=_saved_values(saved_solver["trajectory_initial_rate"],"trajectory initial evaluation rate")
        saved_state=_saved_values(saved_solver["trajectory_initial_state"],"trajectory initial state")
        length(rate)==index.differential_count || error("saved trajectory initial evaluation rate has wrong dimensions")
        length(saved_state)==index.unknown_count || error("saved trajectory initial state has wrong dimensions")
        scales=zeros(index.unknown_count)
        for block in index.blocks;scales[block.value_range].=block.reference_scale;end
        saved_time=Float64(saved_solver["trajectory_initial_time_s"])
        if isfinite(saved_time) && abs(saved_time-start_time)<=1e-12 && maximum(abs.((saved_state.-previous)./scales);init=0.0)<=1e-3
            return (rate=rate,known=true,source="saved_trajectory_initial_rate")
        end
    end
    if saved_construction isa AbstractDict && haskey(saved_construction,"initial_state") && haskey(saved_construction,"initial_rate") && abs(start_time)<=1e-12
        constructed_state=_saved_values(saved_construction["initial_state"],"saved constructed initial state")
        constructed_rate=_saved_values(saved_construction["initial_rate"],"saved constructed initial rate")
        if length(constructed_state)==index.unknown_count && length(constructed_rate)==index.differential_count
            scales=zeros(index.unknown_count)
            for block in index.blocks;scales[block.value_range].=block.reference_scale;end
            if maximum(abs.((constructed_state.-previous)./scales);init=0.0)<=1e-3
                return (rate=constructed_rate,known=false,source="construction_rate_not_proven_as_trajectory_rate")
            end
        end
    end
    fallback
end

"""Rebuild accepted implicit steps from a saved result without advancing them."""
function load_saved_trajectory(candidate, config::AbstractString, saved_path::AbstractString;
                               tolerance::Real, initial_state_override=nothing)
    isfinite(tolerance) && tolerance > 0 || error("saved-trajectory tolerance must be finite and positive")
    saved = TOML.parsefile(saved_path)
    haskey(saved, "run") && haskey(saved, "solver") && haskey(saved, "implicit_trajectory") ||
        error("saved file is not a complete implicit-trajectory result")
    run, solver = saved["run"], saved["solver"]
    solver_kind = String(solver["kind"])
    solver_kind in ("implicit_euler", "implicit_trajectory_checkpoint_resume","steady_plus_implicit_window",
                    "saved_trajectory_reevaluation","saved_native_spatial_reevaluation","saved_semantic_trajectory_reevaluation") &&
        solver["status"] == "converged" ||
        error("only a fully converged implicit trajectory can be restored")
    # A complete saved trajectory carries its own actual states, rates, times
    # and equation traces. Historical provenance stays in the record but is
    # not an extra file/PID admission gate; the physical checks below apply.
    if solver_kind=="steady_plus_implicit_window"
        get(solver,"equilibrium_status","")=="converged" && get(solver,"trajectory_initial_rate_known",false)===true &&
            all(k->haskey(solver,k),("trajectory_initial_state","trajectory_initial_rate","trajectory_initial_time_s")) ||
            error("equilibrium trajectory lacks its actual converged initial state and rate")
    end
    source_config=String(get(run,"config_path",""))
    snapshot=get(saved,"candidate_graph",nothing)
    if snapshot isa AbstractDict
        original_candidate=FusionConceptStage01.IR.candidate_from_dict(snapshot)
        initialized_ports=saved_constructed_state_ports(saved,candidate)
        native_evaluation_graph_equal(original_candidate,candidate;initialized_state_ports=initialized_ports) ||
            error("saved trajectory candidate graph differs from the requested physical graph")
    elseif _normalized_path(source_config)!=_normalized_path(config)
        isfile(source_config) || error("saved trajectory physical input is unavailable")
        source_candidate=native_replay_candidate(source_config)
        native_evaluation_graph_equal(source_candidate,candidate) ||
            error("saved trajectory belongs to different physical equations or inputs")
    end
    index = state_index(candidate)
    Int(run["unknown_count"]) == index.unknown_count || error("saved state unknown count differs from candidate")
    Int(run["differential_count"]) == index.differential_count || error("saved differential count differs from candidate")
    Int(run["equation_count"]) == count(op -> op.kind == :equation, values(candidate.operators)) ||
        error("saved equation block count differs from candidate")
    Int(run["residual_count"]) == index.unknown_count || error("saved residual row count differs from candidate")

    steps_saved = saved["implicit_trajectory"]
    snapshot_version=Int(get(run,"input_snapshot_version",0))
    snapshot_version in (0,1) || error("unsupported saved input snapshot version")
    if snapshot_version==1
        input_ids=Set(id for (id,op) in candidate.operators if op.kind==:input_data)
        for (i,item) in enumerate(steps_saved)
            traces=get(item,"operator_traces",Dict())
            all(id->haskey(traces,id) && haskey(traces[id],"input_values"),input_ids) ||
                error("saved step $i is missing its required input snapshot")
        end
        traces=get(saved,"operator_traces",Dict())
        all(id->haskey(traces,id) && haskey(traces[id],"input_values"),input_ids) ||
            error("saved final result is missing its required input snapshot")
    end
    dt = Float64(solver["dt_s"])
    validate_temporal_step_contract(candidate,dt)
    isfinite(dt) && dt > 0 || error("saved trajectory has an invalid time step")
    durations=haskey(solver,"step_durations_s") ? Float64.(solver["step_durations_s"]) : fill(dt,length(steps_saved))
    length(durations)==length(steps_saved) && all(x->isfinite(x)&&x>0,durations) || error("saved trajectory has invalid step durations")
    length(steps_saved) == Int(solver["completed_steps"]) == Int(solver["requested_steps"]) ||
        error("saved trajectory is not a complete requested prefix")
    iterations_by_step=get(solver,"iterations_by_step",[step["iterations"] for step in steps_saved])
    norms_by_step=get(solver,"scaled_residual_norm_by_step",[step["scaled_residual_norm"] for step in steps_saved])
    length(steps_saved) == length(iterations_by_step) == length(norms_by_step) ||
        error("saved solver summary does not match the trajectory steps")
    isempty(steps_saved) && error("saved trajectory has no accepted steps")

    first_time = Float64(steps_saved[1]["time_s"])
    inferred_start = first_time - first(durations)
    start_time = haskey(solver,"trajectory_initial_time_s") ? Float64(solver["trajectory_initial_time_s"]) : inferred_start
    # A resumed result from an older loader may have reconstructed its start
    # by subtraction. When its actual source checkpoint still exists and has
    # the same recorded initial state and rate, prefer that original binary
    # time rather than silently changing the phase of time-dependent physics.
    source_checkpoint=get(solver,"source_checkpoint_result",nothing)
    if source_checkpoint isa AbstractString && isfile(source_checkpoint)
        source_header=TOML.parsefile(source_checkpoint);source_solver=get(source_header,"solver",Dict())
        if source_solver isa AbstractDict && haskey(source_solver,"trajectory_initial_time_s") &&
           haskey(source_solver,"trajectory_initial_state") && haskey(solver,"trajectory_initial_state") &&
           source_solver["trajectory_initial_state"]==solver["trajectory_initial_state"] &&
           get(source_solver,"trajectory_initial_rate",nothing)==get(solver,"trajectory_initial_rate",nothing) &&
           _saved_match(Float64(source_solver["dt_s"]),dt)
            original_time=Float64(source_solver["trajectory_initial_time_s"])
            _saved_match(original_time,inferred_start) && (start_time=original_time)
        end
    end
    _saved_match(start_time,inferred_start) || error("recorded trajectory start does not match its first time step")
    all(isfinite, (first_time, start_time)) || error("saved trajectory start time is nonfinite")
    # Explicit --y starts and continued checkpoint states are part of the
    # saved trajectory. Rebuild from that actual state when it was recorded.
    recorded_initial = haskey(solver, "trajectory_initial_state") ?
        _saved_values(solver["trajectory_initial_state"], "trajectory initial state") : nothing
    override_initial = initial_state_override===nothing ? nothing :
        _saved_values(initial_state_override, "recorded trajectory initial state")
    if recorded_initial!==nothing && override_initial!==nothing
        recorded_initial==override_initial || error("recorded initial state differs from the trajectory")
    end
    previous = recorded_initial!==nothing ? recorded_initial :
        override_initial!==nothing ? override_initial : initial_state(candidate)
    length(previous) == index.unknown_count || error("configured initial state dimensions differ from candidate")
    initial_rate=saved_trajectory_initial_rate(index,previous,start_time,get(saved,"construction",nothing),solver)
    initial_rate_known=initial_rate.known
    start_evaluation = assemble_residual(candidate,initial_rate.rate,previous,start_time)
    rebuilt = LawSolveResult[]
    max_scaled_residual_difference = 0.0
    max_rate_relative_difference = 0.0
    maximum_scaled_residual = 0.0
    equation_ids=FusionConceptStage01.build_execution_plan(candidate).equation_ids

    for (step_number, item) in enumerate(steps_saved)
        time = Float64(item["time_s"])
        step_dt=durations[step_number]
        expected_time = start_time + sum(@view durations[1:step_number])
        abs(time-expected_time) <= 64eps(Float64)*max(1.0,abs(expected_time)) ||
            error("saved step $step_number time is inconsistent with dt and the configured start")
        y = _saved_values(item["y"], "step $step_number state")
        ydot = _saved_values(item["ydot"], "step $step_number derivative")
        length(y) == index.unknown_count || error("saved step $step_number state dimension differs")
        length(ydot) == index.differential_count || error("saved step $step_number derivative dimension differs")

        expected_ydot = FusionConceptStage01.Solvers.backward_euler_rate(index,y,previous,step_dt)
        rate_scale = max.(abs.(expected_ydot), abs.(ydot), 1.0)
        rate_error = maximum(abs.(ydot .- expected_ydot) ./ rate_scale; init=0.0)
        rate_error <= 1e-10 || error("saved step $step_number derivative is inconsistent with its accepted states (relative difference $rate_error)")
        max_rate_relative_difference = max(max_rate_relative_difference, rate_error)

        evaluation = with_actual_temporal_step(candidate,step_dt) do
            assemble_residual(candidate, ydot, y, time)
        end
        length(evaluation.residual) == index.unknown_count || error("rebuilt step $step_number residual dimension differs")
        saved_residual = _saved_values(item["residual"], "step $step_number residual")
        length(saved_residual) == length(evaluation.residual) || error("saved step $step_number residual dimension differs")
        base_evaluation=with_actual_temporal_step(candidate,step_dt) do
            assemble_residual(candidate, zeros(index.differential_count), previous, time;residual_trial=true)
        end
        rowscale = FusionConceptStage01.Solvers.residual_row_scales(candidate,base_evaluation)
        scaled_difference = maximum(abs.(evaluation.residual .- saved_residual) ./ rowscale; init=0.0)
        scaled_difference <= Float64(tolerance) ||
            error("saved step $step_number residual is inconsistent with the current shared residual (scaled difference $scaled_difference)")
        max_scaled_residual_difference = max(max_scaled_residual_difference, scaled_difference)
        reconstructed_norm = maximum(abs.(evaluation.residual) ./ rowscale; init=0.0)
        saved_norm = Float64(item["scaled_residual_norm"])
        abs(reconstructed_norm-saved_norm) <= Float64(tolerance) ||
            error("saved step $step_number scaled residual norm cannot be reconstructed")
        reconstructed_norm <= Float64(tolerance) ||
            error("saved step $step_number scaled residual $reconstructed_norm exceeds tolerance $tolerance")
        maximum_scaled_residual = max(maximum_scaled_residual, reconstructed_norm)
        Int(item["iterations"]) == Int(iterations_by_step[step_number]) ||
            error("saved step $step_number iteration count differs from its solver summary")
        abs(saved_norm-Float64(norms_by_step[step_number])) <= 1e-12 ||
            error("saved step $step_number residual norm differs from its solver summary")

        _saved_equations_match(item["equations"], saved_residual, equation_ids, "step $step_number")
        _require_trace_roots_match(candidate, evaluation.operator_traces,
                                   item["operator_traces"], "step $step_number operator traces", :ast)
        _require_trace_roots_match(candidate, evaluation.equation_traces,
                                   item["equation_traces"], "step $step_number equation traces", :equation)
        push!(rebuilt, LawSolveResult(:converged, y, ydot, time, Int(item["iterations"]),
              reconstructed_norm, evaluation.residual, evaluation, nothing, NamedTuple[]))
        previous = y
    end

    final_saved = steps_saved[end]
    _saved_match(Float64(run["time_s"]), Float64(final_saved["time_s"])) || error("top-level final time differs from saved trajectory")
    _require_saved_match(toml_safe(rebuilt[end].y), run["y"], "top-level final state")
    _require_saved_match(toml_safe(rebuilt[end].ydot), run["ydot"], "top-level final derivative")
    _require_saved_match(final_saved["residual"], run["residual"], "top-level final residual")
    _saved_equations_match(saved["equations"], run["residual"], equation_ids, "top-level")
    _require_trace_roots_match(candidate, rebuilt[end].evaluation.operator_traces,
                               saved["operator_traces"], "top-level operator traces", :ast)
    _require_trace_roots_match(candidate, rebuilt[end].evaluation.equation_traces,
                               saved["equation_traces"], "top-level equation traces", :equation)

    for block in index.blocks
        state = get(saved["states"], block.operator_id, nothing)
        state === nothing && error("saved state metadata omits $(block.operator_id)")
        state["indices"] == collect(block.value_range) || error("saved indices differ for state $(block.operator_id)")
        String(state["role"]) == String(block.role) || error("saved role differs for state $(block.operator_id)")
        String(state["unit"]) == block.unit || error("saved unit differs for state $(block.operator_id)")
        String(state["physical_domain"]) == String(block.physical_domain) ||
            error("saved physical domain differs for state $(block.operator_id)")
        _require_saved_match(toml_safe(block.reference_scale), state["reference_scale"],
                             "reference scale for state $(block.operator_id)")
        _require_saved_match(toml_safe(rebuilt[end].y[block.value_range]),
                             _saved_values(state["value"], "state $(block.operator_id)"),
                             "state value for $(block.operator_id)")
        if block.rate_range !== nothing
            state["rate_indices"] == collect(block.rate_range) ||
                error("saved rate indices differ for state $(block.operator_id)")
        end
    end

    (saved=saved, start_evaluation=start_evaluation, initial_rate_known=initial_rate_known, initial_rate_source=initial_rate.source, trajectory=rebuilt,
     dt=dt, durations=durations, start_time=start_time, maximum_scaled_residual=maximum_scaled_residual,
     max_scaled_residual_difference=max_scaled_residual_difference,
     max_rate_relative_difference=max_rate_relative_difference,
     trace_roots_matched=true)
end

function _require_new_result_path(output_dir::AbstractString)
    for name in ("result.toml", "solver_status.toml", "conserved_reevaluation.toml")
        isfile(joinpath(output_dir, name)) &&
            error("refusing to overwrite existing $(joinpath(output_dir, name)); inspect that run and choose a new --run-dir")
    end
end

"""Carry only solver protocol actually saved with a compatible trajectory."""
function preserve_saved_solver_protocol!(summary::AbstractDict,source::AbstractDict)
    for key in ("acceptance_tolerance","trajectory_numerical_tolerance")
        value=get(source,key,nothing)
        value isa Real && !(value isa Bool) && isfinite(value) && value>0 && (summary[key]=value)
    end
    for key in ("step_durations_s","original_requested_steps","original_window_end_time_s","full_window_status","step_error_tolerance")
        haskey(source,key) && (summary[key]=deepcopy(source[key]))
    end
    linear=get(source,"linear_solver",nothing)
    linear isa AbstractString && !isempty(strip(linear)) && (summary["linear_solver"]=String(linear))
    kind=String(get(source,"trajectory_origin_solver_kind",get(source,"kind","")))
    kind in ("implicit_euler","implicit_trajectory_checkpoint_resume","steady_plus_implicit_window") &&
        (summary["trajectory_origin_solver_kind"]=kind)
    summary
end

function re_evaluate_native_spatial_saved(candidate,config::AbstractString,saved_path::AbstractString,
                                         output_dir::AbstractString;tolerance::Real,semantic_compilation=nothing,
                                         evaluation_source_config=nothing,sheet_model_transform=nothing)
    _require_new_result_path(output_dir)
    source_config=evaluation_source_config===nothing ? config : String(evaluation_source_config)
    evaluation_only=evaluation_source_config!==nothing
    source_graph=source_config
    target_graph=semantic_compilation===nothing ? config : joinpath(output_dir,"compiled_candidate.toml")
    if evaluation_only
        source_raw=TOML.parsefile(source_config)
        source_candidate=if haskey(source_raw,"semantic_graph")
            source_dir=joinpath(output_dir,"evaluation_source_compilation")
            ispath(source_dir) && error("evaluation source compilation output already exists")
            mkpath(source_dir)
            source_compilation=FusionConceptStage01.load_semantic_candidate(source_config;
                run_dir=source_dir,sheet_model_transform)
            source_graph=joinpath(source_dir,"compiled_candidate.toml")
            source_compilation.candidate
        else
            load_candidate(source_config)
        end
        native_evaluation_graph_equal(source_candidate,candidate) || error("evaluation-only replay changes the physical candidate graph")
        isfile(source_graph) && isfile(target_graph) || error("evaluation-only physical graph artifact is missing")
    end
    restored=load_saved_trajectory(candidate,source_config,saved_path;tolerance)
    saved_initial=get(restored.saved,"solver",Dict{String,Any}())
    account=native_spatial_account_for_trajectory(candidate,restored.start_evaluation,restored.trajectory;
        saved_steps=restored.saved["implicit_trajectory"],
        saved_boundary_report=get(get(restored.saved,"native_spatial_account",Dict()),"energy_boundary_account",nothing),
        saved_derived_report=get(get(restored.saved,"native_spatial_account",Dict()),"derived_energy_inventories",nothing),
        saved_derived_balance_report=get(get(restored.saved,"native_spatial_account",Dict()),"derived_energy_balances",nothing),
        saved_component_report=get(get(restored.saved,"native_spatial_account",Dict()),"component_energy_account",nothing),
        include_initial=restored.initial_rate_known && haskey(saved_initial,"trajectory_initial_state"),
        stability_tolerance=Float64(get(saved_initial,"trajectory_numerical_tolerance",tolerance)),
        allow_evaluation_basis_change=evaluation_only)
    metadata=Dict{String,Any}("source_saved_result"=>abspath(saved_path),"candidate_id"=>candidate.id,
        "accepted_steps_rebuilt"=>length(restored.trajectory),"dt_s"=>restored.dt,
        "start_time_s"=>restored.start_time,"end_time_s"=>restored.trajectory[end].time,
        "maximum_reconstructed_scaled_residual"=>restored.maximum_scaled_residual,
        "maximum_scaled_residual_reconstruction_difference"=>restored.max_scaled_residual_difference,
        "maximum_rate_reconstruction_relative_difference"=>restored.max_rate_relative_difference,
        "trace_roots_matched"=>restored.trace_roots_matched,"new_trajectory_steps"=>0,
        "method"=>"reconstruct saved state/rate/time and verify native spatial source, geometry and face traces")
    if evaluation_only
        metadata["evaluation_only_source_config"]=abspath(source_config)
        metadata["evaluation_only_target_config"]=abspath(config)
        metadata["evaluation_only_physical_graph_verified"]=true
        metadata["evaluation_only_source_physical_graph"]=abspath(source_graph)
        metadata["evaluation_only_target_physical_graph"]=abspath(target_graph)
    end
    solve_summary=Dict{String,Any}("kind"=>"saved_native_spatial_reevaluation","status"=>"converged",
        "dt_s"=>restored.dt,"requested_steps"=>length(restored.trajectory),"completed_steps"=>length(restored.trajectory),
        "iterations_by_step"=>[step.iterations for step in restored.trajectory],
        "scaled_residual_norm_by_step"=>[step.residual_norm for step in restored.trajectory],"source_saved_result"=>abspath(saved_path),
        "process_id"=>getpid(),
        "trajectory_initial_rate_known"=>restored.initial_rate_known)
    preserve_saved_solver_protocol!(solve_summary,saved_initial)
    if restored.initial_rate_known
        solve_summary["trajectory_initial_state"]=copy(restored.start_evaluation.y)
        solve_summary["trajectory_initial_rate"]=copy(restored.start_evaluation.ydot)
        solve_summary["trajectory_initial_time_s"]=restored.start_time
    end
    path=save_result(joinpath(output_dir,"result.toml"),config,candidate,restored.trajectory[end].evaluation;
        solve_summary,trajectory=restored.trajectory,motion_updates=[Dict{String,Any}() for _ in restored.trajectory],
        saved_trajectory_reevaluation=metadata,native_spatial_account=account,
        semantic_compilation=(semantic_compilation===nothing ? nothing : semantic_compilation.report))
    println("offline native spatial account: ",account["status"],"; full evaluation=",account["full_evaluation"],"; new steps=0; ",path)
    (account=account,restored=restored,path=path)
end

"""Refine explicit semantic balance rates at an unchanged physical state.

No acceptance scale or tolerance is relaxed. The resulting full residual is
checked against the original row-scaling rule before it can be used.
"""
function refine_semantic_explicit_initial_rate(compilation::FusionConceptStage01.SemanticCompilation,
        original::Evaluation; tolerance::Real)
    index=original.state_index
    index.differential_count==index.unknown_count || error("initial-rate refinement requires all-differential states")
    rate=copy(original.ydot);changes=Dict{String,Any}[];seen=Set{Int}()
    candidate=compilation.candidate
    plan=build_execution_plan(candidate)
    for (sid,row) in compilation.source_map["stores"]
        haskey(row,"residual_equation") && haskey(row,"state_operator") || error("store lacks explicit balance mapping")
        opid=String(row["state_operator"]);eqid=String(row["residual_equation"])
        block=only(filter(b->b.operator_id==opid,index.blocks))
        block.rate_range!==nothing || error("initial-rate refinement requires differential rates")
        equation=candidate.operators[eqid];lead=get(equation.ast,"start",nothing)
        lead isa ASTNode && lead.op==:scale && lead.args==["\$rate"] && lead.factor==1.0 ||
            error("balance does not expose the expected unit-coefficient derivative")
        rate_source=plan.incoming[(eqid,"rate")]
        rate_source.operator==opid && rate_source.port=="rate" &&
            count(==("\$rate"),Iterators.flatten(n.args for n in values(equation.ast)))==1 ||
            error("balance derivative is not the single rate edge from its store")
        for port in keys(equation.inputs)
            port=="rate" && continue
            source=plan.incoming[(eqid,port)]
            (candidate.operators[source.operator].kind!=:state || source.port!="rate") &&
                all(dep->dep[2]!="rate",FusionConceptStage01.IR.operator_state_sources(candidate,plan,source.operator)) ||
                error("explicit rate refinement requires rate-independent balance contributions")
        end
        rate_unit=candidate.operators[opid].outputs["rate"].type.physical.unit
        residual_unit=equation.outputs["residual"].type.physical.unit
        to_rate=FusionConceptStage01.Types.unit_conversion_factor(residual_unit,rate_unit)
        residual=original.residual_by_equation[eqid]
        residual_components=residual isa Real ? [Float64(residual)] : Float64.(vec(residual))
        length(residual_components)==length(block.rate_range) && all(isfinite,residual_components) ||
            error("initial balance residual is not finite or does not match the rate shape")
        for (component,(i,value)) in enumerate(zip(block.rate_range,residual_components))
            i in seen && error("two stores share an initial-rate component")
            push!(seen,i)
            before=rate[i];rate[i]-=to_rate*value
            push!(changes,Dict("store"=>sid,"equation"=>eqid,"component"=>component,"old_rate"=>before,
                "refined_rate"=>rate[i],"old_residual"=>value))
        end
    end
    length(seen)==index.differential_count || error("initial-rate refinement does not cover all differential components")
    corrected=FusionConceptStage01.IR.with_evaluation_inputs(compilation.candidate,original) do
        assemble_residual(compilation.candidate,rate,original.y,original.time)
    end
    rows=FusionConceptStage01.Solvers.residual_row_scales(compilation.candidate,corrected)
    norm=maximum(abs.(corrected.residual)./rows;init=0.0)
    isfinite(norm) && norm<=tolerance || error("refined rates fail the original scaled residual tolerance")
    (evaluation=corrected,rate=rate,changes=changes,scaled_residual_norm=norm)
end

"""Refine initial rates on the original residual, including derived DAE constraints.

The existing explicit balance method remains the fast path. If a derived or
implicit relation is present, use the existing coupled initializer and accept
only an unchanged initial state and the original scaled residual tolerance.
"""
function refine_semantic_initial_rate(compilation::FusionConceptStage01.SemanticCompilation,
                                      original::Evaluation; tolerance::Real)
    try
        result=refine_semantic_explicit_initial_rate(compilation,original;tolerance)
        return merge(result,(method="explicit_semantic_balances",))
    catch explicit_error
        explicit_error isa Union{ErrorException,ArgumentError,DimensionMismatch} || rethrow()
        candidate=compilation.candidate;plan=build_execution_plan(candidate)
        consistent=FusionConceptStage01.IR.with_evaluation_inputs(candidate,original) do
            FusionConceptStage01.Solvers.consistent_initialize(candidate,plan;
                y0=original.y,ydot0=original.ydot,time=original.time,tolerance)
        end
        consistent.status==:converged || error("consistent DAE initialization failed after explicit refinement: "*
            string(consistent.failure)*"; explicit reason: "*sprint(showerror,explicit_error))
        consistent.y==original.y || error("consistent DAE rate refinement changed an initial state")
        corrected=FusionConceptStage01.IR.with_evaluation_inputs(candidate,original) do
            assemble_residual(candidate,consistent.rates,original.y,original.time;plan)
        end
        rows=FusionConceptStage01.Solvers.residual_row_scales(candidate,corrected;plan)
        norm=maximum(abs.(corrected.residual)./rows;init=0.0)
        isfinite(norm) && norm<=tolerance || error("consistent DAE rates fail the original scaled residual tolerance")
        changes=Dict{String,Any}[]
        for block in original.state_index.blocks
            block.rate_range===nothing && continue
            for (component,i) in enumerate(block.rate_range)
                push!(changes,Dict("state_operator"=>block.operator_id,"component"=>component,
                    "old_rate"=>original.ydot[i],"refined_rate"=>consistent.rates[i]))
            end
        end
        return (evaluation=corrected,rate=consistent.rates,changes=changes,scaled_residual_norm=norm,
                method="consistent_DAE_with_differentiated_constraints")
    end
end

"""Recheck a conserved semantic account from the actual saved initial rate and accepted steps."""
function re_evaluate_conserved_saved(compilation::FusionConceptStage01.SemanticCompilation,
                                   config::AbstractString,saved_path::AbstractString,
                                   output_dir::AbstractString; tolerance::Real, reference_path=nothing,
                                   evaluation_source_config=nothing, refine_initial_rate::Bool=false)
    _require_new_result_path(output_dir)
    source_config=evaluation_source_config===nothing ? config : String(evaluation_source_config)
    if evaluation_source_config!==nothing
        source_compilation=FusionConceptStage01.load_semantic_candidate(source_config)
        native_evaluation_graph_equal(source_compilation.candidate,compilation.candidate) ||
            error("evaluation-only semantic replay changes the physical candidate graph")
    end
    restored=load_saved_trajectory(compilation.candidate,source_config,saved_path;tolerance)
    construction=get(restored.saved,"construction",nothing)
    initial=copy(restored.start_evaluation.y)
    actual_rate=copy(restored.start_evaluation.ydot)
    if !restored.initial_rate_known && construction isa AbstractDict && haskey(construction,"initial_state") && haskey(construction,"initial_rate")
        fallback=_saved_values(construction["initial_state"],"construction initial state")
        _require_saved_match(fallback,initial,"actual trajectory initial state")
        actual_rate=_saved_values(construction["initial_rate"],"construction initial rate")
    end
    length(actual_rate)==state_index(compilation.candidate).differential_count || error("saved initial rate dimension differs from candidate")
    start=assemble_residual(compilation.candidate,actual_rate,initial,restored.start_time)
    refined_rates=Dict{String,Any}[]
    if refine_initial_rate
        restored.initial_rate_known || error("initial-rate refinement requires recorded rate provenance")
        refined=refine_semantic_initial_rate(compilation,start;tolerance)
        actual_rate=refined.rate;start=refined.evaluation;refined_rates=refined.changes
    end
    start_scale=FusionConceptStage01.Solvers.residual_row_scales(compilation.candidate,start)
    initial_norm=maximum(abs.(start.residual)./start_scale;init=0.0)
    isfinite(initial_norm) && initial_norm<=tolerance || error("saved consistent initial residual exceeds tolerance")
    report=FusionConceptStage01.Accounting.semantic_conserved_report(compilation,start,restored.trajectory;initial_rate_known=restored.initial_rate_known)
    if reference_path !== nothing
        isfile(reference_path) || error("optional semantic reference file does not exist: $reference_path")
        FusionConceptStage01.Accounting.semantic_apply_compatible_reference!(report,compilation,start,restored.trajectory,TOML.parsefile(reference_path))
    end
    metadata=Dict{String,Any}("source_saved_result"=>abspath(saved_path),
        "accepted_steps_rebuilt"=>length(restored.trajectory),"new_trajectory_steps"=>0,
        "dt_s"=>restored.dt,"start_time_s"=>restored.start_time,"end_time_s"=>restored.trajectory[end].time,
        "trace_roots_matched"=>restored.trace_roots_matched,
        "initial_rate_source"=>restored.initial_rate_source,
        "initial_rate_known"=>restored.initial_rate_known,
        "initial_scaled_residual"=>initial_norm,
        "maximum_reconstructed_scaled_residual"=>restored.maximum_scaled_residual,
        "maximum_scaled_residual_reconstruction_difference"=>restored.max_scaled_residual_difference,
        "maximum_rate_reconstruction_relative_difference"=>restored.max_rate_relative_difference,
        "method"=>"reconstruct saved states and rates, then evaluate declared local balances")
    if refine_initial_rate
        metadata["initial_rate_source"]="refined from recorded rate against the original semantic balances"
        metadata["initial_rate_refinement"]=refined_rates
        metadata["initial_state_changed"]=false
        metadata["initial_rate_refinement_scope"]="original scaled residual and DAE consistency at unchanged initial state; saved accepted steps remain unchanged"
    end
    if evaluation_source_config!==nothing
        metadata["evaluation_only_source_config"]=abspath(source_config)
        metadata["evaluation_only_target_config"]=abspath(config)
        metadata["evaluation_only_physical_graph_verified"]=true
    end
    mkpath(output_dir)
    output=joinpath(output_dir,"conserved_reevaluation.toml")
    open(output,"w") do io
        TOML.print(io,toml_safe(Dict("saved_trajectory_reevaluation"=>metadata,"semantic_reference"=>report)))
    end
    source_solver=get(restored.saved,"solver",Dict())
    solve_summary=Dict{String,Any}("kind"=>"saved_semantic_trajectory_reevaluation","status"=>"converged",
        "dt_s"=>restored.dt,"requested_steps"=>length(restored.trajectory),"completed_steps"=>length(restored.trajectory),
        "iterations_by_step"=>[step.iterations for step in restored.trajectory],
        "scaled_residual_norm_by_step"=>[step.residual_norm for step in restored.trajectory],
        "trajectory_initial_rate_known"=>restored.initial_rate_known,"source_saved_result"=>abspath(saved_path),"process_id"=>getpid())
    preserve_saved_solver_protocol!(solve_summary,source_solver)
    if restored.initial_rate_known
        solve_summary["trajectory_initial_state"]=copy(start.y);solve_summary["trajectory_initial_rate"]=copy(start.ydot)
        solve_summary["trajectory_initial_time_s"]=restored.start_time
    end
    full_output=save_result(joinpath(output_dir,"result.toml"),config,compilation.candidate,restored.trajectory[end].evaluation;
        solve_summary,trajectory=restored.trajectory,motion_updates=[Dict{String,Any}() for _ in restored.trajectory],
        saved_trajectory_reevaluation=metadata,semantic_compilation=compilation.report,semantic_reference=report)
    println("saved conserved account: ",report["status"],", declared objective result=",report["result_status"],
        ", operating regime=",get(report["system_energy"],"operating_regime","unverified"),
            ", rebuilt steps=",length(restored.trajectory),", new steps=0; ",output)
    report["status"]=="computed" || error("saved conserved account is incomplete; report preserved")
    (report=report,restored=restored,path=full_output,compatibility_path=output)
end

"""Rebuild a provable accepted prefix of an interrupted implicit run.

Current failure records retain every accepted state and physical trace. Older
records containing only endpoints establish a prefix only for exactly one
step. No new step is solved; the ordinary loader consumes the rebuilt result.
"""
function rebuild_interrupted_single_prefix(candidate, config::AbstractString,
                                            status_path::AbstractString, output_dir::AbstractString;
                                            tolerance::Real)
    raw=TOML.parsefile(status_path);solver=get(raw,"solver",nothing)
    solver isa AbstractDict || error("interrupted result has no solver record")
    required_balance=native_requires_balance_prefix(candidate)
    function reject_fallback(records)
        if Int(get(solver,"input_snapshot_version",0))==1
            input_ids=[id for (id,op) in candidate.operators if op.kind==:input_data]
            for (i,item) in enumerate(records)
                traces=get(item,"operator_traces",Dict())
                all(id->haskey(traces,id) && haskey(traces[id],"input_values"),input_ids) ||
                    error("interrupted step $i is missing its required input snapshot")
            end
        end
        required_balance || return
        for (i,item) in enumerate(records), event in get(item,"solver_trace",[])
            get(event,"event","")=="search_refinement_fallback" &&
                error("interrupted step $i has a balance refinement fallback and is not a verified resumable prefix")
        end
    end
    if get(solver,"kind","")=="implicit_trajectory_checkpoint_resume"
        source=String(get(solver,"source_checkpoint_result",""))
        isfile(source) || error("interrupted continuation source checkpoint is missing")
        original=load_saved_trajectory(candidate,config,source;tolerance)
        count=Int(get(solver,"completed_suffix_steps",0));saved_steps=get(raw,"accepted_suffix_trajectory",nothing)
        get(solver,"status","")!="converged" && count>0 && saved_steps isa AbstractVector && length(saved_steps)==count ||
            error("interrupted continuation has no complete accepted suffix record")
        reject_fallback(saved_steps)
        length(original.trajectory)==Int(solver["accepted_prefix_steps"]) || error("interrupted source prefix length differs")
        dt=Float64(solver["dt_s"]);isfinite(dt) && dt>0 || error("interrupted continuation time step is invalid")
        index=state_index(candidate);plan=build_execution_plan(candidate)
        previous=copy(original.trajectory[end].y);previous_evaluation=original.trajectory[end].evaluation;start=original.trajectory[end].time
        suffix=LawSolveResult[]
        for (k,item) in enumerate(saved_steps)
            # The solver advances by repeated t += dt. Verify the intended
            # phase, then reassemble at the actual saved binary time; replacing
            # it with start+k*dt can perturb time-dependent physical traces.
            time=Float64(item["time_s"])
            _saved_match(time,start+k*dt) || error("interrupted suffix time differs")
            state=Float64.(item["y"]);length(state)==index.unknown_count || error("interrupted suffix state dimension differs")
            rates=FusionConceptStage01.Solvers.backward_euler_rate(index,state,previous,dt)
            stored_rate=Float64.(item["ydot"])
            length(stored_rate)==length(rates) &&
                maximum(abs.(stored_rate.-rates)./max.(abs.(stored_rate),abs.(rates),1.0);init=0.0)<=1e-10 ||
                error("interrupted suffix rate differs from its state increment")
            evaluation=with_actual_temporal_step(candidate,dt) do
                assemble_residual(candidate,rates,state,time;plan)
            end
            base=with_actual_temporal_step(candidate,dt) do
                assemble_residual(candidate,zeros(index.differential_count),previous,time;plan,residual_trial=true)
            end
            scales=FusionConceptStage01.Solvers.residual_row_scales(candidate,base;plan)
            norm_value=maximum(abs.(evaluation.residual)./scales;init=0.0)
            recorded=Float64(item["scaled_residual_norm"])
            norm_value<=tolerance && abs(norm_value-recorded)<=tolerance || error("interrupted suffix residual is not accepted")
            stored_residual=Float64.(item["residual"])
            length(stored_residual)==length(evaluation.residual) &&
                maximum(abs.(stored_residual.-evaluation.residual)./scales;init=0.0)<=tolerance ||
                error("interrupted suffix residual differs from its stored residual")
            restored_step=LawSolveResult(:converged,state,rates,time,Int(item["iterations"]),norm_value,
                evaluation.residual,evaluation,nothing,NamedTuple[])
            if required_balance
                checked=with_actual_temporal_step(candidate,dt) do
                    native_required_prefix_check(candidate,previous_evaluation,restored_step)
                end
                checked.passed || error("interrupted step $k failed required balance: $(checked.reason)")
            end
            push!(suffix,restored_step)
            previous_evaluation=evaluation
            previous=state
        end
        _require_saved_match(toml_safe(previous),solver["last_accepted_state"],"interrupted continuation final accepted state")
        _saved_match(last(suffix).time,Float64(solver["last_accepted_time_s"])) || error("interrupted continuation final time differs")
        physical=native_full_saved_trace_compatibility([step.evaluation for step in suffix],saved_steps)
        get(physical,"status","")=="consistent" || error("interrupted suffix physical traces differ: $(get(physical,"issues",Any[]))")
        trajectory=vcat(original.trajectory,suffix);durations=vcat(original.durations,fill(dt,length(suffix)));source_solver=original.saved["solver"]
        original.initial_rate_known || error("interrupted continuation has no actual initial rate")
        summary=Dict{String,Any}("kind"=>"implicit_euler","status"=>"converged","dt_s"=>original.dt,
            "step_durations_s"=>durations,"requested_steps"=>length(trajectory),"completed_steps"=>length(trajectory),
            "iterations_by_step"=>[step.iterations for step in trajectory],
            "scaled_residual_norm_by_step"=>[step.residual_norm for step in trajectory],
            "linear_solver"=>String(solver["linear_solver"]),"process_id"=>Int(solver["resume_process_id"]),
            "acceptance_tolerance"=>Float64(get(source_solver,"acceptance_tolerance",tolerance)),
            "trajectory_numerical_tolerance"=>Float64(get(source_solver,"trajectory_numerical_tolerance",tolerance)),
            "trajectory_initial_state"=>copy(original.start_evaluation.y),
            "trajectory_initial_rate"=>copy(original.start_evaluation.ydot),
            "trajectory_initial_time_s"=>original.start_time,"trajectory_initial_rate_known"=>true,
            "source_interrupted_status"=>abspath(status_path),"source_checkpoint_result"=>abspath(source),
            "reconstructed_accepted_prefix_only"=>true,"new_trajectory_steps"=>0)
        haskey(source_solver,"original_requested_steps") && (summary["original_requested_steps"]=source_solver["original_requested_steps"])
        haskey(source_solver,"step_error_tolerance") && (summary["step_error_tolerance"]=source_solver["step_error_tolerance"])
        if haskey(source_solver,"original_window_end_time_s")
            summary["original_window_end_time_s"]=source_solver["original_window_end_time_s"]
        elseif haskey(source_solver,"original_requested_steps")
            summary["original_window_end_time_s"]=original.start_time+Int(source_solver["original_requested_steps"])*original.dt
        end
        previous=copy(original.start_evaluation.y);motions=Any[]
        for (step,step_dt) in zip(trajectory,durations)
            update=spatial_motion_update(candidate,index,previous,step.ydot,step_dt)
            push!(motions,update===nothing ? Dict{String,Any}() : Dict{String,Any}(
                "old_cell_measures"=>update.old_measures,"new_cell_measures"=>update.new_measures,
                "finite_difference_measure_rate"=>update.finite_measure_rate,"swept_measure_rate"=>update.swept_measure_rate,
                "face_sweep_rate"=>update.face_sweep_rate,"geometric_conservation_error"=>update.gcl_error))
            previous=step.y
        end
        mkpath(output_dir);path=joinpath(output_dir,"result.toml")
        save_result(path,config,candidate,trajectory[end].evaluation;solve_summary=summary,
            trajectory,motion_updates=motions,construction=get(original.saved,"construction",nothing))
        return path
    end
    count=Int(get(solver,"completed_steps",0))
    get(solver,"kind","") in ("implicit_euler","steady_plus_implicit_window") && get(solver,"status","")!="converged" && count>0 ||
        error("interrupted result does not prove an accepted implicit prefix")
    get(solver,"trajectory_initial_rate_known",false)===true || error("interrupted prefix has no actual initial rate")
    record_path=joinpath(dirname(dirname(abspath(status_path))),"record.json")
    source_config=if haskey(solver,"input_config")
        String(solver["input_config"])
    else
        isfile(record_path) || error("interrupted run's recorded input configuration is missing")
        record=read(record_path,String)
        matched=match(r"\"input_config\"\s*:\s*(\"(?:\\.|[^\"\\])*\")",record)
        matched===nothing && error("interrupted run has no recorded input configuration")
        String(TOML.parse("path = "*matched.captures[1])["path"])
    end
    _normalized_path(source_config)==_normalized_path(config) || error("interrupted run used a different physical configuration")
    initial=Float64.(solver["trajectory_initial_state"]);initial_rate=Float64.(solver["trajectory_initial_rate"])
    final=Float64.(haskey(raw,"last_accepted_state") ? raw["last_accepted_state"] : raw["state"]);dt=Float64(solver["dt_s"])
    start=Float64(solver["trajectory_initial_time_s"]);time=Float64(raw["time_s"])
    durations=Float64.(get(solver,"step_durations_s",fill(dt,count)))
    length(durations)==count && all(d->isfinite(d) && d>0,durations) ||
        error("interrupted prefix durations are invalid")
    isfinite(dt) && dt>0 && abs(time-(start+sum(durations)))<=64eps(max(abs(time),1.0)) ||
        error("interrupted accepted state time does not match its recorded prefix")
    index=state_index(candidate);length(initial)==length(final)==index.unknown_count || error("interrupted prefix state dimensions differ")
    length(initial_rate)==index.differential_count || error("interrupted prefix rate dimension differs")
    foreach(width->validate_temporal_step_contract(candidate,width),unique(durations))
    plan=build_execution_plan(candidate)
    assemble_residual(candidate,initial_rate,initial,start;plan)
    saved_steps=get(raw,"accepted_prefix_trajectory",nothing)
    if !(saved_steps isa AbstractVector && length(saved_steps)==count)
        count==1 || error("interrupted record does not retain every accepted prefix state and trace")
        saved_steps=nothing
    end
    saved_steps===nothing || reject_fallback(saved_steps)
    trajectory=LawSolveResult[];motions=Dict{String,Any}[];previous=initial
    previous_evaluation=required_balance ? assemble_residual(candidate,initial_rate,initial,start;plan) : nothing
    grid_time=start
    for (k,step_dt) in enumerate(durations)
        item=saved_steps===nothing ? nothing : saved_steps[k]
        state=item===nothing ? final : Float64.(item["y"])
        grid_time+=step_dt
        step_time=item===nothing ? grid_time : Float64(item["time_s"])
        abs(step_time-grid_time)<=64eps(max(abs(grid_time),1.0)) ||
            error("interrupted step time differs from its recorded prefix")
        rates=FusionConceptStage01.Solvers.backward_euler_rate(index,state,previous,step_dt)
        if item!==nothing
            stored_rate=Float64.(item["ydot"])
            length(stored_rate)==length(rates) &&
                maximum(abs.(stored_rate.-rates)./max.(abs.(stored_rate),abs.(rates),1.0);init=0.0)<=1e-10 ||
                error("interrupted step rate differs from its actual state increment")
        end
        evaluation=assemble_residual(candidate,rates,state,step_time;plan)
        base=assemble_residual(candidate,zeros(index.differential_count),previous,step_time;plan,residual_trial=true)
        scales=FusionConceptStage01.Solvers.residual_row_scales(candidate,base;plan)
        norm_value=maximum(abs.(evaluation.residual)./scales;init=0.0)
        recorded=Float64(solver["scaled_residual_norm_by_step"][k])
        abs(norm_value-recorded)<=tolerance && norm_value<=tolerance ||
            error("interrupted accepted step does not reconstruct its recorded original residual")
        if item!==nothing
            stored_residual=Float64.(item["residual"])
            length(stored_residual)==length(evaluation.residual) &&
                maximum(abs.(stored_residual.-evaluation.residual)./scales;init=0.0)<=tolerance ||
                error("interrupted accepted step residual differs from its stored physical residual")
        end
        iteration=Int(solver["iterations_by_step"][k])
        result=LawSolveResult(:converged,state,rates,step_time,iteration,norm_value,
                              evaluation.residual,evaluation,nothing,NamedTuple[])
        if required_balance
            checked=native_required_prefix_check(candidate,previous_evaluation,result)
            checked.passed || error("interrupted step $k failed required balance: $(checked.reason)")
            previous_evaluation=evaluation
        end
        push!(trajectory,result)
        update=spatial_motion_update(candidate,index,previous,rates,step_dt)
        push!(motions,update===nothing ? Dict{String,Any}() : Dict{String,Any}(
            "old_cell_measures"=>update.old_measures,"new_cell_measures"=>update.new_measures,
            "finite_difference_measure_rate"=>update.finite_measure_rate,"swept_measure_rate"=>update.swept_measure_rate,
            "face_sweep_rate"=>update.face_sweep_rate,"geometric_conservation_error"=>update.gcl_error))
        previous=state
    end
    _require_saved_match(toml_safe(previous),toml_safe(final),"interrupted last accepted state")
    if saved_steps!==nothing
        physical=native_full_saved_trace_compatibility([step.evaluation for step in trajectory],saved_steps)
        get(physical,"status","")=="consistent" || error("interrupted prefix physical traces differ: $(get(physical,"issues",Any[]))")
    end
    prefix_solver=Dict{String,Any}("kind"=>"implicit_euler","status"=>"converged",
        "dt_s"=>dt,"step_durations_s"=>durations,"requested_steps"=>count,"completed_steps"=>count,
        "iterations_by_step"=>[step.iterations for step in trajectory],
        "scaled_residual_norm_by_step"=>[step.residual_norm for step in trajectory],
        "linear_solver"=>String(solver["linear_solver"]),"process_id"=>Int(solver["process_id"]),
        "acceptance_tolerance"=>Float64(solver["acceptance_tolerance"]),
        "trajectory_numerical_tolerance"=>Float64(solver["trajectory_numerical_tolerance"]),
        "trajectory_initial_state"=>initial,"trajectory_initial_rate"=>initial_rate,
        "trajectory_initial_time_s"=>start,"trajectory_initial_rate_known"=>true,
        "source_interrupted_status"=>abspath(status_path),
        "reconstructed_accepted_prefix_only"=>true,"new_trajectory_steps"=>0)
    if haskey(solver,"original_window_end_time_s")
        prefix_solver["original_window_end_time_s"]=solver["original_window_end_time_s"]
    end
    if haskey(solver,"original_requested_steps") || !haskey(solver,"original_window_end_time_s")
        prefix_solver["original_requested_steps"]=get(solver,"original_requested_steps",solver["requested_steps"])
    end
    haskey(solver,"step_error_tolerance") && (prefix_solver["step_error_tolerance"]=solver["step_error_tolerance"])
    isfile(record_path) && (prefix_solver["source_record"]=record_path)
    resource=joinpath(dirname(abspath(status_path)),"initial_resource_check.toml")
    if isfile(resource)
        get(TOML.parsefile(resource),"status","")=="passed" || error("interrupted run's recorded initial resource check did not pass")
        prefix_solver["source_initial_resource_check"]=resource
    end
    mkpath(output_dir);path=joinpath(output_dir,"result.toml")
    save_result(path,config,candidate,trajectory[end].evaluation;solve_summary=prefix_solver,
                trajectory=trajectory,motion_updates=motions,construction=get(raw,"construction",nothing))
    path
end

function resume_saved_trajectory(candidate, config::AbstractString, saved_path::AbstractString,
                                 output_dir::AbstractString,
                                 suffix_steps::Integer; tolerance::Real,
                                 max_iterations::Integer, resume_dt=nothing, search_initial_failure=nothing,
                                 linear_solver::Symbol=:dense_reference,semantic_compilation=nothing,
                                 resource_contract_path=nothing)
    suffix_steps > 0 || error("--steps must be positive for --resume-trajectory")
    isfinite(tolerance) && tolerance > 0 || error("--tol must be finite and positive")
    max_iterations > 0 || error("--max-iterations must be positive")
    _require_new_result_path(output_dir)
    started_ns = time_ns()
    checkpoint=abspath(saved_path)
    raw_checkpoint=TOML.parsefile(checkpoint)
    if !haskey(raw_checkpoint,"run") && haskey(raw_checkpoint,"solver")
        checkpoint=rebuild_interrupted_single_prefix(candidate,config,checkpoint,
            joinpath(output_dir,"accepted_prefix");tolerance)
    end
    restored = load_saved_trajectory(candidate, config, checkpoint; tolerance)
    prefix_solver = restored.saved["solver"]
    step_error_tolerance=get(prefix_solver,"step_error_tolerance",nothing)
    declared_steps=haskey(prefix_solver,"original_requested_steps") ? Int(prefix_solver["original_requested_steps"]) : nothing
    suffix_dt=resume_dt===nothing ? restored.dt : Float64(resume_dt)
    isfinite(suffix_dt) && suffix_dt>0 || error("resume step must be finite and positive")
    window_end=haskey(prefix_solver,"original_window_end_time_s") ? Float64(prefix_solver["original_window_end_time_s"]) :
        declared_steps===nothing ? nothing : restored.start_time+declared_steps*restored.dt
    window_end===nothing || restored.trajectory[end].time+suffix_steps*suffix_dt<=window_end+64eps(max(abs(window_end),1.0)) ||
        error("continuation would exceed the originally declared trajectory window")
    prefix_linear_solver = Symbol(get(prefix_solver, "linear_solver", "dense_reference"))
    prefix_linear_solver == linear_solver ||
        error("trajectory checkpoint linear solver differs from the requested continuation method")
    retained_graph = semantic_compilation isa FusionConceptStage01.IR.SemanticGraphCompilation
    if retained_graph && resource_contract_path!==nothing
        native_requires_balance_prefix(candidate) || error("native continuation has no declared frozen resource contract")
        contract=TOML.parsefile(resource_contract_path)
        task=FusionConceptStage01.IR.native_system_energy_contract(candidate)
        task["fixed_resource_contract"]==contract && contract["status"]=="frozen_before_new_evaluations" &&
            task["reference_evaluation_settings"]==reference_system_task(contract) &&
            suffix_dt==restored.dt==contract["dt_s"] && declared_steps==contract["steps"] &&
            get(prefix_solver,"acceptance_tolerance",nothing)==tolerance==contract["tolerance"] &&
            get(prefix_solver,"trajectory_numerical_tolerance",nothing)==tolerance==contract["trajectory_tolerance"] &&
            String(linear_solver)==contract["linear_solver"] || error("native continuation differs from its frozen protocol")
        snapshot=FusionConceptStage01.Accounting.native_initial_inventory_snapshot(candidate,restored.start_evaluation)
        check=shared_initial_resource_check(snapshot,contract;identity_projection=get(task,"resource_identity_projection",nothing))
        mkpath(output_dir)
        open(joinpath(output_dir,"initial_resource_check.toml"),"w") do io
            TOML.print(io,merge(check,Dict("initial_inventory_snapshot"=>snapshot)))
        end
        check["status"]=="passed" || error("reconstructed initial resources do not meet the frozen contract")
    end
    source_pid = Int(get(prefix_solver, "process_id", 0))
    source_pid > 0 || error("checkpoint result lacks a recorded source process id")
    source_pid != getpid() || error("trajectory checkpoint must be continued by a different Julia process")

    search_guess=nothing
    if search_initial_failure!==nothing
        failure=TOML.parsefile(abspath(search_initial_failure))["solver"]
        get(failure,"kind","")=="implicit_trajectory_checkpoint_resume" || error("search guess must come from a failed continuation")
        get(failure,"status","") in ("iteration_limit","line_search_failed","balance_check_failed") || error("search guess is not a failed step")
        abspath(String(failure["source_checkpoint_result"]))==checkpoint || error("search guess source checkpoint differs")
        Int(failure["completed_suffix_steps"])==0 || error("search guess must follow the same accepted prefix")
        Float64(failure["dt_s"])==suffix_dt || error("search guess step differs")
        Float64(failure["last_accepted_time_s"])==restored.trajectory[end].time || error("search guess start time differs")
        Float64(failure["failed_step_time_s"])==restored.trajectory[end].time+suffix_dt || error("search guess target time differs")
        Float64.(failure["last_accepted_state"])==restored.trajectory[end].y || error("search guess previous state differs")
        search_guess=Float64.(failure["failed_step_state"])
    end

    suffix_started_ns = time_ns()
    refinement=(semantic_compilation===nothing || retained_graph) && native_requires_balance_prefix(candidate) ?
        (previous,current)->native_balance_search_refined(candidate,previous,current) : nothing
    if refinement!==nothing
        for (i,item) in enumerate(get(restored.saved,"implicit_trajectory",[])), event in get(item,"solver_trace",[])
            get(event,"event","")=="search_refinement_fallback" &&
                error("saved step $i has a balance refinement fallback and is not a verified resumable prefix")
        end
    end
    function record_suffix(history,current,current_time)
        mkpath(output_dir)
        progress=Dict{String,Any}("kind"=>"implicit_trajectory_checkpoint_resume","status"=>"accepted_prefix","input_snapshot_version"=>1,
            "source_checkpoint_result"=>abspath(checkpoint),"resume_process_id"=>getpid(),
            "accepted_prefix_steps"=>length(restored.trajectory),"requested_suffix_steps"=>suffix_steps,
            "completed_suffix_steps"=>length(history),"dt_s"=>suffix_dt,"linear_solver"=>String(linear_solver),
            "last_accepted_state"=>current,"last_accepted_time_s"=>current_time)
        search_initial_failure===nothing || (progress["search_guess_source"]=abspath(search_initial_failure))
        # Never replace an already published prefix: force replacement can
        # remove the previous checkpoint before rename on Windows.
        path=joinpath(output_dir,"accepted_suffix_"*lpad(string(length(history)),6,'0')*".toml")
        ispath(path) && error("accepted suffix checkpoint already exists")
        temporary=path*".tmp"
        open(temporary,"w") do io
            TOML.print(io,toml_safe(Dict("solver"=>progress,"accepted_suffix_trajectory"=>accepted_step_records(history))))
        end
        mv(temporary,path)
    end
    function record_suffix_linearization(step,step_time,J,z,r,work,rows,previous,columns,basis)
        save_implicit_step_linearization(output_dir,step,step_time,J,z,r,work,rows,previous,columns,basis;suffix=true)
    end
    suffix = with_actual_temporal_step(candidate,suffix_dt) do
        solve_trajectory(candidate; adaptive=false, y0=restored.trajectory[end].y,
            start_time=restored.trajectory[end].time, dt=suffix_dt, steps=suffix_steps,
            tolerance, max_iterations, linear_solver,step_error_tolerance,search_refinement=refinement,
            initial_evaluation=restored.trajectory[end].evaluation,on_accepted_step=record_suffix,
            first_step_guess=search_guess,
            check_accepted_step=refinement===nothing ? nothing : (previous,step)->native_required_prefix_check(candidate,previous,step),
            on_step_linearization=refinement===nothing ? nothing : record_suffix_linearization)
    end
    suffix_elapsed_s = (time_ns()-suffix_started_ns)/1e9
    source = abspath(checkpoint)
    if suffix.status != :converged
        failed_step = suffix.trajectory[end]
        failed_rate=failed_implicit_step_rate(state_index(candidate),failed_step.y,suffix.final_state,suffix_dt)
        output_dir_abs = abspath(output_dir)
        mkpath(output_dir_abs)
        summary = Dict{String,Any}(
            "kind"=>"implicit_trajectory_checkpoint_resume", "status"=>String(suffix.status),"input_snapshot_version"=>1,
            "source_checkpoint_result"=>source, "source_process_id"=>source_pid,
            "resume_process_id"=>getpid(), "accepted_prefix_steps"=>length(restored.trajectory),
            "requested_suffix_steps"=>Int(suffix_steps),
            "completed_suffix_steps"=>count(step -> step.status == :converged, suffix.trajectory),
            "dt_s"=>suffix_dt, "linear_solver"=>String(linear_solver),
            "suffix_solve_elapsed_s"=>suffix_elapsed_s,
            "failure"=>something(suffix.failure, ""),
            "failed_step_time_s"=>failed_step.time,
            "failed_step_status"=>String(failed_step.status),
            "failed_step_residual_norm"=>failed_step.residual_norm,
            "failed_step_residual"=>failed_step.residual,
                "failed_step_state"=>failed_step.y,
                "failed_step_rate"=>failed_rate,
                "failed_step_rate_source"=>"backward-Euler difference between actual failed and last accepted states",
                "solver_reported_failed_step_rate"=>failed_step.ydot,
                "failed_step_trace"=>failed_step.trace,
            "last_accepted_state"=>suffix.final_state,
            "last_accepted_time_s"=>suffix.final_time)
        search_initial_failure===nothing || (summary["search_guess_source"]=abspath(search_initial_failure))
        open(joinpath(output_dir_abs, "solver_status.toml"), "w") do io
            TOML.print(io, toml_safe(Dict("solver"=>summary,
                "accepted_suffix_trajectory"=>accepted_step_records(suffix.trajectory))))
        end
        println("trajectory checkpoint continuation failed: status=", suffix.status,
                " accepted prefix=", length(restored.trajectory),
                " completed suffix=", summary["completed_suffix_steps"],
                "; failure saved to ", joinpath(output_dir_abs, "solver_status.toml"))
        return (status=suffix.status, path=joinpath(output_dir_abs, "solver_status.toml"),
                restored=restored, suffix=suffix)
    end

    trajectory = vcat(restored.trajectory, suffix.trajectory)
    durations=vcat(restored.durations,fill(suffix_dt,length(suffix.trajectory)))
    saved_initial=get(restored.saved,"solver",Dict{String,Any}())
    saved_native_account=get(restored.saved,"native_spatial_account",nothing)
    # Persist the actual converged trajectory before the potentially longer
    # full-window assessment. This is the existing resume path's ordinary
    # checkpoint, not a second solver or an acceptance result.
    prefix_tolerance=Float64(get(saved_initial,"trajectory_numerical_tolerance",tolerance))
    _saved_match(prefix_tolerance,tolerance) || error("checkpoint and suffix numerical tolerances differ")
    index=state_index(candidate);previous=copy(restored.start_evaluation.y);motion_updates=Any[]
    for (step,step_dt) in zip(trajectory,durations)
        update=spatial_motion_update(candidate,index,previous,step.ydot,step_dt)
        push!(motion_updates,update===nothing ? Dict{String,Any}() : Dict{String,Any}(
            "old_cell_measures"=>update.old_measures,"new_cell_measures"=>update.new_measures,
            "finite_difference_measure_rate"=>update.finite_measure_rate,"swept_measure_rate"=>update.swept_measure_rate,
            "face_sweep_rate"=>update.face_sweep_rate,"geometric_conservation_error"=>update.gcl_error))
        previous=step.y
    end
    checkpoint_summary=Dict{String,Any}("kind"=>"implicit_euler","status"=>"converged",
        "dt_s"=>restored.dt,"step_durations_s"=>durations,"requested_steps"=>length(trajectory),"completed_steps"=>length(trajectory),
        "iterations_by_step"=>[step.iterations for step in trajectory],
        "scaled_residual_norm_by_step"=>[step.residual_norm for step in trajectory],
        "linear_solver"=>String(linear_solver),"process_id"=>getpid(),
        "acceptance_tolerance"=>Float64(get(saved_initial,"acceptance_tolerance",tolerance)),
        "trajectory_numerical_tolerance"=>prefix_tolerance,"trajectory_initial_rate_known"=>restored.initial_rate_known,
        "trajectory_initial_state"=>copy(restored.start_evaluation.y),
        "trajectory_initial_time_s"=>restored.start_time,"source_checkpoint_result"=>source,
        "scope"=>"accepted trajectory checkpoint before full assessment; no acceptance result")
    search_initial_failure===nothing || (checkpoint_summary["search_guess_source"]=abspath(search_initial_failure))
    declared_steps===nothing || (checkpoint_summary["original_requested_steps"]=declared_steps)
    step_error_tolerance===nothing || (checkpoint_summary["step_error_tolerance"]=step_error_tolerance)
    if window_end!==nothing
        checkpoint_summary["original_window_end_time_s"]=window_end
        checkpoint_summary["full_window_status"]=_saved_match(trajectory[end].time,window_end) ? "pending_assessment" : "incomplete"
    end
    restored.initial_rate_known && (checkpoint_summary["trajectory_initial_rate"]=copy(restored.start_evaluation.ydot))
    save_result(joinpath(output_dir,"accepted_prefix","result.toml"),config,candidate,trajectory[end].evaluation;
        solve_summary=checkpoint_summary,trajectory,motion_updates,construction=get(restored.saved,"construction",nothing))
    if window_end!==nothing && !_saved_match(trajectory[end].time,window_end)
        println("accepted prefix ",length(trajectory)," steps through ",trajectory[end].time,
                " s; full-window evaluation deferred until ",window_end," s")
        return (status=:prefix_accepted,path=joinpath(output_dir,"accepted_prefix","result.toml"),
                restored=restored,suffix=suffix)
    end
    has_native_spatial=any(op.kind==:equation && any(node.op==:spatial_balance for node in values(op.ast)) for op in values(candidate.operators))
    native_account=has_native_spatial ? native_spatial_account_for_trajectory(candidate,restored.start_evaluation,trajectory;
        saved_steps=restored.saved["implicit_trajectory"],
        saved_boundary_report=get(get(restored.saved,"native_spatial_account",Dict()),"energy_boundary_account",nothing),
        saved_derived_report=get(get(restored.saved,"native_spatial_account",Dict()),"derived_energy_inventories",nothing),
        saved_derived_balance_report=get(get(restored.saved,"native_spatial_account",Dict()),"derived_energy_balances",nothing),
        saved_component_report=get(get(restored.saved,"native_spatial_account",Dict()),"component_energy_account",nothing),
        # A reconstructed but physically verified prefix may legitimately
        # have no prior accounting report. Rebuild its accounts from its full
        # saved physical traces instead of requiring a report that never existed.
        allow_evaluation_basis_change=(saved_native_account===nothing),
        include_initial=restored.initial_rate_known && haskey(saved_initial,"trajectory_initial_state"),
        stability_tolerance=Float64(get(saved_initial,"trajectory_numerical_tolerance",tolerance))) : nothing
    semantic_report=semantic_compilation!==nothing && !has_native_spatial ?
        FusionConceptStage01.Accounting.semantic_conserved_report(semantic_compilation,restored.start_evaluation,trajectory;
            initial_rate_known=restored.initial_rate_known) : nothing
    elapsed_s = (time_ns()-started_ns)/1e9
    recovery = Dict{String,Any}(
        "source_checkpoint_result"=>source,
        "source_process_id"=>source_pid,
        "resume_process_id"=>getpid(),
        "resumed_in_new_process"=>(source_pid != getpid()),
        "accepted_prefix_steps_rebuilt"=>length(restored.trajectory),
        "new_suffix_steps_solved"=>length(suffix.trajectory),
        "combined_accepted_steps"=>length(trajectory),
        "dt_s"=>restored.dt, "linear_solver"=>String(linear_solver),
        "start_time_s"=>restored.start_time,
        "end_time_s"=>trajectory[end].time,
        "prefix_solver_elapsed_s"=>Float64(get(prefix_solver, "solve_elapsed_s", NaN)),
        "suffix_solver_elapsed_s"=>suffix_elapsed_s,
        "resume_total_elapsed_s"=>elapsed_s,
        "maximum_prefix_scaled_residual"=>restored.maximum_scaled_residual,
        "maximum_prefix_residual_reconstruction_difference"=>restored.max_scaled_residual_difference)
    solve_summary = Dict{String,Any}(
        "kind"=>"implicit_trajectory_checkpoint_resume", "status"=>"converged",
        "dt_s"=>restored.dt, "step_durations_s"=>durations, "requested_steps"=>length(trajectory),
        "completed_steps"=>length(trajectory),
        "iterations_by_step"=>[step.iterations for step in trajectory],
        "scaled_residual_norm_by_step"=>[step.residual_norm for step in trajectory],
        "linear_solver"=>String(linear_solver),
        "source_checkpoint_result"=>source, "source_process_id"=>source_pid,
        "process_id"=>getpid(), "suffix_solve_elapsed_s"=>suffix_elapsed_s,
        "failure"=>"")
    window_end===nothing || (solve_summary["original_window_end_time_s"]=window_end)
    declared_steps===nothing || (solve_summary["original_requested_steps"]=declared_steps)
    step_error_tolerance===nothing || (solve_summary["step_error_tolerance"]=step_error_tolerance)
    # The suffix was solved with this explicit tolerance. Record one common
    # protocol only when the already-saved prefix used that same value;
    # otherwise retain the per-segment values without inventing equivalence.
    recovery["suffix_acceptance_tolerance"]=Float64(tolerance)
    recovery["suffix_trajectory_numerical_tolerance"]=Float64(tolerance)
    for key in ("acceptance_tolerance","trajectory_numerical_tolerance")
        previous_tolerance=get(prefix_solver,key,nothing)
        if previous_tolerance isa Real && isfinite(previous_tolerance) && previous_tolerance>0
            recovery["prefix_"*key]=Float64(previous_tolerance)
            Float64(previous_tolerance)==Float64(tolerance) && (solve_summary[key]=Float64(tolerance))
        end
    end
    # A resumed trajectory must retain the verified initial state/rate of its
    # complete prefix; otherwise a later saved-state evaluation would have to
    # guess the initial rate or lose valid tangent-space provenance.
    solve_summary["trajectory_initial_rate_known"]=restored.initial_rate_known
    if restored.initial_rate_known
        solve_summary["trajectory_initial_state"]=copy(restored.start_evaluation.y)
        solve_summary["trajectory_initial_rate"]=copy(restored.start_evaluation.ydot)
        solve_summary["trajectory_initial_time_s"]=restored.start_time
    end
    result_path = save_result(joinpath(output_dir, "result.toml"), config, candidate,
        trajectory[end].evaluation; solve_summary, trajectory, motion_updates,
        trajectory_checkpoint_recovery=recovery,
        native_spatial_account=native_account,semantic_reference=semantic_report,
        semantic_compilation=(semantic_compilation===nothing ? nothing : semantic_compilation.report))
    shared_status=has_native_spatial ? get(get(native_account,"capabilities",Dict()),"result_status","not_evaluated") :
        semantic_report===nothing ? "not_evaluated" : get(semantic_report,"result_status","not_evaluated")
    println("new-process checkpoint recovery: source PID=", source_pid,
            " resume PID=", getpid(), " prefix=", length(restored.trajectory),
            " suffix=", length(suffix.trajectory), " shared result=", shared_status,
            " elapsed=", round(elapsed_s; sigdigits=6), " s")
    println("recovered trajectory evaluation: ", result_path)
    (status=:converged, evaluation=(has_native_spatial ? native_account : semantic_report), restored=restored,
     trajectory=trajectory, path=result_path)
end

function run_phase01_references(raw_config, output_dir::AbstractString)
    report = FusionConceptStage01.Accounting.phase01_reference_results(raw_config)
    mkpath(output_dir)
    output = joinpath(output_dir, "result.toml")
    open(output, "w") do io
        TOML.print(io, report)
    end
    println("Phase 01 reference cases: ", report["status"], " -> ", output)
    report["status"] == "passed" || error("one or more Phase 01 independent reference checks failed")
    report
end

# Shared Phase 6.5 initial-resource gate. The magnetic scale is independent of
# thermal inventory and the source-space terms are not counted a second time.
function shared_initial_resource_check(snapshot::AbstractDict,contract::AbstractDict;identity_projection=nothing)
    get(snapshot,"status","")=="computed" || return Dict("status"=>"incomplete","reason"=>"initial declared inventories are unavailable")
    refs=get(contract,"inventories_start_J",nothing);speciesrefs=get(contract,"species_inventory_start_particles",nothing)
    refs isa AbstractDict && speciesrefs isa AbstractDict || return Dict("status"=>"incomplete","reason"=>"initial reference inventories are missing")
    energies=get(snapshot,"energy_J",Dict());materials=get(snapshot,"material",Dict())
    if identity_projection!==nothing
        identity_projection isa AbstractDict || return Dict("status"=>"incomplete","reason"=>"resource projection is invalid")
        try
            ep=get(identity_projection,"energy_components",nothing);mp=get(identity_projection,"material_components",nothing)
            species=get(identity_projection,"material_species",nothing)
            extra=get(identity_projection,"additional_energy_reference_J",nothing);relations=get(identity_projection,"derived_material_relations",nothing)
            ep isa AbstractDict && mp isa AbstractDict && species isa AbstractDict && extra isa AbstractDict && relations isa AbstractDict ||
                throw(ArgumentError("resource projection needs explicit energy, material, extra-resource and derived-material coverage"))
            Set(String.(keys(ep)))==Set(String.(keys(refs))) && Set(String.(keys(mp)))==Set(String.(keys(speciesrefs))) &&
                Set(String.(keys(species)))==Set(String.(keys(speciesrefs))) ||
                throw(ArgumentError("resource projection does not preserve all original reference identities"))
            seen_energy=Set{String}();seen_material=Set{String}();projected_energy=Dict{String,Float64}();projected_material=Dict{String,Any}()
            for (key,items) in ep
                items isa AbstractVector && !isempty(items) && all(x->x isa AbstractString && !isempty(strip(x)),items) || throw(ArgumentError("energy projection has no actual components"))
                for id in items
                    haskey(energies,id) && !(String(id) in seen_energy) || throw(ArgumentError("projected energy component is absent or duplicated"))
                    push!(seen_energy,String(id))
                end
                projected_energy[String(key)]=sum(Float64(energies[id]) for id in items)
            end
            for (key,items) in mp
                items isa AbstractVector && !isempty(items) && all(x->x isa AbstractString && !isempty(strip(x)),items) || throw(ArgumentError("material projection has no actual components"))
                expected_species=get(species,key,nothing);expected_species isa AbstractString && !isempty(strip(expected_species)) || throw(ArgumentError("reference material species is missing"))
                quantity=0.0
                for id in items
                    haskey(materials,id) && !(String(id) in seen_material) || throw(ArgumentError("projected material component is absent or duplicated"))
                    item=materials[id];get(item,"species","unknown")==expected_species && get(item,"quantity","") in ("number","species","species_density","particle_inventory") ||
                        throw(ArgumentError("projected material identity is unavailable"))
                    factor=FusionConceptStage01.Types.unit_conversion_factor(FusionConceptStage01.Types.parse_si_unit(String(item["unit"])),FusionConceptStage01.Types.parse_si_unit("1"))
                    quantity+=Float64(item["value"])*factor
                    push!(seen_material,String(id))
                end
                projected_material[String(key)]=Dict("quantity"=>"number","unit"=>"1","species"=>String(expected_species),"value"=>quantity)
            end
            rtol=get(contract,"inventory_rtol",nothing);rtol isa Real && isfinite(rtol) && rtol>=0 || throw(ArgumentError("reference inventory tolerance is invalid"))
            for (id,entry) in extra
                entry isa AbstractDict && haskey(entry,"value_J") && get(entry,"basis",nothing) isa AbstractString && !isempty(strip(entry["basis"])) ||
                    throw(ArgumentError("additional actual energy resource lacks a frozen reference and basis"))
                haskey(energies,id) && !(String(id) in seen_energy) || throw(ArgumentError("additional energy resource is absent or repeated"))
                actual=Float64(energies[id]);reference=Float64(entry["value_J"])
                all(isfinite,(actual,reference)) && isapprox(actual,reference;rtol=Float64(rtol),atol=0.0) &&
                    actual<=reference+1e-12*abs(reference) || return Dict("status"=>"resource_out_of_bounds","reason"=>"additional actual energy resource differs from its original reference: $id")
                push!(seen_energy,String(id))
            end
            for (id,entry) in relations
                entry isa AbstractDict && get(entry,"components",nothing) isa AbstractDict && get(entry,"basis",nothing) isa AbstractString && !isempty(strip(entry["basis"])) &&
                    get(entry,"species",nothing) isa AbstractString && !isempty(strip(entry["species"])) ||
                    throw(ArgumentError("derived material relationship needs actual components and basis"))
                haskey(materials,id) && !(String(id) in seen_material) || throw(ArgumentError("derived material inventory is absent or repeated"))
                parts=entry["components"];!isempty(parts) || throw(ArgumentError("derived material relationship is empty"))
                all(k->String(k) in seen_material,keys(parts)) || throw(ArgumentError("derived material relation uses an unverified component"))
                all(x->x isa Real && isfinite(x),values(parts)) || throw(ArgumentError("derived material weights are invalid"))
                get(materials[id],"species",nothing)==entry["species"] || throw(ArgumentError("derived material species differs"))
                conversion(item)=FusionConceptStage01.Types.unit_conversion_factor(FusionConceptStage01.Types.parse_si_unit(String(item["unit"])),FusionConceptStage01.Types.parse_si_unit("1"))
                actual=Float64(materials[id]["value"])*conversion(materials[id])
                expected=sum(Float64(weight)*Float64(materials[key]["value"])*conversion(materials[key]) for (key,weight) in parts)
                all(isfinite,(actual,expected)) && abs(actual-expected)<=1e-10*max(abs(actual),abs(expected),1e-300) ||
                    throw(ArgumentError("derived material inventory does not equal actual component inventories"))
                push!(seen_material,String(id))
            end
            seen_energy==Set(String.(keys(energies))) && seen_material==Set(String.(keys(materials))) ||
                throw(ArgumentError("resource projection omits an actual declared inventory"))
            projected_contract=copy(contract);delete!(projected_contract,"energy_inventory_identity");delete!(projected_contract,"material_inventory_identity")
            # The underlying failure report can contain only strings and is
            # then inferred as Dict{String,String}; retain its status/reason
            # while allowing the actual projection evidence to be attached.
            checked=Dict{String,Any}(shared_initial_resource_check(Dict("status"=>"computed","energy_J"=>projected_energy,"material"=>projected_material),projected_contract))
            checked["identity_projection"]=identity_projection
            checked["actual_additional_energy_J"]=Dict(String(id)=>energies[id] for id in keys(extra))
            return checked
        catch err
            return Dict("status"=>"incomplete","reason"=>sprint(showerror,err))
        end
    end
    emap=get(contract,"energy_inventory_identity",Dict());mmap=get(contract,"material_inventory_identity",Dict())
    emap isa AbstractDict && mmap isa AbstractDict || return Dict("status"=>"incomplete","reason"=>"inventory identity mappings are invalid")
    actual_energy=Dict{String,Float64}();actual_material=Dict{String,Float64}()
    for (key,_) in refs
        target=String(get(emap,key,key));haskey(energies,target) || return Dict("status"=>"incomplete","reason"=>"declared energy inventory $target is unavailable")
        actual_energy[String(key)]=Float64(energies[target])
    end
    for (key,_) in speciesrefs
        target=String(get(mmap,key,key));haskey(materials,target) || return Dict("status"=>"incomplete","reason"=>"declared material inventory $target is unavailable")
        item=materials[target];get(item,"species","unknown")!="unknown" || return Dict("status"=>"incomplete","reason"=>"material species for $target is unknown")
        get(item,"quantity","") in ("number","species","species_density","particle_inventory") || return Dict("status"=>"incomplete","reason"=>"material quantity for $target is not a particle inventory")
        factor=FusionConceptStage01.Types.unit_conversion_factor(FusionConceptStage01.Types.parse_si_unit(String(item["unit"])),FusionConceptStage01.Types.parse_si_unit("1"))
        actual_material[String(key)]=Float64(item["value"])*factor
    end
    length(unique([String(get(emap,key,key)) for key in keys(refs)]))==length(refs) || return Dict("status"=>"incomplete","reason"=>"energy identity mapping repeats an inventory")
    length(unique([String(get(mmap,key,key)) for key in keys(speciesrefs)]))==length(speciesrefs) || return Dict("status"=>"incomplete","reason"=>"material identity mapping repeats an inventory")
    Set(String(get(emap,key,key)) for key in keys(refs))==Set(String.(keys(energies))) || return Dict("status"=>"incomplete","reason"=>"energy reference does not cover all declared inventories")
    Set(String(get(mmap,key,key)) for key in keys(speciesrefs))==Set(String.(keys(materials))) || return Dict("status"=>"incomplete","reason"=>"material reference does not cover all declared inventories")
    all(isfinite,values(actual_energy)) && all(isfinite,values(actual_material)) || return Dict("status"=>"incomplete","reason"=>"initial inventory is nonfinite")
    rtol=get(contract,"inventory_rtol",nothing);rtol isa Real && isfinite(rtol) && rtol>=0 || return Dict("status"=>"incomplete","reason"=>"inventory tolerance is invalid")
    grouped=Set{String}();groups=Dict{String,Any}()
    # Historical contracts explicitly provide a textual sum of named items;
    # read that declaration rather than deriving component identities by role.
    for (rawkey,definition) in contract
        key=String(rawkey);endswith(key,"_definition") || continue
        prefix=key[1:end-length("_definition")];budgetkey=prefix*"_budget_J";roundkey=prefix*"_roundoff_J"
        haskey(contract,budgetkey) || continue
        definition isa AbstractString || return Dict("status"=>"incomplete","reason"=>"resource group definition must be an explicit sum")
        members=strip.(split(String(definition),'+'))
        !isempty(members) && length(unique(members))==length(members) && all(id->haskey(actual_energy,id),members) ||
            return Dict("status"=>"incomplete","reason"=>"resource group references missing or repeated inventories")
        isempty(intersect(grouped,Set(members))) || return Dict("status"=>"incomplete","reason"=>"resource group overlaps another group")
        union!(grouped,members);total=sum(actual_energy[id] for id in members)
        limit=contract[budgetkey];allowance=get(contract,roundkey,0.0)
        all(x->x isa Real && isfinite(x) && x>=0,(limit,allowance)) || return Dict("status"=>"incomplete","reason"=>"resource group budget is invalid")
        0<=total<=Float64(limit)+Float64(allowance) || return Dict("status"=>"resource_out_of_bounds","reason"=>"declared group $prefix exceeds its resource budget")
        groups[prefix]=Dict("members"=>members,"total_J"=>total,"budget_J"=>Float64(limit),"roundoff_J"=>Float64(allowance))
    end
    for key in keys(contract)
        endswith(String(key),"_budget_J") || continue
        prefix=String(key)[1:end-length("_budget_J")]
        haskey(groups,prefix) || return Dict("status"=>"incomplete","reason"=>"resource budget $prefix lacks an explicit component definition")
    end
    for (actual,reference,label) in ((actual_energy,refs,"energy"),(actual_material,speciesrefs,"material"))
        for (rawkey,refvalue) in reference
            key=String(rawkey);label=="energy" && key in grouped && continue
            refvalue isa Real && isfinite(refvalue) || return Dict("status"=>"incomplete","reason"=>"reference $label $key is invalid")
            isapprox(actual[key],Float64(refvalue);rtol=Float64(rtol),atol=0.0) &&
                actual[key]<=Float64(refvalue)+1e-12*abs(Float64(refvalue)) ||
                return Dict("status"=>"resource_out_of_bounds","reason"=>"$label initial inventory differs or exceeds reference: $key")
        end
    end
    Dict{String,Any}("status"=>"passed","energy_J"=>actual_energy,"material_particles"=>actual_material,
        "groups"=>groups,"scope"=>"actual declared initial resources against explicit reference identities and component groups")
end

function part065_initial_resource_check(inventory, species, contract)
    magnetic=("external_circuit_inductor_J", "plasma_self_magnetic_green_J", "coil_plasma_mutual_magnetic_J")
    ref=contract["inventories_start_J"]; refspecies=contract["species_inventory_start_particles"]
    Set(keys(inventory))==Set(keys(ref)) && Set(keys(species))==Set(keys(refspecies)) ||
        return Dict{String,Any}("status"=>"incomplete", "reason"=>"initial inventory fields differ or are missing")
    all(x->x isa Real && isfinite(x),values(inventory)) && all(x->x isa Real && isfinite(x),values(species)) ||
        return Dict{String,Any}("status"=>"incomplete", "reason"=>"non-finite initial inventory")
    rtol=Float64(contract["inventory_rtol"])
    for (actual,reference,label) in ((inventory,ref,"energy"),(species,refspecies,"particle"))
        for k in keys(reference)
            k in magnetic && continue
            isapprox(actual[k],reference[k];rtol=rtol,atol=0.0) ||
                return Dict{String,Any}("status"=>"resource_out_of_bounds","reason"=>"$label initial inventory differs: $k")
            # The historical 0.1% comparison band is not a grant of extra
            # fuel or energy. Permit only a tiny scale-based rounding allowance.
            Float64(actual[k]) <= Float64(reference[k]) + 1e-12*abs(Float64(reference[k])) ||
                return Dict{String,Any}("status"=>"resource_out_of_bounds", "reason"=>"$label initial resource exceeds fixed reference: $k")
        end
    end
    terms=Dict{String,Any}(k=>Float64(inventory[k]) for k in magnetic)
    total=sum(values(terms)); limit=Float64(contract["magnetic_budget_J"]); allowance=Float64(contract["magnetic_roundoff_J"])
    report=Dict{String,Any}("status"=>(0<=total<=limit+allowance ? "passed" : "resource_out_of_bounds"),
        "magnetic_terms_J"=>terms,"magnetic_total_J"=>total,"magnetic_budget_J"=>limit,
        "magnetic_roundoff_J"=>allowance,"magnetic_headroom_J"=>limit-total)
    report
end

function main(args; output_io::IO=stdout)
    options, trace = parse_cli(args)
    linear_solver = Symbol(get(options, "--linear-solver", "dense_reference"))
    linear_solver == :dense_reference ||
        error("--linear-solver must be dense_reference")
    initialization_solver = Symbol(get(options,"--initialization-solver","dense_reference"))
    initialization_solver == :dense_reference ||
        error("--initialization-solver must be dense_reference")
    config_option=get(options,"--semantic-input",get(options,"--config",""))
    config = isabspath(config_option) ? config_option : joinpath(pwd(), config_option)
    isfile(config) || error("configuration file does not exist: $config")
    output_dir = isabspath(options["--run-dir"]) ? options["--run-dir"] : joinpath(pwd(), options["--run-dir"])
    if haskey(options,"--model-library")
        FusionConceptStage01.load_model_library!(options["--model-library"])
    end
    raw_config = TOML.parsefile(config)
    semantic_mode=haskey(options,"--semantic-input")
    if haskey(raw_config, "phase01_reference")
        semantic_mode && error("--semantic-input cannot be used with Phase 01 reference cases")
        run_phase01_references(raw_config, output_dir)
        return
    end
    semantic_graph_mode = semantic_mode && haskey(raw_config,"semantic_graph")
    haskey(options,"--semantic-import-conserved") && !(lowercase(options["--semantic-import-conserved"]) in ("true","false")) &&
        error("--semantic-import-conserved must be true or false")
    semraw=get(raw_config,"semantic",Dict{String,Any}())
    has_conserved=any(key->!isempty(get(semraw,key,Any[])),
        ("conserved_processes","algebraic_relations","computed_processes","residual_relations","derived_relations"))
    legacy_scalar=semantic_mode && !semantic_graph_mode && !has_conserved
    requested=get(options,"--semantic-import-conserved",nothing)
    import_conserved=requested===nothing ? legacy_scalar : lowercase(requested)=="true"
    # Preserve the old CLI spelling while routing scalar thermal and power
    # inputs to the conserved evaluator. Incomplete geometry or G3 edits are
    # rejected by the importer instead of dropping them or using an old audit.
    if legacy_scalar && requested!==nothing && lowercase(requested)=="false"
        @warn "--semantic-import-conserved=false is deprecated; this scalar input is imported and evaluated by the conserved core"
        import_conserved=true
    end
    import_conserved && !legacy_scalar && error("conserved importer requires a legacy 0D --semantic-input")
    semantic_conserved_mode = semantic_mode && !semantic_graph_mode && (import_conserved || has_conserved)
    semantic_graph_mode && mkpath(output_dir)
    haskey(options,"--phase07-model") && !semantic_graph_mode && error("--phase07-model requires a multidimensional semantic graph")
    sheet_transform = haskey(options,"--phase07-model") ?
        ((c,s)->phase07_apply_model!(c,s,options["--phase07-model"])) : nothing
    semantic_compilation = if !semantic_mode
        nothing
    elseif import_conserved
        imported=FusionConceptStage01.IR.import_legacy_thermal_input(raw_config)
        compiled=FusionConceptStage01.lower_semantic_model(imported.model)
        imported.generation===nothing || (compiled.report["semantic_generation"]=imported.generation)
        imported.power_metadata===nothing || (compiled.report["legacy_power_translation"]=imported.power_metadata)
        compiled
    else
        FusionConceptStage01.load_semantic_candidate(config;
            run_dir=(semantic_graph_mode ? output_dir : nothing),sheet_model_transform=sheet_transform)
    end
    candidate = semantic_compilation === nothing ? load_candidate(config) : semantic_compilation.candidate
    if semantic_compilation !== nothing && get(ENV,"FUSIONCONCEPT_SEARCH_DESIGN_KEY","")=="1"
        semantic_compilation.report["search_design_key"]=bytes2hex(sha256(FusionConceptStage01.IR.structural_identity(candidate)))
    end
    if semantic_mode && !semantic_graph_mode && haskey(raw_config,"semantic_evolution")
        mkpath(output_dir)
        compiled_path=joinpath(output_dir,"compiled_candidate.toml")
        isfile(compiled_path) && error("refusing to overwrite generated semantic candidate $compiled_path")
        save_candidate(candidate,compiled_path)
    end
    semantic_graph_mode && haskey(options,"--semantic-probes") &&
        error("--semantic-probes currently applies to scalar semantic inputs, not multidimensional semantic_graph overlays")
    semantic_probes = nothing
    if haskey(options,"--semantic-probes")
        probe_path=isabspath(options["--semantic-probes"]) ? options["--semantic-probes"] :
            joinpath(pwd(),options["--semantic-probes"])
        isfile(probe_path) || error("semantic probe manifest does not exist: $probe_path")
        semantic_probes=FusionConceptStage01.semantic_negative_probe_report(semantic_compilation,probe_path)
        mkpath(output_dir)
        open(joinpath(output_dir,"semantic_probes.toml"),"w") do io
            TOML.print(io,toml_safe(semantic_probes))
        end
        semantic_probes["status"]=="passed" || error("semantic negative probes failed; evidence saved to $(joinpath(output_dir,"semantic_probes.toml"))")
    end
    execution_config = semantic_graph_mode ? semantic_compilation.configuration : raw_config
    use_parent_guess=haskey(options,"--warm-start-trajectory")
    use_parent_guess==haskey(options,"--warm-start-sha256") || error("warm start requires a trajectory and its SHA256")
    if use_parent_guess
        semantic_graph_mode && get(options,"--solve","")=="implicit" &&
            !any(k->haskey(options,k),("--re-evaluate-saved","--resume-trajectory")) ||
            error("parent trajectory guesses require a fresh shared implicit solve of a semantic_graph")
    end
    if semantic_mode
        if !haskey(options,"--re-evaluate-saved") && !haskey(options,"--resume-trajectory")
            haskey(options,"--solve") && options["--solve"] in ("implicit","evaluate") ||
                error("--semantic-input requires a shared implicit/equilibrium solve, saved reevaluation or trajectory continuation")
        end
        if !semantic_graph_mode
            semantic_conserved_mode || haskey(options,"--semantic-oracle") || error("--semantic-input requires --semantic-oracle FILE for the registered analytical reference")
        end
    end
    evaluation_source_config=get(options,"--evaluation-source-config",nothing)
    if evaluation_source_config!==nothing
        haskey(options,"--re-evaluate-saved") && (!semantic_mode || semantic_graph_mode || semantic_conserved_mode) ||
            error("--evaluation-source-config requires shared saved reevaluation")
        evaluation_source_config=abspath(String(evaluation_source_config))
        isfile(evaluation_source_config) || error("evaluation source config does not exist")
    end
    haskey(options,"--resume-trajectory") && haskey(options,"--re-evaluate-saved") &&
        error("--resume-trajectory and --re-evaluate-saved select different saved-trajectory modes")
    saved_mode_count=count(key->haskey(options,key),
        ("--resume-trajectory","--re-evaluate-saved","--prepared-state"))
    saved_mode_count<=1 || error("saved-state modes cannot be combined")
    construct_compatible_current = lowercase(get(options,
        "--construct-initial-current-continuity-compatible", "false")) in ("true", "1")
    construct_compatible_current && saved_mode_count > 0 && error(
        "initial-current compatibility construction applies only to a new design, not saved-state recovery or re-evaluation")
    if haskey(options,"--refine-semantic-initial-rate") && !(haskey(options,"--re-evaluate-saved") && semantic_conserved_mode)
        error("--refine-semantic-initial-rate requires conserved semantic saved reevaluation")
    end
    if haskey(options, "--re-evaluate-saved")
        has_native_spatial=any(op.kind==:equation && any(node.op==:spatial_balance for node in values(op.ast)) for op in values(candidate.operators))
        !semantic_mode && !has_native_spatial && error("--re-evaluate-saved requires an evaluation contract or a native spatial equation")
        forbidden = ("--solve", "--dt", "--steps", "--y", "--ydot", "--time", "--step",
                     "--max-iterations", "--resume-trajectory")
        supplied = filter(key -> haskey(options, key), forbidden)
        isempty(supplied) || error("--re-evaluate-saved cannot be combined with $(join(supplied, ", ")); it rebuilds the saved states without advancing them")
        tolerance = parse(Float64, get(options, "--tol", "1e-3"))
        isfinite(tolerance) && tolerance > 0 || error("--tol must be finite and positive")
        if semantic_graph_mode
            has_native_spatial || error("semantic graph requires a native spatial equation for shared saved reevaluation")
            re_evaluate_native_spatial_saved(candidate,config,options["--re-evaluate-saved"],output_dir;
                tolerance,semantic_compilation,evaluation_source_config,sheet_model_transform=sheet_transform)
        elseif semantic_conserved_mode
            refine_arg=get(options,"--refine-semantic-initial-rate","false")
            refine_arg in ("true","false") || error("--refine-semantic-initial-rate must be true or false")
            reference_path=get(options,"--semantic-oracle",nothing)
            saved_header=TOML.parsefile(options["--re-evaluate-saved"])
            saved_processes=get(get(saved_header,"semantic_compilation",Dict()),"processes",Dict())
            legacy_saved=import_conserved && any(v->v isa AbstractDict && haskey(v,"flow_operator"),values(saved_processes))
            if legacy_saved
                refine_arg=="false" || error("initial-rate refinement is unavailable for legacy flow-operator snapshots")
                re_evaluate_imported_legacy_saved(semantic_compilation,config,options["--re-evaluate-saved"],output_dir;
                    tolerance,reference_path,evaluation_source_config)
            else
                re_evaluate_conserved_saved(semantic_compilation,config,options["--re-evaluate-saved"],output_dir;
                    tolerance,reference_path,evaluation_source_config,refine_initial_rate=(refine_arg=="true"))
            end
        elseif semantic_mode
            error("semantic scalar input was not imported to the conserved evaluator")
        else
            has_native_spatial || error("shared saved reevaluation requires a native spatial equation")
            re_evaluate_native_spatial_saved(candidate,config,options["--re-evaluate-saved"],output_dir;tolerance,evaluation_source_config)
        end
        return
    end
    haskey(options,"--resume-dt") && !haskey(options,"--resume-trajectory") &&
        error("--resume-dt requires --resume-trajectory")
    haskey(options,"--search-initial-failure") && !haskey(options,"--resume-trajectory") &&
        error("--search-initial-failure requires --resume-trajectory")
    if haskey(options, "--resume-trajectory")
        haskey(options, "--steps") || error("--resume-trajectory requires --steps for the suffix length")
        forbidden = ("--solve", "--dt", "--y", "--ydot", "--time", "--step", "--re-evaluate-saved")
        supplied = filter(key -> haskey(options, key), forbidden)
        isempty(supplied) || error("--resume-trajectory cannot be combined with $(join(supplied, ", ")); it continues the saved prefix")
        suffix_steps = parse(Int, options["--steps"])
        tolerance = parse(Float64, get(options, "--tol", "1e-3"))
        max_iterations = parse(Int, get(options, "--max-iterations", "30"))
        isfinite(tolerance) && tolerance > 0 || error("--tol must be finite and positive")
        max_iterations > 0 || error("--max-iterations must be positive")
        resume_saved_trajectory(candidate, config, options["--resume-trajectory"],
            output_dir, suffix_steps; tolerance, max_iterations,
            resume_dt=haskey(options,"--resume-dt") ? parse(Float64,options["--resume-dt"]) : nothing,
            search_initial_failure=get(options,"--search-initial-failure",nothing),
            linear_solver,semantic_compilation,
            resource_contract_path=get(options,"--phase065-resource-contract",nothing))
        return
    end
    construction_started_ns = time_ns()
    construction_allocated_start=Base.gc_bytes()
    if haskey(options,"--prepared-state")
        get(options,"--solve","")=="implicit" || error("--prepared-state requires --solve implicit")
        any(key->haskey(options,key),("--y","--ydot","--time")) &&
            error("--prepared-state supplies its own initial state, rates, and start time")
        prepared_path=isabspath(options["--prepared-state"]) ? options["--prepared-state"] :
            joinpath(pwd(),options["--prepared-state"])
        isfile(prepared_path) || error("prepared-state result does not exist: $prepared_path")
        prepared=TOML.parsefile(prepared_path)
        source_construction=get(prepared,"construction",nothing)
        saved_solver=get(prepared,"solver",Dict{String,Any}())
        saved_solver isa AbstractDict || (saved_solver=Dict{String,Any}())
        prepared_time=Float64(source_construction isa AbstractDict && haskey(source_construction,"initial_state") ?
            get(source_construction,"initial_time_s",0.0) :
            get(saved_solver,"trajectory_initial_time_s",0.0))
        isfinite(prepared_time) || error("prepared initial time must be finite")
        initial_rate_available=source_construction isa AbstractDict &&
            haskey(source_construction,"initial_rate")
        if source_construction isa AbstractDict && haskey(source_construction,"initial_state")
            y0=_saved_values(source_construction["initial_state"],"prepared initial state")
            initial_rate_available || error("prepared construction has no saved consistent initial rate")
            ydot0=_saved_values(source_construction["initial_rate"],"prepared initial rate")
            summary=Dict{String,Any}(String(k)=>v for (k,v) in source_construction)
        else
            saved_solver isa AbstractDict && haskey(saved_solver,"trajectory_initial_state") ||
                error("prepared-state source has no constructed state")
            prefix_norms=Float64.(get(saved_solver,"scaled_residual_norm_by_step",Float64[]))
            !isempty(prefix_norms) && isfinite(prefix_norms[1]) && prefix_norms[1]<=
                parse(Float64,get(options,"--tol","1e-3")) || error(
                    "prepared-state source has no accepted positive-time prefix")
            y0=_saved_values(saved_solver["trajectory_initial_state"],"saved trajectory initial state")
            ydot0=initial_rate(candidate)
            initial_rate_available=false
            summary=Dict{String,Any}(
                "status"=>"constructed",
                "initialization_mode"=>"reuse constructed t0 state from failed trajectory result",
                "initialization_reused_from"=>abspath(prepared_path),
                "initialization_compute_seconds_this_run"=>0.0,
                "initial_rate_available"=>false,
                "initial_rate_note"=>"the failed result did not save the consistent t0 rate; implicit Euler derives each step rate from the saved state and next state",
                "initial_state"=>y0)
        end
        plan=build_execution_plan(candidate)
        length(y0)==plan.state_index.unknown_count ||
            throw(DimensionMismatch("prepared initial state does not match this candidate's state index"))
        length(ydot0)==plan.state_index.differential_count ||
            throw(DimensionMismatch("prepared initial rate does not match this candidate's differential state index"))
        initial=assemble_residual(candidate,ydot0,y0,prepared_time;plan)
        initial_scales=FusionConceptStage01.Solvers.residual_row_scales(candidate,initial;plan)
        initial_norm=maximum(abs.(initial.residual./initial_scales);init=0.0)
        tolerance=parse(Float64,get(options,"--tol","1e-3"))
        if initial_rate_available
            initial_norm<=tolerance || error(
                "prepared initial state fails the original equation residual check ($initial_norm > $tolerance)")
        else
            constraint_ids=FusionConceptStage01.Solvers.initialization_constraint_ids(candidate,plan)
            inconsistent=FusionConceptStage01.Solvers.initialization_inconsistent_rows(candidate,
                plan,initial,initial_scales,constraint_ids,tolerance)
            isempty(inconsistent) || error(
                "prepared constructed state fails a fixed initial-value constraint")
            summary["fixed_initial_constraint_check"]="passed; checked from saved state"
            summary["declared_seed_rate_raw_scaled_residual_norm"] = initial_norm
        end
        summary["initialization_reused_from"] = abspath(prepared_path)
        summary["initialization_mode"] = initial_rate_available ?
            "reuse saved constructed state and rate" :
            "reuse saved constructed state; implicit Euler forms the step rate"
        summary["initialization_compute_seconds_this_run"] = 0.0
        initial_rate_available &&
            (summary["prepared_state_original_equation_scaled_residual_norm"] = initial_norm)
        summary["initial_state"] = y0
        summary["initial_time_s"] = prepared_time
        summary["initial_rate_available"] = initial_rate_available
        initial_rate_available && (summary["initial_rate"] = ydot0)
        construction=(state_index=plan.state_index,initial_state=y0,initial_rate=ydot0,
            initial_evaluation=initial,summary=summary,execution_plan=plan,
            initialization_trace=Any[])
    else
        tolerance=parse(Float64,get(options,"--tol","1e-3"))
        construction_time=haskey(options,"--time") && !haskey(options,"--y") && !haskey(options,"--ydot") ?
            parse(Float64,options["--time"]) : 0.0
        isfinite(construction_time) || error("initial construction time must be finite")
        if construct_compatible_current
            compatibility = try
                FusionConceptStage01.Solvers.construct_initial_current_continuity_compatible!(candidate;
                    tolerance)
            catch err
                mkpath(output_dir)
                open(joinpath(output_dir,"construction_status.toml"),"w") do io
                    TOML.print(io,Dict("construction"=>Dict(
                        "status"=>"initial_current_compatibility_failed",
                        "failure_kind"=>"shared_construction_failure",
                        "construction_rule"=>"B2 weighted minimum-change current-continuity construction",
                        "failure"=>sprint(showerror,err))))
                end
                rethrow()
            end
            if compatibility.status == :unsupported
                mkpath(output_dir)
                open(joinpath(output_dir,"construction_status.toml"),"w") do io
                    TOML.print(io,Dict("construction"=>Dict{String,Any}(
                        "status"=>"unsupported",
                        "failure_kind"=>"unsupported_structure",
                        "construction_rule"=>"B2 weighted current-continuity construction applicability check",
                        "initial_current_continuity_compatible_construction"=>compatibility.record)))
                end
                error("current-continuity construction is unsupported for this graph: $(compatibility.record["reason"])")
            elseif compatibility.status == :not_applicable
                construction=complete_construction!(candidate;linear_solver=initialization_solver,
                    tolerance,time=construction_time)
                construction.summary["initial_current_continuity_compatible_construction"] = compatibility.record
            elseif compatibility.status == :constructed
                construction=complete_construction!(candidate;linear_solver=initialization_solver,
                    tolerance,time=construction_time)
                construction.summary["initial_current_continuity_compatible_construction"] = compatibility.record
            else
                error("current-continuity constructor returned unknown applicability $(compatibility.status)")
            end
        else
            construction=complete_construction!(candidate;linear_solver=initialization_solver,
                tolerance,time=construction_time)
        end
    end
    construction_elapsed_s=(time_ns()-construction_started_ns)/1e9
    construction_allocated_bytes=Base.gc_bytes()-construction_allocated_start
    # The trajectory reuses and resets this plan. Preserve initialization's
    # counters before that reset, including on a failed trajectory.
    construction_plan_stats=deepcopy(construction.execution_plan.stats)
    if construction.summary["status"] != "constructed"
        mkpath(output_dir)
        open(joinpath(output_dir,"construction_status.toml"),"w") do io
            TOML.print(io,Dict("construction"=>toml_safe(merge(copy(construction.summary),
                    Dict("construction_elapsed_s"=>construction_elapsed_s,
                         "construction_allocated_bytes"=>construction_allocated_bytes))),
                "state"=>construction.initial_state,"rate"=>construction.initial_rate,
                "residual"=>construction.initial_evaluation.residual,
                "initialization_trace"=>toml_safe(construction.initialization_trace),
                "execution_plan_stats"=>construction.execution_plan.stats))
        end
        error("consistent initialization returned $(construction.summary["status"]); evidence saved to $(joinpath(output_dir,"construction_status.toml"))")
    end
    index = construction.state_index
    plan = construction.execution_plan
    y = haskey(options, "--y") ? parse_vector(options["--y"], "--y") : construction.initial_state
    ydot = haskey(options, "--ydot") ? parse_vector(options["--ydot"], "--ydot") : construction.initial_rate
    time = haskey(options, "--time") ? parse(Float64, options["--time"]) : Float64(get(construction.summary,"initial_time_s",0.0))
    isfinite(time) || error("--time must be finite")
    result = !haskey(options,"--y") && !haskey(options,"--ydot") && time == 0.0 ?
        construction.initial_evaluation : assemble_residual(candidate, ydot, y, time)
    if haskey(options,"--phase065-resource-contract")
        contract=TOML.parsefile(options["--phase065-resource-contract"])
        get(contract,"status","")=="frozen_before_new_evaluations" || error("resource contract is not frozen")
        reference_settings=reference_system_task(contract)
        if semantic_conserved_mode
            task=semantic_compilation.model.physical_task
            get(task,"reference_evaluation_settings",nothing)==reference_settings || error("semantic physical task boundary, materials or thresholds differ from the frozen reference")
            get(task,"fixed_resource_contract",nothing)==contract || error("semantic physical task resource contract differs from the frozen reference")
        else
            task=FusionConceptStage01.IR.native_system_energy_contract(candidate)
            task isa AbstractDict || error("fixed resource contract requires a declared shared system task")
            get(task,"reference_evaluation_settings",nothing)==reference_settings || error("shared task boundary, materials or thresholds differ from the frozen reference")
            get(task,"fixed_resource_contract",nothing)==contract || error("shared task resource contract differs from the frozen reference")
        end
        get(options,"--solve","") in ("implicit","evaluate") && parse(Float64,options["--dt"])==contract["dt_s"] &&
            parse(Int,options["--steps"])==contract["steps"] && parse(Float64,get(options,"--tol","1e-3"))==contract["tolerance"] &&
            String(linear_solver)==contract["linear_solver"] || error("fixed resource task protocol differs")
        snapshot=try
            semantic_conserved_mode ? FusionConceptStage01.Accounting.semantic_initial_inventory_snapshot(semantic_compilation,result) :
                FusionConceptStage01.Accounting.native_initial_inventory_snapshot(candidate,result)
        catch err
            Dict{String,Any}("status"=>"incomplete","reason"=>sprint(showerror,err))
        end
        projection=semantic_conserved_mode ? nothing : get(task,"resource_identity_projection",nothing)
        resource_check=Dict{String,Any}(shared_initial_resource_check(snapshot,contract;identity_projection=projection))
        resource_check["initial_inventory_snapshot"]=snapshot
        resource_check["inventory_start_J"]=get(resource_check,"energy_J",Dict())
        resource_check["species_start_particles"]=get(resource_check,"material_particles",Dict())
        resource_check["construction_initialization_s"]=construction_elapsed_s
        mkpath(output_dir)
        open(joinpath(output_dir,"initial_resource_check.toml"),"w") do io
            TOML.print(io,resource_check)
        end
        resource_check["status"]=="passed" || error("initial resource preflight rejected: $(resource_check["status"])")
    end
    step_result = nothing
    step_size = nothing
    spatial_update = nothing
    solve_summary = nothing
    trajectory = nothing
    motion_updates = nothing
    trajectory_start_evaluation = nothing
    solve_kind = get(options, "--solve", "")
    tolerance = parse(Float64, get(options, "--tol", "1e-3"))
    trajectory_tolerance = parse(Float64, get(options, "--trajectory-tol", string(tolerance)))
    max_iterations = parse(Int, get(options, "--max-iterations", "30"))
    isfinite(tolerance) && tolerance > 0 || error("--tol must be finite and positive")
    isfinite(trajectory_tolerance) && 0 < trajectory_tolerance <= tolerance ||
        error("--trajectory-tol must be positive and no larger than --tol")
    haskey(options,"--trajectory-tol") && solve_kind != "implicit" &&
        error("--trajectory-tol requires --solve implicit")
    max_iterations > 0 || error("--max-iterations must be positive")
    if solve_kind == "steady"
        reset_execution_stats!(plan)
        solve_started_ns=time_ns()
        solve_allocated_bytes=@allocated solution = solve_steady(candidate; y0=y, time,
            tolerance, max_iterations,plan,linear_solver)
        solve_elapsed_s=(time_ns()-solve_started_ns)/1e9
        solve_summary = Dict{String,Any}("kind"=>"steady", "status"=>String(solution.status),
            "iterations"=>solution.iterations, "scaled_residual_norm"=>solution.residual_norm,
            "failure"=>something(solution.failure, ""),
            "linear_solver"=>String(linear_solver),"solver_elapsed_s"=>solve_elapsed_s,
            "solver_allocated_bytes"=>solve_allocated_bytes,
            "execution_plan_stats"=>deepcopy(plan.stats),
            "green_kernel_cache_bytes"=>Base.summarysize(plan.green_kernel_cache),
            "equation_blocks"=>sort!([id for (id,op) in candidate.operators if op.kind == :equation]))
        if solution.status != :converged
            record_numerical_failure!(solve_summary)
            output_dir = isabspath(options["--run-dir"]) ? options["--run-dir"] : joinpath(pwd(), options["--run-dir"])
            mkpath(output_dir)
            open(joinpath(output_dir, "solver_status.toml"), "w") do io
                TOML.print(io, Dict("solver"=>solve_summary, "state"=>solution.y,
                                    "residual"=>solution.residual, "time_s"=>solution.time))
            end
            error("steady solve returned $(solution.status): $(solution.failure); status saved to $(joinpath(output_dir, "solver_status.toml"))")
        end
        result = solution.evaluation
        y, ydot, time = solution.y, solution.ydot, solution.time
    elseif solve_kind == "implicit"
        haskey(options,"--dt") && (haskey(options,"--steps") != haskey(options,"--end-time")) ||
            error("--solve implicit requires --dt and exactly one of --steps or --end-time")
        dt = parse(Float64,options["--dt"])
        steps = haskey(options,"--steps") ? parse(Int,options["--steps"]) : nothing
        end_time = haskey(options,"--end-time") ? parse(Float64,options["--end-time"]) : nothing
        step_error_tolerance = haskey(options,"--step-error-tol") ? parse(Float64,options["--step-error-tol"]) : nothing
        isfinite(dt) && dt>0 && (steps===nothing || steps>0) || error("--dt and --steps must be positive")
        validate_temporal_step_contract(candidate,dt)
        adaptive=haskey(options,"--adaptive") && isempty(FusionConceptStage01.IR.numerical_step_contracts(candidate))
        (end_time===nothing && step_error_tolerance===nothing) || adaptive ||
            error("--end-time and --step-error-tol require a variable step contract")
        trajectory_start_time=time
        window_end=end_time===nothing ? time+steps*dt : end_time
        declared_control_contracts = semantic_compilation isa FusionConceptStage01.SemanticCompilation ?
            FusionConceptStage01.IR.semantic_control_contracts(semantic_compilation.model;dt=(adaptive ? nothing : dt)) : Dict{String,Any}[]
        step_caps=[contract["maximum_step_s"] for contract in declared_control_contracts if haskey(contract,"maximum_step_s")]
        max_dt=isempty(step_caps) ? nothing : minimum(step_caps)
        trajectory_initial = copy(y)
        trajectory_start_evaluation = assemble_residual(candidate,ydot,y,time;plan)
        initial_rate_refinement=Dict{String,Any}("status"=>"not_needed")
        if semantic_conserved_mode && !haskey(options,"--ydot") &&
           trajectory_initial_rate_is_known(options,construction,y,time)
            rows=FusionConceptStage01.Solvers.residual_row_scales(candidate,trajectory_start_evaluation;plan)
            initial_norm=maximum(abs.(trajectory_start_evaluation.residual)./rows;init=0.0)
            if !isfinite(initial_norm) || initial_norm>tolerance
                try
                    refined=refine_semantic_initial_rate(semantic_compilation,trajectory_start_evaluation;tolerance)
                    ydot=refined.rate;trajectory_start_evaluation=refined.evaluation
                    initial_rate_refinement=Dict{String,Any}("status"=>"refined_original_balances",
                        "old_scaled_residual_norm"=>initial_norm,"scaled_residual_norm"=>refined.scaled_residual_norm,
                        "initial_state_changed"=>false,"rates"=>refined.changes,"method"=>refined.method)
                catch err
                    initial_rate_refinement=Dict{String,Any}("status"=>"not_applied",
                        "reason"=>sprint(showerror,err),"old_scaled_residual_norm"=>initial_norm)
                end
            end
        end
        reset_execution_stats!(plan)
        solve_started_ns = time_ns()
        identity_scale_records=Dict{String,Any}[]
        capture_identity_scales=semantic_compilation isa FusionConceptStage01.SemanticCompilation &&
            any(k->haskey(semantic_compilation.source_map,k),("g2_surface","g2_revolved"))
        balance_refinement=(!semantic_conserved_mode && (haskey(options,"--phase065-resource-contract") || native_requires_balance_prefix(candidate))) ?
            (previous,current)->native_balance_search_refined(candidate,previous,current) : nothing
        # Preserve each genuinely accepted implicit step in the same format
        # consumed by rebuild_interrupted_single_prefix. This is a checkpoint,
        # not a completed trajectory or an additional acceptance path.
        output_dir = isabspath(options["--run-dir"]) ? options["--run-dir"] : joinpath(pwd(), options["--run-dir"])
        function record_implicit_prefix(history,current,current_time)
            mkpath(output_dir)
            known=trajectory_initial_rate_is_known(options,construction,trajectory_initial,time)
            progress=Dict{String,Any}("kind"=>"implicit_euler","status"=>"accepted_prefix",
                "input_config"=>abspath(config),"input_snapshot_version"=>1,
                "dt_s"=>dt,"requested_steps"=>something(steps,length(history)),"completed_steps"=>length(history),
                "process_id"=>getpid(),"linear_solver"=>String(linear_solver),
                "acceptance_tolerance"=>tolerance,"trajectory_numerical_tolerance"=>trajectory_tolerance,
                "trajectory_initial_rate_known"=>known,"trajectory_initial_state"=>copy(trajectory_initial),
                "trajectory_initial_rate"=>copy(ydot),"trajectory_initial_time_s"=>time,
                "iterations_by_step"=>[step.iterations for step in history],
                "scaled_residual_norm_by_step"=>[step.residual_norm for step in history])
            if adaptive
                progress["step_durations_s"]=diff(Float64[trajectory_start_time;[step.time for step in history]])
                progress["original_window_end_time_s"]=window_end
                step_error_tolerance===nothing || (progress["step_error_tolerance"]=step_error_tolerance)
                steps===nothing || (progress["original_requested_steps"]=steps)
            end
            saved_construction=merge(copy(construction.summary),Dict("initial_state"=>construction.initial_state,
                "construction_elapsed_s"=>construction_elapsed_s,"construction_allocated_bytes"=>construction_allocated_bytes))
            get(construction.summary,"initial_rate_available",true) && (saved_construction["initial_rate"]=construction.initial_rate)
            # An immutable file per accepted step avoids removing the prior
            # checkpoint before replacement on Windows. A partial .tmp is
            # never considered an accepted checkpoint.
            path=joinpath(output_dir,"implicit_trajectory_prefix_"*lpad(string(length(history)),6,'0')*".toml")
            ispath(path) && error("implicit prefix checkpoint already exists")
            temporary=path*".tmp"
            open(temporary,"w") do io
                TOML.print(io,toml_safe(Dict("solver"=>progress,"state"=>current,"time_s"=>current_time,
                    "construction"=>saved_construction,"accepted_prefix_trajectory"=>accepted_step_records(history))))
            end
            mv(temporary,path)
        end
        progress_path=joinpath(output_dir,"implicit_search_progress.log")
        ispath(progress_path) && error("implicit search progress log already exists")
        function record_implicit_search_progress(event)
            mkpath(output_dir)
            open(progress_path,"a") do io
                println(io,repr(event))
            end
        end
        parent_guess=use_parent_guess ? native_parent_trajectory_guess(candidate,options["--warm-start-trajectory"],
            options["--warm-start-sha256"],time,dt,steps,tolerance,trajectory_tolerance,y,ydot) : nothing
        if parent_guess!==nothing
            open(joinpath(output_dir,"parent_trajectory_guess.toml"),"w") do io
                TOML.print(io,parent_guess.receipt;sorted=true)
            end
        end
        solve_allocated_bytes = @allocated run = solve_trajectory(candidate; adaptive,max_dt,y0=y,
            start_time=time, dt, steps, end_time, tolerance=trajectory_tolerance,step_error_tolerance,
            acceptance_tolerance=tolerance,max_iterations,plan,linear_solver,
            parent_state_guess=(parent_guess===nothing ? nothing : parent_guess.guess),
            scale_records=(capture_identity_scales ? identity_scale_records : nothing),
            search_refinement=balance_refinement,initial_evaluation=trajectory_start_evaluation,
            on_accepted_step=record_implicit_prefix,
            on_search_progress=record_implicit_search_progress,
            check_accepted_step=balance_refinement===nothing ? nothing : (previous,step)->native_required_prefix_check(candidate,previous,step))
        solve_elapsed_s = (time_ns()-solve_started_ns)/1e9
        trajectory = run.trajectory
        actual_durations=adaptive ? diff(Float64[trajectory_start_time;[step.time for step in trajectory]]) : fill(dt,length(trajectory))
        solve_summary = Dict{String,Any}("kind"=>"implicit_euler", "status"=>String(run.status),
            "dt_s"=>dt, "requested_steps"=>something(steps,length(trajectory)),
            "acceptance_tolerance"=>tolerance,"trajectory_numerical_tolerance"=>trajectory_tolerance,
            "completed_steps"=>count(step->step.status==:converged,trajectory),
            "attempted_steps"=>length(trajectory),
            "trajectory_initial_state"=>trajectory_initial,
            "trajectory_initial_rate"=>copy(ydot),
            "trajectory_initial_rate_known"=>trajectory_initial_rate_is_known(options,construction,y,time),
            "trajectory_initial_time_s"=>time,
            "iterations_by_step"=>[step.iterations for step in trajectory],
            "scaled_residual_norm_by_step"=>[step.residual_norm for step in trajectory],
            "process_id"=>getpid(), "solve_elapsed_s"=>solve_elapsed_s,
            "linear_solver"=>String(linear_solver),
            "solver_allocated_bytes"=>solve_allocated_bytes,
            "execution_plan_stats"=>deepcopy(plan.stats),
            "green_kernel_cache_bytes"=>Base.summarysize(plan.green_kernel_cache),
            "max_dense_jacobian_elements"=>plan.stats["max_dense_jacobian_elements"],
            "failure"=>something(run.failure, ""),
            "equation_blocks"=>sort!([id for (id,op) in candidate.operators if op.kind == :equation]))
        parent_guess===nothing || (solve_summary["parent_trajectory_guess"]=parent_guess.receipt)
        isempty(declared_control_contracts) || (solve_summary["declared_control_contracts"]=declared_control_contracts)
        semantic_conserved_mode && (solve_summary["initial_rate_refinement"]=initial_rate_refinement)
        if semantic_compilation isa FusionConceptStage01.SemanticCompilation
            source_keys=[k for k in ("g2_surface","g2_revolved") if haskey(semantic_compilation.source_map,k)]
            if length(source_keys)==1
                source=semantic_compilation.source_map[only(source_keys)]
                if haskey(source,"design_identity")
                    external_initial=any(k->haskey(options,k),("--y","--ydot","--prepared-state","--resume-trajectory",
                        "--construct-initial-current-continuity-compatible","--phase065-resource-contract"))
                    identity_task=Dict{String,Any}("solver"=>"implicit_euler","dt_s"=>dt,
                        "tolerance"=>tolerance,"trajectory_tolerance"=>trajectory_tolerance,
                        "max_iterations"=>max_iterations,"linear_solver"=>String(linear_solver),
                        "initialization_solver"=>String(initialization_solver),
                        "start_time_s"=>time,"initial_conditions"=>(external_initial ? "external_override_unknown" : "declared_semantics"))
                    if adaptive
                        identity_task["end_time_s"]=window_end
                        step_error_tolerance===nothing || (identity_task["step_error_tolerance"]=step_error_tolerance)
                        identity_task["step_durations_s"]=actual_durations[1:solve_summary["completed_steps"]]
                    else
                        identity_task["steps"]=steps
                    end
                    if run.status==:converged && haskey(construction.summary,"effective_initialization_scales") &&
                            length(identity_scale_records)==length(trajectory)
                        identity_task["effective_scales"]=Dict{String,Any}("schema"=>"solver_scales_v1",
                            "initialization"=>construction.summary["effective_initialization_scales"],"steps"=>identity_scale_records)
                    end
                    identity=FusionConceptStage01.semantic_evaluation_identity(semantic_compilation;numerical_task=identity_task)
                    source["evaluation_identity_inputs"]=identity.evaluation
                    source["evaluation_identity_status"]=external_initial ? "incomplete_external_initial_override" : "declared_model_and_task_recorded"
                end
            end
        end
        if adaptive
            solve_summary["step_durations_s"]=actual_durations[1:solve_summary["completed_steps"]]
            steps===nothing || (solve_summary["original_requested_steps"]=steps)
            solve_summary["original_window_end_time_s"]=window_end
            step_error_tolerance===nothing || (solve_summary["step_error_tolerance"]=step_error_tolerance)
            solve_summary["adaptive"]=true
            if run.status==:converged
                solve_summary["requested_steps"]=length(trajectory)
                if semantic_compilation isa FusionConceptStage01.SemanticCompilation
                    solve_summary["semantic_control_contracts"]=FusionConceptStage01.IR.semantic_control_contracts(
                        semantic_compilation.model;dt=maximum(actual_durations))
                end
            end
        end
        if run.status != :converged
            record_numerical_failure!(solve_summary)
            # Preserve the numerical failure, while separately recording an
            # actual outward initial direction when its rate and residual are
            # known. This reports evidence and never gates the solve.
            direction=try
                FusionConceptStage01.Solvers.initial_domain_direction_evidence(candidate,trajectory_start_evaluation;
                    initial_rate_known=solve_summary["trajectory_initial_rate_known"],dt,tolerance,plan)
            catch err
                Dict{String,Any}("status"=>"unknown","reason"=>sprint(showerror,err))
            end
            solve_summary["initial_domain_direction"]=direction
            get(direction,"status","")=="outward_initial_direction_observed" &&
                push!(solve_summary["failure_classes"],"initial_bound_outward_rate_observed")
            output_dir = isabspath(options["--run-dir"]) ? options["--run-dir"] : joinpath(pwd(), options["--run-dir"])
            mkpath(output_dir)
            open(joinpath(output_dir, "solver_status.toml"), "w") do io
                saved_construction=merge(copy(construction.summary),Dict(
                    "initial_state"=>construction.initial_state,
                    "construction_elapsed_s"=>construction_elapsed_s,
                    "construction_allocated_bytes"=>construction_allocated_bytes))
                get(construction.summary,"initial_rate_available",true) &&
                    (saved_construction["initial_rate"]=construction.initial_rate)
                TOML.print(io, Dict("solver"=>solve_summary, "state"=>run.final_state,
                                    "time_s"=>run.final_time,
                                    "accepted_prefix_trajectory"=>accepted_step_records(trajectory),
                                    "construction"=>toml_safe(saved_construction),
                                    "construction_execution_plan_stats"=>construction_plan_stats,
                                    "last_attempt_state"=>isempty(trajectory) ? Float64[] : trajectory[end].y,
                                    "last_accepted_state"=>run.final_state,
                                    "last_attempt_time_s"=>isempty(trajectory) ? time : trajectory[end].time,
                                    "last_attempt_rate"=>isempty(trajectory) ? Float64[] :
                                        failed_implicit_step_rate(index,trajectory[end].y,run.final_state,last(actual_durations)),
                                    "last_step_residual"=>isempty(trajectory) ? Float64[] : trajectory[end].residual,
                                    "last_step_residual_norm"=>isempty(trajectory) ? -1.0 : trajectory[end].residual_norm,
                                    "last_step_trace"=>isempty(trajectory) ? Any[] : toml_safe(trajectory[end].trace)))
            end
            error("implicit solve returned $(run.status) after $(solve_summary["completed_steps"]) accepted step(s): $(run.failure); status saved to $(joinpath(output_dir, "solver_status.toml"))")
        end
        result = trajectory[end].evaluation
        y, ydot, time = run.final_state, trajectory[end].ydot, run.final_time
        previous = trajectory_initial
        motion_updates = Any[]
        for (step,step_dt) in zip(trajectory,actual_durations)
            update = spatial_motion_update(candidate, index, previous, step.ydot, step_dt)
            push!(motion_updates, update === nothing ? Dict{String,Any}() : Dict{String,Any}(
                "old_cell_measures"=>update.old_measures,
                "new_cell_measures"=>update.new_measures,
                "finite_difference_measure_rate"=>update.finite_measure_rate,
                "swept_face_measure_rate"=>update.swept_measure_rate,
                "geometric_conservation_error"=>update.gcl_error))
            previous = step.y
        end
    elseif solve_kind == "evaluate"
        haskey(options,"--dt") && haskey(options,"--steps") ||
            error("a shared equilibrium/window task requires explicit --dt and --steps")
        dt = parse(Float64,options["--dt"])
        steps = parse(Int,options["--steps"])
        isfinite(dt) && dt > 0 && steps > 0 || error("equilibrium evaluation dt and steps must be positive")
        prefix_steps=haskey(options,"--prefix-steps") ? parse(Int,options["--prefix-steps"]) : steps
        1<=prefix_steps<=steps || error("prefix length must be within the declared full window")
        output_dir = isabspath(options["--run-dir"]) ? options["--run-dir"] : joinpath(pwd(), options["--run-dir"])
        mkpath(output_dir)
        # A saved, possibly unconverged iteration is only a numerical guess.
        # The actual resource initialization above still uses the declared
        # original state and the frozen reference is never replaced.
        steady_guess=copy(y)
        if haskey(options,"--steady-guess")
            saved_guess=TOML.parsefile(options["--steady-guess"])
            steady_guess=_saved_values(get(saved_guess,"state",nothing),"saved steady iteration guess")
            length(steady_guess)==index.unknown_count || error("saved steady guess has a different state dimension")
            open(joinpath(output_dir,"steady_guess_source.toml"),"w") do io
                TOML.print(io,Dict("source"=>options["--steady-guess"],"role"=>"numerical guess only; original frozen resources unchanged"))
            end
        end
        function record_steady_iteration(iteration,current,residual_norm,solver_trace)
            path=joinpath(output_dir,"steady_iteration_progress.toml");temporary=path*".tmp"
            open(temporary,"w") do io
                TOML.print(io,toml_safe(Dict("status"=>"running_not_yet_accepted", "time_s"=>time,
                    "iteration"=>iteration,"state"=>current,"scaled_residual_norm"=>residual_norm,
                    "original_tolerance"=>tolerance,"solver_trace"=>solver_trace)))
            end
            mv(temporary,path;force=true)
        end
        resource_residuals=nothing;resource_acceptance=nothing;resource_fixed=Int[];resource_linearization=nothing
        steady_search_relations=nothing;steady_search_labels=String[]
        if haskey(options,"--phase065-resource-contract")
            resource_snapshot=ev->(semantic_conserved_mode ?
                FusionConceptStage01.Accounting.semantic_initial_inventory_snapshot(semantic_compilation,ev) :
                FusionConceptStage01.Accounting.native_initial_inventory_snapshot(candidate,ev))
            projection=semantic_conserved_mode ? nothing : get(FusionConceptStage01.IR.native_system_energy_contract(candidate),"resource_identity_projection",nothing)
            first_resource=FusionConceptStage01.Accounting.native_frozen_resource_residuals(resource_snapshot(result),contract;identity_projection=projection)
            resource_residuals=ev->begin
                actual=FusionConceptStage01.Accounting.native_frozen_resource_residuals(resource_snapshot(ev),contract;identity_projection=projection)
                actual.labels==first_resource.labels || error("actual resource identities changed during steady solve")
                actual.residuals
            end
            resource_acceptance=ev->get(shared_initial_resource_check(resource_snapshot(ev),contract;identity_projection=projection),"status","")=="passed"
            if !semantic_conserved_mode
                resource_fixed=FusionConceptStage01.Accounting.native_zero_resource_coordinates(candidate,result,contract;identity_projection=projection)
                aggregate_matrix=try
                    FusionConceptStage01.Solvers.aggregate_state_search_matrix(candidate,plan)
                catch err
                    open(joinpath(output_dir,"aggregate_steady_search.toml"),"w") do io
                        TOML.print(io,Dict("status"=>"unavailable","reason"=>sprint(showerror,err),
                            "scope"=>"optional steady numerical search; normal evaluator retains incomplete evidence"))
                    end
                    zeros(0,index.unknown_count)
                end
                if size(aggregate_matrix,1)>0
                    steady_search_relations=ev->aggregate_matrix*ev.y
                    steady_search_labels=["aggregate_search:$i" for i in axes(aggregate_matrix,1)]
                end
            end
            function save_resource_matrix(J,C,z,r,h,basis,fixed)
                for (name,matrix) in (("steady_equation_jacobian.csv",J),("steady_resource_jacobian.csv",C))
                    path=joinpath(output_dir,name);temporary=path*".tmp"
                    open(temporary,"w") do io
                        for row in eachrow(matrix);println(io,join(row,','));end
                    end
                    mv(temporary,path;force=true)
                end
                open(joinpath(output_dir,"steady_resource_linearization.toml"),"w") do io
                    TOML.print(io,toml_safe(Dict("labels"=>vcat(first_resource.labels,steady_search_labels),"scaled_state"=>z,
                        "equation_residual"=>r,"resource_residual"=>h,"fixed_state_indices"=>fixed,
                        "direction_indices"=>[d.indices for d in basis],"direction_weights"=>[d.weights for d in basis])))
                end
            end
            resource_linearization=save_resource_matrix
        end
        equilibrium = solve_steady(candidate; y0=steady_guess, time, tolerance, max_iterations,linear_solver,
            on_accepted_iteration=record_steady_iteration,resource_residuals,resource_acceptance,
            fixed_state_indices=resource_fixed,on_resource_linearization=resource_linearization,
            search_relations=steady_search_relations)
        equilibrium.status == :converged || begin
            output_dir = isabspath(options["--run-dir"]) ? options["--run-dir"] : joinpath(pwd(), options["--run-dir"])
            mkpath(output_dir)
            summary = Dict("kind"=>"steady_before_window", "status"=>String(equilibrium.status),
                "iterations"=>equilibrium.iterations,"scaled_residual_norm"=>equilibrium.residual_norm,
                "failure"=>something(equilibrium.failure,""))
            record_numerical_failure!(summary)
            open(joinpath(output_dir,"solver_status.toml"),"w") do io
                TOML.print(io,toml_safe(Dict("solver"=>summary,"state"=>equilibrium.y,
                    "residual"=>equilibrium.residual,"time_s"=>equilibrium.time,"solver_trace"=>equilibrium.trace)))
            end
            error("equilibrium solve returned $(equilibrium.status): $(equilibrium.failure)")
        end
        if haskey(options,"--phase065-resource-contract")
            # The steady solver may change differential state values. The
            # pre-construction resource check alone therefore cannot establish
            # that the actual window starts within the same frozen budget.
            snapshot=try
                semantic_conserved_mode ? FusionConceptStage01.Accounting.semantic_initial_inventory_snapshot(semantic_compilation,equilibrium.evaluation) :
                    FusionConceptStage01.Accounting.native_initial_inventory_snapshot(candidate,equilibrium.evaluation)
            catch err
                Dict{String,Any}("status"=>"incomplete","reason"=>sprint(showerror,err))
            end
            projection=semantic_conserved_mode ? nothing : get(FusionConceptStage01.IR.native_system_energy_contract(candidate),"resource_identity_projection",nothing)
            equilibrium_resource=Dict{String,Any}(shared_initial_resource_check(snapshot,contract;identity_projection=projection))
            equilibrium_resource["initial_inventory_snapshot"]=snapshot
            output_dir = isabspath(options["--run-dir"]) ? options["--run-dir"] : joinpath(pwd(), options["--run-dir"])
            mkpath(output_dir)
            open(joinpath(output_dir,"equilibrium_resource_check.toml"),"w") do io
                TOML.print(io,toml_safe(equilibrium_resource))
            end
            equilibrium_resource["status"]=="passed" || error("actual equilibrium resource preflight rejected: $(equilibrium_resource["status"])")
        end
        trajectory_start_evaluation = equilibrium.evaluation
        y, ydot, time = equilibrium.y, equilibrium.ydot, equilibrium.time
        output_dir = isabspath(options["--run-dir"]) ? options["--run-dir"] : joinpath(pwd(), options["--run-dir"])
        mkpath(output_dir)
        function record_steady_prefix(history,current,current_time)
            status=Dict{String,Any}("kind"=>"steady_plus_implicit_window","status"=>"running",
                "equilibrium_status"=>"converged","equilibrium_scaled_residual_norm"=>equilibrium.residual_norm,
                "dt_s"=>dt,"requested_steps"=>steps,"completed_steps"=>length(history),"process_id"=>getpid(),
                "acceptance_tolerance"=>tolerance,"trajectory_numerical_tolerance"=>trajectory_tolerance,
                "linear_solver"=>String(linear_solver),"trajectory_initial_rate_known"=>true,
                "trajectory_initial_state"=>equilibrium.y,"trajectory_initial_rate"=>equilibrium.ydot,
                "trajectory_initial_time_s"=>equilibrium.time)
            path=joinpath(output_dir,"steady_trajectory_prefix.toml");temporary=path*".tmp"
            open(temporary,"w") do io
                TOML.print(io,toml_safe(Dict("solver"=>status,"state"=>current,"time_s"=>current_time,
                    "accepted_prefix_trajectory"=>accepted_step_records(history))))
            end
            mv(temporary,path;force=true)
        end
        record_steady_prefix(LawSolveResult[],y,time)
        function record_step_linearization(step,step_time,J,z,r,work,rows,previous,columns,basis)
            save_implicit_step_linearization(output_dir,step,step_time,J,z,r,work,rows,previous,columns,basis)
        end
        balance_refinement=(!semantic_conserved_mode && (haskey(options,"--phase065-resource-contract") || native_requires_balance_prefix(candidate))) ?
            (previous,current)->native_balance_search_refined(candidate,previous,current) : nothing
        run = solve_trajectory(candidate; adaptive=false, y0=y, start_time=time, dt, steps=prefix_steps,
                               tolerance, max_iterations,linear_solver,on_accepted_step=record_steady_prefix,
                               search_refinement=balance_refinement,initial_evaluation=trajectory_start_evaluation,
                               check_accepted_step=balance_refinement===nothing ? nothing : (previous,step)->native_required_prefix_check(candidate,previous,step),
                               on_step_linearization=balance_refinement===nothing ? nothing : record_step_linearization)
        trajectory = run.trajectory
        solve_summary = Dict{String,Any}("kind"=>"steady_plus_implicit_window","input_config"=>abspath(config),
            "equilibrium_status"=>String(equilibrium.status),
            "equilibrium_iterations"=>equilibrium.iterations,
            "equilibrium_scaled_residual_norm"=>equilibrium.residual_norm,
            "status"=>String(run.status),"dt_s"=>dt,"requested_steps"=>steps,"linear_solver"=>String(linear_solver),
            "trajectory_initial_rate_known"=>true,"trajectory_initial_state"=>copy(equilibrium.y),
            "trajectory_initial_rate"=>copy(equilibrium.ydot),"trajectory_initial_time_s"=>equilibrium.time,
            "acceptance_tolerance"=>tolerance,"trajectory_numerical_tolerance"=>trajectory_tolerance,"process_id"=>getpid(),
            "completed_steps"=>count(step->step.status==:converged,trajectory),
            "attempted_steps"=>length(trajectory),
            "iterations_by_step"=>[step.iterations for step in trajectory],
            "scaled_residual_norm_by_step"=>[step.residual_norm for step in trajectory],
            "failure"=>something(run.failure,""),
            "equation_blocks"=>sort!([id for (id,op) in candidate.operators if op.kind==:equation]))
        if run.status != :converged
            record_numerical_failure!(solve_summary)
            output_dir = isabspath(options["--run-dir"]) ? options["--run-dir"] : joinpath(pwd(), options["--run-dir"])
            mkpath(output_dir)
            failed_rate=isempty(trajectory) ? Float64[] :
                failed_implicit_step_rate(index,trajectory[end].y,run.final_state,dt)
            open(joinpath(output_dir,"solver_status.toml"),"w") do io
                TOML.print(io,Dict("solver"=>solve_summary,"state"=>run.final_state,
                    "time_s"=>run.final_time,"last_step_residual"=>isempty(trajectory) ? Float64[] : trajectory[end].residual,
                    "last_step_residual_norm"=>isempty(trajectory) ? -1.0 : trajectory[end].residual_norm,
                    "failed_step_state"=>isempty(trajectory) ? Float64[] : trajectory[end].y,
                    "failed_step_rate"=>failed_rate,
                    "failed_step_rate_source"=>"backward-Euler difference between actual failed and last accepted states",
                    "solver_reported_failed_step_rate"=>isempty(trajectory) ? Float64[] : trajectory[end].ydot,
                    "failed_step_time_s"=>isempty(trajectory) ? run.final_time : trajectory[end].time,
                    "failed_step_trace"=>isempty(trajectory) ? Any[] : toml_safe(trajectory[end].trace),
                    "accepted_prefix_trajectory"=>accepted_step_records(trajectory)))
            end
            error("equilibrium dynamic window returned $(run.status) after $(solve_summary["completed_steps"]) accepted step(s): $(run.failure)")
        end
        if prefix_steps<steps
            # A requested checkpoint is an actual prefix, never a complete
            # task or replacement of the declared full-window protocol.
            prefix=copy(solve_summary);prefix["requested_steps"]=prefix_steps
            prefix["original_requested_steps"]=steps;prefix["full_window_status"]="incomplete"
            account=semantic_conserved_mode ? Dict{String,Any}("status"=>"incomplete","reason"=>"native prefix account unavailable") :
                native_spatial_account_for_trajectory(candidate,trajectory_start_evaluation,trajectory;compute_stability=false)
            spatial_issues=get(account,"issues",["spatial account unavailable"])
            pointwise=get(account,"pointwise_state_account",Dict())
            pointwise_issues=get(pointwise,"issues",["pointwise account unavailable"])
            derived=get(get(account,"derived_energy_balances",Dict()),"balances",Dict())
            declarations=FusionConceptStage01.Accounting.native_derived_energy_inventory_declarations(candidate)
            required=[String(id) for (id,d) in declarations if d isa AbstractDict && haskey(d,"balance_equation")]
            derived_ok=all(id->haskey(derived,id) && get(derived[id],"status","")=="computed",required)
            aggregate=if any(op->haskey(op.metadata,"native_material_aggregate_view"),values(candidate.operators))
                try
                    samples=Evaluation[trajectory_start_evaluation;[step.evaluation for step in trajectory]]
                    material=FusionConceptStage01.Accounting.native_rebuild_material_account(candidate,samples)
                    FusionConceptStage01.Accounting.native_material_aggregate_view_report(candidate,samples,material)
                catch err
                    Dict{String,Any}("status"=>"incomplete","reason"=>sprint(showerror,err))
                end
            else
                Dict{String,Any}("status"=>"not_applicable")
            end
            aggregate_ok=get(aggregate,"status","") in ("partial","not_applicable")
            check=Dict{String,Any}("status"=>(isempty(spatial_issues) && isempty(pointwise_issues) && derived_ok && aggregate_ok ? "passed" : "incomplete"),
                "scope"=>"actual accepted prefix only; full declared window remains incomplete",
                "original_requested_steps"=>steps,"prefix_steps"=>prefix_steps,"physical_residual_tolerance"=>tolerance,
                "actual_step_residuals"=>[x.residual_norm for x in trajectory],
                "spatial_issues"=>spatial_issues,"pointwise_issues"=>pointwise_issues,
                "required_derived_balances"=>required,"derived_balances_passed"=>derived_ok,
                "declared_material_aggregate"=>aggregate)
            open(joinpath(output_dir,"prefix_balance_check.toml"),"w") do io;TOML.print(io,toml_safe(check));end
            result=trajectory[end].evaluation
            save_result(joinpath(output_dir,"result.toml"),config,candidate,result;solve_summary=prefix,
                trajectory,construction=construction.summary,native_spatial_account=account)
            println("actual prefix balance: ",check["status"],"; full window remains incomplete")
            return
        end
        result = trajectory[end].evaluation
        y, ydot, time = run.final_state, trajectory[end].ydot, run.final_time
        previous = copy(trajectory_start_evaluation.y)
        motion_updates = Any[]
        for step in trajectory
            update = spatial_motion_update(candidate,index,previous,step.ydot,dt)
            push!(motion_updates, update === nothing ? Dict{String,Any}() : Dict(
                "old_cell_measures"=>update.old_measures,"new_cell_measures"=>update.new_measures,
                "finite_difference_measure_rate"=>update.finite_measure_rate,
                "swept_face_measure_rate"=>update.swept_measure_rate,
                "geometric_conservation_error"=>update.gcl_error))
            previous = step.y
        end
    elseif !isempty(solve_kind)
        error("--solve must be steady or implicit")
    elseif haskey(options, "--step")
        step_size = parse(Float64, options["--step"])
        isfinite(step_size) && step_size > 0 || error("--step must be finite and positive")
        y_next = copy(y)
        for block in index.blocks
            block.rate_range === nothing && continue
            y_next[block.value_range] .+= (step_size / block.rate_conversion) .* ydot[block.rate_range]
        end
        step_result = assemble_residual(candidate, ydot, y_next, time + step_size)
        spatial_update = spatial_motion_update(candidate, index, y, ydot, step_size)
    end

    println(output_io,"candidate: ", candidate.id, " — ", candidate.name)
    println(output_io,"F(ydot,y,t): unknowns=", result.state_index.unknown_count,
            " (differential=", result.state_index.differential_count,
            ", algebraic=", result.state_index.unknown_count-result.state_index.differential_count,
            "), residuals=", length(result.residual), ", t=", result.time, " s")
    println(output_io,"state index:")
    for block in result.state_index.blocks
        println(output_io,"  ", block.operator_id, " ", block.role, " indices ", first(block.value_range), ":", last(block.value_range),
                " [", block.unit, "] = ", display_value(result.y[block.value_range]))
    end
    println(output_io,"equation residuals:")
    for id in sort!(collect(keys(result.residual_by_equation)))
        println(output_io,"  ", id, " = ", display_value(result.residual_by_equation[id]))
        if trace
            for node_id in sort!(collect(keys(result.equation_traces[id])))
                println(output_io,"    ", node_id, " = ", display_value(result.equation_traces[id][node_id]))
            end
        end
    end
    println(output_io,"assembled residual vector = ", display_value(result.residual))
    if solve_summary !== nothing
        println(output_io,"common solver: ", solve_summary["kind"], " status=", solve_summary["status"],
                ", completed steps=", get(solve_summary,"completed_steps",0),
                ", scaled residual=", get(solve_summary,"scaled_residual_norm",
                    maximum(get(solve_summary,"scaled_residual_norm_by_step",[NaN]))))
    end
    if step_result !== nothing
        println(output_io,"explicit Euler update: dt=", step_size, " s, t=", step_result.time,
                " s, updated unknowns=", length(step_result.y),
                ", residual norm=", round(sqrt(sum(abs2, step_result.residual)); sigdigits=8))
        println(output_io,"updated residual vector = ", display_value(step_result.residual))
        if spatial_update !== nothing
            println(output_io,"mesh measure update = ", display_value(spatial_update.old_measures),
                    " -> ", display_value(spatial_update.new_measures),
                    "; max GCL defect = ", maximum(abs, spatial_update.gcl_error; init=0.0))
        end
    end
    evaluation_save_started_ns=time_ns()
    native_account = nothing
    actual_initial_rate_known = solve_kind=="evaluate" ||
        (solve_summary isa AbstractDict && get(solve_summary,"trajectory_initial_rate_known",false)===true)
    has_native_spatial=any(op.kind==:equation && any(node.op==:spatial_balance for node in values(op.ast)) for op in values(candidate.operators))
    if has_native_spatial && (semantic_compilation===nothing || semantic_graph_mode) &&
       trajectory !== nothing && trajectory_start_evaluation isa Evaluation && solve_summary !== nothing &&
       get(solve_summary,"status","") == "converged"
        native_account=native_spatial_account_for_trajectory(candidate,trajectory_start_evaluation,trajectory;
            include_initial=actual_initial_rate_known,stability_tolerance=trajectory_tolerance)
        println(output_io,"native shared spatial account: ",native_account["status"],"; full native evaluation remains ",native_account["full_evaluation"])
    end
    semantic_reference = nothing
    if semantic_compilation !== nothing && !semantic_graph_mode
        if semantic_conserved_mode
            semantic_reference=FusionConceptStage01.Accounting.semantic_conserved_report(
                semantic_compilation,trajectory_start_evaluation,trajectory;initial_rate_known=actual_initial_rate_known)
            if haskey(options,"--semantic-oracle")
                reference_path=options["--semantic-oracle"]
                isfile(reference_path) || error("optional semantic reference file does not exist: $reference_path")
                FusionConceptStage01.Accounting.semantic_apply_compatible_reference!(semantic_reference,semantic_compilation,trajectory_start_evaluation,trajectory,TOML.parsefile(reference_path))
            end
        else
            error("semantic scalar input was not imported to the conserved evaluator")
        end
    end
    saved_construction=merge(copy(construction.summary),
        Dict("construction_elapsed_s"=>construction_elapsed_s,
             "construction_allocated_bytes"=>construction_allocated_bytes,
             "initial_state"=>construction.initial_state,
             "trajectory_linear_solver"=>String(linear_solver),
             "execution_plan_stats"=>construction_plan_stats))
    get(construction.summary,"initial_rate_available",true) &&
        (saved_construction["initial_rate"]=construction.initial_rate)
    if solve_summary isa AbstractDict && get(get(solve_summary,"initial_rate_refinement",Dict()),"status","")=="refined_original_balances"
        saved_construction["pre_refinement_initial_rate"]=copy(construction.initial_rate)
        saved_construction["initial_rate"]=copy(solve_summary["trajectory_initial_rate"])
        saved_construction["initial_rate_refinement"]=deepcopy(solve_summary["initial_rate_refinement"])
    end
    output_path = save_result(joinpath(output_dir, "result.toml"), config, candidate, result;
                              step_result, step_size, spatial_update,
                              solve_summary, trajectory, motion_updates,
                              construction=saved_construction,
                              semantic_compilation=(semantic_compilation===nothing ? nothing : semantic_compilation.report),
                              semantic_reference,semantic_probes,native_spatial_account=native_account)
    println(output_io,"result file: ", output_path)
    if haskey(options,"--phase065-resource-contract") || haskey(options,"--phase065-stage-timing")
        open(joinpath(output_dir,"phase_timing.toml"),"w") do io
            TOML.print(io,Dict("construction_initialization_s"=>construction_elapsed_s,
                "integration_s"=>(solve_summary===nothing ? 0.0 : get(solve_summary,"solve_elapsed_s",0.0)),
                "evaluation_and_save_s"=>(time_ns()-evaluation_save_started_ns)/1e9))
        end
    end
    if semantic_reference !== nothing
        if semantic_conserved_mode
            println(output_io,"semantic conserved account: ",semantic_reference["status"],
                ", declared objective result=",semantic_reference["result_status"],
                ", operating regime=",get(semantic_reference["system_energy"],"operating_regime","unverified"))
        else
            println(output_io,"semantic reference audit: ",semantic_reference["status"],
                ", independent balance defect=",semantic_reference["checks"]["independent_system_energy_balance"]["relative_defect"])
        end
        semantic_reference["status"]==(semantic_conserved_mode ? "computed" : "passed") ||
            error("semantic reference audit failed; result preserved at $output_path")
    end
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    if !isempty(ARGS) && ARGS[1] == "--phase07-reference"
        include("phase07_reference.jl")
        phase07_reference_dispatch(ARGS)
    elseif !isempty(ARGS) && ARGS[1] == "--phase07-audit"
        include("phase07_reference.jl")
        phase07_audit_dispatch(ARGS)
    elseif !isempty(ARGS) && ARGS[1] == "--phase07-fit"
        include("phase07_source_basis.jl")
        phase07_fit_dispatch(ARGS)
    elseif !isempty(ARGS) && ARGS[1] == "--phase07-revision-diagnostic"
        include("phase07_source_basis.jl")
        include("phase07_revision.jl")
        phase07_revision_diagnostic(ARGS)
    elseif !isempty(ARGS) && ARGS[1] == "--phase07-revision-train"
        include("phase07_source_basis.jl")
        include("phase07_revision.jl")
        phase07_revision_train(ARGS)
    elseif !isempty(ARGS) && ARGS[1] == "--phase07-revision-validate"
        include("phase07_source_basis.jl")
        include("phase07_revision.jl")
        phase07_revision_validate(ARGS)
    elseif !isempty(ARGS) && ARGS[1] == "--phase07-revision-integration-audit"
        include("phase07_source_basis.jl")
        include("phase07_revision.jl")
        phase07_revision_integration_audit(ARGS)
    elseif !isempty(ARGS) && ARGS[1] == "--phase07-domain-production-audit"
        include("phase07_source_basis.jl")
        include("phase07_revision.jl")
        phase07_domain_production_audit(ARGS)
    elseif !isempty(ARGS) && ARGS[1] == "--phase07-poynting-audit"
        include("phase07_poynting_audit.jl")
        phase07_poynting_audit(ARGS)
    elseif !isempty(ARGS) && ARGS[1] == "--phase07-validate"
        include("phase07_source_basis.jl")
        phase07_predict_dispatch(ARGS)
    elseif !isempty(ARGS) && ARGS[1] == "--phase07-holdout-input"
        include("phase07_source_basis.jl")
        phase07_holdout_input_dispatch(ARGS)
    elseif !isempty(ARGS) && ARGS[1] == "--phase07-holdout-reference"
        include("phase07_source_basis.jl")
        include("phase07_reference.jl")
        phase07_holdout_reference_dispatch(ARGS)
    elseif !isempty(ARGS) && ARGS[1] == "--conduction-reference"
        length(ARGS)==5 && ARGS[2]=="--input" && ARGS[4]=="--output" ||
            error("usage: scripts/run.jl --conduction-reference --input FILE --output FILE")
        run(`python $(joinpath(@__DIR__, "r05_transient_cylinder_reference.py")) $(ARGS[3]) $(ARGS[5])`)
    elseif !isempty(ARGS) && ARGS[1] == "--semantic-search"
        run(`python $(joinpath(@__DIR__, "law_semantic_search.py")) $(ARGS[2:end]) --launcher-start $(string(RUN_PROCESS_START_UNIX))`)
    else
        if "--phase07-model" in ARGS
            include("phase07_source_basis.jl")
            include("phase07_revision.jl")
        end
        main(ARGS)
    end
end
