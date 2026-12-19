"""Enumerate missing thermal links using an existing typed transfer process.

The existing process supplies the constitutive category and explicit geometry
and material inputs. No external energy boundary, parameter value, or loss is
invented. The two temperature inputs and the paired energy contributions must
refer to the same two inventories.
"""
function semantic_thermal_transfer_matches(compilation::SemanticCompilation)
    model=compilation.model
    thermal=sort!([id for (id,s) in model.stores if s.thermal && s.quantity=="energy" &&
        s.state_role=="differential" && s.energy_role=="inventory"])
    existing=Set{Tuple{String,String}}()
    donors=SemanticConservedProcess[]
    for p in values(model.conserved_processes)
        p.balance_kind=="internal_exchange" && isempty(p.expression) && length(p.contributions)==2 || continue
        haskey(p.inputs,"temperature_from") && haskey(p.inputs,"temperature_to") || continue
        from=p.inputs["temperature_from"];to=p.inputs["temperature_to"]
        startswith(from,"temperature:") && startswith(to,"temperature:") || continue
        a=from[length("temperature:")+1:end];b=to[length("temperature:")+1:end]
        a in thermal && b in thermal || continue
        signs=Dict(c.store_id=>c.coefficient for c in p.contributions)
        get(signs,a,0.0)==-1.0 && get(signs,b,0.0)==1.0 || continue
        all(c->unit_compatible(parse_si_unit(c.coefficient_unit),parse_si_unit("1")),p.contributions) || continue
        push!(existing,Tuple(sort([a,b])));push!(donors,p)
    end
    matches=NamedTuple[]
    for donor in sort!(donors;by=p->p.id), i in eachindex(thermal), j in i+1:length(thermal)
        a,b=thermal[i],thermal[j]
        (a,b) in existing && continue
        push!(matches,(layer="G1",rule="insert_typed_thermal_transfer",donor=donor.id,
            from_store=a,to_store=b,category=donor.required_closure_category))
    end
    matches
end

"""Insert the matched conservative link into the typed semantic model."""
function semantic_insert_thermal_transfer(compilation::SemanticCompilation,match; child_id::String)
    any(m->m==match,semantic_thermal_transfer_matches(compilation)) ||
        throw(ArgumentError("thermal transfer match is stale or incompatible"))
    m=compilation.model; donor=m.conserved_processes[match.donor]
    used=union(Set(keys(m.stores)),Set(keys(m.conserved_processes)),Set(keys(m.computed_processes)),
        Set(keys(m.parameters)),Set(keys(m.boundaries)))
    id=unique_operator_id(used,"semantic_thermal_transfer")
    inputs=copy(donor.inputs)
    inputs["temperature_from"]="temperature:"*match.from_store
    inputs["temperature_to"]="temperature:"*match.to_store
    contributions=[SemanticContribution(match.from_store,-1.0,"1"),SemanticContribution(match.to_store,1.0,"1")]
    process=SemanticConservedProcess(id,donor.required_closure_category,inputs,contributions,
        copy(donor.conservation_laws),"",Dict{String,ASTNode}(),"","internal_exchange",nothing,
        Dict{String,String}(),Dict{String,Any}[],donor.account_role,deepcopy(donor.model_error))
    processes=copy(m.conserved_processes); processes[id]=process
    task=deepcopy(m.physical_task)
    contract=get(task,"system_energy_contract",nothing)
    contract isa AbstractDict || throw(ArgumentError("thermal link needs an explicit system energy contract"))
    required=get(contract,"required_contributions",nothing)
    required isa AbstractVector || throw(ArgumentError("thermal link needs explicit contribution coverage"))
    append!(required,[id*":"*match.from_store,id*":"*match.to_store])
    child=SemanticModel(m.model_id,child_id,m.candidate_name,m.format_version,m.regions,m.stores,
        m.boundaries,m.processes,m.closures,m.declared_g3,m.constraints,m.parameters,processes,
        m.algebraic_relations,m.computed_processes,m.residual_relations,m.derived_relations,task,m.surface_sources)
    # Reassembly performs port, unit, model-domain and contribution checks.
    lower_semantic_model(child)
    child
end
