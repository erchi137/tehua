"""Read explicitly owned spatial energy inventories from declaring equations."""
function native_spatial_energy_inventory_declarations(candidate::Candidate)
    declarations=Dict{String,Any}()
    for (id,op) in candidate.operators
        haskey(op.metadata,"native_spatial_energy_inventory") || continue
        op.kind==:equation || throw(ArgumentError("spatial energy inventory must be declared on its equation"))
        raw=op.metadata["native_spatial_energy_inventory"];raw isa AbstractDict || throw(ArgumentError("spatial energy inventory metadata must be a table"))
        inventory=String(get(raw,"id",""));isempty(inventory) && throw(ArgumentError("energy inventory id is required"))
        haskey(declarations,inventory) && throw(ArgumentError("duplicate spatial energy inventory id"))
        haskey(raw,"equation") && String(raw["equation"])!=id && throw(ArgumentError("inventory equation differs from declaring operator"))
        declarations[inventory]=merge(Dict{String,Any}(String(k)=>v for (k,v) in raw),Dict("equation"=>id))
    end
    declarations
end

"""Account explicitly owned spatial energy components from actual local balances.

Only the declared subset is counted. No complete inventory, loss, boundary,
conversion, gain or full-system assessment is implied.
"""
function native_spatial_energy_inventory_report(candidate::Candidate,spatial::AbstractDict,declarations::AbstractDict)
    eqs=get(spatial,"equations",Dict());eqs isa AbstractDict || throw(ArgumentError("spatial equations are unavailable"))
    owners=Dict{String,Int}();states=Dict{String,Int}()
    for d in values(declarations)
        d isa AbstractDict || continue
        owner=String(get(d,"owner",""));isempty(owner) || (owners[owner]=get(owners,owner,0)+1)
        eqid=String(get(d,"equation",""))
        if haskey(eqs,eqid) && haskey(eqs[eqid],"state_operator")
            state=String(eqs[eqid]["state_operator"]);states[state]=get(states,state,0)+1
        end
    end
    records=Dict{String,Any}();issues=String[]
    for (rawid,decl) in declarations
        id=String(rawid);record=Dict{String,Any}("status"=>"incomplete");records[id]=record
        try
            decl isa AbstractDict || throw(ArgumentError("energy inventory declaration must be a table"))
            all(k->haskey(decl,k) && decl[k] isa AbstractString && !isempty(strip(decl[k])),("equation","owner","basis")) ||
                throw(ArgumentError("energy inventory requires equation, owner and basis"))
            eqid=String(decl["equation"]);owner=String(decl["owner"])
            owners[owner]==1 || throw(ArgumentError("energy inventory owner is repeated"))
            haskey(eqs,eqid) || throw(ArgumentError("declared energy equation is absent"))
            eq=eqs[eqid];get(eq,"status","")=="computed" || throw(ArgumentError("energy equation balance is incomplete"))
            stateid=String(eq["state_operator"]);states[stateid]==1 || throw(ArgumentError("energy state is claimed more than once"))
            state=candidate.operators[stateid];dim=Int(eq["spatial_dimension"])
            unit=unit_multiply(state.outputs["value"].type.physical.unit,unit_power(parse_si_unit("m"),dim))
            factor=unit_conversion_factor(unit,parse_si_unit("J"));components=eq["components"]
            length(components)==1 || throw(ArgumentError("spatial energy inventory requires a scalar field"))
            c=only(components);all(k->haskey(c,k) && c[k] isa Real && isfinite(c[k]),("initial","final","delta","defect")) ||
                throw(ArgumentError("spatial energy values are missing or nonfinite"))
            merge!(record,Dict{String,Any}("status"=>"computed","equation"=>eqid,"state_operator"=>stateid,
                "owner"=>owner,"basis"=>String(decl["basis"]),"unit"=>"J","initial_J"=>Float64(c["initial"])*factor,
                "final_J"=>Float64(c["final"])*factor,"delta_J"=>Float64(c["delta"])*factor,
                "local_balance_defect_J"=>Float64(c["defect"])*factor,"cell_measure_mode"=>String(eq["cell_measure_mode"]),
                "physical_sources"=>"unknown"))
        catch err
            record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records)||!isempty(issues) ? "incomplete" : "partial"),
        "inventories"=>records,"issues"=>issues,"full_evaluation"=>"incomplete",
        "scope"=>"explicitly owned spatial energy subset only; total ownership, physical sources and full system unknown")
end
