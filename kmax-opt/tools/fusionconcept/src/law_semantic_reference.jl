"""Optionally compare unit-bearing report metrics with an external reference.

The reference is a validation input, never a candidate admission requirement.
This comparison does not establish that the reference is physically correct.
"""
function semantic_reference_comparison(report::AbstractDict,reference::AbstractDict)
    specs=get(reference,"comparisons",nothing)
    specs isa AbstractVector && !isempty(specs) || return Dict{String,Any}(
        "status"=>"incomplete","reason"=>"reference comparisons are missing")
    rows=Dict{String,Any}()
    for spec in specs
        spec isa AbstractDict || throw(ArgumentError("reference comparison must be a table"))
        id=String(get(spec,"id",""));!isempty(id) && !haskey(rows,id) || throw(ArgumentError("reference comparison IDs must be nonempty and unique"))
        row=Dict{String,Any}()
        try
            path=get(spec,"path",nothing);path isa AbstractVector && !isempty(path) && all(x->x isa AbstractString,path) ||
                throw(ArgumentError("reference metric path must be a list of keys"))
            value_key=String(get(spec,"value_key","value"));node=report
            for key in path
                node isa AbstractDict && haskey(node,key) || throw(ArgumentError("reference metric path is unavailable"))
                node=node[key]
            end
            node isa AbstractDict && haskey(node,"unit") && haskey(node,value_key) || throw(ArgumentError("reference metric lacks unit or value"))
            value=node[value_key];expected=get(spec,"expected",nothing)
            value isa Real && !(value isa Bool) && isfinite(value) && expected isa Real && !(expected isa Bool) && isfinite(expected) ||
                throw(ArgumentError("reference or computed value is nonfinite"))
            unit=String(get(spec,"unit",""));actual=Float64(value)*unit_conversion_factor(parse_si_unit(String(node["unit"])),parse_si_unit(unit))
            atol=get(spec,"absolute_tolerance",nothing);rtol=get(spec,"relative_tolerance",nothing)
            atol isa Real && rtol isa Real && isfinite(atol) && isfinite(rtol) && atol>=0 && rtol>=0 && (atol>0 || rtol>0) ||
                throw(ArgumentError("reference tolerances must be explicit finite nonnegative values"))
            limit=Float64(atol)+Float64(rtol)*max(abs(actual),abs(Float64(expected)))
            error=abs(actual-Float64(expected))
            merge!(row,Dict{String,Any}("status"=>(error<=limit ? "consistent" : "reference_mismatch"),
                "path"=>String.(path),"value_key"=>value_key,"actual"=>actual,"expected"=>Float64(expected),
                "unit"=>unit,"absolute_error"=>error,"tolerance"=>limit))
        catch err
            row["status"]="incomplete";row["reason"]=sprint(showerror,err)
        end
        rows[id]=row
    end
    status=any(r->r["status"]=="reference_mismatch",values(rows)) ? "reference_mismatch" :
        any(r->r["status"]=="incomplete",values(rows)) ? "incomplete" : "consistent"
    Dict{String,Any}("status"=>status,"comparisons"=>rows,
        "source"=>String(get(reference,"source","unknown")),
        "scope"=>"optional numerical comparison; no independent physical validation is inferred")
end

function semantic_apply_reference!(report::AbstractDict,reference::AbstractDict)
    comparison=semantic_reference_comparison(report,reference)
    report["reference_comparison"]=comparison
    if comparison["status"]!="consistent"
        report["physics_decision_before_reference"]=report["result_status"]
        report["result_status"]="not_evaluated"
        capability=report["capabilities"]["full_evaluation"]
        capability["status"]="incomplete"
        gaps=String[String(x) for x in capability["gaps"]]
        push!(gaps,comparison["status"]=="reference_mismatch" ? "independent reference mismatch" : "reference comparison incomplete")
        capability["gaps"]=gaps
        failure=report["assessment"]["failure"]
        cls=comparison["status"]=="reference_mismatch" ? "reference_mismatch" : "unknown_or_incomplete_metrics"
        classes=String[String(x) for x in failure["classes"]]
        filter!(!=("none"),classes)
        cls in classes || push!(classes,cls)
        failure["classes"]=classes
        failure["classification"]=="none" && (failure["classification"]=cls)
    end
    report
end
