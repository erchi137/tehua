"""Check the saved per-face traces consumed by native energy decomposition."""
function native_energy_face_saved_compatibility(candidate::Candidate,samples::AbstractVector{<:Evaluation},saved_steps,ownership::AbstractDict;rtol::Real=1e-10)
    saved_steps isa AbstractVector && length(samples)==length(saved_steps) && !isempty(samples) ||
        throw(ArgumentError("saved face checks require the actual saved prefix"))
    records=Dict{String,Any}[];issues=String[]
    for (id,inventory) in get(ownership,"inventories",Dict())
        eq=String(inventory["equation"]);op=candidate.operators[eq]
        nodes=[name for (name,node) in op.ast if node.op==:spatial_balance]
        length(nodes)==1 || throw(ArgumentError("energy face account requires one spatial primitive"))
        name=only(nodes)
        for k in eachindex(samples), suffix in ("face_flux_integrals","relative_advection_flux_integrals","face_vertices","face_neighbor","open_boundary_flux_total")
            key=name*"."*suffix;row=Dict{String,Any}("inventory"=>String(id),"step"=>k,"trace"=>key,"status"=>"incomplete");push!(records,row)
            try
                now=get(samples[k].equation_traces,eq,Dict());old=get(get(saved_steps[k],"equation_traces",Dict()),eq,Dict())
                haskey(now,key) && haskey(old,key) || throw(ArgumentError("saved face component trace is missing"))
                a=saved_trace_vector(now[key]);b=saved_trace_vector(old[key])
                length(a)==length(b) && all(isfinite,a) && all(isfinite,b) || throw(ArgumentError("saved face trace shape or values differ"))
                rel=maximum((abs(a[j]-b[j])/max(abs(a[j]),abs(b[j]),1e-300) for j in eachindex(a));init=0.0)
                rel<=rtol || throw(ArgumentError("saved face component or topology differs"))
                row["status"]="consistent";row["max_relative_difference"]=rel
            catch err
                row["reason"]=sprint(showerror,err);push!(issues,"$id step $k $key: $(row["reason"])")
            end
        end
    end
    Dict{String,Any}("status"=>(!isempty(records)&&isempty(issues) ? "consistent" : "incomplete"),
        "comparisons"=>records,"issues"=>issues,"scope"=>"actual saved per-face energy flux and topology traces")
end

"""Split measured FV energy face transport into its actual algebraic parts.

Advection is not automatically a material-energy boundary and the remainder
is not automatically classified as heat.  Such assignments require the
declared physical connection, including an associated material account.
"""
function native_energy_face_partition_report(candidate::Candidate,samples::AbstractVector{<:Evaluation},spatial::AbstractDict,ownership::AbstractDict;tolerance::Real=1e-10)
    length(samples)>=2 && all(s->s.candidate_id==candidate.id,samples) || throw(ArgumentError("actual energy face samples are required"))
    widths=diff([s.time for s in samples]);all(x->isfinite(x)&&x>0,widths) || throw(ArgumentError("invalid energy face times"))
    get(ownership,"status","")=="partial" || throw(ArgumentError("spatial energy ownership is incomplete"))
    records=Dict{String,Any}();issues=String[]
    for (rawid,inv) in get(ownership,"inventories",Dict())
        id=String(rawid);record=Dict{String,Any}("status"=>"incomplete");records[id]=record
        try
            get(inv,"status","")=="computed" || throw(ArgumentError("owned energy inventory is incomplete"))
            eq=String(inv["equation"]);state=String(inv["state_operator"]);op=candidate.operators[eq]
            eqrecord=spatial["equations"][eq];name=String(eqrecord["primitive_node"]);dim=Int(eqrecord["spatial_dimension"])
            factor=unit_conversion_factor(unit_multiply(candidate.operators[state].outputs["value"].type.physical.unit,unit_power(parse_si_unit("m"),dim)),parse_si_unit("J"))
            faces=get(op.metadata,"boundary_faces",nothing);kinds=get(op.metadata,"boundary_kinds",nothing)
            faces isa AbstractVector && kinds isa AbstractVector && length(faces)==length(kinds) || throw(ArgumentError("explicit face kinds are required"))
            declarations=Dict{Tuple{Vararg{Int}},String}()
            for (face,kind) in zip(faces,kinds)
                face isa AbstractVector && all(x->x isa Integer,face) && kind in ("open","wall","periodic") || throw(ArgumentError("face declaration is invalid"))
                key=Tuple(sort!(Int.(face)));haskey(declarations,key) && throw(ArgumentError("duplicate face declaration"));declarations[key]=String(kind)
            end
            channels=Dict("advection"=>Dict{String,Any}("input"=>0.0,"output"=>0.0),"diffusion"=>Dict{String,Any}("input"=>0.0,"output"=>0.0))
            perstep=Dict{String,Any}[];worst=0.0
            for k in eachindex(widths)
                trace=get(samples[k+1].equation_traces,eq,Dict());key(s)=name*"."*s
                all(s->haskey(trace,key(s)),("face_flux_integrals","relative_advection_flux_integrals","face_vertices","face_neighbor","open_boundary_flux_total")) ||
                    throw(ArgumentError("actual per-face transport trace is missing"))
                verts=trace[key("face_vertices")];neighbors=Int.(vec(trace[key("face_neighbor")]))
                verts isa AbstractMatrix && size(verts,1)==dim && size(verts,2)==length(neighbors) || throw(ArgumentError("face topology is invalid"))
                flux=Float64.(vec(trace[key("face_flux_integrals")]));adv=Float64.(vec(trace[key("relative_advection_flux_integrals")]))
                length(flux)==length(neighbors)==length(adv) && all(isfinite,flux) && all(isfinite,adv) || throw(ArgumentError("energy face components are invalid"))
                open=Int[];seen=Set{Tuple{Vararg{Int}}}()
                for f in eachindex(neighbors)
                    neighbors[f]==0 || continue
                    face=Tuple(sort!(Int.(verts[:,f])));haskey(declarations,face) || throw(ArgumentError("external face has no declared kind"));push!(seen,face)
                    declarations[face]=="open" && push!(open,f)
                    declarations[face]=="wall" && !iszero(flux[f]) && throw(ArgumentError("wall has nonzero energy flux"))
                end
                seen==Set(keys(declarations)) || throw(ArgumentError("declared face does not match actual topology"))
                measured=only(Float64.(vec(trace[key("open_boundary_flux_total")])));sumfaces=sum((flux[f] for f in open);init=0.0)
                relative=abs(measured-sumfaces)/max(abs(measured),sum((abs(flux[f]) for f in open);init=0.0),1e-300)
                relative<=tolerance || throw(ArgumentError("face parts disagree with actual open boundary trace"));worst=max(worst,relative)
                aparts=[-adv[f]*factor for f in open];dparts=[-(flux[f]-adv[f])*factor for f in open]
                accumulate_boundary_parts!(channels["advection"],aparts,widths[k]);accumulate_boundary_parts!(channels["diffusion"],dparts,widths[k])
                push!(perstep,Dict("time_s"=>samples[k+1].time,"open_faces"=>open,"advection_signed_into_W"=>aparts,"diffusion_signed_into_W"=>dparts))
            end
            signed=sum((v["input"]-v["output"] for v in values(channels));init=0.0)
            actual=Float64(only(eqrecord["components"])["open_face_signed"])*factor
            abs(signed-actual)<=tolerance*max(abs(actual),sum((v["input"]+v["output"] for v in values(channels));init=0.0),1e-12) ||
                throw(ArgumentError("integrated face parts differ from the owned inventory balance"))
            merge!(record,Dict{String,Any}("status"=>"computed","equation"=>eq,"owner"=>String(inv["owner"]),"unit"=>"J",
                "components"=>channels,"signed_into_J"=>signed,"inventory_face_signed_J"=>actual,
                "maximum_trace_relative_difference"=>worst,"per_step"=>perstep,"physical_categories"=>"unknown"))
        catch err
            record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(!isempty(records)&&isempty(issues) ? "partial" : "incomplete"),"inventories"=>records,
        "issues"=>issues,"full_evaluation"=>"incomplete","scope"=>"actual algebraic face decomposition only; material association and heat classification are not inferred")
end
