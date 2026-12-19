"""Expand actual additive operator graphs and the registered alpha collision kernel.

The input identifies an existing energy-equation term. Every returned piece
retains its connected operator/trace and signed coefficient. Per-cell and
per-step reconstruction is checked before the original term is replaced. This
is a mathematical decomposition, not an inferred physical classification.
"""
function native_energy_source_decomposition(candidate::Candidate,samples::AbstractVector{<:Evaluation},native::AbstractDict,
                                            inventory::AbstractString,termid::AbstractString;tolerance::Real=1e-10)
    owned=get(get(native,"spatial_energy_inventories",Dict()),"inventories",Dict())
    point=get(get(native,"pointwise_energy_inventories",Dict()),"inventories",Dict())
    derived=get(get(native,"derived_energy_inventories",Dict()),"inventories",Dict())
    inv=haskey(owned,inventory) ? owned[inventory] : haskey(point,inventory) ? point[inventory] : get(derived,inventory,nothing)
    inv isa AbstractDict || throw(ArgumentError("energy decomposition inventory is unavailable"))
    isderived=haskey(derived,inventory)
    eqid=isderived ? String(native["derived_energy_balances"]["balances"][inventory]["equation"]) : String(inv["equation"])
    eq=candidate.operators[eqid]
    if haskey(owned,inventory)
        report=native["equations"][eqid];node=eq.ast[String(report["primitive_node"])];root=String(node.args[8]);geoid=eqid;gnode=String(report["primitive_node"])
    elseif !isderived
        rootnode=eq.ast[eq.root];rootnode.op==:subtract || throw(ArgumentError("pointwise energy root is unsupported"))
        root=String(rootnode.args[2]);geoid=String(inv["geometry_equation"]);geo=candidate.operators[geoid]
        nodes=[name for (name,x) in geo.ast if x.op==:spatial_balance];length(nodes)==1 || throw(ArgumentError("energy decomposition geometry is ambiguous"));gnode=String(only(nodes))
    else
        root=String(eq.root);geoid=nothing;gnode=nothing
    end
    original=filter(x->x.id==termid,equation_source_leaves(candidate,eq,root))
    length(original)==1 || throw(ArgumentError("energy decomposition target is absent or ambiguous"));original=only(original)
    parts=NamedTuple[]
    function emit(kind,opid,ref,port,diagnostic,coefficient,path)
        isfinite(coefficient) || throw(ArgumentError("nonfinite energy source coefficient"))
        push!(parts,(id=String(termid)*"."*string(length(parts)+1),kind=kind,operator=String(opid),reference=String(ref),
            port=String(port),diagnostic=String(diagnostic),coefficient=Float64(coefficient),path=String(path)))
    end
    function expand(op,ref,coefficient,path,seen)
        key=(op.id,String(ref));key in seen && throw(ArgumentError("energy source graph contains a cycle"))
        next=copy(seen);push!(next,key)
        if startswith(ref,"\$")
            port=String(ref)[2:end];edges=filter(e->e.target.operator==op.id && e.target.port==port,candidate.connections)
            length(edges)==1 || throw(ArgumentError("energy source connection is ambiguous"));src=only(edges).source;up=candidate.operators[src.operator]
            if up.kind==:ast && up.root!==nothing && length(up.outputs)==1 && haskey(up.outputs,src.port)
                primitive=up.ast[up.root].op
                if primitive in (:add,:subtract,:scale,:negate,:fast_alpha_energy_rate,:driver_resource_rate)
                    expand(up,String(up.root),coefficient,path*"/"*up.id,next);return
                end
            end
            emit(:port,src.operator,"",src.port,"",coefficient,path);return
        end
        haskey(op.ast,ref) || throw(ArgumentError("energy source expression is missing"));n=op.ast[ref]
        if n.op in (:add,:subtract) && n.factor==1 && length(n.args)==2
            expand(op,String(n.args[1]),coefficient,path*"/1",next)
            expand(op,String(n.args[2]),n.op==:add ? coefficient : -coefficient,path*"/2",next)
        elseif n.op==:scale && length(n.args)==1
            expand(op,String(only(n.args)),coefficient*n.factor,path*"/1",next)
        elseif n.op==:negate && n.factor==1 && length(n.args)==1
            expand(op,String(only(n.args)),-coefficient,path*"/1",next)
        elseif n.op==:fast_alpha_energy_rate
            op.kind==:ast && op.root==ref || throw(ArgumentError("alpha source decomposition requires the actual primitive output"))
            for (diagnostic,sign) in (("alpha_birth_power_density_W_m3",1.0),("power_to_electron_W_m3",-1.0),
                                      ("power_to_ion_W_m3",-1.0),("escape_power_density_W_m3",-1.0))
                emit(:diagnostic,op.id,String(ref),"value",diagnostic,coefficient*sign,path*"/"*diagnostic)
            end
        elseif n.op==:driver_resource_rate
            op.kind==:ast && op.root==ref || throw(ArgumentError("driver source decomposition requires the actual primitive output"))
            for diagnostic in ("signed_circuit_power_W","driver_total_heat_W")
                emit(:diagnostic,op.id,String(ref),"value",diagnostic,-coefficient,path*"/"*diagnostic)
            end
        else
            emit(:node,op.id,String(ref),String(ref),"",coefficient,path)
        end
    end
    direction=isderived ? -1.0 : 1.0
    if original.kind==:port
        upstream=candidate.operators[original.source_operator]
        if upstream.kind==:ast && upstream.root!==nothing && length(upstream.outputs)==1 && haskey(upstream.outputs,original.source_port)
            expand(upstream,String(upstream.root),direction*original.coefficient,"source/"*upstream.id,Set{Tuple{String,String}}())
        else
            emit(:port,original.source_operator,"",original.source_port,"",direction*original.coefficient,"source")
        end
    else
        expand(eq,String(original.reference),direction*original.coefficient,"source",Set{Tuple{String,String}}())
    end
    length(parts)>1 || throw(ArgumentError("selected actual source does not have a decomposable contribution graph"))
    widths=diff(Float64[s.time for s in samples]);rates=Dict(p.id=>Float64[] for p in parts);worst=0.0
    for k in eachindex(widths)
        sample=samples[k+1];vol=isderived ? [1.0] : Float64.(vec(sample.equation_traces[geoid][gnode*".cell_measures"]));nc=length(vol)
        targetunit=parse_si_unit(isderived ? "W" : "W/m^3")
        whole=direction.*vec(sample_source_matrix(candidate,eq,sample,original,1,nc,targetunit))
        contributions=Vector{Vector{Float64}}()
        for p in parts
            owner=candidate.operators[p.operator]
            values=if p.kind==:diagnostic
                trace=get(sample.operator_traces,p.operator,nothing)
                trace isa AbstractDict && haskey(trace,p.reference*"."*p.diagnostic) || throw(ArgumentError("actual alpha collision trace is missing"))
                raw=trace[p.reference*"."*p.diagnostic]
                (raw isa Real ? [Float64(raw)] : Float64.(vec(raw))).*p.coefficient
            else
                leaf=p.kind==:port ? (kind=:port,source_operator=p.operator,source_port=p.port,coefficient=p.coefficient) :
                    (kind=:node,reference=p.reference,coefficient=p.coefficient)
                vec(sample_source_matrix(candidate,owner,sample,leaf,1,nc,targetunit))
            end
            length(values)==nc && all(isfinite,values) || throw(ArgumentError("actual decomposed source cells are invalid"))
            push!(contributions,values);push!(rates[p.id],sum(values.*vol))
        end
        for i in 1:nc
            reconstructed=sum(v[i] for v in contributions);scale=max(abs(whole[i]),sum(abs(v[i]) for v in contributions),1e-300)
            relative=abs(whole[i]-reconstructed)/scale
            relative<=tolerance || throw(ArgumentError("decomposed source differs from its actual cell contribution"));worst=max(worst,relative)
        end
    end
    result=Dict("status"=>"computed","inventory"=>String(inventory),"original_term"=>String(termid),"equation"=>eqid,
        "maximum_relative_difference"=>worst,"pieces"=>[Dict("id"=>p.id,"kind"=>String(p.kind),"source_operator"=>p.operator,
            "source_port"=>p.port,"diagnostic"=>p.diagnostic,"coefficient"=>p.coefficient,"lineage"=>p.path,
            "rates_W"=>rates[p.id],"amount_J"=>sum(rates[p.id][k]*widths[k] for k in eachindex(widths))) for p in parts])
    geoid === nothing || (result["geometry_equation"]=geoid)
    result
end
