"""Read at most one explicit native system-energy contract from a model operator."""
function native_system_energy_contract(candidate::Candidate)
    found=[op.metadata["native_system_energy_contract"] for op in values(candidate.operators) if haskey(op.metadata,"native_system_energy_contract")]
    length(found)<=1 || throw(ArgumentError("multiple native system energy contracts"))
    isempty(found) ? nothing : only(found)
end

function equation_source_leaves(candidate::Candidate,op::HyperOperator,root::String)
    leaves=NamedTuple[]
    function visit(ref::String,coefficient::Float64,trail::String,seen::Set{String})
        isfinite(coefficient) || throw(ArgumentError("nonfinite source coefficient"))
        if startswith(ref,"\$")
            port=ref[2:end];haskey(op.inputs,port) || throw(ArgumentError("source port is absent"))
            edges=filter(e->e.target.operator==op.id && e.target.port==port,candidate.connections)
            length(edges)==1 || throw(ArgumentError("source port must have one actual connection"))
            source=only(edges).source;haskey(candidate.operators,source.operator) || throw(ArgumentError("source operator is missing"))
            haskey(candidate.operators[source.operator].outputs,source.port) || throw(ArgumentError("source output port is missing"))
            push!(leaves,(id="term_$(length(leaves)+1)",kind=:port,reference=ref,coefficient=coefficient,
                trail=trail,source_operator=source.operator,source_port=source.port))
            return
        end
        ref in seen && throw(ArgumentError("source expression contains a cycle"))
        haskey(op.ast,ref) || throw(ArgumentError("source AST term is missing"))
        node=op.ast[ref];next=copy(seen);push!(next,ref)
        if node.op==:add && node.factor==1 && length(node.args)==2
            visit(node.args[1],coefficient,trail*"/1",next);visit(node.args[2],coefficient,trail*"/2",next)
        elseif node.op==:subtract && node.factor==1 && length(node.args)==2
            visit(node.args[1],coefficient,trail*"/1",next);visit(node.args[2],-coefficient,trail*"/2",next)
        elseif node.op==:negate && node.factor==1 && length(node.args)==1
            visit(only(node.args),-coefficient,trail*"/1",next)
        elseif node.op==:scale && length(node.args)==1
            visit(only(node.args),coefficient*node.factor,trail*"/1",next)
        else
            push!(leaves,(id="term_$(length(leaves)+1)",kind=:node,reference=ref,coefficient=coefficient,
                trail=trail,source_operator=op.id,source_port=ref))
        end
    end
    visit(root,1.0,"source",Set{String}())
    isempty(leaves) && throw(ArgumentError("source decomposition is empty"))
    leaves
end

"""Read spatial material inventories that explicitly classify their actual sources.

Face transport and carried energy remain separate obligations. An existing
face-only declaration without source classifications remains handled by the
bounded face adapter; it is not silently upgraded by this function.
"""
function native_spatial_material_source_declarations(candidate::Candidate)
    declarations=Dict{String,Any}()
    for (eq,op) in candidate.operators
        raw=get(op.metadata,"native_spatial_material_inventory",nothing)
        raw isa AbstractDict && haskey(raw,"source_classifications") || continue
        op.kind==:equation || throw(ArgumentError("spatial material inventory requires an equation"))
        id=String(get(raw,"id",eq));!isempty(id) && !haskey(declarations,id) || throw(ArgumentError("spatial material inventory id is missing or repeated"))
        declarations[id]=merge(Dict{String,Any}(String(k)=>v for (k,v) in raw),Dict("equation"=>eq))
    end
    declarations
end

_part05_ref(candidate::Candidate, operator::String, port::String) = begin
    edges = [c for c in candidate.connections if c.target.operator == operator && c.target.port == port]
    length(edges) == 1 || throw(ArgumentError("$(operator).$(port) must have one connected source"))
    only(edges).source
end

const FUSION_Q_METRIC="fusion_Q"
system_uses_fusion_q(task)=get(task,"search_metric","")==FUSION_Q_METRIC
function require_system_search_metric(task)
    get(task,"search_metric","inventory_adjusted_useful_net_J") in (FUSION_Q_METRIC,"inventory_adjusted_useful_net_J") ||
        throw(ArgumentError("unsupported physical task search_metric"))
end
_q_basis(value)=value isa AbstractString && !isempty(strip(value)) && lowercase(strip(value))!="unknown"
_q_number(value)=value isa Real && !(value isa Bool) && isfinite(value)

function operator_state_sources(candidate::Candidate,plan::LawExecutionPlan,
                                     operator_id::String)
    sources=Set{Tuple{String,String}}()
    visited=Set{String}()
    function visit(operator_id)
        operator_id in visited && return
        push!(visited,operator_id)
        op=candidate.operators[operator_id]
        op.kind in (:input_data,:time,:state) && return
        for port in keys(op.inputs)
            source=plan.incoming[(operator_id,port)]
            source_op=candidate.operators[source.operator]
            if source_op.kind==:state
                push!(sources,(source.operator,source.port))
            elseif source_op.kind ∉ (:input_data,:time)
                visit(source.operator)
            end
        end
    end
    visit(operator_id)
    sort!(collect(sources))
end

_law_constraint_state_sources(candidate::Candidate,plan::LawExecutionPlan,
                               equation_id::String) =
    operator_state_sources(candidate,plan,equation_id)
