function _law_eval_operator_id(settings, role::String)
    ids = get(settings, "operator_ids", Dict{String,Any}())
    actual = get(ids, role, role)
    actual isa AbstractString && !isempty(actual) ||
        throw(ArgumentError("operator_ids.$role must be a nonempty operator id"))
    String(actual)
end

function _law_eval_operator(candidate::Candidate, settings, role::String)
    candidate.operators[_law_eval_operator_id(settings, role)]
end

function _law_eval_cell_value(candidate::Candidate, evaluation::Evaluation, id::String, settings)
    actual_id = _law_eval_operator_id(settings, id)
    operator = candidate.operators[actual_id]
    port = operator.outputs["value"]
    block_index = findfirst(b -> b.operator_id == actual_id, evaluation.state_index.blocks)
    value = if block_index !== nothing
        block = evaluation.state_index.blocks[block_index]
        view(evaluation.y, block.value_range)
    elseif operator.kind == :input_data
        with_evaluation_inputs(candidate,evaluation) do
            port.value === nothing && throw(ArgumentError("$actual_id input value is missing"))
            deepcopy(port.value)
        end
    else
        traces = operator.kind == :equation ? evaluation.equation_traces : evaluation.operator_traces
        haskey(traces, actual_id) && haskey(traces[actual_id], operator.root) ||
            throw(KeyError("$actual_id has neither a state block nor an evaluated root trace"))
        traces[actual_id][operator.root]
    end
    shape = port.type.physical.shape
    dims = (shape.component_extents..., shape.spatial_extents...)
    values = value isa Number ? [Float64(value)] : Float64.(vec(value))
    isempty(dims) ? only(values) : reshape(copy(values), dims)
end

function _law_eval_scalar_state(candidate::Candidate, evaluation::Evaluation, id::String, settings)
    value = _law_eval_cell_value(candidate, evaluation, id, settings)
    value isa Number && return Float64(value)
    length(value) == 1 || throw(DimensionMismatch("$id is not scalar in the evaluation state"))
    Float64(only(value))
end

function _law_storage_components(volumes,ee,ei,ni,momentum,ion_mass,wall_thermal,circuit,plasma_self,coil_plasma_mutual,fast_alpha)
    length(volumes)==length(ee)==length(ei)==length(ni)==length(fast_alpha) ||
        throw(DimensionMismatch("storage fields and cell volumes do not match"))
    size(momentum)==(3,length(volumes)) || throw(DimensionMismatch("momentum and cell volumes do not match"))
    rho_i=Float64.(ni).*Float64(ion_mass)
    all(>(0),rho_i) || throw(ArgumentError("storage kinetic energy requires positive mass density"))
    kinetic_density=vec(sum(Float64.(momentum).^2;dims=1))./(2.0.*rho_i)
    Dict{String,Float64}("electron_thermal_J"=>sum(Float64.(ee).*volumes),
        "ion_thermal_J"=>sum(Float64.(ei).*volumes),"wall_thermal_J"=>Float64(wall_thermal),
        "plasma_self_magnetic_green_J"=>Float64(plasma_self),"coil_plasma_mutual_magnetic_J"=>Float64(coil_plasma_mutual),
        "external_circuit_inductor_J"=>Float64(circuit),"plasma_kinetic_J"=>sum(kinetic_density.*volumes),
        "fast_alpha_energy_J"=>sum(Float64.(fast_alpha).*volumes))
end

function _law_species_inventory(volumes,fields)
    Dict{String,Float64}(key=>begin
        length(value)==length(volumes) || throw(DimensionMismatch("species $key does not match cell volumes"))
        sum(Float64.(value).*volumes)
    end for (key,value) in fields)
end
