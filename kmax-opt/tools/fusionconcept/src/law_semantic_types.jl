struct SemanticConstraintSpec
    id::String
    name::String
    process_id::String
    diagnostic::String
    unit::String
    comparison::String
    threshold::Float64
    required::Bool
    threshold_basis::String
    aggregation::String
end

struct SemanticSignalObject
    id::String
    ports::Dict{String,TypeSpec}
    dependencies::Vector{String}
end

struct SemanticParameter
    id::String
    type::TypeSpec
    value::Any
    domain::Dict{String,Any}
end
SemanticParameter(id,type,value)=SemanticParameter(id,type,value,Dict{String,Any}())

struct SemanticContribution
    store_id::String
    coefficient::Float64
    coefficient_unit::String
end

struct SemanticConservedProcess
    id::String
    required_closure_category::String
    inputs::Dict{String,String}
    contributions::Vector{SemanticContribution}
    conservation_laws::Vector{String}
    boundary_id::String
    expression::Dict{String,ASTNode}
    root::String
    balance_kind::String
    release_energy_J::Union{Nothing,Float64}
    spatial_relation::Dict{String,String}
    reaction_channels::Vector{Dict{String,Any}}
    account_role::String
    model_error::Dict{String,Any}
end
SemanticConservedProcess(id,category,inputs,contributions,laws,boundary_id,expression,root,kind,release,spatial,channels,role) =
    SemanticConservedProcess(id,category,inputs,contributions,laws,boundary_id,expression,root,kind,release,spatial,channels,role,Dict{String,Any}("status"=>"unknown"))
SemanticConservedProcess(id,category,inputs,contributions,laws,boundary_id) =
    SemanticConservedProcess(id,category,inputs,contributions,laws,boundary_id,Dict{String,ASTNode}(),"","unspecified",nothing,Dict{String,String}(),Dict{String,Any}[],"unclassified")

function _sem_process_expression(id, raw)
    raw isa AbstractDict || throw(ArgumentError("process $id expression must be a table"))
    root=String(get(raw,"root","")); nodes_raw=get(raw,"nodes",nothing)
    !isempty(root) && nodes_raw isa AbstractDict && !isempty(nodes_raw) || throw(ArgumentError("process $id expression requires root and nodes"))
    nodes=_ast(nodes_raw)
    all(n->n.op in (:constant,:add,:subtract,:minimum,:maximum,:multiply,:divide,:scale,:negate,:absolute,:power,:dimensionless_power,:exp,:log,
        :matvec,:component,:sum_components,:dot,:inner,:outer,:cell_integral,:gradient_1d,:uniform_face_average_1d,
        :face_difference,:optically_thin_bremsstrahlung,:pwlinear_1d,:boundary_cell,_SHELL_AST_OPS...),values(nodes)) ||
        throw(ArgumentError("process $id expression contains unsupported or uncontracted operator"))
    nodes,root
end

# Selected registered models become known only during lowering. Inspect the
# actual output operators to enforce one value per shared factor everywhere.
function _sem_validate_active_error_factors(ops,task)
    factor_samples=Dict{String,Float64}(); factor_unsampled=Set{String}()
    for op in values(ops)
        error=get(op.metadata,"semantic_model_error",nothing)
        error isa AbstractDict && get(error,"status","")=="bounded" || continue
        factor=String(error["factor"])
        if haskey(error,"sample")
            sample=Float64(error["sample"])
            haskey(factor_samples,factor) && factor_samples[factor]!=sample && throw(ArgumentError("selected model error factor $factor has inconsistent samples"))
            factor_samples[factor]=sample
        else
            push!(factor_unsampled,factor)
        end
    end
    isempty(intersect(Set(keys(factor_samples)),factor_unsampled)) || throw(ArgumentError("selected model error factor sampled on only some actual outputs"))
    support=get(task,"model_error_joint_support",nothing)
    if support!==nothing
        support isa AbstractDict && get(support,"interpretation","")=="exhaustive_discrete" &&
            get(support,"basis",nothing) isa AbstractString && !isempty(strip(support["basis"])) ||
            throw(ArgumentError("joint model-error support needs an explicit discrete interpretation and basis"))
        rows=get(support,"samples",nothing)
        rows isa AbstractVector && !isempty(rows) && all(r->r isa AbstractDict && !isempty(r) &&
            all(x->x isa Real && !(x isa Bool) && isfinite(x),values(r)),rows) ||
            throw(ArgumentError("joint model-error support must contain finite factor tables"))
        if !isempty(factor_samples)
            any(r->Set(String.(keys(r)))==Set(keys(factor_samples)) &&
                all(Float64(r[k])==v for (k,v) in factor_samples),rows) ||
                throw(ArgumentError("selected joint model-error factor sample is outside the declared discrete support"))
        end
    end
    nothing
end

struct SemanticAlgebraicRelation
    id::String
    state_id::String
    required_closure_category::String
    inputs::Dict{String,String}
    residual_scale::Float64
end

struct SemanticComputedProcess
    id::String
    required_closure_category::String
    inputs::Dict{String,String}
    layer::String
    expression::Dict{String,ASTNode}
    root::String
    model_error::Dict{String,Any}
    available_context_ports::Dict{String,String}
end
SemanticComputedProcess(id,category,inputs,layer,expression,root,model_error) =
    SemanticComputedProcess(id,category,inputs,layer,expression,root,model_error,Dict{String,String}())
function _sem_context_is_limit end
SemanticComputedProcess(id,category,inputs,layer,expression,root) = SemanticComputedProcess(id,category,inputs,layer,expression,root,Dict{String,Any}("status"=>"unknown"))
SemanticComputedProcess(id,category,inputs,layer) = SemanticComputedProcess(id,category,inputs,layer,Dict{String,ASTNode}(),"")

struct SemanticResidualRelation
    id::String
    state_id::String
    required_closure_category::String
    inputs::Dict{String,String}
    residual_scale::Float64
end

struct SemanticDerivedRelation
    id::String
    state_id::String
    source_process::String
    residual_scale::Float64
end

struct SemanticModel
    model_id::String
    candidate_id::String
    candidate_name::String
    format_version::Int
    regions::Dict{String,SemanticRegion}
    stores::Dict{String,SemanticStore}
    boundaries::Dict{String,SemanticBoundary}
    processes::Dict{String,SemanticProcess}
    closures::Vector{ClosureContract}
    declared_g3::Dict{String,Vector{SemanticSignalObject}}
    constraints::Vector{SemanticConstraintSpec}
    parameters::Dict{String,SemanticParameter}
    conserved_processes::Dict{String,SemanticConservedProcess}
    algebraic_relations::Dict{String,SemanticAlgebraicRelation}
    computed_processes::Dict{String,SemanticComputedProcess}
    residual_relations::Dict{String,SemanticResidualRelation}
    derived_relations::Dict{String,SemanticDerivedRelation}
    physical_task::Dict{String,Any}
    surface_sources::Vector{SemanticSurfaceSource}
end

# Legacy callers have no surface objects; retain their existing constructor.
SemanticModel(model_id,candidate_id,candidate_name,format_version,regions,stores,boundaries,
    processes,closures,declared_g3,constraints,parameters,conserved_processes,algebraic_relations,
    computed_processes,residual_relations,derived_relations,physical_task) =
    SemanticModel(model_id,candidate_id,candidate_name,format_version,regions,stores,boundaries,
        processes,closures,declared_g3,constraints,parameters,conserved_processes,algebraic_relations,
        computed_processes,residual_relations,derived_relations,physical_task,SemanticSurfaceSource[])

SemanticModel(model_id,candidate_id,candidate_name,format_version,regions,stores,
    boundaries,processes,closures,declared_g3,constraints) = SemanticModel(model_id,candidate_id,
    candidate_name,format_version,regions,stores,boundaries,processes,closures,
    declared_g3,constraints,Dict{String,SemanticParameter}(),Dict{String,SemanticConservedProcess}(),
    Dict{String,SemanticAlgebraicRelation}(),Dict{String,SemanticComputedProcess}(),
    Dict{String,SemanticResidualRelation}(),Dict{String,SemanticDerivedRelation}(),
    Dict{String,Any}("status"=>"unknown_legacy_input"))

# Keep metadata-only model copies made by older callers source-compatible.
SemanticModel(model_id,candidate_id,candidate_name,format_version,regions,stores,
    boundaries,processes,closures,declared_g3) = SemanticModel(model_id,candidate_id,
    candidate_name,format_version,regions,stores,boundaries,processes,closures,
    declared_g3,SemanticConstraintSpec[])

struct SemanticCompilation
    model::SemanticModel
    candidate::Candidate
    source_map::Dict{String,Any}
    report::Dict{String,Any}
end

"""A semantic overlay compiled onto an existing typed multidimensional hypergraph."""
struct SemanticGraphCompilation
    candidate::Candidate
    configuration::Dict{String,Any}
    source_map::Dict{String,Any}
    report::Dict{String,Any}
    base_configuration_path::String
end

const _SEM_GRAPH_PHYSICAL_CLOSURE_FORMULAS = Set((
    :em_field_biot_savart, :em_flux_linkage, :em_electric_field,
    :em_current_continuity, :em_ohm_residual, :em_current_density, :em_lorentz_force,
    :em_joule_heat, :em_circuit_rl, :matter_velocity, :matter_comoving_momentum_source, :matter_pressure,
    :matter_electron_ion_exchange, :fusion_dt_rate, :fusion_dt_deposition,
    :fusion_dt_wall_power, :classical_electron_heat_source,
    :classical_ion_heat_source, :optically_thin_bremsstrahlung,
    :fast_alpha_energy_rate, :fast_alpha_electron_power, :fast_alpha_ion_power,
    :spatial_balance, :spatial_divergence, :spatial_work, :spatial_pressure_flux_divergence,
    :spatial_kinetic_mixing_heat, :spatial_kinetic_boundary_power, :spatial_material_diffusion_energy,
    :spatial_cell_measures, :spatial_relative_measure_rate, :temperature_sensor,
    :first_order_filter_rate, :controller_command, :controller_integral_rate,
    :actuator_rate, :resource_limited_voltage, :driver_resource_rate,
    :bounded_inventory_flow, :thermal_reservoir_power, :material_enthalpy_transfer,
    :periodic_voltage_pulse, :momentum_reservoir_force, _SHELL_AST_OPS...,
))

function _sem_graph_runtime_check_specs(formula::Symbol)
    formula in _SEM_GRAPH_PHYSICAL_CLOSURE_FORMULAS ||
        throw(ArgumentError("no typed applicability profile is registered for physical closure $formula"))
    specs=Dict{String,Any}[
        Dict("kind"=>"finite_inputs","scope"=>"all typed AST arguments"),
        Dict("kind"=>"formula_kernel_domain","scope"=>"selected shared physical formula"),
    ]
    positive=Dict{Symbol,Vector{Int}}(
        :em_field_biot_savart=>[6], :em_flux_linkage=>[5],
        :em_electric_field=>[6], :em_circuit_rl=>[3,4], :em_ohm_residual=>[1],
        :em_joule_heat=>[5], :matter_velocity=>[1,3], :matter_comoving_momentum_source=>[3],
        :spatial_pressure_flux_divergence=>[7,8], :spatial_kinetic_mixing_heat=>[1,9,10],
        :spatial_kinetic_boundary_power=>[1,9,10], :spatial_material_diffusion_energy=>[1],
        :matter_pressure=>[1,2], :matter_electron_ion_exchange=>[1,2,3,4],
        :classical_electron_heat_source=>[1,2,3,4,6],
        :classical_ion_heat_source=>[1,2,3,4,6],
        :optically_thin_bremsstrahlung=>[1,2,3],
        :fast_alpha_energy_rate=>[3,4,5,6,7],
        :fast_alpha_electron_power=>[3,4,5,6,7],
        :fast_alpha_ion_power=>[3,4,5,6,7],
        :fusion_dt_rate=>[3,4],
        :temperature_sensor=>[1,2],
        :first_order_filter_rate=>[1,2,3],
        :resource_limited_voltage=>[4,6],
        :controller_command=>Int[], :controller_integral_rate=>Int[],
        :actuator_rate=>Int[], :driver_resource_rate=>Int[],
        :thermal_reservoir_power=>[1], :material_enthalpy_transfer=>[6,7],
        :momentum_reservoir_force=>[2])
    nonnegative=Dict{Symbol,Vector{Int}}(
        :fast_alpha_energy_rate=>[1,2], :fast_alpha_electron_power=>[1,2],
        :fast_alpha_ion_power=>[1,2], :fusion_dt_deposition=>[1],
        :fusion_dt_wall_power=>[1], :resource_limited_voltage=>[2],
        :driver_resource_rate=>[4], :em_current_density=>[1], :fusion_dt_rate=>[1,2],
        :bounded_inventory_flow=>[1,2],
        :material_enthalpy_transfer=>[1,2,3,4,5], :spatial_work=>[1],
        :spatial_material_diffusion_energy=>[2,5], :spatial_kinetic_mixing_heat=>[7,8],
        :spatial_kinetic_boundary_power=>[7,8])
    haskey(positive,formula) && !isempty(positive[formula]) &&
        push!(specs,Dict("kind"=>"positive_inputs","indices"=>positive[formula]))
    haskey(nonnegative,formula) &&
        push!(specs,Dict("kind"=>"nonnegative_inputs","indices"=>nonnegative[formula]))
    if haskey(_SHELL_MODEL_DOMAINS,formula)
        domain=_SHELL_MODEL_DOMAINS[formula]
        isempty(domain.positive) || push!(specs,Dict("kind"=>"positive_inputs","indices"=>collect(domain.positive)))
        isempty(domain.nonnegative) || push!(specs,Dict("kind"=>"nonnegative_inputs","indices"=>collect(domain.nonnegative)))
    end
    formula in (:resource_limited_voltage,:driver_resource_rate) &&
        push!(specs,Dict("kind"=>"efficiency_interval","index"=>(formula==:resource_limited_voltage ? 5 : 3),
            "lower_exclusive"=>0.0,"upper_inclusive"=>1.0))
    formula==:fusion_dt_rate && push!(specs,Dict("kind"=>"dt_ion_temperature_range",
        "unit"=>"keV", "lower_inclusive"=>0.2,"upper_exclusive"=>100.0))
    formula in (:fusion_dt_rate,:fusion_dt_deposition,:fusion_dt_wall_power) &&
        push!(specs,Dict("kind"=>"dt_energy_partition"))
    formula in (:controller_command,:controller_integral_rate,:actuator_rate) &&
        push!(specs,Dict("kind"=>"pi_controller_parameters"))
    formula==:actuator_rate && push!(specs,Dict("kind"=>"actuator_state_within_controller_bounds"))
    specs
end

_sem_safe_id(id::AbstractString) = replace(String(id), r"[^A-Za-z0-9_]" => "_")

function _sem_items(raw, key::String)
    items = get(raw, key, Any[])
    items isa AbstractVector || throw(ArgumentError("semantic.$key must be an array of tables"))
    items
end

function _sem_unique_id(id::AbstractString, seen::Set{String}, context::String)
    value = String(id)
    occursin(r"^[A-Za-z][A-Za-z0-9_]*$", value) ||
        throw(ArgumentError("$context id '$value' must start with a letter and contain only letters, digits, or underscores"))
    value in seen && throw(ArgumentError("duplicate semantic $context id '$value'"))
    push!(seen, value)
    value
end

function _sem_type(raw, context::String)
    raw isa AbstractDict || throw(ArgumentError("$context must declare a typed unit and shape"))
    type = parse_port_type(raw)
    type.physical.shape.location == :global && isempty(type.physical.shape.component_extents) ||
        throw(DimensionMismatch("$context must be a global scalar in this lumped Phase 02 path"))
    type
end

function _sem_is_compatible(actual::TypeSpec, declared::TypeSpec, context::String)
    unit_compatible(actual.physical.unit, declared.physical.unit) ||
        throw(DimensionMismatch("$context unit mismatch: actual $(actual.unit), declared $(declared.unit)"))
    sa, sb = actual.physical.shape, declared.physical.shape
    sa.component_extents == sb.component_extents && sa.location == sb.location &&
        sa.space == sb.space && (isempty(sa.spatial_extents) || isempty(sb.spatial_extents) ||
                                 sa.spatial_extents == sb.spatial_extents) ||
        throw(DimensionMismatch("$context shape mismatch: actual $(shape_label(sa)), declared $(shape_label(sb))"))
    true
end
