"""Typed AST primitives which couple the common mesh residual to resistive MHD.

These operators are local physical kernels. They do not own state, select a
device backend, or integrate time; their values and residuals are evaluated
inside `assemble_residual` and `solve_implicit_step`.
"""

const _COUPLED_AST_OPS = Set((
    :em_field_biot_savart, :em_electric_field, :em_flux_linkage,
    :em_current_continuity, :em_ohm_residual, :em_lorentz_force,
    :em_current_density, :em_joule_heat, :em_circuit_rl, :matter_velocity, :matter_comoving_momentum_source, :matter_pressure,
    :matter_electron_ion_exchange, :fusion_dt_rate, :temperature_sensor,
    :controller_command, :controller_integral_rate, :first_order_filter_rate, :actuator_rate,
    :fusion_dt_deposition, :fusion_dt_wall_power,
    :classical_electron_heat_source, :classical_ion_heat_source,
    :optically_thin_bremsstrahlung, :fast_alpha_energy_rate,
    :fast_alpha_electron_power, :fast_alpha_ion_power,
    :bounded_inventory_flow, :thermal_reservoir_power, :material_enthalpy_transfer,
    :periodic_voltage_pulse, :momentum_reservoir_force,
    :resource_limited_voltage, :driver_resource_rate,
    :semantic_process_rate,
))

_is_coupled_ast(op::Symbol) = op in _COUPLED_AST_OPS || op in _SHELL_AST_OPS

# Direct, in-process model registration. Entries are installed explicitly by
# callers; there is no discovery, fallback, or candidate-name dispatch.

function _coupled_cell_field(type::TypeSpec, components::Tuple, context::String)
    shape = type.physical.shape
    shape.location == :cells || throw(DimensionMismatch("$context must be a cell field"))
    shape.component_extents == components ||
        throw(DimensionMismatch("$context must have cell components $components, got $(shape_label(shape))"))
    shape
end

function _coupled_global_scalar(type::TypeSpec, unit::String, context::String)
    is_global_scalar(type.physical.shape) || throw(DimensionMismatch("$context must be a global scalar"))
    unit_compatible(type.physical.unit, parse_si_unit(unit)) ||
        throw(ArgumentError("$context must have units $unit, got $(type.unit)"))
end

function _coupled_matrix_metadata(value, context::String)
    value isa AbstractMatrix && return Matrix{Float64}(value)
    value isa AbstractVector && !isempty(value) && all(row -> row isa AbstractVector, value) ||
        throw(ArgumentError("$context must be a rectangular numeric matrix"))
    rows = [Float64.(row) for row in value]
    all(length(row) == length(rows[1]) for row in rows) ||
        throw(DimensionMismatch("$context rows must have equal length"))
    permutedims(hcat(rows...))
end

function _law_dt_model(metadata)
    DTFusionModel(
        alpha_deposition_fraction=Float64(get(metadata, "alpha_deposition_fraction", NaN)),
        neutron_deposition_fraction=Float64(get(metadata, "neutron_deposition_fraction", NaN)),
    )
end

function _law_pi_controller(metadata)
    LawPIController(
        setpoint=Float64(get(metadata, "setpoint_K", NaN)),
        kp=Float64(get(metadata, "kp_V_K", NaN)),
        ki=Float64(get(metadata, "ki_V_K_s", NaN)),
        bias=Float64(get(metadata, "bias_V", 0.0)),
        lower=Float64(get(metadata, "lower_V", NaN)),
        upper=Float64(get(metadata, "upper_V", NaN)),
        actuator_tau_s=Float64(get(metadata, "actuator_tau_s", 1.0)),
        actuator_slew_per_s=Float64(get(metadata, "actuator_slew_V_s", Inf)),
    )
end

function _law_control_phase(metadata, time::Float64, context::String)
    if haskey(metadata, "period_s")
        period = Float64(metadata["period_s"])
        origin = Float64(get(metadata, "phase_origin_s", 0.0))
        start_phase = Float64(get(metadata, "drive_start_phase_s", 0.0))
        end_phase = Float64(get(metadata, "drive_end_phase_s", period))
        isfinite(period) && period > 0 && isfinite(origin) &&
            isfinite(start_phase) && isfinite(end_phase) &&
            0.0 <= start_phase < end_phase <= period ||
            throw(ArgumentError("$context requires a finite period and an ordered drive phase inside it"))
        phase = mod(time-origin, period)
        return phase, period, start_phase <= phase < end_phase
    end
    start_time = Float64(get(metadata, "drive_start_s", -1.0e30))
    end_time = Float64(get(metadata, "drive_end_s", 1.0e30))
    isfinite(start_time) && isfinite(end_time) && end_time > start_time ||
        throw(ArgumentError("$context requires a finite, increasing drive window"))
    time, 0.0, start_time <= time < end_time
end

function _coupled_geometry_types(coordinates::TypeSpec, connectivity::TypeSpec,
                                 context::String)
    xs, cs = coordinates.physical.shape, connectivity.physical.shape
    xs.location == :vertices || throw(DimensionMismatch("$context coordinates must be at vertices"))
    cs.location == :cells || throw(DimensionMismatch("$context connectivity must be at cells"))
    length(xs.component_extents) == length(cs.component_extents) == 1 ||
        throw(DimensionMismatch("$context requires vector coordinates and simplex connectivity"))
    dim = only(xs.component_extents)
    only(cs.component_extents) == dim + 1 ||
        throw(DimensionMismatch("$context simplex connectivity must have $(dim + 1) vertex IDs"))
    dim == 3 || throw(DimensionMismatch("$context electromagnetic kernels require a 3-D tetrahedral mesh"))
    xs.space == cs.space || throw(DimensionMismatch("$context coordinate/connectivity spaces differ"))
    unit_compatible(coordinates.physical.unit, parse_si_unit("m")) ||
        throw(ArgumentError("$context coordinates must have length units"))
    unit_compatible(connectivity.physical.unit, SI_UNITY) ||
        throw(ArgumentError("$context connectivity must be dimensionless"))
    xs, cs
end

function _coupled_segments(type::TypeSpec, context::String)
    shape = type.physical.shape
    shape.location == :global && length(shape.component_extents) == 2 &&
        first(shape.component_extents) == 3 && last(shape.component_extents) >= 6 &&
        iseven(last(shape.component_extents)) ||
        throw(DimensionMismatch("$context must be a 3×(2N) tensor of wire segment endpoint coordinates"))
    unit_compatible(type.physical.unit, parse_si_unit("m")) ||
        throw(ArgumentError("$context wire endpoint coordinates must use metres"))
    nothing
end

function _coupled_declared_type(op::HyperOperator, node_id::String, node::ASTNode,
                                args::Vector{TypeSpec})
    context = "$(op.id).$node_id"
    node.op in _SHELL_AST_OPS && return _shell_ast_type(node,args,context)
    expected = Dict(:em_field_biot_savart => 6, :em_electric_field => 6,
                    :em_flux_linkage => 5, :em_current_continuity => 4,
                    :em_ohm_residual => 5, :em_lorentz_force => 2, :em_current_density => 4,
                    :em_joule_heat => 5, :em_circuit_rl => 6,
                    :matter_velocity => 3, :matter_comoving_momentum_source => 3, :matter_pressure => 2,
                    :matter_electron_ion_exchange => 5,
                    :fusion_dt_rate => 4, :temperature_sensor => 4,
                    :controller_command => 3, :controller_integral_rate => 3,
                    :first_order_filter_rate => 3,
                    :actuator_rate => 2, :fusion_dt_deposition => 1,
                    :fusion_dt_wall_power => 3,
                    :bounded_inventory_flow => 2, :thermal_reservoir_power => 1,
                    :material_enthalpy_transfer => 7,
                    :classical_electron_heat_source => 8,
                    :classical_ion_heat_source => 8,
                    :optically_thin_bremsstrahlung => 3,
                    :fast_alpha_energy_rate => 7,
                    :fast_alpha_electron_power => 7,
                    :fast_alpha_ion_power => 7,
                    :resource_limited_voltage => 6,
                    :driver_resource_rate => 4,
                    :periodic_voltage_pulse => 1, :momentum_reservoir_force => 2,
                    :semantic_process_rate => -1)[node.op]
    if node.op == :controller_command
        length(args) in (3,4) || throw(ArgumentError("$context controller_command expects 3 or 4 inputs, got $(length(args))"))
    elseif node.op == :em_electric_field
        length(args) in (6,7,9,10,11) || throw(ArgumentError("$context em_electric_field expects 6, 7, 9, 10, or 11 inputs, got $(length(args))"))
    elseif node.op == :fusion_dt_rate
        length(args) in (4,5,6,7) || throw(ArgumentError("$context fusion_dt_rate expects 4 inputs, optional time, and optional ion energy/density inputs; got $(length(args))"))
        (length(args) in (4,5)) == (get(op.metadata,"single_temperature",false) === true) ||
            throw(ArgumentError("$context D-T reaction requires ion energy and density or an explicit single_temperature=true declaration"))
    elseif node.op == :semantic_process_rate
        # Formula signatures are typed, ordered ports declared by the semantic
        # closure contract. The physical formula, not the candidate name, selects
        # the equation and its required dimensions.
        formula = String(get(op.metadata, "semantic_formula", ""))
        haskey(semantic_model_registry(),formula) || _semantic_restore_reaction_contract!(formula,args)
        if haskey(semantic_model_registry(),formula)
            contract=semantic_model_registry()[formula].contract
            length(args)==length(contract.input_order) || throw(ArgumentError("$context registered model input count mismatch"))
            for (i,name) in enumerate(contract.input_order)
                _compatible(args[i],contract.input_types[name]) ||
                    throw(DimensionMismatch("$context registered model input $name has incompatible unit or shape"))
            end
            output=_registered_output_type(contract,args)
            unit_compatible(output.physical.unit,parse_si_unit(node.unit)) ||
                throw(DimensionMismatch("$context registered model output unit mismatch"))
            node.shape==output.shape || throw(DimensionMismatch("$context registered model output shape mismatch"))
            return TypeSpec(node.unit,node.shape,TypedPhysicalType(parse_si_unit(node.unit),output.physical.shape))
        end
        signatures = Dict(
            "linear_conductance" => [["K", "K", "W/K"]],
            "boundary_power" => [["K", "W"]],
            "spitzer_electron_ion_exchange" => [["K", "K", "1/m^3", "m^3", "kg"], ["K", "K", "1/m^3", "m^3", "kg", "1"]],
            "sonic_enthalpy_flow" => [["K", "J", "J/K", "m", "kg", "1", "J"]],
            "sonic_material_energy_flow" => [["K", "J", "J/K", "m", "kg", "1", "1", "J"]],
            "hydrogenic_bremsstrahlung" => [["K", "1/m^3", "m^3"], ["K", "1/m^3", "m^3", "1"]],
            "magnetic_mirror_loss" => [["J", "K", "1", "s", "T", "1/m^3"]],
            "inertial_disassembly_loss" => [["J", "K", "m", "1", "kg", "kg/m^3"]],
            "iec_upscatter_loss" => [["J", "K", "eV", "1", "s", "1"]],
            "tandem_mirror_loss" => [
                ["J", "K", "keV", "s", "1", "keV", "keV"],
                ["J", "K", "J", "F", "s", "1", "keV", "1"]],
            "tandem_mirror_capture" => [["J", "K", "J", "F", "s", "1", "keV", "1"]],
            "tandem_mirror_escape" => [["J", "K", "J", "F", "s", "1", "keV", "1"]])
        haskey(signatures, formula) ||
            throw(ArgumentError("$context has unsupported semantic process formula '$formula'"))
        options = filter(units->length(args)==length(units),signatures[formula])
        isempty(options) && throw(ArgumentError(
            "$context $formula does not accept $(length(args)) typed inputs"))
        any(all(unit_compatible(args[i].physical.unit,parse_si_unit(units[i]))
            for i in eachindex(units)) for units in options) ||
            throw(ArgumentError("$context $formula input units do not match a declared typed signature"))
        for arg in args
            arg.physical.shape.location == :global && isempty(arg.physical.shape.component_extents) ||
                throw(DimensionMismatch("$context $formula inputs must be global scalars"))
        end
    else
        length(args) == expected || throw(ArgumentError("$context $(node.op) expects $expected inputs, got $(length(args))"))
    end
    result = if node.op == :em_field_biot_savart
        xs, cs = _coupled_geometry_types(args[1], args[2], context)
        _coupled_segments(args[3], "$context coil_segments")
        _coupled_global_scalar(args[4], "A", "$context coil current")
        jshape = _coupled_cell_field(args[5], (3,), "$context plasma current density")
        _coupled_global_scalar(args[6], "m", "$context conductor core radius")
        xs.space == jshape.space || throw(DimensionMismatch("$context plasma current and mesh spaces differ"))
        TypedPhysicalType(parse_si_unit("T"), FieldShape((3,); space=xs.space,
            location=:cells, spatial=jshape.spatial_extents))
    elseif node.op == :em_electric_field
        xs, cs = _coupled_geometry_types(args[1], args[2], context)
        _coupled_segments(args[3], "$context coil_segments")
        _coupled_global_scalar(args[4], "A/s", "$context coil current rate")
        phi = _coupled_cell_field(args[5], (), "$context electrostatic potential")
        _coupled_global_scalar(args[6], "m", "$context conductor core radius")
        if length(args) >= 7
            jrate = _coupled_cell_field(args[7], (3,), "$context plasma current-density rate")
            jrate.space == phi.space || throw(DimensionMismatch("$context plasma current-rate and mesh spaces differ"))
            unit_compatible(args[7].physical.unit, parse_si_unit("A/m^2/s")) ||
                throw(ArgumentError("$context plasma current-density rate must use A/m^2/s"))
        end
        if length(args) == 9
            B = _coupled_cell_field(args[8], (3,), "$context magnetic field")
            w = _coupled_cell_field(args[9], (3,), "$context mesh velocity")
            B.space == w.space == phi.space && B.spatial_extents == w.spatial_extents == phi.spatial_extents ||
                throw(DimensionMismatch("$context moving-surface field, velocity and mesh spaces differ"))
            unit_compatible(args[8].physical.unit, parse_si_unit("T")) ||
                throw(ArgumentError("$context moving-surface magnetic field must use tesla"))
            unit_compatible(args[9].physical.unit, parse_si_unit("m/s")) ||
                throw(ArgumentError("$context mesh velocity must use m/s"))
        end
        if length(args) in (10,11)
            B = _coupled_cell_field(args[8], (3,), "$context magnetic field")
            w = _coupled_cell_field(args[9], (3,), "$context mesh velocity")
            J = _coupled_cell_field(args[10], (3,), "$context plasma current density")
            B.space == w.space == J.space == phi.space &&
                B.spatial_extents == w.spatial_extents == J.spatial_extents == phi.spatial_extents ||
                throw(DimensionMismatch("$context moving Green field, current, and velocity spaces differ"))
            unit_compatible(args[8].physical.unit, parse_si_unit("T")) ||
                throw(ArgumentError("$context magnetic field must use tesla"))
            unit_compatible(args[9].physical.unit, parse_si_unit("m/s")) ||
                throw(ArgumentError("$context mesh velocity must use m/s"))
            unit_compatible(args[10].physical.unit, parse_si_unit("A/m^2")) ||
                throw(ArgumentError("$context plasma current density must use A/m^2"))
        end
        if length(args) == 11
            wv = args[11].physical.shape
            wv.location == :vertices && wv.component_extents == xs.component_extents &&
                wv.space == xs.space && wv.spatial_extents == xs.spatial_extents ||
                throw(DimensionMismatch("$context vertex velocity must match the mesh coordinates"))
            unit_compatible(args[11].physical.unit, parse_si_unit("m/s")) ||
                throw(ArgumentError("$context vertex velocity must use m/s"))
        end
        xs.space == phi.space || throw(DimensionMismatch("$context potential and mesh spaces differ"))
        unit_compatible(args[5].physical.unit, parse_si_unit("V")) ||
            throw(ArgumentError("$context electrostatic potential must use volts"))
        TypedPhysicalType(parse_si_unit("V/m"), FieldShape((3,); space=xs.space,
            location=:cells, spatial=phi.spatial_extents))
    elseif node.op == :em_flux_linkage
        xs, cs = _coupled_geometry_types(args[1], args[2], context)
        _coupled_segments(args[3], "$context coil_segments")
        jshape = _coupled_cell_field(args[4], (3,), "$context plasma current density")
        _coupled_global_scalar(args[5], "m", "$context conductor core radius")
        xs.space == jshape.space || throw(DimensionMismatch("$context current and mesh spaces differ"))
        TypedPhysicalType(parse_si_unit("Wb"), FieldShape(;))
    elseif node.op == :em_current_continuity
        jshape = _coupled_cell_field(args[1], (3,), "$context current density")
        phishape = _coupled_cell_field(args[2], (), "$context scalar potential")
        xs, cs = _coupled_geometry_types(args[3], args[4], context)
        jshape.space == phishape.space == xs.space ||
            throw(DimensionMismatch("$context current, potential and mesh spaces differ"))
        unit_compatible(args[1].physical.unit, parse_si_unit("A/m^2")) ||
            throw(ArgumentError("$context current density must have A/m^2 units"))
        unit_compatible(args[2].physical.unit, parse_si_unit("V")) ||
            throw(ArgumentError("$context scalar potential must have volts"))
        # Rows are normalized by explicit current and voltage scales in metadata;
        # this permits a gauge pin and divergence equations in one dimensionless block.
        TypedPhysicalType(SI_UNITY, FieldShape(; space=xs.space, location=:cells,
                                                spatial=jshape.spatial_extents))
    elseif node.op == :em_ohm_residual
        sigma = _coupled_cell_field(args[1], (), "$context conductivity")
        e = _coupled_cell_field(args[2], (3,), "$context electric field")
        b = _coupled_cell_field(args[3], (3,), "$context magnetic field")
        u = _coupled_cell_field(args[4], (3,), "$context flow velocity")
        j = _coupled_cell_field(args[5], (3,), "$context current density")
        all(s.space == sigma.space for s in (e,b,u,j)) ||
            throw(DimensionMismatch("$context fields belong to different spatial domains"))
        unit_compatible(args[1].physical.unit, parse_si_unit("S/m")) ||
            throw(ArgumentError("$context conductivity must have S/m units"))
        unit_compatible(args[2].physical.unit, parse_si_unit("V/m")) ||
            throw(ArgumentError("$context electric field must have V/m units"))
        unit_compatible(args[3].physical.unit, parse_si_unit("T")) ||
            throw(ArgumentError("$context magnetic field must have tesla units"))
        unit_compatible(args[4].physical.unit, parse_si_unit("m/s")) ||
            throw(ArgumentError("$context velocity must have m/s units"))
        unit_compatible(args[5].physical.unit, parse_si_unit("A/m^2")) ||
            throw(ArgumentError("$context current density must have A/m^2 units"))
        TypedPhysicalType(parse_si_unit("A/m^2"), FieldShape((3,); space=sigma.space,
            location=:cells, spatial=sigma.spatial_extents))
    elseif node.op == :em_current_density
        sigma = _coupled_cell_field(args[1], (), "$context conductivity")
        e = _coupled_cell_field(args[2], (3,), "$context electric field")
        b = _coupled_cell_field(args[3], (3,), "$context magnetic field")
        u = _coupled_cell_field(args[4], (3,), "$context flow velocity")
        all(s.space == sigma.space for s in (e,b,u)) ||
            throw(DimensionMismatch("$context fields belong to different spatial domains"))
        unit_compatible(args[1].physical.unit, parse_si_unit("S/m")) ||
            throw(ArgumentError("$context conductivity must have S/m units"))
        unit_compatible(args[2].physical.unit, parse_si_unit("V/m")) ||
            throw(ArgumentError("$context electric field must have V/m units"))
        unit_compatible(args[3].physical.unit, parse_si_unit("T")) ||
            throw(ArgumentError("$context magnetic field must have tesla units"))
        unit_compatible(args[4].physical.unit, parse_si_unit("m/s")) ||
            throw(ArgumentError("$context velocity must have m/s units"))
        TypedPhysicalType(parse_si_unit("A/m^2"), FieldShape((3,); space=sigma.space,
            location=:cells, spatial=sigma.spatial_extents))
    elseif node.op == :em_lorentz_force
        j = _coupled_cell_field(args[1], (3,), "$context current density")
        b = _coupled_cell_field(args[2], (3,), "$context magnetic field")
        j.space == b.space || throw(DimensionMismatch("$context current and magnetic field spaces differ"))
        unit_compatible(args[1].physical.unit, parse_si_unit("A/m^2")) ||
            throw(ArgumentError("$context current density must have A/m^2 units"))
        unit_compatible(args[2].physical.unit, parse_si_unit("T")) ||
            throw(ArgumentError("$context magnetic field must have tesla units"))
        TypedPhysicalType(parse_si_unit("N/m^3"), FieldShape((3,); space=j.space,
            location=:cells, spatial=j.spatial_extents))
    elseif node.op == :em_joule_heat
        j = _coupled_cell_field(args[1], (3,), "$context current density")
        e = _coupled_cell_field(args[2], (3,), "$context electric field")
        b = _coupled_cell_field(args[3], (3,), "$context magnetic field")
        u = _coupled_cell_field(args[4], (3,), "$context velocity")
        sigma = _coupled_cell_field(args[5], (), "$context conductivity")
        all(s.space == j.space for s in (e,b,u,sigma)) || throw(DimensionMismatch("$context field spaces differ"))
        TypedPhysicalType(parse_si_unit("W/m^3"), FieldShape(; space=j.space,
            location=:cells, spatial=j.spatial_extents))
    elseif node.op == :em_circuit_rl
        _coupled_global_scalar(args[1], "A/s", "$context coil current rate")
        _coupled_global_scalar(args[2], "A", "$context coil current")
        _coupled_global_scalar(args[3], "Ohm", "$context circuit resistance")
        _coupled_global_scalar(args[4], "H", "$context coil inductance")
        _coupled_global_scalar(args[5], "V", "$context source voltage")
        _coupled_global_scalar(args[6], "Wb/s", "$context plasma flux-linkage rate")
        TypedPhysicalType(parse_si_unit("V"), FieldShape())
    elseif node.op == :matter_comoving_momentum_source
        rate=_coupled_cell_field(args[1],(),"$context particle source")
        velocity=_coupled_cell_field(args[2],(3,),"$context velocity")
        rate.space==velocity.space && rate.spatial_extents==velocity.spatial_extents || throw(DimensionMismatch("$context particle and velocity spaces differ"))
        _coupled_global_scalar(args[3],"kg","$context effective particle mass")
        unit_compatible(args[1].physical.unit,parse_si_unit("1/(m^3 s)")) || throw(ArgumentError("$context particle source must use number density per time"))
        unit_compatible(args[2].physical.unit,parse_si_unit("m/s")) || throw(ArgumentError("$context velocity must use m/s"))
        TypedPhysicalType(parse_si_unit("N/m^3"),FieldShape((3,);space=rate.space,location=:cells,spatial=rate.spatial_extents))
    elseif node.op == :matter_velocity
        n = _coupled_cell_field(args[1], (), "$context ion number density")
        m = _coupled_cell_field(args[2], (3,), "$context momentum density")
        _coupled_global_scalar(args[3], "kg", "$context ion mass")
        n.space == m.space || throw(DimensionMismatch("$context density and momentum spaces differ"))
        unit_compatible(args[1].physical.unit, parse_si_unit("1/m^3")) ||
            throw(ArgumentError("$context ion density must have m^-3 units"))
        unit_compatible(args[2].physical.unit, parse_si_unit("kg/(m^2 s)")) ||
            throw(ArgumentError("$context momentum density must have kg/(m^2 s) units"))
        TypedPhysicalType(parse_si_unit("m/s"), FieldShape((3,); space=n.space,
            location=:cells, spatial=n.spatial_extents))
    elseif node.op == :matter_pressure
        ee = _coupled_cell_field(args[1], (), "$context electron energy density")
        ei = _coupled_cell_field(args[2], (), "$context ion energy density")
        ee.space == ei.space || throw(DimensionMismatch("$context energy spaces differ"))
        unit_compatible(args[1].physical.unit, parse_si_unit("J/m^3")) ||
            throw(ArgumentError("$context electron energy must have J/m^3 units"))
        unit_compatible(args[2].physical.unit, parse_si_unit("J/m^3")) ||
            throw(ArgumentError("$context ion energy must have J/m^3 units"))
        TypedPhysicalType(parse_si_unit("Pa"), FieldShape(; space=ee.space,
            location=:cells, spatial=ee.spatial_extents))
    elseif node.op == :matter_electron_ion_exchange
        ne = _coupled_cell_field(args[1], (), "$context electron density")
        ni = _coupled_cell_field(args[2], (), "$context ion density")
        ee = _coupled_cell_field(args[3], (), "$context electron energy")
        ei = _coupled_cell_field(args[4], (), "$context ion energy")
        coeff = args[5].physical.shape.location == :global ? args[5].physical.shape :
                _coupled_cell_field(args[5], (), "$context exchange coefficient")
        all(s.space == ne.space for s in (ni,ee,ei)) || throw(DimensionMismatch("$context matter spaces differ"))
        args[5].physical.shape.location == :global || coeff.space == ne.space ||
            throw(DimensionMismatch("$context exchange coefficient space differs"))
        unit_compatible(args[1].physical.unit, parse_si_unit("1/m^3")) || throw(ArgumentError("$context electron density must have m^-3 units"))
        unit_compatible(args[2].physical.unit, parse_si_unit("1/m^3")) || throw(ArgumentError("$context ion density must have m^-3 units"))
        unit_compatible(args[3].physical.unit, parse_si_unit("J/m^3")) || throw(ArgumentError("$context electron energy must have J/m^3 units"))
        unit_compatible(args[4].physical.unit, parse_si_unit("J/m^3")) || throw(ArgumentError("$context ion energy must have J/m^3 units"))
        unit_compatible(args[5].physical.unit, parse_si_unit("W/(m^3 K)")) || throw(ArgumentError("$context exchange coefficient must use W/(m^3 K)"))
        TypedPhysicalType(parse_si_unit("W/m^3"), FieldShape(; space=ne.space,
            location=:cells, spatial=ne.spatial_extents))
    elseif node.op == :fusion_dt_rate
        nD = _coupled_cell_field(args[1], (), "$context D density")
        nT = _coupled_cell_field(args[2], (), "$context T density")
        Ee = _coupled_cell_field(args[3], (), "$context electron energy density")
        ne = _coupled_cell_field(args[4], (), "$context electron number density")
        all(s.space == nD.space && s.spatial_extents == nD.spatial_extents for s in (nT,Ee,ne)) ||
            throw(DimensionMismatch("$context D/T/Ee/ne fields must share one cell space and shape"))
        for (arg, unit) in zip(args, ("1/m^3", "1/m^3", "J/m^3", "1/m^3"))
            unit_compatible(arg.physical.unit, parse_si_unit(unit)) ||
                throw(ArgumentError("$context reaction input must use $unit-compatible units"))
        end
        if length(args) in (5,7)
            _coupled_global_scalar(args[5], "s", "$context time")
        end
        if length(args) in (6,7)
            Ei = _coupled_cell_field(args[end-1], (), "$context ion energy density")
            ni = _coupled_cell_field(args[end], (), "$context ion number density")
            all(s.space == nD.space && s.spatial_extents == nD.spatial_extents for s in (Ei,ni)) ||
                throw(DimensionMismatch("$context ion thermal fields must match the reaction cell shape"))
            unit_compatible(args[end-1].physical.unit, parse_si_unit("J/m^3")) ||
                throw(ArgumentError("$context ion energy must use J/m^3"))
            unit_compatible(args[end].physical.unit, parse_si_unit("1/m^3")) ||
                throw(ArgumentError("$context ion density must use m^-3"))
        end
        TypedPhysicalType(parse_si_unit("1/(m^3 s)"),
            FieldShape(; space=nD.space, location=:cells, spatial=nD.spatial_extents))
    elseif node.op in (:classical_electron_heat_source, :classical_ion_heat_source)
        ee = _coupled_cell_field(args[1], (), "$context electron energy")
        ei = _coupled_cell_field(args[2], (), "$context ion energy")
        ne = _coupled_cell_field(args[3], (), "$context electron density")
        ni = _coupled_cell_field(args[4], (), "$context ion density")
        B = _coupled_cell_field(args[5], (3,), "$context magnetic field")
        _coupled_global_scalar(args[6], "kg", "$context effective ion mass")
        xs, cs = _coupled_geometry_types(args[7], args[8], context)
        all(s.space == ee.space && s.spatial_extents == ee.spatial_extents for s in (ei,ne,ni)) &&
            B.space == ee.space && B.spatial_extents == ee.spatial_extents && xs.space == ee.space ||
            throw(DimensionMismatch("$context thermal state and geometry shapes/spaces differ"))
        for (arg, unit) in zip(args[1:4], ("J/m^3","J/m^3","1/m^3","1/m^3"))
            unit_compatible(arg.physical.unit, parse_si_unit(unit)) ||
                throw(ArgumentError("$context thermal field must use $unit"))
        end
        unit_compatible(args[5].physical.unit, parse_si_unit("T")) ||
            throw(ArgumentError("$context magnetic field must use tesla"))
        TypedPhysicalType(parse_si_unit("W/m^3"),
            FieldShape(; space=ee.space, location=:cells, spatial=ee.spatial_extents))
    elseif node.op == :optically_thin_bremsstrahlung
        ee = _coupled_cell_field(args[1], (), "$context electron energy")
        ne = _coupled_cell_field(args[2], (), "$context electron density")
        ni = _coupled_cell_field(args[3], (), "$context ion density")
        ee.space == ne.space == ni.space && ee.spatial_extents == ne.spatial_extents ||
            throw(DimensionMismatch("$context radiation fields must share one cell shape"))
        unit_compatible(args[1].physical.unit, parse_si_unit("J/m^3")) &&
            unit_compatible(args[2].physical.unit, parse_si_unit("1/m^3")) &&
            unit_compatible(args[3].physical.unit, parse_si_unit("1/m^3")) ||
            throw(ArgumentError("$context radiation inputs have incompatible SI units"))
        TypedPhysicalType(parse_si_unit("W/m^3"),
            FieldShape(; space=ee.space, location=:cells, spatial=ee.spatial_extents))
    elseif node.op in (:fast_alpha_energy_rate, :fast_alpha_electron_power, :fast_alpha_ion_power)
        fast = _coupled_cell_field(args[1], (), "$context fast-alpha energy inventory")
        birth = _coupled_cell_field(args[2], (), "$context alpha birth rate")
        ee = _coupled_cell_field(args[3], (), "$context electron energy")
        ei = _coupled_cell_field(args[4], (), "$context ion energy")
        ne = _coupled_cell_field(args[5], (), "$context electron density")
        ni = _coupled_cell_field(args[6], (), "$context ion density")
        _coupled_global_scalar(args[7], "kg", "$context effective ion mass")
        all(s.space == fast.space && s.spatial_extents == fast.spatial_extents for s in (birth,ee,ei,ne,ni)) ||
            throw(DimensionMismatch("$context fast-alpha fields must share one cell shape"))
        for (arg, unit) in zip(args[1:6], ("J/m^3","1/(m^3 s)","J/m^3","J/m^3","1/m^3","1/m^3"))
            unit_compatible(arg.physical.unit, parse_si_unit(unit)) ||
                throw(ArgumentError("$context fast-alpha input must use $unit"))
        end
        TypedPhysicalType(parse_si_unit("W/m^3"),
            FieldShape(; space=fast.space, location=:cells, spatial=fast.spatial_extents))
    elseif node.op == :temperature_sensor
        Ee = _coupled_cell_field(args[1], (), "$context electron energy")
        ne = _coupled_cell_field(args[2], (), "$context electron density")
        xs, cs = _coupled_geometry_types(args[3], args[4], context)
        Ee.space == ne.space == xs.space && Ee.spatial_extents == ne.spatial_extents ||
            throw(DimensionMismatch("$context sensor fields and geometry must have a shared cell space"))
        unit_compatible(args[1].physical.unit, parse_si_unit("J/m^3")) ||
            throw(ArgumentError("$context energy sensor input must use J/m^3"))
        unit_compatible(args[2].physical.unit, parse_si_unit("1/m^3")) ||
            throw(ArgumentError("$context density sensor input must use 1/m^3"))
        TypedPhysicalType(parse_si_unit("K"), FieldShape())
    elseif node.op in (:controller_command, :controller_integral_rate)
        _coupled_global_scalar(args[1], "K", "$context temperature sensor")
        _coupled_global_scalar(args[2], "K*s", "$context integral controller state")
        _coupled_global_scalar(args[3], "s", "$context time")
        if node.op == :controller_command
            length(args) in (3, 4) || throw(ArgumentError("$context accepts an optional bounded feed-forward voltage"))
            length(args) == 4 && _coupled_global_scalar(args[4], "V", "$context feed-forward voltage")
        else
            length(args) == 3 || throw(ArgumentError("$context requires measurement, integral state and time"))
        end
        TypedPhysicalType(parse_si_unit(node.op == :controller_command ? "V" : "K"), FieldShape())
    elseif node.op == :first_order_filter_rate
        _coupled_global_scalar(args[1], "K", "$context measured temperature")
        _coupled_global_scalar(args[2], "K", "$context filter state")
        _coupled_global_scalar(args[3], "s", "$context filter time constant")
        TypedPhysicalType(parse_si_unit("K/s"), FieldShape())
    elseif node.op == :resource_limited_voltage
        _coupled_global_scalar(args[1], "V", "$context actuator output request")
        _coupled_global_scalar(args[2], "J", "$context remaining driver energy")
        _coupled_global_scalar(args[3], "A", "$context circuit current")
        _coupled_global_scalar(args[4], "s", "$context resource release time")
        _coupled_global_scalar(args[5], "1", "$context conversion efficiency")
        _coupled_global_scalar(args[6], "V", "$context maximum voltage")
        TypedPhysicalType(parse_si_unit("V"), FieldShape())
    elseif node.op == :driver_resource_rate
        _coupled_global_scalar(args[1], "V", "$context actual circuit voltage")
        _coupled_global_scalar(args[2], "A", "$context circuit current")
        _coupled_global_scalar(args[3], "1", "$context conversion efficiency")
        _coupled_global_scalar(args[4], "J", "$context remaining driver energy")
        TypedPhysicalType(parse_si_unit("W"), FieldShape())
    elseif node.op == :actuator_rate
        _coupled_global_scalar(args[1], "V", "$context voltage command")
        _coupled_global_scalar(args[2], "V", "$context actuator voltage state")
        TypedPhysicalType(parse_si_unit("V/s"), FieldShape())
    elseif node.op == :fusion_dt_deposition
        r = _coupled_cell_field(args[1], (), "$context event rate")
        unit_compatible(args[1].physical.unit, parse_si_unit("1/(m^3 s)")) ||
            throw(ArgumentError("$context event rate must have units m^-3 s^-1"))
        TypedPhysicalType(parse_si_unit("W/m^3"),
            FieldShape(; space=r.space, location=:cells, spatial=r.spatial_extents))
    elseif node.op == :fusion_dt_wall_power
        r = _coupled_cell_field(args[1], (), "$context event rate")
        xs, cs = _coupled_geometry_types(args[2], args[3], context)
        r.space == xs.space || throw(DimensionMismatch("$context event rate and geometry spaces differ"))
        unit_compatible(args[1].physical.unit, parse_si_unit("1/(m^3 s)")) ||
            throw(ArgumentError("$context event rate must have units m^-3 s^-1"))
        TypedPhysicalType(parse_si_unit("W"), FieldShape())
    elseif node.op == :bounded_inventory_flow
        inventory = _coupled_cell_field(args[1], (), "$context inventory")
        reaction = _coupled_cell_field(args[2], (), "$context reaction rate")
        inventory.space == reaction.space && inventory.spatial_extents == reaction.spatial_extents ||
            throw(DimensionMismatch("$context inventory and reaction shapes differ"))
        unit_compatible(args[1].physical.unit, parse_si_unit("1/m^3")) ||
            throw(ArgumentError("$context inventory must have m^-3 units"))
        unit_compatible(args[2].physical.unit, parse_si_unit("1/(m^3 s)")) ||
            throw(ArgumentError("$context reaction rate must have m^-3 s^-1 units"))
        TypedPhysicalType(parse_si_unit("1/(m^3 s)"),
            FieldShape(; space=inventory.space, location=:cells,
                       spatial=inventory.spatial_extents))
    elseif node.op == :thermal_reservoir_power
        energy = _coupled_cell_field(args[1], (), "$context energy density")
        unit_compatible(args[1].physical.unit, parse_si_unit("J/m^3")) ||
            throw(ArgumentError("$context energy density must have J/m^3 units"))
        TypedPhysicalType(parse_si_unit("W/m^3"),
            FieldShape(; space=energy.space, location=:cells,
                       spatial=energy.spatial_extents))
    elseif node.op == :material_enthalpy_transfer
        feed_d = _coupled_cell_field(args[1], (), "$context D feed")
        fields = [_coupled_cell_field(args[i], (), "$context material field $i") for i in 2:7]
        all(s.space == feed_d.space && s.spatial_extents == feed_d.spatial_extents for s in fields) ||
            throw(DimensionMismatch("$context material fields must share one cell space and shape"))
        for i in 1:5
            unit_compatible(args[i].physical.unit, parse_si_unit("1/(m^3 s)")) ||
                throw(ArgumentError("$context material flow $i must have m^-3 s^-1 units"))
        end
        unit_compatible(args[6].physical.unit, parse_si_unit("J/m^3")) ||
            throw(ArgumentError("$context ion energy density must have J/m^3 units"))
        unit_compatible(args[7].physical.unit, parse_si_unit("1/m^3")) ||
            throw(ArgumentError("$context ion density must have m^-3 units"))
        TypedPhysicalType(parse_si_unit("W/m^3"),
            FieldShape(; space=feed_d.space, location=:cells,
                       spatial=feed_d.spatial_extents))
    elseif node.op == :semantic_process_rate
        TypedPhysicalType(parse_si_unit("W"), FieldShape())
    elseif node.op == :periodic_voltage_pulse
        _coupled_global_scalar(args[1], "s", "$context time")
        TypedPhysicalType(parse_si_unit("V"), FieldShape())
    elseif node.op == :momentum_reservoir_force
        momentum = _coupled_cell_field(args[1], (3,), "$context momentum density")
        density = _coupled_cell_field(args[2], (), "$context ion density")
        momentum.space == density.space && momentum.spatial_extents == density.spatial_extents ||
            throw(DimensionMismatch("$context momentum and ion density shapes differ"))
        unit_compatible(args[1].physical.unit, parse_si_unit("kg/(m^2 s)")) ||
            throw(ArgumentError("$context momentum density must use kg/(m^2 s)"))
        unit_compatible(args[2].physical.unit, parse_si_unit("1/m^3")) ||
            throw(ArgumentError("$context ion density must use m^-3"))
        TypedPhysicalType(parse_si_unit("N/m^3"),
            FieldShape(; space=momentum.space, location=:cells,
                       components=(3,), spatial=momentum.spatial_extents))
    end
    declared = parse_si_unit(node.unit)
    unit_compatible(result.unit, declared) ||
        throw(ArgumentError("AST node $context declares unit $(node.unit), inferred $(result.unit)"))
    shape_class = result.shape.location == :global ? component_kind(result.shape) : result.shape.location
    node.shape == shape_class || throw(DimensionMismatch("AST node $context must declare shape $shape_class"))
    TypeSpec(node.unit, node.shape, TypedPhysicalType(declared, result.shape))
end
