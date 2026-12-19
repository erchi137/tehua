function _coupled_mesh(args::Vector{TypedPhysicalValue}, coordinate_index::Int,
                       connectivity_index::Int, metadata;
                       execution_plan::Union{Nothing,LawExecutionPlan}=nothing)
    _spatial_mesh_from_args(args[coordinate_index], args[connectivity_index], metadata;
                            execution_plan)
end

function _em_boundary_currents(mesh, metadata, face_lookup)
    haskey(metadata,"boundary_outward_current_A") || return nothing
    current=metadata["boundary_outward_current_A"]
    faces=metadata["boundary_faces"]
    length(current)==length(faces) || throw(DimensionMismatch("boundary current table must match declared boundary faces"))
    result=zeros(length(mesh.face_owner))
    assigned=Set{Int}()
    for (face, ampere) in zip(faces,current)
        f=face_lookup[_face_key(face)]
        f in assigned && throw(ArgumentError("duplicate current declaration on boundary face $f"))
        push!(assigned,f)
        result[f]=Float64(ampere)
    end
    result
end

function _cached_exact_ast(f,plan::LawExecutionPlan,key,args)
    # One exact snapshot per node. Changed inputs, including finite-difference
    # trials, run the original kernel and all its domain and uncertainty checks.
    cache=plan.exact_ast_cache
    prior=get(cache,key,nothing)
    if prior!==nothing && length(prior[1])==length(args) &&
            all(a.type==b.type && isequal(a.value,b.value) for (a,b) in zip(args,prior[1]))
        return deepcopy(prior[2])
    end
    result=f()
    cache[key]=(deepcopy(args),deepcopy(result))
    result
end

function _evaluate_coupled_ast(op::HyperOperator, node::ASTNode,
                               args::Vector{TypedPhysicalValue};
                               execution_plan::Union{Nothing,LawExecutionPlan}=nothing,
                               residual_trial::Bool=false,trace::Bool=true)
    if node.op in _SHELL_AST_OPS
        if execution_plan===nothing || !(node.op in (:shell_sol_fraction,:shell_sol_state_for_fraction) ||
                (node.op==:shell_toroidal_3d_diagnostic && !residual_trial))
            return _shell_ast_evaluate(node,args;residual_trial)
        end
        return _cached_exact_ast(execution_plan,(op.id,node),args) do
            _shell_ast_evaluate(node,args;residual_trial)
        end
    end
    context = "$(op.id).$(node.op)"
    metadata = op.metadata
    if node.op == :semantic_process_rate
        formula = String(get(metadata, "semantic_formula", ""))
        local_contract = get(metadata, "semantic_local_closure", nothing)
        if local_contract isa AbstractDict
            names = String.(local_contract["input_order"])
            length(names)==length(args) || throw(ArgumentError("$context local closure input count changed"))
            bound = Dict(name=>args[i] for (i,name) in enumerate(names))
            for name in ("temperature_from", "temperature_to")
                haskey(bound,name) || continue
                input=bound[name]
                temp=Float64(input.value)*unit_conversion_factor(input.type.unit,parse_si_unit("K"))
                lo=Float64(local_contract["temperature_min_K"])
                hi=Float64(local_contract["temperature_max_K"])
                inside=temp>=lo && (Bool(local_contract["temperature_max_inclusive"]) ? temp<=hi : temp<hi)
                inside || throw(SemanticAssemblyError("closure_domain_exit",String(get(metadata,"semantic_id",op.id)),
                    "local closure temperature is outside its declared domain",Dict{String,Any}("input"=>name,"temperature_K"=>temp)))
            end
            for condition in local_contract["applicability"]
                name=String(condition["input"])
                haskey(bound,name) || throw(SemanticAssemblyError("applicability_unknown",String(get(metadata,"semantic_id",op.id)),
                    "local closure applicability input is unavailable",Dict{String,Any}("input"=>name)))
                input=bound[name]
                values=input.value isa Real ? (input.value,) : input.value
                all(x->_sem_condition_matches(condition,x,input.type.unit),values) ||
                    throw(SemanticAssemblyError("closure_domain_exit",String(get(metadata,"semantic_id",op.id)),
                        "local closure condition failed on its actual bound input",Dict{String,Any}("input"=>name,"condition"=>condition)))
            end
        end
        if haskey(semantic_model_registry(),formula)
            entry=semantic_model_registry()[formula]
            contract=entry.contract
            function calculate()
                inputs=Dict{String,TypedPhysicalValue}(name=>args[i] for (i,name) in enumerate(contract.input_order))
                result,diagnostics=evaluate_registered_model(contract,inputs;trace)
                factor=unit_conversion_factor(contract.output_type.physical.unit,parse_si_unit(node.unit))
                value=result.value isa Real ? Float64(result.value)*factor : Float64.(result.value).*factor
                value,diagnostics
            end
            # Portable scalar cards are pure expressions with fixed typed
            # contracts. Winding protection, for example, has constant inputs
            # during an entire trajectory, including every nonlinear iteration.
            if execution_plan!==nothing && !isempty(entry.card_digest) && all(a->a.value isa Real,args)
                cache_id=op.id*":"*entry.card_digest*(trace ? ":trace" : ":value")
                return _cached_exact_ast(calculate,execution_plan,(cache_id,node),args)
            end
            return calculate()
        end
        v = Float64[Float64(a.value) for a in args]
        # These closures are evaluated in SI, regardless of the compatible
        # units selected by a semantic input's ports.
        new_si_signatures = Dict(
            "linear_conductance" => ["K", "K", "W/K"],
            "spitzer_electron_ion_exchange" => ["K", "K", "1/m^3", "m^3", "kg", "1"],
            "sonic_enthalpy_flow" => ["K", "J", "J/K", "m", "kg", "1", "J"],
            "sonic_material_energy_flow" => ["K", "J", "J/K", "m", "kg", "1", "1", "J"],
            "hydrogenic_bremsstrahlung" => ["K", "1/m^3", "m^3", "1"])
        if haskey(new_si_signatures, formula)
            units = new_si_signatures[formula]
            v = [v[i] * unit_conversion_factor(args[i].type.unit, parse_si_unit(units[i]))
                 for i in eachindex(v)]
        end
        all(isfinite, v) || throw(ArgumentError("$context $formula inputs must be finite"))
        kB = SI_BOLTZMANN_J_K
        eV_per_K = 8.617333262145e-5
        if formula == "linear_conductance"
            power_W=(v[1]-v[2])*v[3]
            return power_W*unit_conversion_factor(parse_si_unit("W"),parse_si_unit(node.unit)), Dict{String,Any}()
        elseif formula == "boundary_power"
            temperature_K, source_power_W = v
            temperature_K > 0 && source_power_W > 0 ||
                throw(ArgumentError("$context boundary power requires positive temperature and source power"))
            return source_power_W, Dict{String,Any}(
                "declared_boundary_power_W" => source_power_W,
                "source_temperature_K" => temperature_K)
        elseif formula == "spitzer_electron_ion_exchange"
            electron_K, ion_K, density_m3, volume_m3, ion_mass_kg = v[1:5]
            zeff = length(v) == 6 ? v[6] : 1.0
            zeff >= 1.0 || throw(ArgumentError("$context effective ion charge must be at least one"))
            me = SI_ELECTRON_MASS_KG
            electron_K > 0 && ion_K > 0 && density_m3 > 0 && volume_m3 > 0 && ion_mass_kg > me ||
                throw(ArgumentError("$context Spitzer exchange requires positive temperatures, density, volume and ion mass > electron mass"))
            exchange=_plasma_spitzer_exchange(electron_K,ion_K,density_m3,density_m3,ion_mass_kg,sqrt(zeff))
            power=exchange.power_density*volume_m3
            isfinite(power) || throw(ArgumentError("$context nonfinite total exchange power"))
            return power * unit_conversion_factor(parse_si_unit("W"), parse_si_unit(node.unit)), Dict{String,Any}("coulomb_logarithm"=>exchange.log_lambda,
                "equilibration_time_s"=>exchange.tau,"electron_ion_exchange_W"=>power,"Z_eff"=>zeff,
                "electron_temperature_eV"=>exchange.electron_eV,"ion_temperature_eV"=>exchange.ion_eV)
        elseif formula in ("sonic_enthalpy_flow", "sonic_material_energy_flow")
            temperature_K, other_energy_J, other_capacity, radius_m, ion_mass_kg, gamma = v[1:6]
            all(x->x>0, (temperature_K, other_energy_J, other_capacity, radius_m, ion_mass_kg, gamma)) ||
                throw(ArgumentError("$context sonic flow requires positive temperature, other inventory and capacity, radius, mass, and gamma"))
            other_K = other_energy_J / other_capacity
            cs = sqrt(gamma * kB * (temperature_K + other_K) / ion_mass_kg)
            lifetime = radius_m / cs
            power = if formula == "sonic_enthalpy_flow"
                inventory_J = v[7]
                inventory_J > 0 || throw(ArgumentError("$context flow inventory must be positive"))
                (5 / 3) * inventory_J / lifetime
            else
                number, ionization_J = v[7:8]
                number > 0 && ionization_J >= 0 || throw(ArgumentError("$context particle number and ionization energy outside domain"))
                # The paired flow carries the bulk kinetic energy of both
                # the ion and its electron, although electron inertia is
                # negligible in the acoustic-speed approximation.
                number * (ionization_J + 0.5 * (ion_mass_kg + SI_ELECTRON_MASS_KG) * cs^2) / lifetime
            end
            return power * unit_conversion_factor(parse_si_unit("W"), parse_si_unit(node.unit)), Dict{String,Any}("sound_speed_m_s"=>cs,
                "sound_transit_time_s"=>lifetime,"other_temperature_K"=>other_K)
        elseif formula == "hydrogenic_bremsstrahlung"
            temperature_K, density_m3, volume_m3 = v[1:3]
            zeff = length(v) == 4 ? v[4] : 1.0
            zeff >= 1.0 || throw(ArgumentError("$context effective ion charge must be at least one"))
            temperature_K > 0 && density_m3 > 0 && volume_m3 > 0 ||
                throw(ArgumentError("$context bremsstrahlung requires positive temperature, density and volume"))
            power = 1.69e-38 * zeff * density_m3^2 * volume_m3 * sqrt(temperature_K * eV_per_K)
            return power * unit_conversion_factor(parse_si_unit("W"), parse_si_unit(node.unit)), Dict{String,Any}("bremsstrahlung_power_W"=>power,"Z_eff"=>zeff)
        elseif formula == "magnetic_mirror_loss"
            energy_J, temperature_K, mirror_ratio, bounce_time_s, B_T, density_m3 = v
            energy_J > 0 && temperature_K > 0 && mirror_ratio > 1 &&
                bounce_time_s > 0 && B_T > 0 && density_m3 > 0 ||
                throw(ArgumentError("$context magnetic mirror inputs must be positive and mirror_ratio > 1"))
            sin2_loss_angle = 1.0 / mirror_ratio
            loss_cone_half_angle_rad = asin(sqrt(sin2_loss_angle))
            # Two symmetric loss cones occupy 1-cos(alpha_L) of an isotropic
            # velocity sphere. The bounce/refill assumption is declared by input.
            loss_cone_fraction = 1.0 - sqrt(1.0 - sin2_loss_angle)
            loss_time_s = bounce_time_s / loss_cone_fraction
            pressure_Pa = 2.0 * density_m3 * kB * temperature_K
            beta = 2.0 * (4pi * 1e-7) * pressure_Pa / B_T^2
            power_W = energy_J / loss_time_s
            isfinite(power_W) && isfinite(beta) ||
                throw(ArgumentError("$context magnetic mirror result is non-finite"))
            return power_W, Dict{String,Any}(
                "loss_cone_sin2_half_angle" => sin2_loss_angle,
                "loss_cone_half_angle_rad" => loss_cone_half_angle_rad,
                "loss_cone_solid_angle_fraction_two_ends" => loss_cone_fraction,
                "bounce_refill_loss_time_s" => loss_time_s,
                "plasma_pressure_Pa" => pressure_Pa,
                "magnetic_beta" => beta)
        elseif formula == "inertial_disassembly_loss"
            energy_J, temperature_K, radius_m, sound_speed_factor, ion_mass_kg, mass_density_kg_m3 = v
            energy_J > 0 && temperature_K > 0 && radius_m > 0 && sound_speed_factor > 0 &&
                ion_mass_kg > 0 && mass_density_kg_m3 > 0 ||
                throw(ArgumentError("$context inertial hot-spot inputs must be positive"))
            sound_speed_m_s = sqrt(sound_speed_factor * kB * temperature_K / ion_mass_kg)
            disassembly_time_s = radius_m / sound_speed_m_s
            rhoR_g_cm2 = mass_density_kg_m3 * radius_m * 0.1
            power_W = energy_J / disassembly_time_s
            isfinite(power_W) && isfinite(rhoR_g_cm2) ||
                throw(ArgumentError("$context inertial disassembly result is non-finite"))
            return power_W, Dict{String,Any}(
                "sound_speed_m_s" => sound_speed_m_s,
                "sound_speed_factor" => sound_speed_factor,
                "disassembly_time_s" => disassembly_time_s,
                "hotspot_areal_density_g_cm2" => rhoR_g_cm2)
        elseif formula == "iec_upscatter_loss"
            energy_J, temperature_K, well_depth_eV, charge_number, tau_ii_s,
                particle_number = v
            energy_J > 0 && temperature_K > 0 && well_depth_eV > 0 &&
                charge_number > 0 && tau_ii_s > 0 && particle_number > 0 ||
                throw(ArgumentError("$context IEC loss inputs must be positive"))
            x = charge_number * well_depth_eV / (eV_per_K * temperature_K)
            0 < x < 100 || throw(ArgumentError("$context IEC well-depth ratio x must lie in (0,100)"))
            tau_loss_over_tau_ii = sqrt(2pi) / (3.0^(3/2)) * expm1(x)
            tau_loss_s = tau_ii_s * tau_loss_over_tau_ii
            mean_ion_thermal_energy_J = energy_J / particle_number
            mean_energy_from_temperature_J = 1.5 * kB * temperature_K
            abs(mean_ion_thermal_energy_J - mean_energy_from_temperature_J) <=
                1e-6 * max(mean_ion_thermal_energy_J, mean_energy_from_temperature_J) ||
                throw(ArgumentError("$context fixed-N thermal inventory is inconsistent with its single-species temperature"))
            ion_loss_rate_s = particle_number / tau_loss_s
            # Rider (1995), Eq. 14 supplies the particle loss time. For the
            # boundary energy, use a reduced exponential excess above the
            # well threshold with mean kB*Ti after paying the potential cost.
            escape_kinetic_energy_J = kB * temperature_K
            power_W = ion_loss_rate_s * escape_kinetic_energy_J
            isfinite(power_W) && tau_loss_s > 0 ||
                throw(ArgumentError("$context IEC upscattering result is non-finite"))
            return power_W, Dict{String,Any}(
                "well_depth_over_ion_temperature" => x,
                "tau_ii_s" => tau_ii_s,
                "tau_loss_over_tau_ii" => tau_loss_over_tau_ii,
                "ion_loss_time_s" => tau_loss_s,
                "fixed_ion_population" => particle_number,
                "ion_loss_rate_per_s" => ion_loss_rate_s,
                "assumed_escape_kinetic_energy_per_ion_J" => escape_kinetic_energy_J,
                "well_energy_per_ion_J" => x * escape_kinetic_energy_J,
                "escape_kinetic_power_W" => power_W,
                "boundary_power_over_thermal_inventory_per_s" => power_W / energy_J)
        elseif formula in ("tandem_mirror_loss", "tandem_mirror_capture", "tandem_mirror_escape")
            if length(v) == 7
                energy_J, temperature_K, phi_i_keV, tau_ii_s, mirror_ratio,
                    perpendicular_energy_keV, delta_phi_keV = v
            elseif length(v) == 8
                energy_J, temperature_K, plug_energy_J, capacitance_F, tau_ii_s,
                    mirror_ratio, perpendicular_energy_keV, barrier_fraction = v
                plug_energy_J > 0 && capacitance_F > 0 ||
                    throw(ArgumentError("$context tandem-mirror plug energy and capacitance must be positive"))
                0.0 <= barrier_fraction <= 1.0 ||
                    throw(ArgumentError("$context tandem-mirror barrier fraction must lie in [0,1]"))
                phi_i_keV = sqrt(2.0 * plug_energy_J / capacitance_F) / 1.0e3
                delta_phi_keV = barrier_fraction * phi_i_keV
            else
                throw(ArgumentError("$context tandem_mirror_loss expects 7 static-potential or 8 state-coupled inputs"))
            end
            energy_J > 0 && temperature_K > 0 && phi_i_keV > 0 &&
                tau_ii_s > 0 && mirror_ratio > 1 && perpendicular_energy_keV > 0 &&
                delta_phi_keV >= 0 ||
                throw(ArgumentError("$context tandem-mirror inputs are outside the positive closure domain"))
            Ti_keV = temperature_K * eV_per_K / 1e3
            x = phi_i_keV / Ti_keV
            isfinite(x) && x > 0 || throw(ArgumentError("$context tandem-mirror potential ratio must be finite and positive"))
            # Reduced Pastukhov scaling with the leading logarithmic mirror
            # factor. The representative escaping ion leaves kB*Ti beyond
            # the barrier, after transferring the potential energy e*Phi.
            mirror_log = log(mirror_ratio)
            tau_loss_over_tau_ii = mirror_log * x * exp(x)
            tau_loss_s = tau_ii_s * tau_loss_over_tau_ii
            barrier_margin_keV = perpendicular_energy_keV * (mirror_ratio - 1.0) - delta_phi_keV
            escape_kinetic_W = (2.0 / 3.0) * energy_J / tau_loss_s
            captured_potential_W = x * escape_kinetic_W
            total_energy_loss_W = captured_potential_W + escape_kinetic_W
            potential_fraction = x / (1.0 + x)
            escaping_kinetic_fraction = inv(1.0 + x)
            power_W = if formula == "tandem_mirror_capture"
                captured_potential_W
            elseif formula == "tandem_mirror_escape"
                escape_kinetic_W
            else
                total_energy_loss_W
            end
            all(isfinite, (tau_loss_s, total_energy_loss_W, barrier_margin_keV)) && tau_loss_s > 0 ||
                throw(ArgumentError("$context tandem-mirror result is non-finite"))
            return power_W, Dict{String,Any}(
                "potential_over_center_cell_temperature" => x,
                "ion_confining_potential_keV" => phi_i_keV,
                "mirror_electrostatic_drop_keV" => delta_phi_keV,
                "tau_ii_s" => tau_ii_s,
                "log_mirror_ratio" => mirror_log,
                "pastukhov_tau_loss_over_tau_ii" => tau_loss_over_tau_ii,
                "ion_end_loss_time_s" => tau_loss_s,
                "total_ion_thermal_energy_loss_W" => total_energy_loss_W,
                "potential_energy_partition_fraction" => potential_fraction,
                "escaping_kinetic_partition_fraction" => escaping_kinetic_fraction,
                "process_partition_role" => formula,
                "mirror_electrostatic_barrier_margin_keV" => barrier_margin_keV,
                "mirror_electrostatic_barrier_status" =>
                    barrier_margin_keV >= 0 ? "within_declared_barrier" : "barrier_exceeded")
        end
        throw(ArgumentError("$context has unsupported semantic process formula '$formula'"))
    elseif node.op == :fusion_dt_rate
        validate_state_driven_reaction_metadata(metadata)
        model = _law_dt_model(metadata)
        reaction_temperature = if length(args) in (6,7)
            ei = Float64.(vec(_spatial_convert(args[end-1].value, args[end-1].type.unit,
                                                parse_si_unit("J/m^3"))))
            ni = Float64.(vec(_spatial_convert(args[end].value, args[end].type.unit,
                                                parse_si_unit("1/m^3"))))
            length(ei) == length(ni) ||
                throw(DimensionMismatch("$context ion energy and density lengths differ"))
            all(>(0.0), ni) || throw(ArgumentError("$context ion density must remain positive"))
            ti = ei ./ (1.5 .* ni .* _LAW_BOLTZMANN_J_K)
            all(isfinite, ti) && all(>(0.0), ti) ||
                throw(ArgumentError("$context ion reaction temperature must remain finite and positive"))
            ti
        else
            nothing
        end
        time = nothing
        if length(args) in (5,7)
            time = Float64(_spatial_convert(args[5].value, args[5].type.unit, parse_si_unit("s")))
            isfinite(time) || throw(ArgumentError("$context reaction evaluation time must be finite"))
        end
        state = [vec(_spatial_convert(arg.value, arg.type.unit, parse_si_unit(unit)))
            for (arg, unit) in zip(args, ("1/m^3", "1/m^3", "J/m^3", "1/m^3"))]
        rate, diag = dt_fusion_event_rate_at_time(model, state...; reaction_temperature_K=reaction_temperature,
            single_temperature=get(metadata,"single_temperature",false) === true, time_s=time)
        alpha_inventory_fraction = Float64(get(metadata, "alpha_inventory_fraction", 0.0))
        isfinite(alpha_inventory_fraction) && 0.0 <= alpha_inventory_fraction <= 1.0 ||
            throw(ArgumentError("$context alpha_inventory_fraction must lie in [0,1]"))
        alpha_birth_power = rate .* (DT_ALPHA_ENERGY_J * alpha_inventory_fraction)
        return rate, Dict{String,Any}(
            "event_rate_m3_s" => rate,
            "reaction_time_gate" => "none; state driven",
            "reaction_evaluation_time_s" => something(time, NaN),
            "electron_temperature_K" => diag.electron_temperature_K,
            "electron_temperature_keV" => diag.electron_temperature_keV,
            "reaction_temperature_K" => diag.reaction_temperature_K,
            "reaction_temperature_keV" => diag.reaction_temperature_keV,
            "reactivity_m3_s" => diag.reactivity_m3_s,
            "D_consumption_rate_m3_s" => diag.D_consumption_rate_m3_s,
            "T_consumption_rate_m3_s" => diag.T_consumption_rate_m3_s,
            "He4_production_rate_m3_s" => diag.He4_production_rate_m3_s,
            "neutron_production_rate_m3_s" => diag.neutron_production_rate_m3_s,
            "fixed_Q_J_per_event" => diag.fixed_Q_J_per_event,
            "release_power_density_W_m3" => diag.release_power_density_W_m3,
            "deposition_power_density_W_m3" => diag.deposition_power_density_W_m3,
            "escaped_power_density_W_m3" => diag.escaped_power_density_W_m3 .- alpha_birth_power,
            "alpha_birth_power_density_W_m3" => alpha_birth_power,
            "alpha_inventory_fraction" => alpha_inventory_fraction,
            "escaped_energy_fraction" => diag.escaped_energy_fraction,
            "alpha_deposition_fraction" => diag.alpha_deposition_fraction,
            "neutron_deposition_fraction" => diag.neutron_deposition_fraction,
            "reaction_assumptions" => diag.assumptions,
        )
    elseif node.op in (:classical_electron_heat_source, :classical_ion_heat_source)
        ee = Float64.(vec(_spatial_convert(args[1].value, args[1].type.unit, parse_si_unit("J/m^3"))))
        ei = Float64.(vec(_spatial_convert(args[2].value, args[2].type.unit, parse_si_unit("J/m^3"))))
        ne = Float64.(vec(_spatial_convert(args[3].value, args[3].type.unit, parse_si_unit("1/m^3"))))
        ni = Float64.(vec(_spatial_convert(args[4].value, args[4].type.unit, parse_si_unit("1/m^3"))))
        B = Matrix{Float64}(_spatial_convert(args[5].value, args[5].type.unit, parse_si_unit("T")))
        ion_mass = Float64(_spatial_convert(args[6].value, args[6].type.unit, parse_si_unit("kg")))
        Te = ee ./ (1.5 .* ne .* _LAW_BOLTZMANN_J_K)
        Ti = ei ./ (1.5 .* ni .* _LAW_BOLTZMANN_J_K)
        mesh, boundary_kinds, periodic_pairs, _ = _coupled_mesh(args, 7, 8, metadata; execution_plan)
        log_lambda = Float64(get(metadata, "coulomb_logarithm", NaN))
        charge = Float64(get(metadata, "effective_ion_charge_number", 1.0))
        isfinite(log_lambda) && log_lambda > 0 && isfinite(charge) && charge > 0 ||
            throw(ArgumentError("$context requires explicit positive Coulomb logarithm and ion charge"))
        conductivity = classical_magnetized_conductivity(Te, Ti, ne, reshape(ni, 1, :),
            [charge], [ion_mass], B, log_lambda)
        electron_channel = node.op == :classical_electron_heat_source
        T = electron_channel ? Te : Ti
        kpar = electron_channel ? conductivity.electron_parallel_W_mK : vec(conductivity.ion_parallel_W_mK[1, :])
        kperp = electron_channel ? conductivity.electron_perpendicular_W_mK : vec(conductivity.ion_perpendicular_W_mK[1, :])
        boundary_temperature = nothing
        if haskey(metadata, "open_boundary_temperature_K")
            open_faces = [f for f in eachindex(mesh.face_owner)
                          if mesh.face_neighbor[f] == 0 && boundary_kinds[f] == :open]
            raw_boundary = metadata["open_boundary_temperature_K"]
            open_values = raw_boundary isa Number ?
                fill(Float64(raw_boundary), length(open_faces)) : Float64.(vec(raw_boundary))
            length(open_values) == length(open_faces) ||
                throw(DimensionMismatch("$context open_boundary_temperature_K needs one value per open boundary face ($(length(open_faces)))"))
            all(isfinite, open_values) && all(>(0.0), open_values) ||
                throw(ArgumentError("$context open-boundary temperatures must be finite and positive"))
            # Only open faces use the prescribed temperatures.
            boundary_temperature = [T[mesh.face_owner[f]] for f in eachindex(mesh.face_owner)]
            for (face, value) in zip(open_faces, open_values)
                boundary_temperature[face] = value
            end
        end
        heat = classical_conductive_heat_source_density(mesh, T, B, kpar, kperp;
            boundary_temperature_K=boundary_temperature,
            boundary_kinds, periodic_pairs)
        return heat.source_W_m3, Dict{String,Any}(
            "temperature_K" => T,
            "temperature_gradient_K_m" => heat.temperature_gradient_K_m,
            "kappa_parallel_W_mK" => kpar,
            "kappa_perpendicular_W_mK" => kperp,
            "face_heat_flux_W_m2" => heat.face_heat_flux_W_m2,
            "integrated_face_heat_rate_W" => heat.integrated_face_heat_rate_W,
            "boundary_face_mask" => heat.boundary_face_mask,
            "cell_net_outward_heat_rate_W" => heat.cell_net_outward_heat_rate_W,
            "internal_face_cancellation_W" => heat.internal_face_cancellation_W,
            "periodic_face_cancellation_W" => heat.periodic_face_cancellation_W,
            "source_W_m3" => heat.source_W_m3,
            "conductivity_closure" => "classical electron-ion collision fits with supplied lnLambda; one effective singly-charged ion species",
            "intermediate_magnetization_closure" => "continuous rational interpolation; not the complete Braginskii tensor",
        )
    elseif node.op == :optically_thin_bremsstrahlung
        ee = Float64.(vec(_spatial_convert(args[1].value, args[1].type.unit, parse_si_unit("J/m^3"))))
        ne = Float64.(vec(_spatial_convert(args[2].value, args[2].type.unit, parse_si_unit("1/m^3"))))
        ni = Float64.(vec(_spatial_convert(args[3].value, args[3].type.unit, parse_si_unit("1/m^3"))))
        Te = ee ./ (1.5 .* ne .* _LAW_BOLTZMANN_J_K)
        charge = Int(get(metadata, "ion_charge_state", 1))
        charge>0 || throw(ArgumentError("bremsstrahlung requires a positive ion charge"))
        terms=thermal_free_free_components.(ne,Te,charge^2 .* ni)
        ei=getproperty.(terms,:electron_ion)
        ee=getproperty.(terms,:electron_electron)
        power=(ei.+ee).*unit_conversion_factor(parse_si_unit("W/m^3"),parse_si_unit(node.unit))
        return power, Dict{String,Any}(
            "electron_temperature_K"=>Te, "electron_ion_power_density_W_m3"=>ei,
            "electron_electron_power_density_W_m3"=>ee, "radiated_power_density_W_m3"=>ei.+ee,
            "bremsstrahlung_fit"=>"Svensson 1982 Eqs. 17 and 19 with NRL Eq. 30 electron-ion normalization",
        )
    elseif node.op in (:fast_alpha_energy_rate, :fast_alpha_electron_power, :fast_alpha_ion_power)
        Ufast = Float64.(vec(_spatial_convert(args[1].value, args[1].type.unit, parse_si_unit("J/m^3"))))
        birth = Float64.(vec(_spatial_convert(args[2].value, args[2].type.unit, parse_si_unit("1/(m^3 s)"))))
        ee = Float64.(vec(_spatial_convert(args[3].value, args[3].type.unit, parse_si_unit("J/m^3"))))
        ei = Float64.(vec(_spatial_convert(args[4].value, args[4].type.unit, parse_si_unit("J/m^3"))))
        ne = Float64.(vec(_spatial_convert(args[5].value, args[5].type.unit, parse_si_unit("1/m^3"))))
        ni = Float64.(vec(_spatial_convert(args[6].value, args[6].type.unit, parse_si_unit("1/m^3"))))
        ion_mass = Float64(_spatial_convert(args[7].value, args[7].type.unit, parse_si_unit("kg")))
        length(Ufast) == length(birth) == length(ee) == length(ei) == length(ne) == length(ni) ||
            throw(DimensionMismatch("$context fast-alpha fields differ in cell count"))
        Te = ee ./ (1.5 .* ne .* _LAW_BOLTZMANN_J_K)
        Ti = ei ./ (1.5 .* ni .* _LAW_BOLTZMANN_J_K)
        charge = Float64(get(metadata, "effective_ion_charge_number", 1.0))
        energy = Float64(get(metadata, "representative_energy_J", NaN))
        haskey(metadata, "escape_rate_s") || throw(ArgumentError("$context must explicitly declare escape_rate_s, including zero"))
        escape_rate = Float64(metadata["escape_rate_s"])
        isfinite(charge) && charge > 0 && isfinite(energy) && energy > 0 ||
            throw(ArgumentError("$context requires positive effective charge and representative energy"))
        results = [law_fast_alpha_collision_sources(Ufast[c], birth[c], ne[c], Te[c],
            [ni[c]], [charge], [ion_mass], Ti[c], energy; escape_rate_s=escape_rate)
            for c in eachindex(Ufast)]
        energy_rate = [r.fast_energy_rate_W_m3 for r in results]
        electron_power = [r.power_to_electron_W_m3 for r in results]
        ion_power = [r.power_to_ion_W_m3 for r in results]
        selected = node.op == :fast_alpha_energy_rate ? energy_rate :
                   node.op == :fast_alpha_electron_power ? electron_power : ion_power
        return selected, Dict{String,Any}(
            "fast_alpha_energy_rate_W_m3" => energy_rate,
            "alpha_birth_power_density_W_m3" => [r.alpha_birth_power_density_W_m3 for r in results],
            "power_to_electron_W_m3" => electron_power,
            "power_to_ion_W_m3" => ion_power,
            "escape_power_density_W_m3" => [r.escape_power_density_W_m3 for r in results],
            "energy_loss_frequency_e_s" => [r.energy_loss_frequency_e_s for r in results],
            "energy_loss_frequency_i_s" => [first(r.energy_loss_frequency_i_s) for r in results],
            "representative_energy_J" => energy,
            "explicit_escape_rate_s" => escape_rate,
            "model_assumptions" => first(results).assumptions,
        )
    elseif node.op == :temperature_sensor
        Ee = Float64.(vec(_spatial_convert(args[1].value, args[1].type.unit, parse_si_unit("J/m^3"))))
        ne = Float64.(vec(_spatial_convert(args[2].value, args[2].type.unit, parse_si_unit("1/m^3"))))
        all(>(0), ne) || throw(ArgumentError("$context sensed electron density must remain positive"))
        temperature = (2.0 / (3.0 * _LAW_BOLTZMANN_J_K)) .* Ee ./ ne
        mesh, _, _, _ = _coupled_mesh(args, 3, 4, metadata; execution_plan)
        length(temperature) == length(mesh.cell_measures) ||
            throw(DimensionMismatch("$context temperature vector does not match geometry"))
        sensed = dot(temperature, mesh.cell_measures) / sum(mesh.cell_measures)
        return sensed, Dict{String,Any}(
            "cell_temperature_K" => temperature,
            "cell_measures_m3" => mesh.cell_measures,
            "volume_weighted_temperature_K" => sensed,
        )
    elseif node.op in (:controller_command, :controller_integral_rate)
        controller = _law_pi_controller(metadata)
        measurement = Float64(args[1].value)
        integral_error = Float64(args[2].value)
        time = Float64(_spatial_convert(args[3].value, args[3].type.unit, parse_si_unit("s")))
        phase, period, active = _law_control_phase(metadata, time, context)
        demand = law_pi_command(controller, integral_error, measurement)
        if node.op == :controller_command
            feedforward = length(args) >= 4 ? Float64(args[4].value) : 0.0
            isfinite(feedforward) || throw(ArgumentError("$context feed-forward voltage must be finite"))
            requested = demand.unconstrained + feedforward
            command = active ? clamp(requested, controller.lower, controller.upper) : controller.lower
            return command, Dict{String,Any}(
                "measurement_K" => measurement,
                "setpoint_K" => controller.setpoint,
                "error_K" => demand.error,
                "integral_error_K_s" => integral_error,
                "unconstrained_voltage_V" => demand.unconstrained,
                "feedforward_voltage_V" => feedforward,
                "requested_voltage_V" => requested,
                "bounded_command_voltage_V" => demand.command,
                "actuator_command_voltage_V" => command,
                "saturated" => demand.saturated || (active && command != requested),
                "schedule_active" => active,
                "schedule_phase_s" => phase,
                "control_period_s" => period,
                "drive_window_s" => haskey(metadata,"period_s") ?
                    [Float64(get(metadata,"drive_start_phase_s",0.0)),Float64(get(metadata,"drive_end_phase_s",period))] :
                    [Float64(get(metadata,"drive_start_s",-1.0e30)),Float64(get(metadata,"drive_end_s",1.0e30))],
            )
        end
        hold_integrator = Bool(get(metadata, "hold_integrator", false))
        rate = active && !hold_integrator ? law_pi_integral_rate(controller, integral_error, measurement) : 0.0
        return rate, Dict{String,Any}(
            "measurement_K" => measurement,
            "error_K" => demand.error,
            "integral_rate_K" => rate,
            "schedule_active" => active,
            "integrator_held" => hold_integrator,
        )
    elseif node.op == :first_order_filter_rate
        measurement = Float64(args[1].value)
        state = Float64(args[2].value)
        tau = Float64(_spatial_convert(args[3].value, args[3].type.unit, parse_si_unit("s")))
        isfinite(tau) && tau > 0 || throw(ArgumentError("$context filter time constant must be finite and positive"))
        rate = (measurement - state) / tau
        isfinite(rate) || throw(ArgumentError("$context filter rate is nonfinite"))
        return rate, Dict{String,Any}("measurement_K"=>measurement,
            "filter_state_K"=>state,"time_constant_s"=>tau,
            "state_rate_K_s"=>rate)
    elseif node.op == :resource_limited_voltage
        requested = Float64(args[1].value)
        reserve = Float64(_spatial_convert(args[2].value,args[2].type.unit,parse_si_unit("J")))
        current = Float64(_spatial_convert(args[3].value,args[3].type.unit,parse_si_unit("A")))
        release_time = Float64(_spatial_convert(args[4].value,args[4].type.unit,parse_si_unit("s")))
        efficiency = Float64(args[5].value)
        voltage_max = Float64(_spatial_convert(args[6].value,args[6].type.unit,parse_si_unit("V")))
        all(isfinite,(requested,reserve,current,release_time,efficiency,voltage_max)) ||
            throw(ArgumentError("$context resource limiter inputs must be finite"))
        reserve >= 0 || throw(ArgumentError("$context driver energy reserve is negative"))
        release_time > 0 || throw(ArgumentError("$context resource release time must be positive"))
        0 < efficiency <= 1 || throw(ArgumentError("$context driver conversion efficiency must lie in (0,1]"))
        voltage_max > 0 || throw(ArgumentError("$context maximum voltage must be positive"))
        power_cap_W = reserve / release_time
        # No available reserve means no commanded circuit voltage, including
        # at zero current. With positive reserve the zero-current limit remains
        # the declared voltage bound; no extra energy source is introduced.
        voltage_cap_V = iszero(reserve) ? 0.0 : abs(current) > 0 ? efficiency * power_cap_W / abs(current) : voltage_max
        effective = sign(requested) * min(abs(requested),voltage_cap_V,voltage_max)
        return effective, Dict{String,Any}("requested_voltage_V"=>requested,
            "actual_limited_voltage_V"=>effective,"resource_voltage_cap_V"=>voltage_cap_V,
            "resource_power_cap_W"=>power_cap_W,
            "resource_limit_active"=>(abs(effective-requested) > 64eps(max(abs(requested),1.0))),
            "driver_energy_reserve_J"=>reserve,"release_time_s"=>release_time,
            "current_A"=>current,"conversion_efficiency"=>efficiency)
    elseif node.op == :driver_resource_rate
        voltage = Float64(_spatial_convert(args[1].value,args[1].type.unit,parse_si_unit("V")))
        current = Float64(_spatial_convert(args[2].value,args[2].type.unit,parse_si_unit("A")))
        efficiency = Float64(args[3].value)
        reserve = Float64(_spatial_convert(args[4].value,args[4].type.unit,parse_si_unit("J")))
        all(isfinite,(voltage,current,efficiency,reserve)) ||
            throw(ArgumentError("$context resource-rate inputs must be finite"))
        reserve >= 0 || throw(ArgumentError("$context driver energy reserve is negative"))
        0 < efficiency <= 1 || throw(ArgumentError("$context driver conversion efficiency must lie in (0,1]"))
        useful_W = abs(voltage*current)
        draw_W = useful_W/efficiency
        loss_W = draw_W-useful_W
        reserve == 0 && draw_W > 64eps(max(draw_W,1.0)) &&
            throw(ArgumentError("$context nonzero driver draw at exhausted reserve"))
        diagnostics=Dict{String,Any}("driver_resource_rate_W"=>-draw_W,
            "driver_resource_draw_W"=>draw_W,"useful_circuit_power_W"=>useful_W,
            "driver_conversion_loss_W"=>loss_W,"driver_energy_reserve_J"=>reserve,
            "actual_voltage_V"=>voltage,"current_A"=>current,
            "conversion_efficiency"=>efficiency)
        # The legacy magnitude traces remain unchanged. A separate, explicitly
        # selected non-regenerative dump sends reverse circuit power and the
        # reserve draw to an external heat sink. The actual resource-rate
        # equation remains -abs(V*I)/efficiency in both directions.
        signed_W=voltage*current
        diagnostics["signed_circuit_power_W"]=signed_W
        mode=get(metadata,"reverse_power_model",nothing)
        if mode=="dissipative_external_heat"
            diagnostics["driver_total_heat_W"]=draw_W-signed_W
            diagnostics["reverse_power_model"]=String(mode)
        elseif mode!==nothing
            throw(ArgumentError("$context unknown driver reverse-power model"))
        elseif signed_W>=0
            diagnostics["driver_total_heat_W"]=loss_W
        end
        return -draw_W,diagnostics
    elseif node.op == :actuator_rate
        controller = _law_pi_controller(metadata)
        command, actuator = Float64(args[1].value), Float64(args[2].value)
        rate = law_limited_actuator_rate(controller, command, actuator)
        return rate, Dict{String,Any}(
            "command_voltage_V" => command,
            "actuator_voltage_V" => actuator,
            "actuator_voltage_rate_V_s" => rate,
            "voltage_saturated" => actuator <= controller.lower || actuator >= controller.upper,
            "voltage_bounds_V" => [controller.lower, controller.upper],
            "voltage_slew_limit_V_s" => controller.actuator_slew_per_s,
        )
    elseif node.op == :fusion_dt_deposition
        model = _law_dt_model(metadata)
        rate = Float64.(vec(args[1].value))
        deposited_per_event = DT_ALPHA_ENERGY_J * model.alpha_deposition_fraction +
                             DT_NEUTRON_ENERGY_J * model.neutron_deposition_fraction
        deposited = rate .* deposited_per_event
        return deposited, Dict{String,Any}(
            "deposition_power_density_W_m3" => deposited,
            "deposited_energy_J_per_event" => deposited_per_event,
        )
    elseif node.op == :fusion_dt_wall_power
        model = _law_dt_model(metadata)
        wall_capture = Float64(get(metadata, "wall_capture_fraction", NaN))
        isfinite(wall_capture) && 0.0 <= wall_capture <= 1.0 ||
            throw(ArgumentError("$context requires explicit wall_capture_fraction in [0,1]"))
        mesh, _, _, _ = _coupled_mesh(args, 2, 3, metadata; execution_plan)
        rate = Float64.(vec(args[1].value))
        length(rate) == length(mesh.cell_measures) ||
            throw(DimensionMismatch("$context rate vector does not match mesh cell count"))
        escaped_per_event = DT_RELEASE_ENERGY_J -
            DT_ALPHA_ENERGY_J * model.alpha_deposition_fraction -
            DT_NEUTRON_ENERGY_J * model.neutron_deposition_fraction -
            DT_ALPHA_ENERGY_J * Float64(get(metadata, "alpha_inventory_fraction", 0.0))
        isfinite(escaped_per_event) && escaped_per_event >= -1e-12 * DT_RELEASE_ENERGY_J ||
            throw(ArgumentError("$context fusion energy fractions over-allocate the fixed reaction release"))
        escaped_per_event = max(escaped_per_event, 0.0)
        escaped_density = rate .* escaped_per_event
        wall_power = sum(escaped_density .* mesh.cell_measures .* wall_capture)
        outside_power = sum(escaped_density .* mesh.cell_measures .* (1.0 - wall_capture))
        return wall_power, Dict{String,Any}(
            "wall_absorbed_fusion_power_W" => wall_power,
            "unrecovered_fusion_escape_power_W" => outside_power,
            "wall_capture_fraction" => wall_capture,
            "escaped_energy_per_event_to_wall_and_outside_J" => escaped_per_event,
            "cell_measures_m3" => mesh.cell_measures,
        )
    elseif node.op == :bounded_inventory_flow
        inventory = Float64.(vec(args[1].value))
        reaction = Float64.(vec(args[2].value))
        length(inventory) == length(reaction) ||
            throw(DimensionMismatch("$context inventory/reaction lengths differ"))
        target = Float64.(get(metadata, "target_density_m3", Float64[]))
        length(target) == length(inventory) ||
            throw(DimensionMismatch("$context target_density_m3 must match the cell count"))
        tau = Float64(get(metadata, "response_time_s", NaN))
        cap = Float64(get(metadata, "maximum_rate_m3_s", NaN))
        mode = String(get(metadata, "mode", ""))
        isfinite(tau) && tau > 0 && isfinite(cap) && cap > 0 && all(isfinite, target) &&
            all(>=(0.0), target) && all(isfinite, inventory) && all(isfinite, reaction) &&
            all(>=(0.0), inventory) && all(>=(0.0), reaction) ||
            throw(ArgumentError("$context requires finite nonnegative inventories, targets and rates, plus positive finite limits"))
        mode in ("feed", "ash") || throw(ArgumentError("$context mode must be 'feed' or 'ash'"))
        correction = mode == "feed" ? (target .- inventory) ./ tau : (inventory .- target) ./ tau
        raw = reaction .+ correction
        flow = clamp.(raw, 0.0, cap)
        return flow, Dict{String,Any}(
            "inventory_m3" => inventory,
            "target_density_m3" => target,
            "reaction_rate_m3_s" => reaction,
            "unbounded_command_m3_s" => raw,
            "rate_m3_s" => flow,
            "response_time_s" => tau,
            "maximum_rate_m3_s" => cap,
            "mode" => mode,
        )
    elseif node.op == :thermal_reservoir_power
        energy = Float64.(vec(args[1].value))
        target = Float64.(get(metadata, "target_energy_density_J_m3", Float64[]))
        length(target) == length(energy) ||
            throw(DimensionMismatch("$context target energy must match the cell count"))
        feedforward = Float64.(get(metadata, "feedforward_power_density_W_m3", zeros(length(energy))))
        length(feedforward) == length(energy) ||
            throw(DimensionMismatch("$context feed-forward power must match the cell count"))
        tau = Float64(get(metadata, "response_time_s", NaN))
        cap = Float64(get(metadata, "maximum_abs_power_density_W_m3", NaN))
        isfinite(tau) && tau > 0 && isfinite(cap) && cap > 0 &&
            all(isfinite, energy) && all(isfinite, target) && all(isfinite, feedforward) &&
            all(>(0.0), energy) && all(>(0.0), target) ||
            throw(ArgumentError("$context requires positive finite energy, target and transfer limits"))
        raw = (target .- energy) ./ tau .+ feedforward
        power = clamp.(raw, -cap, cap)
        return power, Dict{String,Any}(
            "energy_density_J_m3" => energy,
            "target_energy_density_J_m3" => target,
            "feedforward_power_density_W_m3" => feedforward,
            "unbounded_transfer_W_m3" => raw,
            "transfer_power_density_W_m3" => power,
            "response_time_s" => tau,
            "maximum_abs_power_density_W_m3" => cap,
        )
    elseif node.op == :material_enthalpy_transfer
        feed_d, feed_t, loss_d, loss_t, ash, energy, density =
            (Float64.(vec(arg.value)) for arg in args)
        n = length(feed_d)
        all(length(x) == n for x in (feed_t,loss_d,loss_t,ash,energy,density)) ||
            throw(DimensionMismatch("$context material transfer fields differ in length"))
        all(isfinite, feed_d) && all(isfinite, feed_t) && all(isfinite, loss_d) &&
            all(isfinite, loss_t) && all(isfinite, ash) && all(isfinite, energy) &&
            all(isfinite, density) && all(>=(0.0), feed_d) && all(>=(0.0), feed_t) &&
            all(>=(0.0), loss_d) && all(>=(0.0), loss_t) && all(>=(0.0), ash) &&
            all(>(0.0), energy) && all(>(0.0), density) ||
            throw(ArgumentError("$context requires finite nonnegative flows and positive finite plasma energy/density"))
        feed_temperature = Float64(get(metadata, "feed_temperature_K", NaN))
        isfinite(feed_temperature) && feed_temperature >= 0 ||
            throw(ArgumentError("$context feed_temperature_K must be finite and nonnegative"))
        particle_energy_in = 1.5 * _LAW_BOLTZMANN_J_K * feed_temperature
        feed_power = particle_energy_in .* (feed_d .+ feed_t)
        exit_power = (energy ./ density) .* (loss_d .+ loss_t .+ ash)
        net = feed_power .- exit_power
        return net, Dict{String,Any}(
            "feed_enthalpy_power_density_W_m3" => feed_power,
            "exit_enthalpy_power_density_W_m3" => exit_power,
            "net_enthalpy_transfer_power_density_W_m3" => net,
            "feed_particle_energy_J" => particle_energy_in,
            "feed_temperature_K" => feed_temperature,
        )
    elseif node.op == :periodic_voltage_pulse
        time = Float64(_spatial_convert(args[1].value, args[1].type.unit, parse_si_unit("s")))
        period = Float64(get(metadata, "period_s", NaN))
        origin = Float64(get(metadata, "phase_origin_s", NaN))
        start = Float64(get(metadata, "start_phase_s", NaN))
        stop = Float64(get(metadata, "end_phase_s", NaN))
        ramp = Float64(get(metadata, "ramp_s", NaN))
        amplitude = Float64(get(metadata, "amplitude_V", NaN))
            all(isfinite, (time,period,origin,start,stop,ramp,amplitude)) && period > 0 &&
            start >= 0 && stop > start && stop <= period && ramp > 0 &&
            2ramp <= stop-start ||
            throw(ArgumentError("$context requires a finite pulse inside a positive period"))
        phase = mod(time-origin, period)
        envelope = if phase < start || phase >= stop
            0.0
        elseif phase < start+ramp
            0.5 * (1.0-cos(pi*(phase-start)/ramp))
        elseif phase <= stop-ramp
            1.0
        else
            0.5 * (1.0-cos(pi*(stop-phase)/ramp))
        end
        voltage = amplitude*envelope
        return voltage, Dict{String,Any}(
            "phase_s"=>phase,"envelope"=>envelope,"feedforward_voltage_V"=>voltage,
            "amplitude_V"=>amplitude,"start_phase_s"=>start,"end_phase_s"=>stop,
            "ramp_s"=>ramp,"period_s"=>period)
    elseif node.op == :momentum_reservoir_force
        momentum = Matrix{Float64}(args[1].value)
        density = Float64.(vec(args[2].value))
        cell_count = length(density)
        size(momentum) == (3,cell_count) || throw(DimensionMismatch("$context momentum must be 3×cells"))
        target_velocity = _coupled_matrix_metadata(get(metadata,"target_velocity_m_s",Any[]),"$context target_velocity_m_s")
        feedforward = _coupled_matrix_metadata(get(metadata,"feedforward_force_density_N_m3",Any[]),"$context feedforward_force_density_N_m3")
        size(target_velocity) == size(momentum) && size(feedforward) == size(momentum) ||
            throw(DimensionMismatch("$context target velocity and feed-forward force must be 3×cells"))
        ion_mass = Float64(get(metadata,"ion_mass_kg",NaN))
        response_time = Float64(get(metadata,"response_time_s",NaN))
        force_cap = Float64(get(metadata,"maximum_force_density_N_m3",NaN))
        isfinite(ion_mass) && ion_mass > 0 && isfinite(response_time) && response_time > 0 &&
            isfinite(force_cap) && force_cap > 0 && all(isfinite,momentum) &&
            all(isfinite,density) && all(>(0.0),density) && all(isfinite,target_velocity) &&
            all(isfinite,feedforward) ||
            throw(ArgumentError("$context requires finite states, targets and positive bounded actuator parameters"))
        rho = density .* ion_mass
        plasma_velocity = momentum ./ reshape(rho,1,:)
        feedback = (target_velocity .- plasma_velocity) .* reshape(rho ./ response_time,1,:)
        raw_force = feedforward .+ feedback
        force = similar(raw_force)
        saturated_cells = 0
        for cell in 1:cell_count
            magnitude = norm(view(raw_force,:,cell))
            if magnitude > force_cap
                force[:,cell] .= view(raw_force,:,cell) .* (force_cap/magnitude)
                saturated_cells += 1
            else
                force[:,cell] .= view(raw_force,:,cell)
            end
        end
        mechanical_power_density = vec(sum(force .* plasma_velocity;dims=1))
        return force, Dict{String,Any}(
            "force_density_N_m3"=>force,"raw_force_density_N_m3"=>raw_force,
            "target_velocity_m_s"=>target_velocity,"plasma_velocity_m_s"=>plasma_velocity,
            "mechanical_power_density_W_m3"=>mechanical_power_density,
            "response_time_s"=>response_time,"maximum_force_density_N_m3"=>force_cap,
            "saturated_cell_count"=>saturated_cells)
    elseif node.op == :em_field_biot_savart
        mesh, kinds, pairs, _ = _coupled_mesh(args, 1, 2, metadata; execution_plan)
        periodic_shifts = [pair.shift for pair in pairs]
        image_layers = Int(get(metadata, "periodic_image_layers",
                               isempty(pairs) ? 0 : 12))
        segments = _spatial_convert(args[3].value, args[3].type.unit, parse_si_unit("m"))
        current = Float64(args[4].value)
        plasma_current = Matrix{Float64}(_spatial_convert(args[5].value, args[5].type.unit,
                                                          parse_si_unit("A/m^2")))
        radius = Float64(_spatial_convert(args[6].value, args[6].type.unit, parse_si_unit("m")))
        sheet = phase07_sheet_runtime_response(mesh,segments,radius,image_layers,metadata)
        field = magnetoquasistatic_field(mesh, segments, current;
            plasma_current_density=plasma_current, wire_radius=radius,
            periodic_shifts, image_layers, source_response=sheet, execution_plan)
        coil_field = current .* field.coil_magnetic_field_per_amp
        return field.magnetic_field, Dict{String,Any}(
            "magnetic_field_T" => field.magnetic_field,
            "coil_field_T" => coil_field,
            "plasma_self_field_T" => field.plasma_magnetic_field,
            "magnetic_energy_J" => field.domain_magnetic_energy_J,
         "plasma_self_energy_green_all_space_J" => field.plasma_self_energy_green_all_space_J,
         "plasma_coil_flux_linkage_Wb" => field.plasma_coil_flux_linkage_Wb,
         "coil_plasma_mutual_energy_green_all_space_J" => field.coil_plasma_mutual_energy_green_all_space_J,
         "plasma_source_core_radius_m" => field.plasma_source_core_radius_m,
         "green_energy_definition" => field.green_energy_definition,
            "magnetic_energy_density_J_m3" => field.field_energy_density_J_m3,
            "divergence_B_T_m" => field.discrete_divergence_T_m,
            "cell_center_least_squares_divergence_B_T_m" => spatial_divergence(mesh, field.magnetic_field),
            "magnetic_face_flux_Wb" => field.magnetic_face_flux_Wb,
            "field_boundary_model" => field.boundary_model,
            "field_approximation" => field.field_approximation,
            "boundary_face_count" => count(==(0), mesh.face_neighbor),
            "periodic_image_layers" => field.periodic_image_layers,
            "periodic_image_count" => field.periodic_image_count,
            "selected_source_closure" => (sheet===nothing ? "existing_finite_wire" : "symmetric_eight_loop_v1"),
            "source_closure_weight" => (sheet===nothing ? "not_applicable" : metadata["phase07_sheet_source"]["weight_a"]),
        )
    elseif node.op == :em_electric_field
        mesh, kinds, pairs, _ = _coupled_mesh(args, 1, 2, metadata; execution_plan)
        periodic_shifts = [pair.shift for pair in pairs]
        image_layers = Int(get(metadata, "periodic_image_layers",
                               isempty(pairs) ? 0 : 12))
        segments = _spatial_convert(args[3].value, args[3].type.unit, parse_si_unit("m"))
        current_rate = Float64(_spatial_convert(args[4].value, args[4].type.unit, parse_si_unit("A/s")))
        phi = Float64.(vec(_spatial_convert(args[5].value, args[5].type.unit, parse_si_unit("V"))))
        radius = Float64(_spatial_convert(args[6].value, args[6].type.unit, parse_si_unit("m")))
        plasma_current_rate = length(args) >= 7 ?
            Matrix{Float64}(_spatial_convert(args[7].value, args[7].type.unit,
                                              parse_si_unit("A/m^2/s"))) : nothing
        magnetic_field = length(args) in (9,10,11) ?
            Matrix{Float64}(_spatial_convert(args[8].value, args[8].type.unit,
                                              parse_si_unit("T"))) : nothing
        mesh_velocity = length(args) in (9,10,11) ?
            Matrix{Float64}(_spatial_convert(args[9].value, args[9].type.unit,
                                              parse_si_unit("m/s"))) : nothing
        plasma_current_density = length(args) in (10,11) ?
            Matrix{Float64}(_spatial_convert(args[10].value, args[10].type.unit,
                                              parse_si_unit("A/m^2"))) : nothing
        mesh_velocity_vertices = length(args) == 11 ?
            Matrix{Float64}(_spatial_convert(args[11].value, args[11].type.unit,
                                              parse_si_unit("m/s"))) : nothing
        sheet = phase07_sheet_runtime_response(mesh,segments,radius,image_layers,metadata)
        sheet!==nothing && length(args)>7 && throw(SemanticAssemblyError("not_computable","phase07_sheet_source",
            "not_computable: sheet closure does not cover moving geometry",Dict{String,Any}()))
        result = em_electric_field(mesh, segments, current_rate, phi; wire_radius=radius,
            potential_boundary_values=get(metadata, "potential_boundary_values", nothing),
            boundary_kinds=kinds, periodic_pairs=pairs,
            plasma_current_density_rate=plasma_current_rate,
            plasma_current_density, magnetic_field, mesh_velocity, mesh_velocity_vertices,
            periodic_shifts, image_layers,
            source_energy_potential=(sheet===nothing ? nothing : sheet.energy), execution_plan)
        output_frame = String(get(metadata, "output_frame", "moving_surface"))
        output_frame in ("moving_surface", "lab") ||
            throw(ArgumentError("$context output_frame must be moving_surface or lab"))
        output = output_frame == "lab" ? result.physical_electric_field : result.electric_field
        traces = Dict{String,Any}(
            "coil_inductive_electric_field_V_m" => result.coil_inductive_electric_field,
            "plasma_self_inductive_electric_field_V_m" => result.plasma_self_inductive_electric_field,
            "plasma_translation_inductive_electric_field_V_m" => result.plasma_translation_inductive_electric_field,
            "green_source_geometry_power_W" => result.source_geometry_power_W,
            "electrostatic_electric_field_V_m" => -result.potential_gradient_V_m,
            "physical_electric_field_V_m" => result.physical_electric_field,
            "motional_electric_field_V_m" => result.motional_electric_field,
            "moving_surface_emf_V_m" => result.electric_field,
            "output_frame" => output_frame,
            "scalar_potential_gauge" => "reference-cell pin is applied in em_current_continuity",
            "boundary_face_count" => count(==(0), mesh.face_neighbor),
            "periodic_image_layers" => image_layers,
            "periodic_image_count" => isempty(pairs) ? 1 : 2 * image_layers + 1,
        )
        if mesh_velocity_vertices !== nothing
            traces["mesh_velocity_vertices_m_s"] = mesh_velocity_vertices
        end
        return output, traces
    elseif node.op == :em_flux_linkage
        mesh, _, pairs, _ = _coupled_mesh(args, 1, 2, metadata; execution_plan)
        periodic_shifts = [pair.shift for pair in pairs]
        image_layers = Int(get(metadata, "periodic_image_layers",
                               isempty(pairs) ? 0 : 12))
        segments = _spatial_convert(args[3].value, args[3].type.unit, parse_si_unit("m"))
        current = Matrix{Float64}(_spatial_convert(args[4].value, args[4].type.unit,
                                                    parse_si_unit("A/m^2")))
        radius = Float64(_spatial_convert(args[5].value, args[5].type.unit, parse_si_unit("m")))
        sheet = phase07_sheet_runtime_response(mesh,segments,radius,image_layers,metadata)
        linkage = plasma_flux_linkage(mesh, segments, current; wire_radius=radius,
            periodic_shifts, image_layers,
            source_energy_potential=(sheet===nothing ? nothing : sheet.energy), execution_plan)
        return linkage.flux_linkage_Wb, Dict{String,Any}(
            "plasma_flux_linkage_Wb" => linkage.flux_linkage_Wb,
            "flux_linkage_cell_contributions_Wb" => linkage.cell_contributions_Wb,
            "mutual_field_coupling" => linkage.approximation,
            "periodic_image_layers" => image_layers,
            "periodic_image_count" => isempty(pairs) ? 1 : 2 * image_layers + 1,
        )
    elseif node.op == :em_current_continuity
        J = Matrix{Float64}(_spatial_convert(args[1].value, args[1].type.unit,
                                              parse_si_unit("A/m^2")))
        phi = Float64.(vec(_spatial_convert(args[2].value, args[2].type.unit, parse_si_unit("V"))))
        mesh, kinds, pairs, lookup = _coupled_mesh(args, 3, 4, metadata; execution_plan)
        continuity = em_current_continuity(mesh, J, phi; boundary_kinds=kinds,
            boundary_outward_current_A=_em_boundary_currents(mesh,metadata,lookup),
            periodic_pairs=pairs, gauge_cell=Int(get(metadata, "gauge_cell", 1)),
            current_scale=Float64(get(metadata, "current_scale_A", 1.0)),
            potential_scale=Float64(get(metadata, "voltage_scale_V", 1.0)))
        return continuity.scaled_residual, Dict{String,Any}(
            "current_divergence_integral_A" => continuity.raw_cell_divergence_integral_A,
            "current_divergence_A_m3" => continuity.divergence_A_m3,
            "current_gauge_residual_V" => continuity.gauge_condition_V,
            "net_boundary_current_A" => continuity.global_boundary_current_A,
            "boundary_cell_current_A" => continuity.boundary_cell_current_A,
            "outward_electrical_power_W" => continuity.outward_electrical_power_W,
            "face_current_integrals_A" => continuity.face_current_integrals_A,
            "internal_face_current_cancellation_A" => continuity.internal_periodic_cancellation_A,
        )
    elseif node.op in (:em_ohm_residual, :em_lorentz_force, :em_joule_heat)
        if node.op == :em_ohm_residual
            sigma = Float64.(vec(_spatial_convert(args[1].value, args[1].type.unit, parse_si_unit("S/m"))))
            E = Matrix{Float64}(_spatial_convert(args[2].value, args[2].type.unit, parse_si_unit("V/m")))
            B = Matrix{Float64}(_spatial_convert(args[3].value, args[3].type.unit, parse_si_unit("T")))
            u = Matrix{Float64}(_spatial_convert(args[4].value, args[4].type.unit, parse_si_unit("m/s")))
            J = Matrix{Float64}(_spatial_convert(args[5].value, args[5].type.unit, parse_si_unit("A/m^2")))
            data = matter_electromagnetic_exchange(J, E, B, u, sigma;
                require_passive=false)
            return data.ohm_residual_A_m2, Dict{String,Any}("passive_power_identity_defect_W_m3" => data.power_identity_defect_W_m3)
        elseif node.op == :em_lorentz_force
            J = Matrix{Float64}(_spatial_convert(args[1].value, args[1].type.unit, parse_si_unit("A/m^2")))
            B = Matrix{Float64}(_spatial_convert(args[2].value, args[2].type.unit, parse_si_unit("T")))
            force = zeros(3, size(J,2))
            for c in axes(J,2); force[:,c] .= cross(view(J,:,c), view(B,:,c)); end
            all(isfinite, force) || throw(ArgumentError("Lorentz force contains nonfinite values"))
            return force, Dict{String,Any}("lorentz_force_density_N_m3" => force)
        else
            J = Matrix{Float64}(_spatial_convert(args[1].value, args[1].type.unit, parse_si_unit("A/m^2")))
            E = Matrix{Float64}(_spatial_convert(args[2].value, args[2].type.unit, parse_si_unit("V/m")))
            B = Matrix{Float64}(_spatial_convert(args[3].value, args[3].type.unit, parse_si_unit("T")))
            u = Matrix{Float64}(_spatial_convert(args[4].value, args[4].type.unit, parse_si_unit("m/s")))
            sigma = Float64.(vec(_spatial_convert(args[5].value, args[5].type.unit, parse_si_unit("S/m"))))
            data = matter_electromagnetic_exchange(J, E, B, u, sigma;
                require_passive=!(residual_trial || Bool(get(metadata, "allow_nonpassive_trial", false))))
            return data.joule_heating_W_m3, Dict{String,Any}(
                "joule_heating_W_m3" => data.joule_heating_W_m3,
                "mechanical_lorentz_power_W_m3" => data.mechanical_power_W_m3,
                "field_to_matter_power_W_m3" => data.field_to_matter_power_W_m3,
                "power_identity_defect_W_m3" => data.power_identity_defect_W_m3,
            )
        end
    elseif node.op == :em_current_density
        sigma = Float64.(vec(_spatial_convert(args[1].value, args[1].type.unit, parse_si_unit("S/m"))))
        E = Matrix{Float64}(_spatial_convert(args[2].value, args[2].type.unit, parse_si_unit("V/m")))
        B = Matrix{Float64}(_spatial_convert(args[3].value, args[3].type.unit, parse_si_unit("T")))
        u = Matrix{Float64}(_spatial_convert(args[4].value, args[4].type.unit, parse_si_unit("m/s")))
        response = em_material_response(B, E, u, sigma)
        return response.current_density_A_m2, Dict{String,Any}(
            "current_density_A_m2" => response.current_density_A_m2,
            "lorentz_force_density_N_m3" => response.lorentz_force_density_N_m3,
            "joule_heating_W_m3" => response.joule_heating_W_m3,
            "mechanical_power_W_m3" => response.mechanical_power_density_W_m3,
            "electromagnetic_work_W_m3" => response.electromagnetic_work_density_W_m3,
            "power_identity_defect_W_m3" => response.energy_identity_defect_W_m3,
        )
    elseif node.op == :em_circuit_rl
        Idot, I = Float64(args[1].value), Float64(args[2].value)
        R = Float64(_spatial_convert(args[3].value, args[3].type.unit, parse_si_unit("Ohm")))
        L = Float64(_spatial_convert(args[4].value, args[4].type.unit, parse_si_unit("H")))
        V = Float64(_spatial_convert(args[5].value, args[5].type.unit, parse_si_unit("V")))
        fluxdot = Float64(_spatial_convert(args[6].value, args[6].type.unit, parse_si_unit("Wb/s")))
        all(isfinite, (Idot,I,R,L,V,fluxdot)) || throw(ArgumentError("circuit states and parameters must be finite"))
        R > 0 && L > 0 || throw(ArgumentError("RL circuit resistance and inductance must be strictly positive"))
        balance = rl_circuit_balance(I, Idot; source_voltage=V, resistance=R,
                                     inductance=L, mutual_flux_rate=fluxdot)
        return balance.residual_V, Dict{String,Any}(
            "current_A" => balance.current_A,
            "current_rate_A_s" => balance.current_rate_A_s,
            "circuit_source_power_W" => balance.source_power_W,
            "circuit_resistive_loss_W" => balance.resistive_power_W,
            "circuit_inductor_energy_J" => balance.magnetic_storage_J,
            "circuit_inductor_energy_rate_W" => balance.magnetic_storage_rate_W,
            "circuit_moving_inductance_power_W" => balance.moving_inductance_power_W,
            "plasma_induced_voltage_V" => fluxdot,
            "plasma_circuit_exchange_power_W" => balance.mutual_exchange_power_W,
            "circuit_energy_balance_defect_W" => balance.energy_balance_defect_W,
        )
    elseif node.op == :matter_comoving_momentum_source
        rate=Float64.(vec(_spatial_convert(args[1].value,args[1].type.unit,parse_si_unit("1/(m^3 s)"))))
        velocity=Matrix{Float64}(_spatial_convert(args[2].value,args[2].type.unit,parse_si_unit("m/s")))
        mass=Float64(_spatial_convert(args[3].value,args[3].type.unit,parse_si_unit("kg")))
        size(velocity)==(3,length(rate)) && all(isfinite,rate) && all(isfinite,velocity) && isfinite(mass) && mass>0 ||
            throw(ArgumentError("comoving material momentum inputs are invalid"))
        force=velocity.*reshape(mass.*rate,1,:)
        return force,Dict{String,Any}("material_momentum_source_N_m3"=>force,
            "closure"=>"particles enter or leave with the local bulk velocity and declared effective ion mass")
    elseif node.op == :matter_velocity
        n = Float64.(vec(_spatial_convert(args[1].value, args[1].type.unit, parse_si_unit("1/m^3"))))
        m = Matrix{Float64}(_spatial_convert(args[2].value, args[2].type.unit, parse_si_unit("kg/(m^2 s)")))
        ion_mass = Float64(_spatial_convert(args[3].value, args[3].type.unit, parse_si_unit("kg")))
        all(>(0), n) && ion_mass > 0 || throw(ArgumentError("matter velocity closure requires positive density and ion mass"))
        velocity = m ./ reshape(n .* ion_mass, 1, :)
        all(isfinite, velocity) || throw(ArgumentError("matter velocity is non-finite"))
        return velocity, Dict{String,Any}("fluid_velocity_m_s" => velocity,
                                          "mixture_mass_density_kg_m3" => n .* ion_mass)
    elseif node.op == :matter_pressure
        ee = Float64.(vec(_spatial_convert(args[1].value, args[1].type.unit, parse_si_unit("J/m^3"))))
        ei = Float64.(vec(_spatial_convert(args[2].value, args[2].type.unit, parse_si_unit("J/m^3"))))
        all(>(0), ee) && all(>(0), ei) || throw(ArgumentError("ideal-gas energy densities must be positive"))
        pressure = (2/3) .* (ee .+ ei)
        return pressure, Dict{String,Any}("pressure_Pa" => pressure,
                                           "equation_of_state" => "classical fully-ionized monatomic ideal gas, gamma=5/3")
    else # matter_electron_ion_exchange
        ne = Float64.(vec(_spatial_convert(args[1].value, args[1].type.unit, parse_si_unit("1/m^3"))))
        ni = Float64.(vec(_spatial_convert(args[2].value, args[2].type.unit, parse_si_unit("1/m^3"))))
        ee = Float64.(vec(_spatial_convert(args[3].value, args[3].type.unit, parse_si_unit("J/m^3"))))
        ei = Float64.(vec(_spatial_convert(args[4].value, args[4].type.unit, parse_si_unit("J/m^3"))))
        coeff = args[5].value isa Number ? Float64(args[5].value) : Float64.(args[5].value)
        data = matter_two_temperature_closure(ne, ni, ee, ei; exchange_coefficient=coeff)
        return data.exchange_to_electron_W_m3, Dict{String,Any}(
            "temperature_e_K" => data.temperature_e_K,
            "temperature_i_K" => data.temperature_i_K,
            "exchange_to_electron_W_m3" => data.exchange_to_electron_W_m3,
            "exchange_to_ion_W_m3" => data.exchange_to_ion_W_m3,
            "exchange_cancellation_W_m3" => data.exchange_cancellation_W_m3,
        )
    end
end
