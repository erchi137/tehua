const _SHELL_AST_OPS = (:shell_conductive_flux, :em_curve_coil_field, :shell_equilibrium_field,
    :shell_thermal_conductance, :shell_outer_loss, :plasma_spitzer_exchange, :plasma_minimum_coulomb_log,
    :energetic_ion_electron_heating, :energetic_ion_ion_heating, :energetic_ion_downscatter,
    :optically_thin_impurity_lines, :shell_inventory_relaxation_flux,
    :shear_suppressed_diffusivity, :shell_reversal_diagnostic, :shell_boltzmann_transmission,
    :shell_toroidal_diagnostic, :shell_toroidal_3d_diagnostic, :shell_toroidal_vacuum_diagnostic,:shell_ray_peak,:critical_gradient_diffusivity,:shell_q_profile,
    :shell_sol_fraction, :shell_sol_state_for_fraction, :shell_synchrotron, :shell_gas_dynamic_collisionality, :shell_spitzer_heating,
    :shell_pitch_scattering_loss, :shell_pitch_scattering_collisionality, :shell_checked_fraction, :shell_periodic_envelope, :shell_coaxial_inductance,
    :shell_electron_neoclassical_diffusivity, :shell_sudo_density_ratio, :shell_mercier_minimum,
    :magnet_nb3sn_critical_density, :magnet_rebco_critical_density,
    :shell_normalized_log_gradient, :shell_magnetic_shear,:shell_ion_collisionality)

# In addition to these argument checks, the shared typed kernel runs its
# geometry, branch and table checks on every accepted sample.
const _SHELL_MODEL_DOMAINS=let
    domain(basis,positive=(),nonnegative=();error="unquantified model form")=(;basis,positive,nonnegative,error)
    exact="algebraic at the declared mesh and coefficients"
    Dict(
        :shell_conductive_flux=>domain("Conduction on the declared face metric",(1,3,4),(2,);error=exact),
        :em_curve_coil_field=>domain("Biot–Savart field of the declared finite-core segments",(4,);error="winding geometry and segment refinement"),
        :shell_equilibrium_field=>domain("Prescribed flux-surface normal balance",(2,),(4,);error="geometry and reduced magnetic equilibrium"),
        :shell_thermal_conductance=>domain("Series thermal resistance of adjacent shell volumes",(1,),(2,3);error=exact),
        :shell_outer_loss=>domain("Outer cell and reservoir conduction",(1,2,3,4,5);error=exact),
        :plasma_spitzer_exchange=>domain("Maxwellian weak-coupling electron–ion exchange",(1,2,3,4,5,6)),
        :plasma_minimum_coulomb_log=>domain("NRL classical and quantum Coulomb logarithm branches",(1,2,3,4,5,6)),
        :energetic_ion_electron_heating=>domain("Maxwellian electron drag on finite-energy test particles",(1,2,3,4,5,6,8,9,10),(7,)),
        :energetic_ion_ion_heating=>domain("Maxwellian ion drag on finite-energy test particles",(1,2,3,4,5,6,8,9,10),(7,)),
        :energetic_ion_downscatter=>domain("Energy-group flux from continuous slowing",(3,4);error="group-spacing sensitivity"),
        :optically_thin_impurity_lines=>domain("Positive optically thin cooling table",(1,2,4),(3,5);error="declared atomic table and charge-state assumptions"),
        :shell_inventory_relaxation_flux=>domain("Conservative exchange on the declared orbit-residence support",(2,4),(1,3);error="declared orbit model and residence-time assumptions"),
        :shear_suppressed_diffusivity=>domain("Magnetized local transport and curvature-drive shear estimate",(1,2,3,4,5,6,7,8,10),(9,);error="declared radial-transport support"),
        :shell_reversal_diagnostic=>domain("Reduced reversed equilibrium with conserved axial flux",(2,3,4,5,6,7,8,9,10),(1,);error="declared FRC model envelopes"),
        :shell_boltzmann_transmission=>domain("Maxwellian tail across the declared potential barrier";error=exact),
        :shell_toroidal_diagnostic=>domain("Axisymmetric shifted equilibrium and local MHD screens",(2,3,4,5,6,7),(1,);error="declared equilibrium and MHD screening envelopes"),
        :shell_toroidal_3d_diagnostic=>domain("Reduced equilibrium and explicit three-dimensional winding traces",(2,3,4,5,6,7),(1,);error="declared equilibrium and winding envelopes"),
        :shell_toroidal_vacuum_diagnostic=>domain("Vacuum rotational transform on represented flux surfaces",(2,3,4,5,6,8,11),(1,9);error="declared vacuum field-line envelopes"),
        :shell_ray_peak=>domain("Nonnegative sources on fixed volume and receiver quadratures",(2,),(1,3);error="declared neutronics envelope and quadrature convergence"),
        :magnet_nb3sn_critical_density=>domain("Winding-area critical current density for declared Nb3Sn scaling",Tuple(1:6)),
        :magnet_rebco_critical_density=>domain("Winding-area critical current density for declared REBCO scaling",
            (1,2,3,4,6,7,8),(5,)),
        :shell_normalized_log_gradient=>domain("Axis-regular radial logarithmic derivative of a positive shell profile",(1,2,3)),
        :shell_magnetic_shear=>domain("Radial shear of a finite positive safety-factor magnitude",(1,2)),
        :shell_ion_collisionality=>domain("Maxwellian ion pitch scattering relative to local curvature drive",Tuple(1:7)),
        :critical_gradient_diffusivity=>domain("Local critical-gradient transport above the classical floor",(1,2,3,4,5,6,7,8);error="declared transport-form support"),
        :shell_q_profile=>domain("Safety factor on the declared equilibrium profiles",(2,3,4,5,6,7,9),(1,);error="declared equilibrium envelope"),
        :shell_sol_fraction=>domain("Conductive transport and stable sonic sheath branch within the atomic table",
            (1,3,4,5,8,9,10,11,12,13,14,15,17),(2,6,7,16);error="declared SOL temperature and footprint envelopes"),
        :shell_sol_state_for_fraction=>domain("Sonic sheath state at the selected radiative power fraction",
            (1,3,4,5,8,9,10,11,12,13,14,15,17),(2,6,7,16,18);error="declared SOL temperature and footprint envelopes"),
        :shell_synchrotron=>domain("Albajar opacity and Fidone wall correction on reduced toroidal profiles",
            (1,2,3,4,5,6,7),(8,);error="profile and opacity model-form error"),
        :shell_gas_dynamic_collisionality=>domain("Maxwellian thermal ion pitch scattering, active open shells",
            (1,2,3,4),(5,6,7);error="optical length and ion-collision approximation"),
        :shell_pitch_scattering_collisionality=>domain("Maximum collision filling parameter across active open shells",
            (1,2,3,4),(5,6,7);error="parallel optical length and ion collision approximation"),
        :shell_pitch_scattering_loss=>domain("Bounce-averaged Lorentz diffusion into an empty loss cone",
            (1,2,3,4),(5,6,7);error="Energy-dependent scattering frequency and self-consistent ambipolar profiles unquantified"),
        :shell_electron_neoclassical_diffusivity=>domain("Collision-dominated effective-ripple 1/nu ordering",
            (1,2,3,4,6,8,9,10),(5,);error="external orbit integration and electron heat-flux closure"),
        :shell_sudo_density_ratio=>domain("Empirical absorbed-power radiative density scaling",(2,3,4,5),(1,);
            error="device-dependent empirical scaling"),
        :shell_mercier_minimum=>domain("Local Mercier pressure expansion about the declared flux surface quadrature",
            (2,),(1,);error="external finite-beta equilibrium and omitted nonlinear response"),
        :shell_periodic_envelope=>domain("Bounded periodic phase envelope",(2,);error=exact),
        :shell_coaxial_inductance=>domain("Azimuthal field energy between coaxial current sheets",(1,2,3);error="thin coaxial current sheet"),
        :shell_checked_fraction=>domain("Nonnegative partition fraction bounded by unity";error=exact),
        :shell_spitzer_heating=>domain("Parallel Spitzer resistivity for weakly coupled thermal electrons",
            (1,2,3,4,5,6);error="classical resistivity at the declared current profile"))
end

function _shell_ast_field(arg, location, components, context)
    shape=arg.physical.shape
    shape.location==location && shape.component_extents==components &&
        length(shape.spatial_extents)==1 || throw(DimensionMismatch("$context invalid shell field shape"))
    shape
end

function _shell_ast_type(node, args, context)
    node.op in _PLASMA_SHELL_RATES && return _plasma_shell_rate_type(node,args,context)
    if node.op==:shell_conductive_flux
        length(args)==4 || throw(ArgumentError("$context needs cell temperature, face conductance and two boundary temperatures"))
        cells=_shell_ast_field(args[1],:cells,(),context)
        faces=_shell_ast_field(args[2],:faces,(),context)
        cells.space==faces.space && only(faces.spatial_extents)==only(cells.spatial_extents)+1 ||
            throw(DimensionMismatch("$context shell cell and face extents do not match"))
        _coupled_global_scalar(args[3],"K",context); _coupled_global_scalar(args[4],"K",context)
        units=(parse_si_unit("K"),parse_si_unit("W/K"),parse_si_unit("K"),parse_si_unit("K"))
        result=TypedPhysicalType(parse_si_unit("W"),faces)
    elseif node.op==:em_curve_coil_field
        length(args)==4 || throw(ArgumentError("$context needs observation points, coil vertices, current and core radius"))
        location=args[1].physical.shape.location
        location in (:cells,:faces,:vertices) || throw(DimensionMismatch("$context needs a spatial point field"))
        points=_shell_ast_field(args[1],location,(3,),context)
        vertices=args[2].physical.shape
        vertices.location==:global && length(vertices.component_extents)==2 &&
             vertices.component_extents[1]==3 && vertices.component_extents[2]>=3 ||
            throw(DimensionMismatch("$context needs a global 3×N coil vertex matrix"))
        _coupled_global_scalar(args[3],"A",context); _coupled_global_scalar(args[4],"m",context)
        units=(parse_si_unit("m"),parse_si_unit("m"),parse_si_unit("A"),parse_si_unit("m"))
        result=TypedPhysicalType(parse_si_unit("T"),points)
    else
        length(args)==6 || throw(ArgumentError("$context needs coordinates, volumes, vacuum field, pressure, curvature and polarity"))
        faces=_shell_ast_field(args[1],:faces,(),context)
        cells=_shell_ast_field(args[2],:cells,(),context)
        field=_shell_ast_field(args[3],:faces,(3,),context)
        _shell_ast_field(args[4],:faces,(),context)==faces &&
            _shell_ast_field(args[5],:cells,(),context)==cells &&
            _shell_ast_field(args[6],:faces,(),context)==faces && field.space==faces.space==cells.space &&
            field.spatial_extents==faces.spatial_extents && only(faces.spatial_extents)==only(cells.spatial_extents)+1 ||
            throw(DimensionMismatch("$context shell data must share the same mesh"))
        coordinate=args[1].physical.unit
        units=(coordinate,parse_si_unit("m^3"),parse_si_unit("T"),parse_si_unit("Pa"),
            unit_divide(SI_UNITY,coordinate),SI_UNITY)
        result=TypedPhysicalType(parse_si_unit("T"),field)
    end
    all(unit_compatible(arg.physical.unit,unit) for (arg,unit) in zip(args,units)) ||
        throw(ArgumentError("$context shell operator inputs have incompatible units"))
    unit=parse_si_unit(node.unit)
    unit_compatible(unit,result.unit) && node.shape==result.shape.location ||
        throw(ArgumentError("$context shell operator output has incompatible unit or location"))
    TypeSpec(node.unit,node.shape,TypedPhysicalType(unit,result.shape))
end

function _shell_ast_evaluate(node,args; residual_trial=false)
    if node.op in (:shell_sol_fraction,:shell_sol_state_for_fraction)
        units, _, _, _, _ = _plasma_shell_rate_signature(node.op)
        inputs=map(zip(args,units)) do (arg,unit)
            _spatial_convert(arg.value,arg.type.unit,parse_si_unit(unit))
        end
        state=two_zone_exhaust(inputs...)
        return state.fraction,Dict("target_temperature_K"=>state.target_temperature,
            "upstream_temperature_K"=>state.upstream_temperature,"peak_heat_flux_W_m2"=>state.peak_flux,
            "upstream_density_m3"=>state.upstream_density,"upstream_pressure_Pa"=>state.upstream_pressure,
            "target_pressure_Pa"=>state.target_pressure,"parallel_heat_flux_W_m2"=>state.parallel_heat_flux,
            "target_ion_flux_m2_s"=>state.target_ion_flux,"target_density_m3"=>state.target_density,
            "neutral_drag"=>state.neutral_drag)
    end
    if node.op==:shell_toroidal_vacuum_diagnostic
        units, _, _, _, _ = _plasma_shell_rate_signature(node.op)
        a=map(zip(args,units)) do (arg,unit)
            _spatial_convert(arg.value,arg.type.unit,parse_si_unit(unit))
        end
        return toroidal_vacuum_diagnostics(a;residual_trial)
    end
    if node.op in (:shell_toroidal_diagnostic,:shell_toroidal_3d_diagnostic)
        units, _, _, _, _ = _plasma_shell_rate_signature(node.op)
        count=residual_trial ? 10 : length(args)
        a=map(1:count) do i
            arg,unit=args[i],units[i]
            _spatial_convert(arg.value,arg.type.unit,parse_si_unit(unit))
        end
        return toroidal_equilibrium_diagnostics(a;residual_trial)
    end
    if node.op == :shell_reversal_diagnostic
        units, _, output, _, _ = _plasma_shell_rate_signature(node.op)
        a=map(zip(args,units)) do (arg,unit)
            _spatial_convert(arg.value,arg.type.unit,parse_si_unit(unit))
        end
        pressure=a[1]
        field_needed=sqrt(2LAW_EM_MU0*maximum(pressure))
        diagnostics=residual_trial ? Dict{String,Any}() : _shell_reversal_diagnostics(a...)
        return field_needed*unit_conversion_factor(parse_si_unit(output),parse_si_unit(node.unit)),diagnostics
    end
    node.op in _PLASMA_SHELL_RATES && return _plasma_shell_rate(node,args),Dict{String,Any}()
    read(i,unit)=_spatial_convert(args[i].value,args[i].type.unit,unit)
    diagnostics=Dict{String,Any}()
    if node.op==:shell_conductive_flux
        flux=shell_conductive_flux(read(1,parse_si_unit("K")),read(2,parse_si_unit("W/K")),
            read(3,parse_si_unit("K")),read(4,parse_si_unit("K")))
        return flux .* unit_conversion_factor(parse_si_unit("W"),parse_si_unit(node.unit)),diagnostics
    elseif node.op==:em_curve_coil_field
        coil=CurveCoil(read(2,parse_si_unit("m"));current_A=read(3,parse_si_unit("A")),radius_m=read(4,parse_si_unit("m")))
        raw=curve_coil_field(read(1,parse_si_unit("m")),coil).magnetic_field_T
    else
        coordinate=args[1].type.unit
        balance=shell_magnetic_equilibrium(args[1].value,read(2,parse_si_unit("m^3")),
            read(3,parse_si_unit("T")),read(4,parse_si_unit("Pa"));
            curvature=read(5,unit_divide(SI_UNITY,coordinate)),polarity=read(6,SI_UNITY))
        raw=balance.magnetic_field_T
        diagnostics["volume_beta"]=balance.volume_beta
        diagnostics["normal_total_pressure_Pa"]=balance.total_pressure_Pa
    end
    raw .* unit_conversion_factor(parse_si_unit("T"),parse_si_unit(node.unit)),diagnostics
end
