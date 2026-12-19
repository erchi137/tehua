"""Cancel the measured internal transfers of one finite reactor window.

The plasma's actual stored energy is retained. Neutronic Q remains a signed
non-fusion input, distinct from DT release. `plant_balance` is the independent
one-second warm/cold/electric audit returned by `evaluate_plant_3d`, including
the real primary enthalpy and pump-work cancellation. The exact window length
converts its mean powers to energy; a successful audit does not prove steady
operation or bound any omitted transport process.
"""
function reactor_energy_audit(window,transports,source_rates_s,recovered_powers_W,plant_balance;dec_transfer_W=0.)
    F=FusionConceptStage01;N=Neutronics
    length(transports)==length(source_rates_s)>0 && all(x->isfinite(x)&&x>0,source_rates_s) ||
        throw(ArgumentError("one positive source rate per neutron response required"))
    window.balance.independent_balance<1e-6 && plant_balance.relative_defect<1e-6 ||
        throw(ArgumentError("component energy audits must pass before transfer cancellation"))
    same(a,b)=abs(a-b)<=1e-12max(abs(a),abs(b),floatmin(Float64))
    same(sum(source_rates_s),window.source_rate_s) || throw(ArgumentError("burn and neutron rates differ"))
    source_W=Q_W=deposition_W=escape_W=0.
    for (r,rate) in zip(transports,source_rates_s)
        (get(r,:bounded_nuclear_Q,false) || (r.nuclear_Q_complete && iszero(r.mean[12]))) &&
            r.mean[13]==r.mean[19]==r.mean[20]==0 ||
            throw(ArgumentError("unresolved nuclear Q or transported inventory prevents a complete reactor audit"))
        b=N.neutron_energy_balance(r.mean[1],[r.mean[2]],r.mean[3:4];
            escaped_neutron_eV=r.mean[5],escaped_photon_eV=r.mean[6])
        b.relative_defect<1e-12 || throw(ArgumentError("neutron response has no strict macroscopic energy closure"))
        conversion=rate*F.Types.SI_ELEMENTARY_CHARGE_C
        source_W+=r.mean[1]*conversion;Q_W+=r.mean[2]*conversion
        deposition_W+=sum(r.mean[3:4])*conversion;escape_W+=sum(r.mean[5:6])*conversion
    end
    same(source_W,window.neutron_power_W) || throw(ArgumentError("burn and transport source energies differ"))
    plant=plant_balance.signed_contributions
    required=("nuclear_heat","surface_heat","auxiliary_transfer_to_plasma")
    all(k->haskey(plant,k),required) || throw(ArgumentError("complete plant transfer audit required"))
    same(get(plant,"DEC_incident_ions",0.),dec_transfer_W) && dec_transfer_W>=0 ||
        throw(ArgumentError("DEC power needs a spectrum bound to this burn window"))
    if dec_transfer_W>0
        !haskey(recovered_powers_W,"fast_alpha_wall") && same(dec_transfer_W,-window.signed_boundary_powers_W["fast_alpha_wall"]) ||
            throw(ArgumentError("same-window alpha losses must feed only one plant boundary"))
    end
    same(plant["nuclear_heat"],deposition_W) || throw(ArgumentError("plant and neutron deposited powers differ"))
    same(plant["auxiliary_transfer_to_plasma"],-window.signed_boundary_powers_W["auxiliary_heating"]) ||
        throw(ArgumentError("plasma auxiliary work is not the plant's deposited power"))
    fuel_service=get(plant,"fuel_feed_transfer_to_plasma",0.)
    fuel_ports=("quasineutral_fuel","edge_neutral_gas")
    if !iszero(fuel_service)
        fuel_service<0 && all(k->haskey(window.signed_boundary_powers_W,k),fuel_ports) &&
            same(fuel_service,-sum(window.signed_boundary_powers_W[k] for k in fuel_ports)) ||
            throw(ArgumentError("plant fuel heating differs from the measured fuel-feed enthalpy"))
    end
    same(plant["surface_heat"],sum(values(recovered_powers_W))) ||
        throw(ArgumentError("plant heat differs from the declared transferred surface powers"))
    for (name,power) in recovered_powers_W
        name in ("escaping_neutrons","auxiliary_heating","nuclear_release_and_transmutation") &&
            throw(ArgumentError("an internal source cannot be recovered as wall heat"))
        haskey(window.signed_boundary_powers_W,name) && power>=0 &&
            same(power,-window.signed_boundary_powers_W[name]) ||
            throw(ArgumentError("surface recovery differs from its actual outgoing burn port"))
    end
    # Unrecovered radiation, particles, injected fuel and wall material stay
    # on the external boundary with the signs measured by the kinetic solve.
    powers=Dict{String,Float64}("fusion_DT_release"=>window.fusion_power_W,
        "non_fusion_nuclear_Q"=>Q_W,"escaping_neutron_photon_energy"=>-escape_W)
    for (name,power) in window.signed_boundary_powers_W
        name in ("escaping_neutrons","auxiliary_heating","nuclear_release_and_transmutation") && continue
        name in fuel_ports && !iszero(fuel_service) && continue
        name=="fast_alpha_wall" && dec_transfer_W>0 && continue
        haskey(recovered_powers_W,name) && continue
        powers["burn/"*name]=power
    end
    for (name,power) in plant
        (name in required || name in ("DEC_incident_ions","fuel_feed_transfer_to_plasma")) && continue
        powers["plant/"*name]=power
    end
    SI=F.Types;unit=SI.TypedPhysicalType(SI.parse_si_unit("J"),SI.FieldShape())
    typed(x)=F.TypedPhysicalValue(Float64(x),unit)
    terms=Dict(k=>typed(p*window.duration_s) for (k,p) in powers)
    initial=window.initial_stored_energy_J;final=window.final_stored_energy_J
    scale=max(abs(initial),abs(final),sum(abs(v.value) for v in values(terms)),floatmin(Float64))
    balance=F.independent_balance(typed(initial),typed(final),terms;
        required=collect(keys(terms)),scale,tolerance=1e-6)
    (;balance,external_mean_powers_W=powers,source_neutron_power_W=source_W,
        non_fusion_nuclear_Q_W=Q_W,nuclear_deposition_W=deposition_W,
        fusion_release_W=window.fusion_power_W,stored_energy_change_J=final-initial,
        operating_regime="finite_window",steady_or_cycle_closure_established=false,
        l5_full_all_physics_pillars_closed=false,full_physics_verified_net_gain=false)
end
