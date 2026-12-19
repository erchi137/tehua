"""Compare inclusive secondary-energy moments with independently processed kerma.

Each product mean is sampled independently; its sampling variance is
propagated to the reaction-rate weighted heating moment. The comparison
does not replace missing nuclear Q data with an energy residual. Aggregate
MT=5 channels are rejected because they do not specify a unique mass change.
MT=301 is nonlocal charged-particle heating; MT=901 includes local deposition
of the secondary photon energy and is retained as a second cross-check.
"""
function neutron_kernel_energy_audit(data::ProcessedNuclearData,E;
    samples_per_product=256,seed=20261202)
    samples_per_product>=2 || throw(ArgumentError("at least two product samples are needed"))
    data.metadata["particle"]=="neutron" || throw(ArgumentError("neutron data required"))
    rng=MersenneTwister(seed)
    total=mass_release=neutron_energy=photon_energy=variance=0.0
    channels=products=0
    for mt in processed_reaction_ids(data)
        path=data.name*"/reactions/reaction_"*lpad(string(mt),3,'0')
        attributes=data.attributes[path]
        attributes["redundant"]!=0 && continue
        xs=processed_cross_section(data,mt)
        E<first(xs.x) && continue
        sigma=xs(E)
        sigma==0 && continue
        mt==5 && throw(ArgumentError("aggregate MT=5 needs channel-resolved nuclear mass changes"))
        q=evaluated_mass_release(data,mt,attributes)
        q===nothing && throw(ArgumentError("missing evaluated nuclear mass difference for MT=$mt"))
        total+=sigma
        mass_release+=sigma*q
        channels+=1
        for product_path in nuclear_children(data,path)
            startswith(last(split(product_path,'/')),"product_") || continue
            index=parse(Int,last(split(product_path,'_')))
            product=processed_product(data,mt,index)
            yield_value=product.yield_function(E)
            isfinite(yield_value) && yield_value>=0 || error("invalid evaluated product yield")
            yield_value==0 && continue
            # Online central moments avoid cancellation for nearly monoenergetic
            # gamma lines and do not allocate a per-product history array.
            mean_energy=m2=0.0
            for k in 1:samples_per_product
                energy=sample_product(product,E,rng).energy_eV
                delta=energy-mean_energy
                mean_energy+=delta/k
                m2+=delta*(energy-mean_energy)
            end
            coefficient=sigma*yield_value
            if product.particle==:neutron
                neutron_energy+=coefficient*mean_energy
            else
                photon_energy+=coefficient*mean_energy
            end
            variance+=coefficient^2*m2/((samples_per_product-1)*samples_per_product)
            products+=1
        end
    end
    inferred_local_heat=total*E+mass_release-neutron_energy-photon_energy
    evaluated_nonlocal_kerma=processed_cross_section(data,301)(E)
    evaluated_local_kerma=processed_cross_section(data,901)(E)
    (;nuclide=data.name,incident_energy_eV=Float64(E),channels,products,samples_per_product,
        total_cross_section_barn=total,nuclear_mass_release_eV_barn=mass_release,
        neutron_outgoing_energy_eV_barn=neutron_energy,photon_outgoing_energy_eV_barn=photon_energy,
        inferred_charged_heating_eV_barn=inferred_local_heat,
        evaluated_nonlocal_kerma_eV_barn=evaluated_nonlocal_kerma,
        evaluated_local_kerma_eV_barn=evaluated_local_kerma,
        nonlocal_difference_eV_barn=inferred_local_heat-evaluated_nonlocal_kerma,
        local_difference_eV_barn=inferred_local_heat+photon_energy-evaluated_local_kerma,
        sampling_sigma_eV_barn=sqrt(variance),
        scope="inclusive-kernel moment check; not microscopic event or reactor validation")
end

"""Expose input limitations before an event-conserving transport is admitted.

ENDF-102 (2023), sections 0.4.3.5 and 3.3.2, defines MT=5 as an
aggregate and explicitly disallows its ill-defined QM for energy release.
An inclusive spectrum is a one-particle marginal, not an exclusive event
distribution. Neither absence of MT=5 nor a small mean kerma discrepancy
proves that event-level correlations have been supplied.
"""
function neutron_event_input_audit(data::ProcessedNuclearData,E)
    data.metadata["particle"]=="neutron" || throw(ArgumentError("neutron data required"))
    isfinite(E) && E>0 || throw(DomainError(E,"positive finite incident energy required"))
    total=0.0;aggregate=0.0;active=0;multineutron=Int[];photon_reactions=Int[]
    for mt in processed_reaction_ids(data)
        path=data.name*"/reactions/reaction_"*lpad(string(mt),3,'0')
        data.attributes[path]["redundant"]!=0 && continue
        xs=processed_cross_section(data,mt)
        E<first(xs.x) && continue
        sigma=xs(E)
        sigma==0 && continue
        total+=sigma;active+=1
        mt==5 && (aggregate+=sigma)
        neutron_yield=0.0
        for product_path in nuclear_children(data,path)
            startswith(last(split(product_path,'/')),"product_") || continue
            product=processed_product(data,mt,parse(Int,last(split(product_path,'_'))))
            y=product.yield_function(E)
            y==0 && continue
            product.particle==:neutron && (neutron_yield+=y)
            product.particle==:photon && push!(photon_reactions,mt)
        end
        neutron_yield>1 && push!(multineutron,mt)
    end
    total>0 || throw(DomainError(E,"no active neutron reactions"))
    (;nuclide=data.name,incident_energy_eV=Float64(E),active_channels=active,
        total_cross_section_barn=total,aggregate_MT5_cross_section_barn=aggregate,
        aggregate_MT5_fraction=aggregate/total,
        active_multineutron_channels=sort!(multineutron),
        active_photon_channels=sort!(unique!(photon_reactions)),
        exclusive_event_distribution_available=false,
        strict_event_energy_validation_passed=false,
        source_evaluated_sha256=data.metadata["source_evaluated_sha256"],
        source_processed_sha256=data.metadata["source_processed_sha256"])
end

"""Counterexample to treating independent siblings as an exclusive event.

Only integer-yield multiple-neutron reactions are accepted. No energies are
rescaled or rejected. A violation proves that this *independent sampling*
construction is unsuitable; it does not prove that no conservative joint
distribution could exist, or validate an invented joint distribution.
"""
function independent_sibling_energy_probe(data::ProcessedNuclearData,mt,E;
    histories=4096,seed=20261202)
    histories>1 || throw(ArgumentError("at least two histories required"))
    mt==5 && throw(ArgumentError("aggregate MT=5 has no unique nuclear Q"))
    path=data.name*"/reactions/reaction_"*lpad(string(mt),3,'0')
    Q=evaluated_mass_release(data,mt,data.attributes[path])
    Q===nothing && throw(ArgumentError("missing evaluated nuclear mass difference for MT=$mt"))
    products=NuclearProduct[];multiplicities=Int[]
    for child in nuclear_children(data,path)
        startswith(last(split(child,'/')),"product_") || continue
        product=processed_product(data,mt,parse(Int,last(split(child,'_'))))
        product.particle==:neutron || continue
        y=product.yield_function(E)
        isinteger(y) && y>=0 || throw(ArgumentError("probe requires integer neutron yield"))
        push!(products,product);push!(multiplicities,Int(y))
    end
    sum(multiplicities)>1 || throw(ArgumentError("probe requires multiple neutrons"))
    rng=MersenneTwister(seed);violations=0;maximum_outgoing=0.0
    for _ in 1:histories
        outgoing=sum(sum(sample_product(product,E,rng).energy_eV for _ in 1:n;init=0.0)
            for (product,n) in zip(products,multiplicities))
        violations+=outgoing>E+Q
        maximum_outgoing=max(maximum_outgoing,outgoing)
    end
    (;nuclide=data.name,mt=Int(mt),incident_energy_eV=Float64(E),nuclear_Q_eV=Q,
        available_energy_eV=E+Q,histories,seed,energy_budget_violations=violations,
        maximum_outgoing_neutron_energy_eV=maximum_outgoing,
        interpretation="invalid independent-sibling construction; not an exclusive event model")
end
