"""
    neutron_energy_balance(source_eV, reaction_Q_eV, deposition_eV;
                           escaped_neutron_eV, escaped_photon_eV, remaining_eV=0)

Audit independently accumulated history tallies with the mainline energy API.
`reaction_Q_eV` contains signed mass-energy changes, including negative breakup
Q values, not reaction thresholds. Excitation that has not decayed belongs in
`remaining_eV`. The function neither renormalizes tallies nor infers deposition
from the energy remainder. It does not verify whether physical channels are
missing from a supplied history.
"""
function neutron_energy_balance(source_eV::Real, reaction_Q_eV, deposition_eV;
                                escaped_neutron_eV::Real, escaped_photon_eV::Real,
                                remaining_eV::Real=0)
    emissions = Float64[source_eV, escaped_neutron_eV, escaped_photon_eV, remaining_eV]
    all(x -> isfinite(x) && x >= 0, emissions) && source_eV > 0 ||
        throw(ArgumentError("source, escape and remaining energies must be finite and nonnegative"))
    qvalues, heat = Float64.(collect(reaction_Q_eV)), Float64.(collect(deposition_eV))
    all(isfinite, qvalues) && all(x -> isfinite(x) && x >= 0, heat) ||
        throw(ArgumentError("invalid reaction or deposition energy"))
    F = FusionConceptStage01
    SI = F.Types
    unit = SI.TypedPhysicalType(SI.parse_si_unit("J"), SI.FieldShape())
    eV_J = SI.SI_ELEMENTARY_CHARGE_C
    typed(eV) = F.TypedPhysicalValue(eV * eV_J, unit)
    terms = Dict("nuclear_mass_release" => typed(sum(qvalues)),
                 "deposited_heat" => typed(-sum(heat)),
                 "neutron_escape" => typed(-escaped_neutron_eV),
                 "photon_escape" => typed(-escaped_photon_eV))
    scale_eV = max(source_eV, sum(abs, qvalues), sum(heat), sum(emissions[2:4]))
    isfinite(scale_eV) || throw(OverflowError("history energy scale"))
    F.independent_balance(typed(source_eV), typed(remaining_eV), terms;
        required=["nuclear_mass_release", "deposited_heat", "neutron_escape", "photon_escape"],
        scale=scale_eV * eV_J, tolerance=1e-12)
end

"""Build the opt-in mainline map from the same sampled three-dimensional mesh.

One transport result is required per emitting shell. Receiver areas describe
the actual first-material entrance surfaces covered by `primary_receiver`;
they can include a port receiver or an exposed winding. Their currents are
sampled surface crossings, not the probability of having a collision.

Every material region is assigned once to wall, blanket, winding or other.
Each winding region is the actual closed tube of one mainline CurveCoil.
Heat and E>0.1 MeV track length are divided by its measured volume separately.
Results may use the explicitly reported conservation-conditioned estimator;
the original KERMA tallies and covariance remain available in that result.

The exported relative errors here are normal-approximation *sampling* errors.
They exclude geometry, nuclear data and omitted-process uncertainty. In
particular a zero observed score has no qualified rare-event bound. This
mapping audit is therefore not a full neutronics or reactor certification.
"""
function mapped_transport_response(g,shell_geometry,magnet,surfaces,transport_geometry,
    results,materials;region_roles,receiver_area_m2,winding_regions,breeding_observable=:tritons,tritium_origins=nothing,
    initial_nuclear_mass_energy_J,sampling_sigma=3.,aggregate_reactions=Dict(),bounded_inclusive=false,burn_source=nothing)
    F=FusionConceptStage01
    n=length(shell_geometry.centers);nr=length(transport_geometry.regions)
    length(results)==n && length(region_roles)==nr || throw(DimensionMismatch("source shells or region roles"))
    all(r->r in (:wall,:blanket,:winding,:other),region_roles) || throw(ArgumentError("unknown thermal receiver role"))
    all(x->isfinite(x)&&x>0,receiver_area_m2) && !isempty(receiver_area_m2) ||
        throw(ArgumentError("positive physical receiver areas required"))
    isfinite(sampling_sigma) && sampling_sigma>0 || throw(ArgumentError("positive sampling multiplier required"))
    digest=transport_geometry_digest(transport_geometry)
    all(r->r.transport_geometry_sha256==digest,results) ||
        throw(ArgumentError("transport results belong to a different sampled mesh"))
    all(r->size(r.regional_mean,2)==nr && r.standard_error[1]==0,results) ||
        throw(ArgumentError("region dimensions or monoenergetic source differ"))
    length(winding_regions)==length(magnet.coils) && allunique(winding_regions) &&
        sort(collect(winding_regions))==findall(==(:winding),region_roles) ||
        throw(ArgumentError("one exclusive material region is required for each declared winding"))
    volumes=Float64[]
    for (i,region) in enumerate(winding_regions)
        description=transport_geometry.regions[region]
        isempty(description.excluded) || throw(ArgumentError("winding volume needs an uncut tube mesh"))
        solid=transport_geometry.solids[description.outer];coil=magnet.coils[i]
        nominal=π*coil.radius_m^2*magnet.loads.lengths[i]
        isapprox(solid.volume_m3,nominal;rtol=1e-6,atol=0) ||
            throw(DomainError(solid.volume_m3,"sampled winding and ledger volumes disagree"))
        all(p->contains_point(solid,p),eachcol(coil.vertices_m)) ||
            throw(ArgumentError("sampled winding does not contain its declared coil centerline"))
        push!(volumes,solid.volume_m3)
    end
    evidence=transport_reaction_evidence(results,materials;initial_nuclear_mass_energy_J,aggregate_reactions,bounded_inclusive,burn_source)
    columns_eV=evidence.source_shell_energies_eV
    birth=evidence.source_neutron_energy_eV
    columns=[vec(sum(r.regional_mean[1:2,:];dims=1)) for r in results]
    heat=reduce(hcat,columns)
    all(x->isfinite(x)&&x>=0,heat) || throw(DomainError(heat,"negative or nonfinite regional heat"))
    by_role(role)=vec(sum(heat[findall(==(role),region_roles),:];dims=1))./columns_eV
    surface=reduce(hcat,[r.primary_incidence_per_source for r in results])
    size(surface)==(length(receiver_area_m2),n) || throw(DimensionMismatch("surface receiver bins"))
    all(abs.(vec(sum(surface;dims=1)).+[r.mean[18] for r in results].-1).<1e-12) ||
        throw(ArgumentError("sampled entrances and direct source escape do not close"))
    heat_density=heat[winding_regions,:]./reshape(volumes,:,1)
    fast=reduce(hcat,[r.regional_mean[3,winding_regions] for r in results])
    balances=[neutron_energy_balance(r.mean[1],[r.mean[2]],columns[i];
        escaped_neutron_eV=r.mean[5],escaped_photon_eV=r.mean[6]) for (i,r) in enumerate(results)]
    all(b->b.relative_defect<1e-12,balances) ||
        throw(ArgumentError("raw MC energy is not a strict macroscopic map; retain its statistics and use an explicit estimator"))
    breeding_observable in (:tritons,:blanket_lithium_tritons) ||
        throw(ArgumentError("unknown mapped tritium observable"))
    score=only(findall(==(breeding_observable),first(results).global_observables))
    all(r->r.global_observables[score]==breeding_observable,results) ||
        throw(ArgumentError("mismatched breeding scores"))
    tbr=[r.mean[score] for r in results];tbr_error=[r.standard_error[score] for r in results]
    statistical_relative=Float64[];unqualified=String[]
    for (i,r) in enumerate(results),j in (3,4,5,6,score)
        if r.mean[j]>0
            push!(statistical_relative,sampling_sigma*r.standard_error[j]/r.mean[j])
        else
            push!(unqualified,"source_$(i):$(r.global_observables[j])")
        end
    end
    nuclear_uncertainty=maximum(evidence.evaluation_kerma_bound.+(evidence.aggregate_upper.-evidence.aggregate_lower)./2;init=0.)
    relative=maximum(statistical_relative;init=0.)+
        maximum((evidence.evaluation_kerma_bound.+(evidence.aggregate_upper.-evidence.aggregate_lower)./2)./columns_eV)
    breeding_relative=maximum((sampling_sigma*tbr_error[i]/tbr[i] for i in eachindex(tbr) if tbr[i]>0);init=0.)
    row=merge(evidence.row,Dict{String,Any}(
        "geometry_sha256"=>F.mapped_neutron_geometry_digest(g,surfaces,shell_geometry.edges),
        "transport_mesh_sha256"=>digest,"source_neutron_energy_eV"=>birth,
        "coupled_neutron_gamma"=>true,"wall_area_m2"=>Float64.(receiver_area_m2),
        "wall_load_per_W_m2_inv"=>collect.(eachrow(surface./reshape(receiver_area_m2,:,1))),
        "winding_volume_m3"=>volumes,
        "winding_heat_eV_per_source_m3"=>collect.(eachrow(heat_density)),
        "winding_fast_flux_per_source_m2"=>collect.(eachrow(fast./reshape(volumes,:,1))),
        "winding_fast_track_length_m_per_source"=>vec(sum(fast;dims=1)),
        "fast_neutron_threshold_eV"=>1e5,
        "first_wall_heat_fraction"=>by_role(:wall),"blanket_heat_fraction"=>by_role(:blanket),
        "winding_heat_fraction"=>by_role(:winding),"other_heat_fraction"=>by_role(:other),
        "escape_fraction"=>[sum(r.mean[5:6])/E for (r,E) in zip(results,columns_eV)],
        "photon_escape_fraction"=>[r.mean[6]/E for (r,E) in zip(results,columns_eV)],
        "source_unintercepted_fraction"=>[r.mean[18] for r in results],
        "breeding_relative_error"=>[-min(1.,breeding_relative),breeding_relative],
        "sampling_error_only"=>isempty(evidence.inclusive)&&iszero(nuclear_uncertainty),"sampling_sigma_multiplier"=>Float64(sampling_sigma),
        "nuclear_data_uncertainty_eV"=>nuclear_uncertainty,
        "zero_score_intervals_unqualified"=>unqualified,
        "microscopic_histories_renormalized"=>false,"nuclear_Q_inferred_from_residual"=>false))
    if breeding_observable==:blanket_lithium_tritons
        blanket=findall(==(:blanket),region_roles)
        all(r->r.blanket_regions==blanket,results) || throw(ArgumentError("wrong source region in mapped transport"))
        # Preserve all products in the nuclear ledger. The source actually
        # admitted to the blanket may be smaller, even for lithium targets.
        row["blanket_lithium_per_source"]=tbr
        row["blanket_lithium_standard_error"]=tbr_error
        row["outside_lithium_per_source"]=[sum((r.regional_mean[9,i] for i in eachindex(region_roles)
            if region_roles[i]!=:blanket);init=0.) for r in results]
        trace=F.neutron_origin_columns(tritium_origins,digest,n)
        length(trace.layout)==nr && all(eachindex(region_roles)) do i
            name,material,role=trace.layout[i]
            r=transport_geometry.regions[i]
            name==string(r.name) && material==string(r.material) && (role=="blanket")== (region_roles[i]==:blanket)
        end || throw(ArgumentError("analog tritium origins do not belong to this assembly"))
        row["tritium_origins"]=tritium_origins
        row["tritium_origins_sha256"]=F.neutron_origin_digest(tritium_origins)
        row["breeding_observable"]=String(breeding_observable)
    elseif tritium_origins!==nothing
        throw(ArgumentError("undeclared breeding partition"))
    end
    if !isempty(evidence.inclusive)
        row["aggregate_Q_lower_eV_per_source"]=evidence.aggregate_lower
        row["aggregate_Q_upper_eV_per_source"]=evidence.aggregate_upper
    end
    declaration=Dict{String,Any}("source"=>"https://www.nndc.bnl.gov/endf-b8.0/",
        "relative_error"=>[-min(1.,relative),relative],"mapped_responses"=>[row])
    burn_source===nothing || (declaration["dt_finite_burn_source"]=deepcopy(burn_source))
    mapped=F.mapped_shell_neutron_transport(g,shell_geometry,magnet,surfaces,declaration;birth_energy_eV=birth)
    (;row,declaration,mapped,balances,
        TBR_sampling_lower=max.(0.,tbr-sampling_sigma*tbr_error),
        sampling_uncertainty_model="normal approximation; zero-score rare events unqualified",
        upstream_limitations=unique(vcat([r.limitations for r in results]...)),
        whole_gamma1_validated=false,l5_full_all_physics_pillars_closed=false,
        full_physics_verified_net_gain=false)
end

# Likelihood-ratio derivative of the analog triton tally. Track survival
# through all materials and the selected reaction, including descendants.
# Conditional final states are held fixed. Never apply this derivative to
# energy deposition, track-length tallies or an inclusive MT5 adjustment.
function breeding_group_response(geometry,materials,source,blocks;histories,seed=20261202,check_deadline=()->nothing,
    blanket_regions=nothing)
    regions=blanket_regions===nothing ? Int[] : collect(Int,blanket_regions)
    blanket_regions===nothing || (!isempty(regions) && allunique(regions) &&
        all(i->i in eachindex(geometry.regions),regions)) || throw(ArgumentError("invalid breeding partition"))
    observable=blanket_regions===nothing ? "nuclear_total" : "blanket_lithium_tritons"
    histories>=2 && !isempty(blocks) && allunique((b["isotope"],b["MT"]) for b in blocks) ||
        throw(ArgumentError("distinct MF33 reactions and independent histories required"))
    occupied=Set{Tuple{String,Int}}()
    channels=map(blocks) do b
        members=Int.(get(b,"members",[b["MT"]]))
        !isempty(members) || throw(ArgumentError("empty MF33 reaction group"))
        for mt in members
            key=(b["isotope"],mt)
            mt>0 && !(key in occupied) || throw(ArgumentError("overlapping MF33 partials"))
            push!(occupied,key)
        end
        edges=Float64.(b["edges_eV"])
        length(edges)>1 && all(isfinite,edges) && all(>(0),diff(edges)) ||
            throw(ArgumentError("invalid incident energy bins"))
        n=length(edges)-1
        (;isotope=b["isotope"],mt=b["MT"],members,edges,score=zeros(n),mean=zeros(n),m2=zeros(n),
            uncovered=Ref(0.),outside_tracks=Ref(0),outside_derivative=Ref(0.))
    end
    params=sort!(unique(vcat([m.parameters for m in values(materials)]...)))
    workspace=MCThreadWorkspace(geometry,materials,params,0)
    rng=MersenneTwister(0)
    tbr=m2=total=0.
    for id in 1:histories
        id%64==1 && check_deadline()
        for b in channels
            fill!(b.score,0.)
            b.uncovered[]=0.
        end
        Random.seed!(rng,transport_seed(seed,id))
        r=transport_history(geometry,materials,source,rng;parameters=params,workspace,tbr_scores=channels)
        # A perturbation acts on all flights, including those outside
        # the blanket. Restrict the response, never its path score.
        total+=r.global_values[7]
        y=blanket_regions===nothing ? r.global_values[7] : sum(r.regional[9,i] for i in regions)
        delta=y-tbr
        tbr+=delta/id
        m2+=delta*(y-tbr)
        for b in channels
            b.outside_derivative[]+=y*b.uncovered[]/histories
        end
        for b in channels,i in eachindex(b.score)
            d=y*b.score[i]
            change=d-b.mean[i]
            b.mean[i]+=change/id
            b.m2[i]+=change*(d-b.mean[i])
        end
    end
    denominator=histories*(histories-1)
    (;geometry_sha256=transport_geometry_digest(geometry),histories,seed,tbr,observable,
        nuclear_tbr=total/histories,blanket_regions=regions,sampling_se=sqrt(m2/denominator),responses=[
            (;b.isotope,b.mt,b.members,b.edges,derivative=b.mean,derivative_se=sqrt.(b.m2./denominator),
                uncovered_segments=b.outside_tracks[],uncovered_derivative=b.outside_derivative[]) for b in channels])
end

"""Collapse independent, conditioned time/energy strata into a spatial column.
Retain integer event counts on the original samples. Reaction rates are
expectations per birth, never rounded to equivalent event counts.
"""
function timed_transport_column(samples,rate_s;weights=nothing)
    !isempty(samples) && rate_s>0 || throw(ArgumentError("empty timed source column"))
    raw=[r.raw for r in samples]
    first_bin=first(raw)
    all(r->r.source_shell==first_bin.source_shell && r.transport_geometry_sha256==first_bin.transport_geometry_sha256 &&
        r.global_observables==first_bin.global_observables &&
        get(r,:blanket_regions,nothing)==get(first_bin,:blanket_regions,nothing) && r.source_rate_s>0 && r.event_counts_retained &&
        r.histories>0 && r.standard_error[1]==0,raw) && allunique(r.seed for r in raw) ||
        throw(ArgumentError("incompatible transport strata"))
    weights===nothing && (weights=[r.source_rate_s/rate_s for r in raw])
    length(weights)==length(raw) && all(x->isfinite(x)&&x>0,weights) ||
        throw(ArgumentError("invalid transport basis weights"))
    isapprox(sum(weights),1.;rtol=1e-12) || throw(ArgumentError("time strata do not recover shell rate"))
    avg(f)=sum(w*f(r) for (r,w) in zip(samples,weights))
    stderr(f)=sqrt.(sum((w.*f(r)).^2 for (r,w) in zip(samples,weights)))
    frequency=Dict{Tuple{String,Int},Float64}()
    heat=Dict{Int,Float64}()
    error=Dict{Int,Float64}()
    for (r,w) in zip(samples,weights)
        for (key,count) in r.raw.event_counts
            frequency[key]=get(frequency,key,0.)+w*(count/r.histories)
        end
        for (cell,v) in r.voxel_heat_eV_per_source
            heat[cell]=get(heat,cell,0.)+w*v
            # Keep the systematic part of each cell band fully correlated.
            error[cell]=get(error,cell,0.)+w*r.voxel_heat_standard_error_eV[cell]
        end
    end
    mean=avg(r->r.mean)
    covariance_of_mean=sum(w^2 .* r.covariance_of_mean for (r,w) in zip(samples,weights))
    analog=(;mean=avg(r->r.raw.mean),event_frequency=frequency,event_counts_retained=true,
        source_rate_s=rate_s,source_energy_eV=mean[1],first_bin.source_shell,
        maximum_source_energy_eV=maximum(r.source_energy_eV for r in raw))
    regional_mean=avg(r->r.regional_mean)
    balance=neutron_energy_balance(mean[1],[mean[2]],vec(regional_mean[1:2,:]);
        escaped_neutron_eV=mean[5],escaped_photon_eV=mean[6])
    balance.relative_defect<1e-12 && isapprox(sum(values(heat)),sum(mean[3:4]);rtol=1e-12) ||
        throw(ArgumentError("timed response lost deposited energy"))
    (;raw=analog,mean,regional_mean,balance,covariance_of_mean,blanket_regions=get(first_bin,:blanket_regions,nothing),
        first_bin.transport_geometry_sha256,first_bin.global_observables,
        standard_error=stderr(r->r.standard_error),regional_standard_error=stderr(r->r.regional_standard_error),
        primary_incidence_per_source=avg(r->r.primary_incidence_per_source),
        primary_incidence_standard_error=stderr(r->r.primary_incidence_standard_error),
        voxel_heat_eV_per_source=heat,voxel_heat_standard_error_eV=error,
        evaluation_kerma_bound_eV=avg(r->r.evaluation_kerma_bound_eV),
        aggregate_MT5_Q_bound_eV=avg(r->r.aggregate_MT5_Q_bound_eV),
        physical_receiver_heat_eV_per_source=avg(r->r.physical_receiver_heat_eV_per_source),
        contiguous_receiver_heat_eV_per_source=avg(r->r.contiguous_receiver_heat_eV_per_source),
        relocated_heat_eV_per_source=avg(r->r.relocated_heat_eV_per_source),
        largest_heat_relocation_ring=maximum(r.largest_heat_relocation_ring for r in samples),
        histories=sum(r.histories for r in raw),seed=[r.seed for r in raw],
        spatial_heat_conditioned=all(r.spatial_heat_conditioned for r in samples),
        bounded_nuclear_Q=all(r.bounded_nuclear_Q for r in samples),whole_gamma1_validated=false,
        limitations=unique(vcat([r.limitations for r in samples]...)))
end

"""Assemble the mainline reaction evidence from actual analog event counts.

Each result is one independently sampled source bin. Q and integer channel
products come from the evaluated kernels; no energy remainder supplies Q.
Aggregate or unresolved channels are rejected. The caller must provide the
physical finite nuclear-energy inventory used by its macroscopic ledger.
Passing this particle/Q contract does not certify transport model closure.
"""
function transport_reaction_evidence(results,materials;initial_nuclear_mass_energy_J,aggregate_reactions=Dict(),bounded_inclusive=false,burn_source=nothing)
    raw=[hasproperty(r,:raw) ? r.raw : r for r in results];n=length(raw)
    n>0 && length(initial_nuclear_mass_energy_J)==n || throw(DimensionMismatch("source-bin nuclear inventory"))
    events(r)=hasproperty(r,:event_frequency) ? r.event_frequency : r.event_counts
    exposure(r)=hasproperty(r,:event_frequency) ? 1. : r.histories
    for r in raw
        r.event_counts_retained && r.mean[13]==r.mean[19]==r.mean[20]==0 ||
            throw(ArgumentError("complete retained and transported reaction tallies are required"))
        unresolved=sum(count for ((_,mt),count) in events(r) if mt==5;init=0)/exposure(r)
        isapprox(r.mean[11],unresolved;atol=1e-12,rtol=0) && isapprox(r.mean[12],unresolved;atol=1e-12,rtol=0) ||
            throw(ArgumentError("non-aggregate nuclear channel or stoichiometry record is incomplete"))
    end
    kernels=Dict{String,NeutronCollisionKernel}()
    for material in values(materials),kernel in material.neutrons
        if haskey(kernels,kernel.name)
            kernels[kernel.name].evaluation_sha256==kernel.evaluation_sha256 ||
                throw(ArgumentError("conflicting evaluations for one isotope"))
        end
        kernels[kernel.name]=kernel
    end
    keys_used=sort!(unique(vcat([collect(keys(events(r))) for r in raw]...)))
    reactions=Dict{String,Any}[]
    inclusive=String[]
    aggregate_delta=zeros(n);aggregate_tritium=zeros(n);aggregate_lower=zeros(n);aggregate_upper=zeros(n)
    evaluation_kerma_bound=zeros(n)
    bounded_present=false
    for (isotope,mt) in keys_used
        kernel=kernels[isotope];j=findfirst(==(mt),kernel.mt)
        j===nothing && throw(ArgumentError("retained event is absent from the evaluated kernel"))
        products=kernel.stoichiometry[j];Q=kernel.nuclear_Q_eV[j]
        id=isotope*"_MT"*string(mt)
        counts=[get(events(r),(isotope,mt),0)/exposure(r) for r in raw]
        if mt==5
            entry=get(aggregate_reactions,id,nothing)
            if entry===nothing && bounded_inclusive
                limits=get(kernel.inclusive_q_bounds_eV,mt,(-15e6,10e6))
                # Any additional kinematically accessible endothermic channel must still fit the declared Q lower bound.
                (haskey(kernel.inclusive_q_bounds_eV,mt) ||
                    (50<=kernel.mass_number<=208 && all(r->0<get(r,:maximum_source_energy_eV,r.mean[1])<=-first(limits),raw))) ||
                    throw(ArgumentError("declared heavy-target MT5 Q interval is outside its scope for "*id))
                q=sum(limits)/2
                bounded_present=true;push!(inclusive,id)
                aggregate_delta.+=q.*counts
                aggregate_lower.+=first(limits).*counts;aggregate_upper.+=last(limits).*counts
                push!(reactions,Dict("id"=>id,"source"=>"https://www.nndc.bnl.gov/endf-b8.0/",
                    "evaluation_sha256"=>kernel.evaluation_sha256,"product_basis"=>"bounded_inclusive_evaluation",
                    "Q_eV"=>q,"Q_interval_eV"=>collect(limits),"events_per_source"=>counts,
                    "target"=>Dict("nucleon_number"=>kernel.mass_number,"charge_number"=>kernel.atomic_number)))
                continue
            end
            entry isa AbstractDict || throw(ArgumentError("independent aggregate Q and product expectation absent for "*id))
            get(entry,"independent_of_transport_residual",false)===true ||
                throw(ArgumentError("aggregate reaction energy cannot be inferred from scored energy residuals"))
            get(entry,"transport_evaluation_sha256",nothing)==kernel.evaluation_sha256 ||
                throw(ArgumentError("aggregate evidence does not match the transport evaluation for "*id))
            q,limits,ps=entry["Q_eV"],entry["Q_interval_eV"],entry["products"]
            push!(inclusive,id)
            aggregate_delta.+=q.*counts;aggregate_lower.+=first(limits).*counts;aggregate_upper.+=last(limits).*counts
            yt=sum(p["count"] for p in ps if p["nucleon_number"]==3 && p["charge_number"]==1;init=0.)
            aggregate_tritium.+=yt.*counts
            push!(reactions,Dict("id"=>id,"source"=>entry["source"],"evaluation_sha256"=>entry["evaluation_sha256"],
                "product_basis"=>"evaluated_aggregate_expectation","Q_eV"=>q,"Q_interval_eV"=>limits,
                "events_per_source"=>counts,"target"=>Dict("nucleon_number"=>kernel.mass_number,"charge_number"=>kernel.atomic_number),
                "products"=>ps,"transport_evaluation_sha256"=>kernel.evaluation_sha256))
            continue
        end
        products!==nothing && Q!==nothing || throw(ArgumentError("retained aggregate reaction lacks independent Q or products"))
        if bounded_inclusive
            evaluation_kerma_bound.+=kernel.kerma_evaluation_bound_eV[j].*counts
        end
        push!(reactions,Dict("id"=>id,
            "source"=>"https://www.nndc.bnl.gov/endf-b8.0/",
            "evaluation_sha256"=>kernel.evaluation_sha256,"Q_eV"=>Q,
            "events_per_source"=>counts,
            "target"=>Dict("nucleon_number"=>kernel.mass_number,"charge_number"=>kernel.atomic_number),
            "products"=>[Dict("nucleon_number"=>a,"charge_number"=>z,"count"=>count) for (a,z,count) in products]))
    end
    source=[r.mean[1] for r in raw]
    F=FusionConceptStage01
    birth=burn_source===nothing ? first(source) : burn_source["mean_neutron_energy_eV"]
    spatial=burn_source!==nothing && haskey(burn_source,"shell_neutron_rates_s")
    spatial || all(==(first(source)),source) || throw(ArgumentError("undeclared heterogeneous neutron birth energies"))
    all(F._neutron_source_energy_matches(r.mean[1],E) for (r,E) in zip(results,source)) ||
        throw(ArgumentError("conditioned response changed the source energy"))
    row=Dict{String,Any}("nuclear_reactions"=>reactions,
        "nuclear_mass_release_eV_per_source"=>[r.mean[2] for r in raw]+aggregate_delta,
        "escaped_neutrons_per_source"=>[r.mean[8] for r in raw],
        "tritons_per_source_neutron"=>[r.mean[7] for r in raw]+aggregate_tritium,
        "initial_nuclear_mass_energy_J"=>Float64.(initial_nuclear_mass_energy_J))
    if !isempty(inclusive)
        row["aggregate_neutron_tally_basis"]="recorded analog MT5 births less MT5 absorptions"
        row["aggregate_analog_neutron_net_per_source"]=[r.mean[27] for r in raw]
    end
    if bounded_present
        row["aggregate_MT5_basis"]="bounded_inclusive_evaluation"
    end
    if bounded_inclusive
        row["evaluation_kerma_bound_eV"]=evaluation_kerma_bound
    end
    if spatial
        row["shell_neutron_energies_eV"]=copy(source)
        all(get(r,:source_shell,nothing)==i && F._neutron_source_energy_matches(get(r,:source_energy_eV,nothing),source[i])
            for (i,r) in pairs(raw)) || throw(ArgumentError("unbound neutron source shell"))
        row["shell_neutron_rates_s"]=[get(r,:source_rate_s,nothing) for r in raw]
    end
    columns=F.neutron_column_energies(row,burn_source,n,birth)
    all(F._neutron_source_energy_matches.(source,columns)) ||
        throw(ArgumentError("transport energy does not match the declared burn source"))
    audit=F.mapped_neutron_reaction_evidence(row,n,columns)
    (;row,audit,source_neutron_energy_eV=birth,source_shell_energies_eV=columns,
        inclusive,aggregate_delta,aggregate_lower,aggregate_upper,aggregate_tritium,evaluation_kerma_bound,bounded_inclusive,
        whole_gamma1_validated=false,full_physics_verified_net_gain=false)
end

"""Explicit statistical conditioning of heat/escape on a known energy law.

Raw analog scores and their raw independent-KERMA energy test are retained.
Only heat and escaping energies are adjusted by a covariance-weighted linear
estimate; evaluated Q, reaction counts, TBR and particle numbers stay fixed.
The full covariance is propagated through the same linear map, including Q
uncertainty and its correlation with the energy outputs. This is not an
event-conservation claim, a new source of heat, or a cure for absent physics.

The raw test must pass before conditioning is allowed. Missing aggregate Q,
unresolved nuclear products and truncated histories are rejected. Negative
conditioned heat is rejected instead of clipped. With spatial covariance,
the identical linear estimate is applied to every heat cell and every saved
linear thermal response. Full voxel coverage is required for this option.
The covariance direction is estimated from this sample; reported errors are
first-order errors and do not include uncertainty of the estimated direction.
"""
function conservation_conditioned_transport(result;maximum_raw_z=5.,spatial=false,reaction_evidence=nothing)
    inclusive=reaction_evidence!==nothing && !isempty(reaction_evidence.inclusive)
    (inclusive || (result.nuclear_Q_complete && result.mean[12]==0)) && result.mean[13]==result.mean[19]==result.mean[20]==0 ||
        throw(ArgumentError("complete nuclear Q, products and transported histories are required"))
    !inclusive || !spatial || throw(ArgumentError("inclusive Q spatial cross moments are unavailable"))
    C=result.regional_covariance_of_mean
    moments=get(result,:energy_conditioning_moments,nothing)
    compact=C===nothing
    compact && moments===nothing && throw(ArgumentError("joint regional covariance or its energy projections are required"))
    isfinite(maximum_raw_z) && maximum_raw_z>0 || throw(ArgumentError("invalid statistical test threshold"))
    ng=length(result.mean);rows=size(result.regional_mean,1);regions=size(result.regional_mean,2)
    x=vcat(result.mean,vec(result.regional_mean))
    if compact
        size(moments.covariance)==(ng+2,ng+2) && size(moments.cross)==(length(x),2) ||
            throw(DimensionMismatch("transport energy covariance projections"))
    else
        size(C)==(length(x),length(x)) || throw(DimensionMismatch("joint transport covariance"))
    end
    heat=[ng+(region-1)*rows+row for region in 1:regions for row in (1,2)]
    mutable=vcat(heat,[5,6]);constraint=zeros(length(x));constraint[[1,2]].=1.;constraint[mutable].=-1.
    raw_defect=dot(constraint,x)
    variance=compact ? moments.covariance[end,end] : dot(constraint,C*constraint)
    covariance_scale=compact ? norm(moments.covariance) : norm(C)
    variance>=-64eps()*covariance_scale || error("negative energy variance")
    sigma=sqrt(max(0.,variance));scale=max(abs(x[1]),abs(x[2]),sum(abs,x[mutable]))
    z=sigma>0 ? abs(raw_defect)/sigma : (abs(raw_defect)<=64eps()*scale ? 0. : Inf)
    bounded=reaction_evidence!==nothing && reaction_evidence.bounded_inclusive
    kerma_bound=bounded ? only(reaction_evidence.evaluation_kerma_bound) : 0.
    q_bound=bounded ? max(abs(only(reaction_evidence.aggregate_lower)),abs(only(reaction_evidence.aggregate_upper))) : 0.
    abs(raw_defect)<=maximum_raw_z*sigma+kerma_bound+q_bound+64eps()*scale ||
        throw(DomainError(z,"raw independent-KERMA energy test fails outside declared uncertainty"))
    known_defect=raw_defect
    interval=if inclusive
        q=only(reaction_evidence.aggregate_delta)
        lim=(only(reaction_evidence.aggregate_lower),only(reaction_evidence.aggregate_upper))
        x[2]+=q
        x[7]+=only(reaction_evidence.aggregate_tritium)
        raw_defect+=q
        # Keep the evaluated interval separate from the sampling standard error.
        # At least one admitted Q must be compatible with the raw measured outputs.
        distance=max(known_defect+first(lim),-known_defect-last(lim),0.)
        bounded || distance<=maximum_raw_z*sigma+64eps()*scale || throw(DomainError(distance,"evaluated aggregate interval fails energy test"))
        collect(lim)
    else
        [0.,0.]
    end
    output_constraint=constraint[mutable]
    direction=compact ? moments.cross[mutable,1] : C[mutable,mutable]*output_constraint
    denominator=compact ? moments.covariance[end-1,end-1] : dot(output_constraint,direction)
    adjusted=copy(x);weights=zeros(length(x))
    apply_projection=abs(raw_defect)>64eps()*scale
    if apply_projection
        denominator>0 || throw(DomainError(denominator,"no output variance available for statistical conditioning"))
        weights[mutable].=direction/denominator
        adjusted[mutable].-=direction*(raw_defect/denominator)
    end
    all(>=(0),adjusted[mutable]) || throw(DomainError(minimum(adjusted[mutable]),"conditioned heat or escape is negative"))
    regional=reshape(adjusted[ng+1:end],rows,regions)
    adjusted[3]=sum(regional[1,:]);adjusted[4]=sum(regional[2,:])
    function projected_variance(raw_variance,weight,cross_defect)
        value=raw_variance-2weight*cross_defect+weight^2*variance
        roundoff_scale=max(raw_variance,abs(2weight*cross_defect),weight^2*variance)
        value>=-128eps()*roundoff_scale || error("conditioned spatial variance is negative")
        max(0.,value)
    end
    projection,conditioned_covariance,global_covariance,regional_variance=if compact
        # The compact global heat scores already sum the regional heat on each
        # history. Apply the same rank-one map to these sums and variances.
        global_weights=weights[1:ng]
        global_weights[3]=sum(view(weights,ng+1:rows:length(x)))
        global_weights[4]=sum(view(weights,ng+2:rows:length(x)))
        cross=moments.covariance[1:ng,end]
        global_cov=moments.covariance[1:ng,1:ng]-global_weights*cross'-
            cross*global_weights'+variance*global_weights*global_weights'
        variances=vec(result.regional_standard_error).^2
        errors=[projected_variance(variances[i],weights[ng+i],moments.cross[ng+i,2]) for i in eachindex(variances)]
        nothing,nothing,(global_cov+global_cov')/2,errors
    else
        map=Matrix{Float64}(I,length(x),length(x))
        apply_projection && (map[mutable,:].-=direction*constraint'/denominator)
        # Redundant global heat scores share the corresponding regional sums.
        map[3,:]=vec(sum(map[ng+1:rows:end,:];dims=1))
        map[4,:]=vec(sum(map[ng+2:rows:end,:];dims=1))
        joint=map*C*map'
        joint=(joint+joint')/2
        map,joint,joint[1:ng,1:ng],diag(joint)[ng+1:end]
    end
    voxel_mean=Dict{Int,Float64}();voxel_error=Dict{Int,Float64}()
    if spatial
        result.voxel_energy_cross_covariance===nothing &&
            throw(ArgumentError("spatial energy cross covariance was not recorded"))
        coverage=sum(values(result.voxel_heat_eV_per_source))
        abs(coverage-sum(x[3:4]))<=1e-12*max(abs(coverage),sum(abs,x[3:4])) ||
            throw(ArgumentError("conditioned heat requires complete spatial coverage"))
        for (cell,value) in result.voxel_heat_eV_per_source
            cross=result.voxel_energy_cross_covariance[cell]
            weight=apply_projection ? cross[1]/denominator : 0.
            voxel_mean[cell]=value-weight*raw_defect
            voxel_mean[cell]>=0 || throw(DomainError(voxel_mean[cell],"conditioned cell heat is negative"))
            voxel_error[cell]=sqrt(projected_variance(result.voxel_heat_standard_error_eV[cell]^2,weight,cross[2]))
        end
        abs(sum(values(voxel_mean))-sum(adjusted[3:4]))<=1e-12*scale ||
            error("spatial and regional conditioned heat do not agree")
    end
    response_weights=apply_projection ? result.heat_response_energy_cross_covariance[:,1]/denominator :
        zeros(length(result.heat_response_mean_eV))
    response_mean=result.heat_response_mean_eV-response_weights*raw_defect
    response_cross=result.heat_response_energy_cross_covariance[:,2]
    response_covariance=result.heat_response_covariance_of_mean-response_weights*response_cross'-
        response_cross*response_weights'+variance*response_weights*response_weights'
    response_covariance=(response_covariance+response_covariance')/2
    response_error=[sqrt(projected_variance(result.heat_response_covariance_of_mean[i,i],
        response_weights[i],response_cross[i])) for i in eachindex(response_weights)]
    balance=neutron_energy_balance(adjusted[1],[adjusted[2]],vec(regional[1:2,:]);
        escaped_neutron_eV=adjusted[5],escaped_photon_eV=adjusted[6])
    balance.relative_defect<1e-12 || error("conditioned macroscopic energy equation did not close")
    merge(result,(;raw=result,mean=adjusted[1:ng],regional_mean=regional,
        standard_error=sqrt.(max.(0.,diag(global_covariance))),
        regional_standard_error=reshape(sqrt.(max.(0.,regional_variance)),rows,regions),
        covariance_of_mean=global_covariance,regional_covariance_of_mean=conditioned_covariance,
        linear_map=projection,voxel_heat_eV_per_source=voxel_mean,voxel_heat_standard_error_eV=voxel_error,
        heat_response_mean_eV=response_mean,heat_response_standard_error_eV=response_error,
        heat_response_covariance_of_mean=response_covariance,
        score_derivatives=nothing,score_derivative_standard_error=nothing,
        conditioned_composition_derivatives_available=false,
        raw_energy_defect_eV=known_defect,raw_energy_standard_error_eV=sigma,raw_energy_z=z,
        energy_defect_with_aggregate_eV=raw_defect,aggregate_Q_interval_eV_per_source=interval,
        evaluation_kerma_bound_eV=kerma_bound,aggregate_MT5_Q_bound_eV=q_bound,
        observation_adjustment_eV=adjusted-x,balance,
        method="covariance-weighted linear heat/escape estimate at fixed independently evaluated nuclear-Q tally",
        microscopic_histories_renormalized=false,nuclear_Q_inferred_from_residual=false,
        spatial_heat_conditioned=spatial,whole_gamma1_validated=false,
        l5_full_all_physics_pillars_closed=false,full_physics_verified_net_gain=false))
end
