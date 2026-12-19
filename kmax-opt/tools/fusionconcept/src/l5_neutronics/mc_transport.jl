"""Exclusive nuclear stoichiometry where ENDF's reaction identifier supplies it.

MT=5 remains unresolved: neither its placeholder QM nor an invented residual
nuclide is accepted. Prompt Be-8 breakup is included as two alpha particles.
Photons carry no nucleons or charge and are accounted in the energy kernel.
The identifiers describe a channel; inclusive energy spectra still do not
provide a microscopic joint distribution for multiple outgoing particles.
"""
function reaction_stoichiometry(A,Z,mt,breakup)
    mt==5 && return nothing
    # Frozen ENDF/B-VIII.0 10B MF6/MT700 lists one triton and two alpha particles.
    (A,Z,mt,breakup)==(10,5,700,1) && return [(3,1,1),(4,2,2)]
    channels=Dict(2=>[(1,0,1)],16=>[(1,0,2)],17=>[(1,0,3)],22=>[(1,0,1),(4,2,1)],
        23=>[(1,0,1),(4,2,3)],24=>[(1,0,2),(4,2,1)],25=>[(1,0,3),(4,2,1)],28=>[(1,0,1),(1,1,1)],
        29=>[(1,0,1),(4,2,2)],30=>[(1,0,2),(4,2,2)],32=>[(1,0,1),(2,1,1)],
        33=>[(1,0,1),(3,1,1)],34=>[(1,0,1),(3,2,1)],35=>[(1,0,1),(2,1,1),(4,2,2)],
        36=>[(1,0,1),(3,1,1),(4,2,2)],37=>[(1,0,4)],41=>[(1,0,2),(1,1,1)],
        42=>[(1,0,3),(1,1,1)],44=>[(1,0,1),(1,1,2)],45=>[(1,0,1),(1,1,1),(4,2,1)],
        102=>Tuple{Int,Int,Int}[],103=>[(1,1,1)],104=>[(2,1,1)],105=>[(3,1,1)],
        106=>[(3,2,1)],107=>[(4,2,1)],108=>[(4,2,2)],109=>[(4,2,3)],111=>[(1,1,2)],
        112=>[(1,1,1),(4,2,1)],113=>[(3,1,1),(4,2,2)],114=>[(2,1,1),(4,2,2)],
        115=>[(1,1,1),(2,1,1)],116=>[(1,1,1),(3,1,1)],117=>[(2,1,1),(4,2,1)])
    primary=51<=mt<=91 ? 2 :
        600<=mt<=649 ? 103 : 650<=mt<=699 ? 104 : 700<=mt<=749 ? 105 :
        750<=mt<=799 ? 106 : 800<=mt<=849 ? 107 : mt
    # ENDF-102 §0.4.3.4: LR 23 adds three alphas to the primary emission.
    # LR 40 forms an electron-positron pair without changing the nuclear products.
    breakup==23 && primary!=2 && return nothing
    effective=breakup in (0,40) ? primary : breakup
    haskey(channels,effective) || return nothing
    products=copy(channels[effective])
    a=A+1-sum(p[1]*p[3] for p in products;init=0)
    z=Z-sum(p[2]*p[3] for p in products;init=0)
    if a==8 && z==4
        push!(products,(4,2,2))
    elseif a>0 && 0<=z<=a
        push!(products,(a,z,1))
    elseif !(a==0 && z==0)
        return nothing
    end
    sum(p[1]*p[3] for p in products)==A+1 && sum(p[2]*p[3] for p in products)==Z ||
        error("nuclear channel violates nucleon or charge conservation")
    products
end

struct NeutronCollisionKernel
    name::String
    mass_ratio::Float64
    atomic_number::Int
    mass_number::Int
    mt::Vector{Int}
    cross_sections::Vector{ENDFTabulation}
    products::Vector{Vector{NuclearProduct}}
    nuclear_Q_eV::Vector{Union{Nothing,Float64}}
    stoichiometry::Vector{Union{Nothing,Vector{Tuple{Int,Int,Int}}}}
    heating::ENDFTabulation
    local_heating::ENDFTabulation
    damage::ENDFTabulation
    production::Dict{Int,ENDFTabulation}
    unresolved_resonance::Union{Nothing,UnresolvedResonanceTable}
    free_gas::Union{Nothing,FreeGasElasticKernel}
    evaluation_sha256::String
    kerma_evaluation_bound_eV::Vector{Float64}
    inclusive_q_bounds_eV::Dict{Int,Tuple{Float64,Float64}}
end

function NeutronCollisionKernel(data::ProcessedNuclearData;temperature::AbstractString="600K")
    data.metadata["particle"]=="neutron" || throw(ArgumentError("neutron evaluated data required"))
    target=data.attributes[data.name];A,Z=Int(target["A"]),Int(target["Z"])
    ids=Int[];xs=ENDFTabulation[];products=Vector{NuclearProduct}[]
    Q=Union{Nothing,Float64}[];stoichiometry=Union{Nothing,Vector{Tuple{Int,Int,Int}}}[]
    kerma_bounds=Float64[]
    q_bounds=Dict{Int,Tuple{Float64,Float64}}()
    for (channel,interval) in get(data.metadata,"reaction_q_bounds",Dict())
        mt=parse(Int,channel)
        interval isa AbstractVector && length(interval)==2 && all(isfinite,interval) && interval[1]<=interval[2] ||
            throw(ArgumentError("invalid evaluated Q interval for $(data.name) MT$mt"))
        q_bounds[mt]=(Float64(interval[1]),Float64(interval[2]))
    end
    for mt in sort(processed_reaction_ids(data))
        path=data.name*"/reactions/reaction_"*lpad(string(mt),3,'0');a=data.attributes[path]
        a["redundant"]!=0 && continue
        push!(ids,mt);push!(xs,processed_cross_section(data,mt;temperature))
        children=filter(p->startswith(last(split(p,'/')),"product_"),nuclear_children(data,path))
        push!(products,[processed_product(data,mt,parse(Int,last(split(p,'_')))) for p in children])
        q=evaluated_mass_release(data,mt,a)
        push!(Q,q)
        # ENDF can encode excitation or inclusive thresholds in LR/QI. Keep
        # their independently tabulated separation from the mass-balance Q
        # in the KERMA model allowance, without using a scored residual.
        convention_bound=q===nothing || mt==2 ? 0.0 :
            max(abs(q-Float64(a["mass_difference_Q_eV"])),abs(q-Float64(a["reaction_Q_eV"])))
        declared_bound=Float64(get(a,"kerma_evaluation_bound_eV",0.0))
        isfinite(declared_bound) && declared_bound>=0 || throw(ArgumentError("invalid KERMA evaluation allowance"))
        push!(kerma_bounds,max(convention_bound,declared_bound))
        push!(stoichiometry,reaction_stoichiometry(A,Z,mt,Int(a["breakup_flag"])))
    end
    production=Dict{Int,ENDFTabulation}()
    for mt in (203,204,205,206,207)
        mt in processed_reaction_ids(data) && (production[mt]=processed_cross_section(data,mt;temperature))
    end
    urr=UnresolvedResonanceTable(data;temperature)
    urr===nothing || !any(mt->mt in (18,19,20,21,38),ids) ||
        throw(ArgumentError("fissile URR kernels are not supported"))
    NeutronCollisionKernel(data.name,Float64(target["atomic_weight_ratio"]),Z,A,ids,xs,products,Q,stoichiometry,
        processed_cross_section(data,301;temperature),processed_cross_section(data,901;temperature),processed_cross_section(data,444;temperature),
        production,urr,haskey(data.arrays,data.name*"/energy/0K") ? FreeGasElasticKernel(data) : nothing,
        data.metadata["source_evaluated_sha256"],kerma_bounds,q_bounds)
end

"""Declared isotope number densities, not an unreported natural-isotope proxy.

`number_density_directions` are analytical derivatives per named composition
parameter. A direction may be negative but must refer only to present
isotopes with positive density, so likelihood ratios retain common support.
Displacement thresholds for the NRT estimator are explicit material inputs.
"""
struct TransportMaterial
    name::String
    neutrons::Vector{NeutronCollisionKernel}
    photons::Vector{PhotonKernel}
    number_density_m3::Vector{Float64}
    photon_number_density_m3::Vector{Float64}
    displacement_threshold_eV::Vector{Float64}
    number_density_directions::Matrix{Float64}
    photon_density_directions::Matrix{Float64}
    parameters::Vector{String}
    temperature_K::Float64
end

function TransportMaterial(name,composition,library;temperature_K=600.,displacement_threshold_eV,
    number_density_directions=Dict{String,Dict{String,Float64}}())
    names=sort!(String.(collect(keys(composition))));parameters=sort!(String.(collect(keys(number_density_directions))))
    !isempty(names) && all(n->isfinite(composition[n])&&composition[n]>0,names) &&
        isfinite(temperature_K) && temperature_K>0 || throw(ArgumentError("positive isotope densities and temperature required"))
    temperature=isinteger(temperature_K) ? string(Int(temperature_K),"K") : string(temperature_K,"K")
    for direction in values(number_density_directions)
        all(k->k in names,keys(direction)) && all(isfinite,values(direction)) || throw(ArgumentError("unsupported composition direction"))
    end
    entries=[library[(:neutron,n)] for n in names]
    all(d->haskey(d.arrays,d.name*"/energy/"*temperature),entries) ||
        throw(DomainError(temperature_K,"no evaluated temperature table shared by the selected isotopes"))
    neutrons=[NeutronCollisionKernel(data;temperature) for data in entries]
    elements=[replace(n,r"[0-9]+$"=>"") for n in names];unique_elements=sort!(unique(elements))
    photons=[PhotonKernel(library[(:photon,n)]) for n in unique_elements]
    density=Float64[composition[n] for n in names]
    photon_density=[sum(density[i] for i in eachindex(names) if elements[i]==element) for element in unique_elements]
    directions=[Float64(get(number_density_directions[p],n,0.)) for n in names,p in parameters]
    photon_directions=[sum(directions[i,j] for i in eachindex(names) if elements[i]==element)
        for element in unique_elements,j in eachindex(parameters)]
    thresholds=Float64[displacement_threshold_eV[n] for n in names]
    all(x->isfinite(x)&&x>0,thresholds) || throw(ArgumentError("positive NRT displacement thresholds required"))
    TransportMaterial(String(name),neutrons,photons,density,photon_density,thresholds,directions,photon_directions,
        parameters,Float64(temperature_K))
end

function supported_xs(table::ENDFTabulation,E)
    E<first(table.x) ? 0. : table(E)
end

function neutron_flight_cross_sections!(partials,kernel::NeutronCollisionKernel,E,quantiles)
    for i in eachindex(partials)
        partials[i]=supported_xs(kernel.cross_sections[i],E)
    end
    heating=supported_xs(kernel.heating,E)
    table=kernel.unresolved_resonance
    if table===nothing || !(first(table.energy_eV)<=E<=last(table.energy_eV))
        return (;partials,heating,urr=false,table_total=sum(partials))
    end
    haskey(quantiles,kernel.name) || throw(ArgumentError("missing correlated URR flight sample"))
    elastic=findfirst(==(2),kernel.mt);capture=findfirst(==(102),kernel.mt)
    elastic!==nothing && capture!==nothing || throw(ArgumentError("URR elastic/capture channels missing"))
    sample=unresolved_resonance_sample(table,E,quantiles[kernel.name];smooth_total_b=sum(partials),
        smooth_elastic_b=partials[elastic],smooth_capture_b=partials[capture],smooth_heating_eV_b=heating)
    partials[elastic]=sample.elastic_b;partials[capture]=sample.capture_b
    (;partials,heating=sample.heating_cross_section_eV_b,urr=true,table_total=sample.table_total_b)
end

neutron_flight_cross_sections(kernel::NeutronCollisionKernel,E,quantiles)=
    neutron_flight_cross_sections!(zeros(length(kernel.mt)),kernel,E,quantiles)

mutable struct CrossSectionWorkspace
    partials::Vector{Vector{Float64}}
    totals::Vector{Float64}
    isotope::Vector{Float64}
    total::Float64
    direction::Vector{Float64}
    heating::Vector{Float64}
    urr::Vector{Bool}
    table_totals::Vector{Float64}
end

function CrossSectionWorkspace(material::TransportMaterial,particle)
    particle in (:neutron,:photon) || throw(ArgumentError("unknown transported species"))
    kernels=particle==:neutron ? material.neutrons : material.photons
    n=length(kernels)
    CrossSectionWorkspace([zeros(length(k.cross_sections)) for k in kernels],zeros(n),zeros(n),0.0,
        zeros(length(material.parameters)),zeros(n),fill(false,n),zeros(n))
end

function transport_cross_sections!(cross::CrossSectionWorkspace,material::TransportMaterial,particle,E,quantiles)
    if particle==:neutron
        for (i,k) in pairs(material.neutrons)
            sample=neutron_flight_cross_sections!(cross.partials[i],k,E,quantiles)
            cross.heating[i]=sample.heating;cross.urr[i]=sample.urr;cross.table_totals[i]=sample.table_total
        end
        density,directions=material.number_density_m3,material.number_density_directions
    elseif particle==:photon
        for (i,k) in pairs(material.photons)
            for j in eachindex(cross.partials[i])
                cross.partials[i][j]=supported_xs(k.cross_sections[j],E)
            end
            cross.table_totals[i]=sum(cross.partials[i])
        end
        density,directions=material.photon_number_density_m3,material.photon_density_directions
    else
        throw(ArgumentError("unknown transported species"))
    end
    for i in eachindex(cross.partials)
        partials=cross.partials[i]
        all(x->isfinite(x)&&x>=0,partials) || error("invalid evaluated interaction cross section")
        cross.totals[i]=sum(partials)
        cross.isotope[i]=(1e-28*density[i])*cross.totals[i]
    end
    cross.total=sum(cross.isotope)
    mul!(cross.direction,transpose(directions),cross.totals,1e-28,0.0)
    cross
end

function transport_cross_sections(material::TransportMaterial,particle,E;urr_quantiles=Dict{String,Float64}())
    c=transport_cross_sections!(CrossSectionWorkspace(material,particle),material,particle,E,urr_quantiles)
    (;c.partials,c.totals,c.isotope,c.total,c.direction,c.heating,c.urr,c.table_totals)
end

struct TransportParticle
    position::Point3
    direction::Point3
    energy_eV::Float64
    kind::Symbol
    primary::Bool
end

function scatter_direction(axis,cosine,azimuth)
    -1-8eps()<=cosine<=1+8eps() || throw(DomainError(cosine,"scattering cosine"))
    # Only remove floating-point overshoot of a normalized cosine.
    mu=clamp(cosine,-1.,1.);u=unit3(axis)
    reference=abs(u[3])<0.8 ? (0.,0.,1.) : (0.,1.,0.)
    v=unit3(cross3(reference,u));w=cross3(u,v)
    unit3(add3(mul3(u,mu),mul3(add3(mul3(v,cos(azimuth)),mul3(w,sin(azimuth))),sqrt((1-mu)*(1+mu)))))
end

function isotropic_neutron(rng,position;energy_eV=14.1e6)
    mu=2rand(rng)-1;phi=2π*rand(rng)
    TransportParticle(point3(position),(sqrt(1-mu^2)*cos(phi),sqrt(1-mu^2)*sin(phi),mu),Float64(energy_eV),:neutron,true)
end

const TRANSPORT_GLOBAL_OBSERVABLES = (:source_eV,:known_nuclear_Q_eV,:neutron_heat_eV,:photon_heat_eV,
    :escaped_neutron_eV,:escaped_photon_eV,:tritons,:escaped_neutrons,:created_neutrons,:consumed_neutrons,
    :unresolved_Q_events,:unresolved_stoichiometry_events,:untransported_neutron_eV,
    :photon_cutoff_heat_eV,:atomic_evaluation_defect_eV,:stationary_thermal_collisions,
    :sampled_resonance_collisions,:source_unintercepted,:history_truncations,:untransported_photon_eV,
    :source_uncollided,:free_gas_elastic_collisions,:thermal_elastic_heat_correction_eV,
    :free_gas_endpoint_continuations,:free_gas_target_speed_tail_bound,:low_energy_nonelastic_collisions,
    :aggregate_analog_neutron_net,:blanket_lithium_tritons)
const TRANSPORT_REGION_OBSERVABLES = (:neutron_heat_eV,:photon_heat_eV,:fast_track_length_m,
    :neutron_track_length_m,:NRT_displacements,:tritium_production_track,:helium_production_track,:hydrogen_production_track,
    :tritons_from_lithium,:tritons_from_other_targets,:unresolved_product_events)

function next_flight_collision_heat(material,cross,particle,rng)
    E=particle.energy_eV
    if particle.kind==:photon
        isotope=nuclear_choice(cross.isotope,rng)
        reaction=nuclear_choice(cross.partials[isotope],rng)
        event=sample_photon_event(material.photons[isotope],E,PHOTON_INTERACTIONS[reaction],rng)
        return event.charged_heat_eV+event.atomic_heat_eV
    end
    heat=0.
    thermal=E<400*1.380649e-23/1.602176634e-19*material.temperature_K
    for (i,kernel) in enumerate(material.neutrons)
        cross.isotope[i]>0 || continue
        contribution=cross.heating[i]
        if thermal && kernel.free_gas!==nothing && !cross.urr[i]
            elastic=findfirst(==(2),kernel.mt)
            if elastic!==nothing && cross.partials[i][elastic]>0
                recoil=sample_free_gas_elastic(kernel.free_gas,E,particle.direction,material.temperature_K,rng)
                correction=recoil.material_energy_transfer_eV-stationary_elastic_mean_heat(kernel.free_gas,E)
                contribution+=cross.partials[i][elastic]*correction
            end
        end
        heat+=cross.isotope[i]/cross.totals[i]*contribution
    end
    heat/cross.total
end

# Region-aware maps reuse the material decision at the collision. Legacy maps
# still receive the spatial point alone.
@inline transport_voxel_index(map,point,region)=applicable(map,point,region) ? map(point,region) : map(point)

"""Conditional expectation of the current flight's winding score.

At a fixed flight start and URR draw, the distance to collision is exponential
in optical depth. Integrate its survival along each winding segment. Sample
only the response of a collision when necessary, on a separate RNG stream.
Later flights still come exclusively from the ordinary analog history.
"""
function score_winding_next_flight!(heat,track,geometry,materials,particle,segments,quantiles,
                                    winding_regions,voxel_index,voxel_tracks,photon_cutoff_eV,rng,cross_sections=nothing)
    last_winding=findlast(s->s.region in winding_regions,segments)
    last_winding===nothing && return
    tau=0.
    for s in @view segments[1:last_winding]
        s.region==0 && continue
        winding=s.region in winding_regions
        start=add3(particle.position,mul3(particle.direction,s.start_m))
        distance=s.end_m-s.start_m
        if particle.kind==:photon && particle.energy_eV<photon_cutoff_eV
            if winding
                cell=transport_voxel_index(voxel_index,add3(start,mul3(particle.direction,distance/2)),s.region)
                heat[cell]=get(heat,cell,0.)+particle.energy_eV
            end
            break
        end
        material=materials[geometry.regions[s.region].material]
        cross=cross_sections===nothing ? transport_cross_sections(material,particle.kind,particle.energy_eV;urr_quantiles=quantiles) :
            transport_cross_sections!(cross_sections[(material.name,particle.kind)],material,particle.kind,particle.energy_eV,quantiles)
        if winding && distance>0
            survival=exp(-tau)
            if survival>0
                response=cross.total>0 ? next_flight_collision_heat(material,cross,particle,rng) : 0.
                for (cell,len) in voxel_tracks(start,particle.direction,distance,s.region)
                    probability=-expm1(-cross.total*len)
                    deposition=survival*probability*response
                    !iszero(deposition) && (heat[cell]=get(heat,cell,0.)+(iszero(cell) ? abs(deposition) : deposition))
                    if particle.kind==:neutron && particle.energy_eV>1e5
                        length_score=survival*(cross.total>0 ? probability/cross.total : len)
                        length_score>0 && (track[cell]=get(track,cell,0.)+length_score)
                    end
                    survival*=exp(-cross.total*len)
                end
            end
        end
        tau+=cross.total*distance
    end
end

"""One analog coupled history. No particle weight or heat is renormalized.

KERMA is a separately processed collision estimator, so it is not forced to
equal an inclusive event's sampled energy remainder. The library's missing
aggregate-Q and bound-atom thermal-scattering treatments remain explicit.
Below 400 kT the elastic kernel uses collision-weighted free-gas target
velocities and evaluated zero-K cross sections. Its actual signed recoil
heat replaces the stationary-target mean elastic contribution in HEATR's
independent total KERMA estimator. This correction is derived from two-body
kinematics, never from a whole-history energy remainder. Missing zero-K data,
nonelastic thermal kinematics and solid/molecular binding remain recorded.
URR total/elastic/capture/heating samples share a quantile at both bounding
energies and across all materials in one flight; damage/gas responses still
use smooth tables and retain that limitation when URR is visited.
Sub-cutoff photon energy is local with its total approximation recorded;
sub-support neutrons remain an unresolved inventory rather than forced heat.
"""
struct MCThreadWorkspace
    ray::RayWorkspace
    global_values::Vector{Float64}
    regional::Matrix{Float64}
    score::Vector{Float64}
    direct_derivatives::Matrix{Float64}
    voxel::Dict{Int,Float64}
    fast_voxel::Dict{Int,Float64}
    event_counts::Dict{Tuple{String,Int},Int}
    conditional_heat::Dict{Int,Float64}
    conditional_track::Dict{Int,Float64}
    primary_incidence::Vector{Float64}
    bank::Vector{TransportParticle}
    local_parameter_indices::Dict{String,Vector{Int}}
    resonances::Vector{Pair{String,UnresolvedResonanceTable}}
    quantiles::Dict{String,Float64}
    cross_sections::Dict{Tuple{String,Symbol},CrossSectionWorkspace}
    photon_event::PhotonEventWorkspace
end

function MCThreadWorkspace(geometry,materials,parameters,receiver_count)
    ng=length(TRANSPORT_GLOBAL_OBSERVABLES)
    regional=zeros(length(TRANSPORT_REGION_OBSERVABLES),length(geometry.regions))
    indices=Dict{String,Vector{Int}}()
    for (name,material) in materials
        indices[name]=map(material.parameters) do p
            index=findfirst(==(p),parameters)
            index===nothing && throw(ArgumentError("transport parameter list omits a material direction"))
            index
        end
    end
    tables=Dict{String,UnresolvedResonanceTable}(k.name=>k.unresolved_resonance for m in values(materials)
        for k in m.neutrons if k.unresolved_resonance!==nothing)
    cross=Dict((name,particle)=>CrossSectionWorkspace(material,particle) for (name,material) in materials
        for particle in (:neutron,:photon))
    tally()=Dict{Int,Float64}()
    MCThreadWorkspace(RayWorkspace(),zeros(ng),regional,zeros(length(parameters)),
        zeros(ng+length(regional),length(parameters)),tally(),tally(),Dict{Tuple{String,Int},Int}(),
        tally(),tally(),zeros(receiver_count),TransportParticle[],indices,
        sort!(collect(tables);by=first),Dict{String,Float64}(),cross,PhotonEventWorkspace())
end

function transport_history(geometry::TransportGeometry3,materials::AbstractDict,source,rng;
    photon_cutoff_eV=1000.,neutron_minimum_eV=1e-5,max_collisions=100000,
    parameters=String[],voxel_index=point->0,voxel_tracks=nothing,retain_events=false,
    primary_receiver=nothing,receiver_count=0,winding_nextflight_regions=Int[],nextflight_rng=nothing,
    nextflight_voxel_tracks=voxel_tracks,workspace=nothing,tbr_scores=nothing)
    photon_cutoff_eV>=1000 && neutron_minimum_eV>=1e-5 && max_collisions>0 || throw(ArgumentError("invalid transport controls"))
    work=workspace===nothing ? MCThreadWorkspace(geometry,materials,parameters,receiver_count) : workspace
    primary=source(rng)
    primary isa TransportParticle && primary.kind==:neutron && primary.primary &&
        primary.energy_eV>=neutron_minimum_eV && isfinite(primary.energy_eV) &&
        isapprox(norm3(primary.direction),1.;rtol=1e-12) && material_region(geometry,primary.position,work.ray)>=0 ||
        throw(ArgumentError("invalid neutron source"))
    receiver_count isa Integer && receiver_count>=0 &&
        ((receiver_count==0)==(primary_receiver===nothing)) ||
        throw(ArgumentError("receiver tally requires a callback and positive bin count together"))
    receiver_count>0 && material_region(geometry,primary.position,work.ray)!=0 &&
        throw(ArgumentError("surface incidence requires a source born in the plasma/vacuum region"))
    (;global_values,regional,score,direct_derivatives,voxel,fast_voxel,event_counts,conditional_heat,
        conditional_track,primary_incidence,bank,local_parameter_indices,quantiles)=work
    for array in (global_values,regional,score,direct_derivatives,primary_incidence)
        fill!(array,0)
    end
    for tally in (voxel,fast_voxel,event_counts,conditional_heat,conditional_track)
        empty!(tally)
    end
    nextflight=!isempty(winding_nextflight_regions)
    !nextflight || (nextflight_voxel_tracks!==nothing && nextflight_rng!==nothing) ||
        throw(ArgumentError("next-flight winding scoring requires a path partition and independent RNG"))
    global_values[1]=primary.energy_eV
    empty!(bank);push!(bank,primary);collisions=0
    max_primary_defect=max_elastic_defect=0.;primary_hit=false;untransported_neutrons=0
    function deposit(region,position,value,photon)
        isfinite(value) || error("nonfinite physical heating estimator")
        iszero(value) && return
        index=photon ? 4 : 3;global_values[index]+=value;regional[photon ? 2 : 1,region]+=value
        cell=transport_voxel_index(voxel_index,position,region)
        cell>=0 || throw(ArgumentError("invalid heat voxel"))
        cell>0 && (voxel[cell]=get(voxel,cell,0.)+value)
    end
    while !isempty(bank)
        particle=pop!(bank);E=particle.energy_eV
        if particle.kind==:neutron && E<neutron_minimum_eV
            global_values[13]+=E;untransported_neutrons+=1;continue
        elseif particle.kind==:photon && E<photon_cutoff_eV
            region=material_region(geometry,particle.position,work.ray)
            if region>0
                if nextflight && region in winding_nextflight_regions
                    cell=transport_voxel_index(voxel_index,particle.position,region)
                    conditional_heat[cell]=get(conditional_heat,cell,0.)+E
                end
                deposit(region,particle.position,E,true);global_values[14]+=E;continue
            end
            # A photon born in vacuum must first reach real material.
        end
        if collisions>=max_collisions
            global_values[19]+=1
            if particle.kind==:neutron
                global_values[13]+=E;untransported_neutrons+=1
            else
                global_values[20]+=E
            end
            continue
        end
        optical=-log1p(-rand(rng))
        hit_region=0
        local hit_material::TransportMaterial, hit_cross::CrossSectionWorkspace, hit_position::Point3
        empty!(quantiles)
        if particle.kind==:neutron
            for (name,table) in work.resonances
                first(table.energy_eV)<=E<=last(table.energy_eV) && (quantiles[name]=rand(rng))
            end
        end
        segments=ray_segments!(work.ray,geometry,particle.position,particle.direction)
        nextflight && score_winding_next_flight!(conditional_heat,conditional_track,geometry,materials,particle,
            segments,quantiles,winding_nextflight_regions,voxel_index,nextflight_voxel_tracks,photon_cutoff_eV,nextflight_rng,
            work.cross_sections)
        for segment in segments
            segment.region==0 && continue
            region=segment.region;description=geometry.regions[region]
            material=materials[description.material]
            distance=segment.end_m-segment.start_m
            if particle.primary && !primary_hit
                primary_hit=true
                if receiver_count>0
                    entrance=add3(particle.position,mul3(particle.direction,segment.start_m))
                    receiver=primary_receiver(entrance,region,particle.direction)
                    receiver isa Integer && 1<=receiver<=receiver_count ||
                        throw(ArgumentError("first material entrance is not covered by a receiver"))
                    primary_incidence[receiver]+=1
                end
            end
            # A photon below the table support is local at its first material
            # interface, not at an arbitrary vacuum point.
            if particle.kind==:photon && E<photon_cutoff_eV
                point=add3(particle.position,mul3(particle.direction,(segment.start_m+segment.end_m)/2))
                deposit(region,point,E,true);global_values[14]+=E
                hit_region=-1;break
            end
            cross=transport_cross_sections!(work.cross_sections[(material.name,particle.kind)],material,particle.kind,E,quantiles)
            travelled=cross.total>0 ? min(distance,optical/cross.total) : distance
            for (i,j) in enumerate(local_parameter_indices[material.name])
                score[j]-=travelled*cross.direction[i]
            end
            if particle.kind==:neutron
                regional[4,region]+=travelled
                E>1e5 && (regional[3,region]+=travelled)
                if E>1e5 && voxel_tracks!==nothing && travelled>0
                    start=add3(particle.position,mul3(particle.direction,segment.start_m))
                    portions=voxel_tracks(start,particle.direction,travelled,region)
                    all(p->first(p) isa Integer && first(p)>=0 && isfinite(last(p)) && last(p)>=0,portions) &&
                        isapprox(sum(last,portions;init=0.),travelled;rtol=1e-12,atol=0) ||
                        throw(ArgumentError("spatial path bins must include all travelled length, with bin 0 for exclusions"))
                    for (cell,length_m) in portions
                        cell>0 && (fast_voxel[cell]=get(fast_voxel,cell,0.)+length_m)
                    end
                end
                for (i,kernel) in enumerate(material.neutrons)
                    factor=travelled*material.number_density_m3[i]*1e-28
                    if tbr_scores!==nothing
                        for block in tbr_scores
                            block.isotope==kernel.name || continue
                            # A lump in MF33 represents one common fractional
                            # perturbation of all member partials, not an
                            # extra physical reaction (e.g. Li7 MT853).
                            xs=0.
                            for mt in block.members
                                j=findfirst(==(mt),kernel.mt)
                                j===nothing || (xs+=cross.partials[i][j])
                            end
                            iszero(xs) && continue
                            group=searchsortedlast(block.edges,E)
                            E==last(block.edges) && (group-=1)
                            if !(1<=group<=length(block.score))
                                block.uncovered[]-=factor*xs
                                block.outside_tracks[]+=1
                                continue
                            end
                            # Derivative of the log flight survival probability
                            # w.r.t. a fractional partial cross section.
                            block.score[group]-=factor*xs
                        end
                    end
                    damage=supported_xs(kernel.damage,E)*0.8/(2material.displacement_threshold_eV[i])
                    regional[5,region]+=factor*damage
                    for (j,p) in enumerate(local_parameter_indices[material.name])
                        row=length(global_values)+length(TRANSPORT_REGION_OBSERVABLES)*(region-1)+5
                        direct_derivatives[row,p]+=travelled*material.number_density_directions[i,j]*1e-28*damage
                    end
                    for (mt,row) in ((205,6),(206,7),(207,7),(203,8),(204,8))
                        if haskey(kernel.production,mt)
                            production=supported_xs(kernel.production[mt],E)
                            regional[row,region]+=factor*production
                            for (j,p) in enumerate(local_parameter_indices[material.name])
                                index=length(global_values)+length(TRANSPORT_REGION_OBSERVABLES)*(region-1)+row
                                direct_derivatives[index,p]+=travelled*material.number_density_directions[i,j]*1e-28*production
                            end
                        end
                    end
                end
            end
            if cross.total>0 && optical<cross.total*distance
                hit_region=region
                hit_position=add3(particle.position,mul3(particle.direction,segment.start_m+travelled))
                hit_material=material
                hit_cross=cross
                break
            end
            optical-=cross.total*distance
        end
        hit_region<0 && continue
        if iszero(hit_region)
            if particle.kind==:neutron
                global_values[5]+=E;global_values[8]+=1
                particle.primary && (global_values[21]+=1)
                particle.primary && !primary_hit && (global_values[18]+=1)
            else
                global_values[6]+=E
            end
            continue
        end
        collisions+=1;region=hit_region;material=hit_material;cross=hit_cross;position=hit_position
        isotope=nuclear_choice(cross.isotope,rng);reaction=nuclear_choice(cross.partials[isotope],rng)
        if particle.kind==:neutron
            density=material.number_density_m3[isotope]
            for (i,j) in enumerate(local_parameter_indices[material.name])
                score[j]+=material.number_density_directions[isotope,i]/density
            end
            kernel=material.neutrons[isotope];mt=kernel.mt[reaction]
            if tbr_scores!==nothing
                for block in tbr_scores
                    if block.isotope==kernel.name && mt in block.members
                        group=searchsortedlast(block.edges,E)
                        E==last(block.edges) && (group-=1)
                        if 1<=group<=length(block.score)
                            block.score[group]+=1.
                        else
                            block.uncovered[]+=1.
                        end
                    end
                end
            end
            retain_events && (event_counts[(kernel.name,mt)]=get(event_counts,(kernel.name,mt),0)+1)
            deposit(region,position,cross.heating[isotope]/cross.totals[isotope],false)
            Q=kernel.nuclear_Q_eV[reaction]
            if Q===nothing;global_values[11]+=1;else;global_values[2]+=Q;end
            stoichiometry=kernel.stoichiometry[reaction]
            if stoichiometry===nothing
                global_values[12]+=1
                regional[11,region]+=1
            else
                # Analog births, not the track-length estimator in row 6.
                # A triton born in e.g. structural vanadium is not a
                # lithium extraction stream. Preserve the global balance.
                produced=sum(p[3] for p in stoichiometry if p[1]==3&&p[2]==1;init=0)
                global_values[7]+=produced
                regional[kernel.atomic_number==3 ? 9 : 10,region]+=produced
            end
            thermal=E<400*1.380649e-23/1.602176634e-19*material.temperature_K
            thermal && mt!=2 && (global_values[26]+=1)
            cross.urr[isotope] && (global_values[17]+=1)
            global_values[10]+=1
            produced=0
            thermal_event=nothing
            if thermal && mt==2
                if kernel.free_gas===nothing || cross.urr[isotope]
                    global_values[16]+=1
                else
                    thermal_event=sample_free_gas_elastic(kernel.free_gas,E,particle.direction,material.temperature_K,rng)
                    correction=thermal_event.material_energy_transfer_eV-stationary_elastic_mean_heat(kernel.free_gas,E)
                    deposit(region,position,correction,false)
                    global_values[22]+=1;global_values[23]+=correction
                    global_values[24]+=thermal_event.endpoint_continuation_used
                    global_values[25]+=thermal_event.target_speed_tail_probability_bound
                    max_elastic_defect=max(max_elastic_defect,thermal_event.relative_energy_defect)
                    push!(bank,TransportParticle(position,thermal_event.direction,thermal_event.energy_eV,:neutron,false))
                    produced+=1
                end
            end
            for product in kernel.products[reaction]
                thermal_event!==nothing && product.particle==:neutron && continue
                yield=Float64(product.yield_function(E))::Float64
                isfinite(yield)&&yield>=0 || error("invalid nuclear secondary yield")
                integer=floor(Int,yield);count=integer+(rand(rng)<yield-integer)
                for _ in 1:count
                    sample=sample_product(product,E,rng)
                    direction=scatter_direction(particle.direction,sample.cosine,2π*rand(rng))
                    sample.energy_eV>=0 && isfinite(sample.energy_eV) || error("invalid outgoing energy")
                    push!(bank,TransportParticle(position,direction,sample.energy_eV,product.particle,false))
                    if product.particle==:neutron
                        produced+=1
                        if mt==2
                            recoil=norm3(sub3(mul3(particle.direction,sqrt(E)),mul3(direction,sqrt(sample.energy_eV))))^2/kernel.mass_ratio
                            max_elastic_defect=max(max_elastic_defect,abs(E-sample.energy_eV-recoil)/E)
                        end
                    end
                end
            end
            global_values[9]+=produced
            mt==5 && (global_values[27]+=produced-1)
            if stoichiometry!==nothing
                expected=sum(p[3] for p in stoichiometry if p[1]==1&&p[2]==0;init=0)
                if produced!=expected
                    global_values[12]+=1
                    regional[11,region]+=1
                end
            end
        else
            density=material.photon_number_density_m3[isotope]
            for (i,j) in enumerate(local_parameter_indices[material.name])
                score[j]+=material.photon_density_directions[isotope,i]/density
            end
            kernel=material.photons[isotope]
            event=sample_photon_event(kernel,E,PHOTON_INTERACTIONS[reaction],rng,work.photon_event)
            deposit(region,position,event.charged_heat_eV+event.atomic_heat_eV,true)
            global_values[15]+=event.atomic_evaluation_defect_eV
            max_primary_defect=max(max_primary_defect,abs(event.primary_energy_defect_eV)/E)
            for secondary in event.photons
                direction=scatter_direction(particle.direction,secondary.cosine,secondary.azimuth)
                push!(bank,TransportParticle(position,direction,secondary.energy_eV,:photon,false))
            end
        end
    end
    sum(view(regional,9:10,:))==global_values[7] && sum(view(regional,11,:))==global_values[12] ||
        error("regional analog tritium source partition failed")
    neutron_defect=1+global_values[9]-global_values[10]-global_values[8]-untransported_neutrons
    neutron_defect==0 || error("analog transported neutron count did not close")
    receiver_count==0 || sum(primary_incidence)+global_values[18]==1 ||
        error("primary entrance and direct escape do not account for the emitted neutron")
    analog_winding_heat=any(!iszero,values(voxel));analog_winding_fast=any(>(0),values(fast_voxel))
    (;global_values,regional,score,direct_derivatives,voxel=nextflight ? conditional_heat : voxel,
        fast_voxel=nextflight ? conditional_track : fast_voxel,analog_winding_heat,analog_winding_fast,
        collisions,event_counts,primary_incidence,
        max_primary_photon_relative_defect=max_primary_defect,max_elastic_relative_defect=max_elastic_defect,
        neutron_number_defect=neutron_defect)
end

function transport_seed(seed::Integer,history::Integer)
    0<=seed<=typemax(UInt64) && 1<=history<=typemax(UInt64) ||
        throw(ArgumentError("nonnegative 64-bit master seed and positive history index required"))
    # XOR alone aliases (master=17,history=1) with (18,2). Hash the two
    # separately encoded inputs, retaining all 256 bits in MT initialization.
    # Fixed little-endian encoding also makes the substreams portable.
    words=htol.([UInt64(seed),UInt64(history)])
    digest=sha256(reinterpret(UInt8,words))
    UInt32[sum(UInt32(digest[4j+k+1])<<(8k) for k in 0:3) for j in 0:7]
end

function transport_energy_moments(global_count,joint_count)
    (;mean=zeros(global_count+2),covariance=zeros(global_count+2,global_count+2),
        cross=zeros(joint_count,2))
end

function score_transport_energy_moments!(moments,x,regional,delta,count,global_count,scores,shift)
    copyto!(scores,1,x,1,global_count)
    scores[3]=sum(view(regional,1,:));scores[4]=sum(view(regional,2,:))
    scores[end-1]=-sum(view(scores,3:6))
    scores[end]=scores[1]+scores[2]+scores[end-1]
    @inbounds for i in eachindex(scores)
        shift[i]=scores[i]-moments.mean[i]
        moments.mean[i]+=shift[i]/count
        scores[i]-=moments.mean[i]
    end
    @inbounds for j in eachindex(scores),i in eachindex(scores)
        moments.covariance[i,j]+=shift[i]*scores[j]
    end
    @inbounds for j in 1:2,i in axes(moments.cross,1)
        moments.cross[i,j]+=delta[i]*scores[global_count+j]
    end
end

# Each key owns its score vectors. The zero-parameter case must still
# emit the same keys, including when a contribution is exactly zero.
function score_transport_voxels!(totals,squares,gradients,gradient_squares,keys_buffer,
        tally,score,cross,energy)
    empty!(keys_buffer)
    for key in keys(tally)
        push!(keys_buffer,key)
    end
    sort!(keys_buffer;alg=QuickSort)
    for key in keys_buffer
        value=tally[key]
        totals[key]=get(totals,key,0.)+value
        squares[key]=get(squares,key,0.)+value^2
        first_moment=get!(() -> zeros(length(score)),gradients,key)
        second_moment=get!(() -> zeros(length(score)),gradient_squares,key)
        @inbounds for j in eachindex(score)
            grad=value*score[j]
            first_moment[j]+=grad
            second_moment[j]+=grad^2
        end
        if cross!==nothing
            pair=get!(() -> zeros(2),cross,key)
            pair[1]+=value*energy[1]
            pair[2]+=value*energy[2]
        end
    end
end

function merge_transport_voxels!(totals,squares,gradients,gradient_squares,keys_buffer,
        tally,second,grad,grad_second,cross,batch_cross)
    empty!(keys_buffer)
    for key in keys(tally)
        push!(keys_buffer,key)
    end
    sort!(keys_buffer;alg=QuickSort)
    for key in keys_buffer
        totals[key]=get(totals,key,0.)+tally[key]
        squares[key]=get(squares,key,0.)+second[key]
        for (dest,src) in ((gradients,grad),(gradient_squares,grad_second))
            v=src[key]
            get!(() -> zeros(length(v)),dest,key) .+= v
        end
        if cross!==nothing
            get!(() -> zeros(2),cross,key) .+= batch_cross[key]
        end
    end
end

function merge_transport_energy_moments!(moments,batch,shift,count_fraction,coupling,global_count)
    summary_shift=batch.mean-moments.mean
    moments.mean .+= summary_shift .* count_fraction
    @inbounds for j in eachindex(summary_shift),i in eachindex(summary_shift)
        moments.covariance[i,j]+=batch.covariance[i,j]+(summary_shift[i]*summary_shift[j])*coupling
    end
    @inbounds for j in 1:2,i in axes(moments.cross,1)
        moments.cross[i,j]+=batch.cross[i,j]+shift[i]*summary_shift[global_count+j]*coupling
    end
end

# Specialize once per batch, outside the elementwise reduction loops.
function merge_transport_batch!(acc,result,count,ng,compact)
    (;mean,m2,derivative,derivative_m2,covariance,heat_covariance,heat_energy_cross_sum,energy_moments,delta,heat_offset)=acc
    nf=length(mean);nc=size(covariance,1);nh=size(heat_covariance,1)
    total=count+result.count;coupling=count*result.count/total
    fraction=result.count/total
    @inbounds for i in 1:nf
        delta[i]=result.mean[i]-mean[i]
        mean[i]+=delta[i]*fraction
        m2[i]+=result.m2[i]+delta[i]^2*coupling
    end
    compact && merge_transport_energy_moments!(energy_moments,result.energy_moments,delta,fraction,coupling,ng)
    @inbounds for j in 1:nc,i in 1:nc
        covariance[i,j]+=result.covariance[i,j]+(delta[i]*delta[j])*coupling
    end
    @inbounds for i in eachindex(derivative)
        change=result.derivative[i]-derivative[i]
        derivative[i]+=change*fraction
        derivative_m2[i]+=result.derivative_m2[i]+change^2*coupling
    end
    @inbounds for j in 1:nh,i in 1:nh
        heat_covariance[i,j]+=result.heat_covariance[i,j]+(delta[heat_offset+i]*delta[heat_offset+j])*coupling
    end
    heat_energy_cross_sum .+= result.heat_energy_cross_sum
    total
end

"""Fixed-batch deterministic multi-thread transport with joint uncertainty.

History seeds depend only on the master seed and history index. Batch
boundaries and reduction order are identical in serial and threaded modes.
Joint covariance, raw regional scores and score-function derivatives are
retained. Missing physics counters prevent a partial kernel being silently
promoted to a certified reactor transport calculation.

`regional_covariance=:energy_conditioning` retains the regional variances,
energy cross moments and global covariance needed for the bounded heat/escape
estimator without allocating a dense regional covariance per worker.
"""
function run_neutron_photon_transport(geometry,materials,source;histories,seed=20261202,
    threaded=true,batch_size=128,parameters=sort!(unique(vcat([m.parameters for m in values(materials)]...))),
    heat_response_weights=zeros(0,0),regional_covariance=false,spatial_covariance=false,
    primary_receiver=nothing,receiver_count=0,winding_nextflight_regions=Int[],
    check_deadline=()->nothing,blanket_regions=(),kwargs...)
    histories>=2 && batch_size>=1 || throw(ArgumentError("at least two neutron histories required"))
    all(r->haskey(materials,r.material),geometry.regions) || throw(ArgumentError("geometry material missing"))
    all(k==v.name for (k,v) in materials) || throw(ArgumentError("material identity mismatch"))
    blanket=collect(Int,blanket_regions)
    allunique(blanket) && all(i->i in eachindex(geometry.regions),blanket) ||
        throw(ArgumentError("invalid blanket partition"))
    ng=length(TRANSPORT_GLOBAL_OBSERVABLES);nr=length(TRANSPORT_REGION_OBSERVABLES)*length(geometry.regions)
    all(isfinite,heat_response_weights) || throw(ArgumentError("nonfinite heat response weights"))
    nh=size(heat_response_weights,1);heat_offset=ng+nr+receiver_count
    nextflight=!isempty(winding_nextflight_regions)
    !nextflight || (isempty(parameters) && nh==0 && !spatial_covariance) ||
        throw(ArgumentError("next-flight winding scoring does not provide response derivatives or spatial conditioning"))
    nf=heat_offset+nh;np=length(parameters)
    regional_covariance in (false,true,:energy_conditioning) || throw(ArgumentError("unknown regional covariance mode"))
    dense=regional_covariance===true
    compact=regional_covariance===:energy_conditioning
    nc=dense ? ng+nr : ng
    batches=cld(histories,batch_size)
    function process_batch(batch)
        local count=0;local mean=zeros(nf);local m2=zeros(nf)
        local derivative=zeros(ng+nr,np);local derivative_m2=zeros(ng+nr,np)
        local heat_covariance=zeros(nh,nh)
        batch_energy_moments=compact ? transport_energy_moments(ng,ng+nr) : nothing
        local heat_energy_cross_sum=zeros(nh,2)
        local voxel_energy_cross_sum=Dict{Int,Vector{Float64}}()
        voxel_sum=Dict{Int,Float64}();voxel_square=Dict{Int,Float64}();events=Dict{Tuple{String,Int},Int}()
        fast_voxel_sum=Dict{Int,Float64}();fast_voxel_square=Dict{Int,Float64}()
        voxel_gradient_sum=Dict{Int,Vector{Float64}}();voxel_gradient_square=Dict{Int,Vector{Float64}}()
        fast_voxel_gradient_sum=Dict{Int,Vector{Float64}}();fast_voxel_gradient_square=Dict{Int,Vector{Float64}}()
        photons=elastic=0.;collisions=0;analog_heat_histories=analog_fast_histories=0
        nextflight_rng=nextflight ? MersenneTwister(transport_seed(UInt64(seed)⊻0xdb79a12b307624c3,batch)) : nothing
        history_ids=(batch-1)*batch_size+1:min(batch*batch_size,histories)
        before_mean=Matrix{Float64}(undef,nc,length(history_ids))
        after_mean=similar(before_mean)
        rng=MersenneTwister(0)
        workspace=MCThreadWorkspace(geometry,materials,parameters,receiver_count)
        local x=Vector{Float64}(undef,nf)
        local delta=similar(x)
        local sorted_keys=Int[]
        local scores=Vector{Float64}(undef,ng+2)
        local shift=similar(scores)
        for id in history_ids
            Random.seed!(rng,transport_seed(seed,id))
            result=transport_history(geometry,materials,source,rng;parameters,primary_receiver,receiver_count,
                winding_nextflight_regions,nextflight_rng,workspace,kwargs...)
            analog_heat_histories+=result.analog_winding_heat;analog_fast_histories+=result.analog_winding_fast
            count+=1
            # Sum inside each history so that the covariance with other
            # regions and with heat is retained, including multiple births.
            result.global_values[28]=sum((result.regional[9,i] for i in blanket);init=0.)
            copyto!(x,1,result.global_values,1,ng)
            copyto!(x,ng+1,result.regional,1,nr)
            copyto!(x,ng+nr+1,result.primary_incidence,1,receiver_count)
            if nh>0
                fill!(view(x,heat_offset+1:nf),0.)
                for (cell,value) in result.voxel
                    1<=cell<=size(heat_response_weights,2) || throw(DimensionMismatch("heat response voxel"))
                    @inbounds for j in 1:nh
                        x[heat_offset+j]+=heat_response_weights[j,cell]*value
                    end
                end
            end
            local output_energy=-sum(view(result.global_values,3:6))
            local energy_pair=(output_energy,sum(view(result.global_values,1:2))+output_energy)
            @inbounds for j in 1:2,i in 1:nh
                heat_energy_cross_sum[i,j]+=x[heat_offset+i]*energy_pair[j]
            end
            # Welford order and the BLAS batch cross-product are unchanged.
            @inbounds for i in 1:nf
                delta[i]=x[i]-mean[i]
                mean[i]+=delta[i]/count
                m2[i]+=delta[i]*(x[i]-mean[i])
            end
            compact && score_transport_energy_moments!(batch_energy_moments,x,result.regional,delta,count,ng,scores,shift)
            @inbounds for i in 1:nc
                before_mean[i,count]=delta[i]
                after_mean[i,count]=x[i]-mean[i]
            end
            @inbounds for j in 1:nh,i in 1:nh
                heat_covariance[i,j]+=delta[heat_offset+i]*(x[heat_offset+j]-mean[heat_offset+j])
            end
            @inbounds for j in 1:np,i in 1:ng+nr
                sample=x[i]*result.score[j]+result.direct_derivatives[i,j]
                local change=sample-derivative[i,j]
                derivative[i,j]+=change/count
                derivative_m2[i,j]+=change*(sample-derivative[i,j])
            end
            score_transport_voxels!(voxel_sum,voxel_square,voxel_gradient_sum,voxel_gradient_square,
                sorted_keys,result.voxel,result.score,spatial_covariance ? voxel_energy_cross_sum : nothing,energy_pair)
            score_transport_voxels!(fast_voxel_sum,fast_voxel_square,fast_voxel_gradient_sum,fast_voxel_gradient_square,
                sorted_keys,result.fast_voxel,result.score,nothing,energy_pair)
            for (key,value) in result.event_counts;events[key]=get(events,key,0)+value;end
            photons=max(photons,result.max_primary_photon_relative_defect)
            elastic=max(elastic,result.max_elastic_relative_defect);collisions+=result.collisions
        end
        local covariance=before_mean*after_mean'
        (;count,mean,m2,covariance,derivative,derivative_m2,heat_covariance,energy_moments=batch_energy_moments,
            heat_energy_cross_sum,voxel_energy_cross_sum,voxel_sum,voxel_square,
            fast_voxel_sum,fast_voxel_square,voxel_gradient_sum,voxel_gradient_square,
            fast_voxel_gradient_sum,fast_voxel_gradient_square,events,photons,elastic,collisions,
            analog_heat_histories,analog_fast_histories)
    end
    count=0;mean=zeros(nf);m2=zeros(nf);covariance=zeros(nc,nc)
    energy_moments=compact ? transport_energy_moments(ng,ng+nr) : nothing
    derivative=zeros(ng+nr,np);derivative_m2=zeros(ng+nr,np);heat_covariance=zeros(nh,nh)
    heat_energy_cross_sum=zeros(nh,2);voxel_energy_cross_sum=Dict{Int,Vector{Float64}}()
    voxels=Dict{Int,Float64}();voxel_squares=Dict{Int,Float64}();event_counts=Dict{Tuple{String,Int},Int}()
    fast_voxels=Dict{Int,Float64}();fast_voxel_squares=Dict{Int,Float64}()
    voxel_gradients=Dict{Int,Vector{Float64}}();voxel_gradient_squares=Dict{Int,Vector{Float64}}()
    fast_voxel_gradients=Dict{Int,Vector{Float64}}();fast_voxel_gradient_squares=Dict{Int,Vector{Float64}}()
    total_collisions=0;total_analog_heat=0;total_analog_fast=0;max_photon_defect=0.;max_elastic_defect=0.
    # Queue a second wave for small covariance blocks to absorb variable
    # flight lengths. Keep dense memory bounded and reduce in batch order.
    workers=threaded ? Threads.nthreads() : 1
    slots=min(batches,workers>1 && compact && nh==0 ? 2workers : workers)
    results=Vector{Any}(undef,slots)
    delta=similar(mean)
    sorted_keys=Int[]
    acc=(;mean,m2,derivative,derivative_m2,covariance,heat_covariance,heat_energy_cross_sum,energy_moments,delta,heat_offset)
    for group in Iterators.partition(1:batches,slots)
        check_deadline()
        if threaded && length(group)>1
            @sync for slot in eachindex(group)
                Threads.@spawn results[slot]=process_batch(group[slot])
            end
        else
            results[1]=process_batch(only(group))
        end
        check_deadline()
        for slot in eachindex(group)
            result=results[slot]
            results[slot]=nothing
            total=merge_transport_batch!(acc,result,count,ng,compact)
            count=total
            merge_transport_voxels!(voxels,voxel_squares,voxel_gradients,voxel_gradient_squares,sorted_keys,
                result.voxel_sum,result.voxel_square,result.voxel_gradient_sum,result.voxel_gradient_square,
                spatial_covariance ? voxel_energy_cross_sum : nothing,result.voxel_energy_cross_sum)
            merge_transport_voxels!(fast_voxels,fast_voxel_squares,fast_voxel_gradients,fast_voxel_gradient_squares,sorted_keys,
                result.fast_voxel_sum,result.fast_voxel_square,result.fast_voxel_gradient_sum,
                result.fast_voxel_gradient_square,nothing,nothing)
            for (key,value) in result.events;event_counts[key]=get(event_counts,key,0)+value;end
            total_collisions+=result.collisions
            total_analog_heat+=result.analog_heat_histories
            total_analog_fast+=result.analog_fast_histories
            max_photon_defect=max(max_photon_defect,result.photons)
            max_elastic_defect=max(max_elastic_defect,result.elastic)
        end
    end
    standard_error=sqrt.(max.(m2,0.)./(count*(count-1)))
    covariance ./=count*(count-1);heat_covariance ./=count*(count-1)
    if compact
        energy_moments.covariance ./=count*(count-1)
        energy_moments.cross ./=count*(count-1)
    end
    derivative_standard_error=sqrt.(max.(derivative_m2,0.)./(count*(count-1)))
    output_energy=-sum(mean[3:6]);energy_pair_mean=[output_energy,sum(mean[1:2])+output_energy]
    heat_energy_cross_covariance=(heat_energy_cross_sum-count*mean[heat_offset+1:end]*energy_pair_mean')/(count*(count-1))
    voxel_energy_cross_covariance=spatial_covariance ?
        Dict(k=>(cross-voxels[k]*energy_pair_mean)/(count*(count-1)) for (k,cross) in voxel_energy_cross_sum) : nothing
    energy_vector=zeros(nc);energy_vector[[1,2]].=1.;energy_vector[[3,4,5,6,13,20]].=-1.
    defect=dot(energy_vector,mean[1:nc]);sigma=sqrt(max(0.,dot(energy_vector,covariance*energy_vector)))
    limitations=String[]
    for (index,message) in ((11,"aggregate nuclear Q is missing"),(12,"exclusive nuclear stoichiometry is incomplete"),
        (13,"neutron energy below evaluated support"),(14,"local sub-cutoff photon deposition requires range bounds"),
        (16,"low-energy elastic target motion unavailable for a missing zero-K or correlated URR kernel"),
        (17,"URR heat/scattering are sampled; NRT and gas-production responses still use smooth tables"),
        (22,"elastic thermal motion uses free atoms; material-bound S(alpha,beta) scattering remains unquantified"),
        (24,"thermal elastic kernel used explicit constant endpoint continuation below/above its zero-K table"),
        (26,"nonelastic thermal target kinematics remain unresolved"),
        (19,"history collision limit reached"))
        mean[index]!=0 && push!(limitations,message)
    end
    mean[15]!=0 && push!(limitations,"evaluated atomic-relaxation energy defects are present")
    push!(limitations,"charged-particle ranges and electron bremsstrahlung require a bound")
    (;histories=count,seed,batch_size,blanket_regions=blanket,global_observables=TRANSPORT_GLOBAL_OBSERVABLES,
        transport_geometry_sha256=transport_geometry_digest(geometry),
        regional_observables=TRANSPORT_REGION_OBSERVABLES,mean=mean[1:ng],standard_error=standard_error[1:ng],
        covariance_of_mean=covariance[1:ng,1:ng],regional_covariance_of_mean=dense ? covariance : nothing,
        energy_conditioning_moments=energy_moments,
        regional_mean=reshape(mean[ng+1:ng+nr],length(TRANSPORT_REGION_OBSERVABLES),:),
        regional_standard_error=reshape(standard_error[ng+1:ng+nr],length(TRANSPORT_REGION_OBSERVABLES),:),
        parameters,score_derivatives=derivative,score_derivative_standard_error=derivative_standard_error,
        primary_incidence_per_source=mean[ng+nr+1:heat_offset],
        primary_incidence_standard_error=standard_error[ng+nr+1:heat_offset],
        heat_response_mean_eV=mean[heat_offset+1:end],heat_response_standard_error_eV=standard_error[heat_offset+1:end],
        heat_response_covariance_of_mean=heat_covariance,
        heat_response_energy_cross_covariance=heat_energy_cross_covariance,
        voxel_energy_cross_covariance,energy_cross_observables=(:negative_output_energy_eV,:raw_energy_defect_eV),
        voxel_heat_eV_per_source=Dict(k=>v/count for (k,v) in voxels),
        voxel_heat_standard_error_eV=Dict(k=>sqrt(max(0.,voxel_squares[k]-v^2/count)/(count*(count-1))) for (k,v) in voxels),
        voxel_fast_track_m_per_source=Dict(k=>v/count for (k,v) in fast_voxels),
        voxel_fast_track_standard_error_m=Dict(k=>sqrt(max(0.,fast_voxel_squares[k]-v^2/count)/(count*(count-1))) for (k,v) in fast_voxels),
        voxel_heat_score_derivatives=Dict(k=>v/count for (k,v) in voxel_gradients),
        voxel_heat_score_derivative_standard_error=Dict(k=>sqrt.(max.(0.,voxel_gradient_squares[k]-v.^2/count)/(count*(count-1))) for (k,v) in voxel_gradients),
        voxel_fast_track_score_derivatives=Dict(k=>v/count for (k,v) in fast_voxel_gradients),
        voxel_fast_track_score_derivative_standard_error=Dict(k=>sqrt.(max.(0.,fast_voxel_gradient_squares[k]-v.^2/count)/(count*(count-1))) for (k,v) in fast_voxel_gradients),
        event_counts,event_counts_retained=get(kwargs,:retain_events,false),collisions=total_collisions,
        winding_estimator=nextflight ? "conditional_next_flight" : "analog",
        analog_winding_heat_histories=total_analog_heat,
        analog_winding_fast_histories=total_analog_fast,
        known_energy_mean_defect_eV=defect,known_energy_standard_error_eV=sigma,
        nuclear_Q_complete=mean[11]==0,energy_statistical_test_available=mean[11]==0&&mean[19]==0,
        primary_photon_relative_defect=max_photon_defect,
        elastic_relative_defect=max_elastic_defect,limitations,
        random_stream_scheme="SHA256(master_u64_le,history_u64_le)-Julia1.10-MersenneTwister",
        neutron_count_defect=0.,whole_gamma1_validated=false,l5_full_all_physics_pillars_closed=false,
        full_physics_verified_net_gain=false,numerical_floor_injection_J=0.)
end
