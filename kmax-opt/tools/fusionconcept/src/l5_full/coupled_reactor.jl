# Keep per-queue closure types out of the large transport and wall kernels.
# Only stage checkpoints pay for dynamic dispatch, never a particle or element.
struct ReactorCheckpoint
    callback::Any
end
(c::ReactorCheckpoint)()=c.callback()
(c::ReactorCheckpoint)(name)=c.callback(name)
reactor_primary_region(point,region,direction)=region

"""Volumes of the actual nested emission meshes, without analytic-volume rescaling."""
function reactor_source_volumes(assembly)
    N=Neutronics
    N.transport_geometry_digest(assembly.geometry)==assembly.geometry_sha256 ||
        throw(ArgumentError("reactor assembly digest does not match its current geometry"))
    volumes=[assembly.geometry.solids[r.outer].volume_m3-
        (r.inner==0 ? 0. : assembly.geometry.solids[r.inner].volume_m3) for r in assembly.source_shells]
    !isempty(volumes) && all(x->isfinite(x)&&x>0,volumes) ||
        throw(ArgumentError("positive nested source volumes required"))
    volumes
end

# Seed the orbit calculation before the burn, using the same actual shell
# volumes, D-T charge inventory and energy quadrature as the FP solver.
function orbit_source_weights(burn,levels,volumes,fuel)
    inventory=get(burn,:original_inventory,nothing)
    (inventory===nothing || inventory.status!="computed" || inventory.cold_fuel.status!="computed" ||
        get(levels,:auxiliary_heater,nothing)===nothing) && return volumes
    n=levels.burn_energy_cells
    angles=something(get(levels,:collision_angle_nodes,nothing),max(16,n÷2))
    grid=Edge.burn_grid(n;angles,fuel)
    seed=project_shell_burn_population(inventory,grid,sum(volumes);zone_volumes=volumes)
    state=get(seed,:shell_state,nothing)
    state===nothing && return volumes
    [r.neutron_s for r in Edge.shell_reaction_sources(grid,state.populations,volumes)]
end

"""Bind each emitting region to the same timed burn steps and shell ordering."""
function burn_shell_neutron_moments(w,volumes=nothing)
    rates=get(w,:shell_neutron_rates_s,nothing)
    rows=get(w,:step_observations,())
    if rates===nothing
        !get(w,:spatial_emissivity_resolved,false) && !any(r->hasproperty(r,:shell_observations),rows) ||
            throw(ArgumentError("spatial neutron rates missing"))
        return nothing
    end
    n=length(rates)
    n>0 && length(rows)==length(w.source_bins)>0 || throw(ArgumentError("missing spatial neutron history"))
    volumes===nothing && (volumes=[s.volume_m3 for s in first(rows).shell_observations])
    length(volumes)==n && all(x->isfinite(x)&&x>0,volumes) || throw(ArgumentError("invalid source volumes"))
    same(a,b)=isfinite(a)&&isfinite(b)&&isapprox(a,b;rtol=1e-12,atol=0.)
    dt=w.integration_step_s
    ev=FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
    count=zeros(n);energy=zeros(n)
    dt>0 && same(length(rows)*dt,w.duration_s) && same(w.time_start_s+w.duration_s,w.time_end_s) ||
        throw(ArgumentError("invalid neutron measurement duration"))
    for (j,r) in pairs(rows)
        b=w.source_bins[j];shells=r.shell_observations
        length(shells)==n && same(r.time_start_s,w.time_start_s+(j-1)*dt) &&
            same(r.time_end_s,w.time_start_s+j*dt) && same(b.time_start_s,r.time_start_s) &&
            same(b.time_end_s,r.time_end_s) && same(b.neutron_rate_s*dt,b.neutron_count) &&
            same(b.mean_neutron_energy_eV*b.neutron_count*ev,b.neutron_energy_J) &&
            same(sum(x.neutron_count for x in shells),b.neutron_count) &&
            same(sum(x.neutron_energy_J for x in shells),b.neutron_energy_J) ||
            throw(ArgumentError("neutron step clock or shell sum mismatch"))
        for (i,s) in pairs(shells)
            s.shell==i && same(s.volume_m3,volumes[i]) && isfinite(s.neutron_count) && s.neutron_count>=0 &&
                isfinite(s.neutron_energy_J) && s.neutron_energy_J>=0 && iszero(s.neutron_count)==iszero(s.neutron_energy_J) ||
                throw(ArgumentError("invalid neutron shell, volume, count or energy"))
            count[i]+=s.neutron_count
            energy[i]+=s.neutron_energy_J
        end
    end
    all(same.(count,rates.*w.duration_s)) && same(sum(rates),w.source_rate_s) &&
        same(sum(energy),w.neutron_power_W*w.duration_s) &&
        same(sum(energy),sum(count)*ev*w.mean_neutron_energy_eV) ||
        throw(ArgumentError("neutron source rates or powers differ from the timed shell ledger"))
    all(>(0),count) || throw(DomainError(findall(iszero,count),"unmeasured neutron energy in inactive source shell"))
    means=energy./count./ev
    deviations=[[iszero(s.neutron_count) ? "no_emission" :
        s.neutron_energy_J/(s.neutron_count*ev*means[i])-1 for (i,s) in pairs(r.shell_observations)] for r in rows]
    (;energies_eV=means,rates_s=collect(rates),step_relative_deviations=deviations)
end

# Group rates here are contributions to the window mean. Preserve
# instantaneous rates for the phase-resolved plant and nomination.
function shell_neutron_groups(s)
    groups=get(s,:neutron_spectrum,nothing)
    groups===nothing && return iszero(s.neutron_count) ? () : ((;group=1,s.neutron_count,s.neutron_energy_J),)
    issorted([g.group for g in groups];lt=isless) && allunique(g.group for g in groups) &&
        all(g->g.group>=1 && g.neutron_count>0 && g.neutron_energy_J>0,groups) &&
        isapprox(sum((g.neutron_count for g in groups);init=0.),s.neutron_count;rtol=1e-12) &&
        isapprox(sum((g.neutron_energy_J for g in groups);init=0.),s.neutron_energy_J;rtol=1e-12) ||
        throw(ArgumentError("energy groups differ from measured shell births"))
    groups
end

# A stationary linear transport operator can be sampled once at each
# endpoint of a group's measured energy range. The two barycentric
# weights reproduce both births and birth energy without extrapolation.
function neutron_basis_plan(w,rates,histories)
    histories isa Integer && histories>=2 || throw(ArgumentError("invalid shell history budget"))
    ev=FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
    groups=Dict{Tuple{Int,Int},Vector{NamedTuple}}()
    for (j,row) in pairs(w.step_observations), (i,s) in pairs(row.shell_observations), z in shell_neutron_groups(s)
        energy=z.neutron_energy_J/(z.neutron_count*ev)
        isfinite(energy) && energy>0 && i==s.shell || throw(ArgumentError("invalid neutron birth"))
        push!(get!(groups,(i,z.group),NamedTuple[]),(;step=j,energy,count=z.neutron_count))
    end
    nodes=NamedTuple[]
    coefficients=Dict{Tuple{Int,Int,Int},Vector{Pair{Int,Float64}}}()
    for ((i,g),points) in sort!(collect(groups);by=first)
        lo,hi=extrema(x.energy for x in points)
        for energy in unique([lo,hi])
            births=0.
            for p in points
                weight=hi==lo ? 1. : (energy==hi ? (p.energy-lo)/(hi-lo) : (hi-p.energy)/(hi-lo))
                iszero(weight) && continue
                0<weight<=1 || throw(ArgumentError("extrapolated neutron response"))
                push!(get!(coefficients,(p.step,i,g),Pair{Int,Float64}[]),length(nodes)+1=>weight)
                births+=weight*p.count
            end
            rate=births/w.duration_s
            # Round up in every stratum. Each shell receives at least
            # the declared histories, including rare nonempty groups.
            n=max(2,ceil(Int,histories*(rate/rates[i])))
            push!(nodes,(;shell=i,group=g,energy,rate,histories=n,relative_span=(hi-lo)/lo))
        end
    end
    for (i,rate) in pairs(rates)
        active=filter(x->x.shell==i,nodes)
        !isempty(active) && isapprox(sum(x.rate for x in active),rate;rtol=1e-12) &&
            sum(x.histories for x in active)>=histories || throw(ArgumentError("incomplete shell exposure"))
    end
    (;nodes,coefficients)
end

# Preserve the physical targets of analog births before conditioning
# energy or merging neutron groups. An inclusive reaction is an event
# with unresolved products, not a measured zero yield.
function reactor_tritium_origins(assembly,r)
    regions=assembly.geometry.regions
    r.transport_geometry_sha256==assembly.geometry_sha256 &&
        length(regions)==length(assembly.region_roles)==size(r.regional_mean,2) &&
        size(r.regional_mean)==size(r.regional_standard_error) ||
        throw(ArgumentError("tritium origin geometry mismatch"))
    idx=map((:tritons_from_lithium,:tritons_from_other_targets,:unresolved_product_events)) do k
        only(findall(==(k),r.regional_observables))
    end
    rows=map(eachindex(regions)) do i
        region=regions[i]
        m=[r.regional_mean[k,i] for k in idx]
        e=[r.regional_standard_error[k,i] for k in idx]
        all(x->isfinite(x) && x>=0,(m...,e...)) || throw(ArgumentError("invalid tritium event count"))
        (;region=i,name=string(region.name),material=string(region.material),role=string(assembly.region_roles[i]),
            lithium=m[1],other=m[2],unresolved=m[3],standard_errors=e)
    end
    blanket=findall(==(:blanket),assembly.region_roles)
    r.blanket_regions==blanket || throw(ArgumentError("breeder tally does not match the installed blanket"))
    k=only(findall(==(:blanket_lithium_tritons),r.global_observables))
    in_blanket=sum((rows[i].lithium for i in blanket);init=0.)
    isapprox(in_blanket,r.mean[k];rtol=1e-12,atol=0) || throw(ArgumentError("blanket source mismatch"))
    lithium=sum(q.lithium for q in rows)
    other=sum(q.other for q in rows)
    unresolved=sum(q.unresolved for q in rows)
    isapprox(lithium+other,r.mean[7];rtol=1e-12,atol=0) &&
        isapprox(unresolved,r.mean[12];rtol=1e-12,atol=0) ||
        throw(ArgumentError("tritium source differs from reaction tallies"))
    (;geometry_sha256=assembly.geometry_sha256,r.histories,r.seed,lithium,other,unresolved,rows,
        blanket_lithium=r.mean[k],blanket_standard_error=r.standard_error[k],
        outside_lithium=sum((q.lithium for q in rows if q.role != "blanket");init=0.),
        order=["lithium","other","unresolved"],scope="Analog products and unresolved events per source, before extraction")
end

function reactor_breeding_response(assembly,raw,transports,rates)
    length(transports)==length(rates)>0 && all(x->isfinite(x)&&x>0,rates) ||
        throw(ArgumentError("missing neutron columns"))
    !isempty(raw) && allunique(r.seed for r in raw) ||
        throw(ArgumentError("independent source histories required for breeding uncertainty"))
    origins=[merge(reactor_tritium_origins(assembly,r),
        (;r.source_shell,r.source_group,r.source_rate_s,r.source_energy_eV)) for r in raw]
    observable=:blanket_lithium_tritons
    fuel_index=only(findall(==(observable),first(transports).global_observables))
    shells=Float64[]
    shell_errors=Float64[]
    all(q->q.source_shell in eachindex(rates) && q.source_rate_s>0,origins) ||
        throw(ArgumentError("invalid breeding basis source"))
    for (i,r) in pairs(transports)
        selected=filter(q->q.source_shell==i,origins)
        rate=rates[i]
        yield=sum(q.source_rate_s*q.blanket_lithium for q in selected)/rate
        se=sqrt(sum((q.source_rate_s*q.blanket_standard_error)^2 for q in selected))/rate
        r.transport_geometry_sha256==assembly.geometry_sha256 &&
            r.global_observables[fuel_index]==observable &&
            isapprox(sum(q.source_rate_s for q in selected),rate;rtol=1e-12) &&
            isapprox(yield,r.mean[fuel_index];rtol=1e-12) &&
            isapprox(se,r.standard_error[fuel_index];rtol=1e-12) &&
            0<=yield<=r.mean[7]+1e-12*abs(r.mean[7]) ||
            throw(ArgumentError("blanket tritium response differs from source history"))
        push!(shells,r.mean[fuel_index])
        push!(shell_errors,r.standard_error[fuel_index])
    end
    weights=rates/sum(rates)
    TBR=dot(weights,shells)
    TBR_error=norm(weights.*shell_errors)
    total=sum(weights[i]*r.mean[7] for (i,r) in pairs(transports))
    partition=Dict("observable"=>String(observable),
        "regions"=>findall(==(:blanket),assembly.region_roles),
        "materials"=>[string(r.material) for r in assembly.geometry.regions])
    source=(;nuclear_TBR=total,blanket_lithium_TBR=TBR,uncredited_atoms_s=(total-TBR)*sum(rates),
        unresolved_events_s=sum(q.unresolved*q.source_rate_s for q in origins),
        scope="Known births in blanket lithium before extraction. Other products receive no fuel credit. Unresolved events are not zero yields.")
    (;TBR,TBR_error,origins,source,partition,observable,fuel_index,shells,shell_errors)
end

function timed_neutron_sources(assembly,plan)
    map(plan.nodes) do node
        source=Neutronics.VolumeNeutronSource(assembly.geometry,[assembly.source_shells[node.shell]],
            reshape([node.rate],1,1),[node.energy])
        (;node...,source)
    end
end

function timed_neutron_response(w,samples,rates,plan)
    response=[Vector{Any}(nothing,length(rates)) for _ in w.step_observations]
    records=NamedTuple[]
    length(samples)==length(plan.nodes) && allunique(r.seed for r in samples) ||
        throw(ArgumentError("missing or dependent transport basis"))
    for (r,node) in zip(samples,plan.nodes)
        r.raw.source_shell==node.shell && r.raw.source_group==node.group &&
            r.histories==node.histories && isapprox(r.raw.source_rate_s,node.rate;rtol=1e-12) &&
            isapprox(r.mean[1],node.energy;rtol=1e-12) || throw(ArgumentError("transport basis mismatch"))
    end
    # Reconstruct instantaneous responses. The window average below is
    # built from independent nodes, never from correlated time samples.
    fuel_index=only(findall(==(:blanket_lithium_tritons),first(samples).global_observables))
    function response_at(ix,weights,rate)
        Neutronics.timed_transport_column(samples[ix],rate;weights)
    end
    # Each time slice reads the same immutable basis. Keep the original
    # chronological, shell and group addition order when verifying exposure.
    slices=Plant.independent_plant_map(eachindex(w.step_observations)) do j
        row=w.step_observations[j]
        step_records=NamedTuple[]
        contributions=Tuple{Vector{Int},Vector{Float64}}[]
        for (i,s) in pairs(row.shell_observations)
            indices=Int[]
            fractions=Float64[]
            for z in shell_neutron_groups(s)
                terms=plan.coefficients[(j,i,z.group)]
                ix=first.(terms)
                weights=last.(terms)
                group_rate=z.neutron_count/w.integration_step_s
                r=response_at(ix,weights,group_rate)
                e=FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
                isapprox(r.mean[1]*z.neutron_count*e,z.neutron_energy_J;rtol=1e-12) ||
                    throw(ArgumentError("basis does not preserve measured neutron energy"))
                append!(indices,ix)
                append!(fractions,weights.*(z.neutron_count/s.neutron_count))
                push!(contributions,(ix,weights.*(z.neutron_count/w.duration_s)))
                basis=map(terms) do (k,weight)
                    b=samples[k]
                    (;weight,b.seed,b.histories,energy_eV=b.mean[1],tritons_per_birth=b.mean[7],
                        blanket_lithium_per_birth=b.mean[fuel_index],blanket_sampling_error=b.standard_error[fuel_index],
                        sampling_error=b.standard_error[7],heat_eV=sum(b.mean[3:4]),nuclear_Q_eV=b.mean[2],
                        escape_eV=sum(b.mean[5:6]),heat_variance_eV2=sum(b.covariance_of_mean[3:4,3:4]))
                end
                push!(step_records,(;step=j,shell=i,z.group,row.time_start_s,row.time_end_s,z.neutron_count,z.neutron_energy_J,
                    source_energy_eV=r.mean[1],source_rate_s=group_rate,basis,
                    nuclear_Q_eV=r.mean[2],heat_eV=sum(r.mean[3:4]),escape_eV=sum(r.mean[5:6]),
                    tritons_per_birth=r.mean[7],sampling_error=r.standard_error[7],r.histories,
                    blanket_lithium_per_birth=r.mean[fuel_index],blanket_sampling_error=r.standard_error[fuel_index],
                    heat_variance_eV2=sum(r.covariance_of_mean[3:4,3:4])))
            end
            if !isempty(indices)
                response[j][i]=response_at(indices,fractions,s.neutron_count/w.integration_step_s)
            end
        end
        (;step_records,contributions)
    end
    used=zeros(length(samples))
    for slice in slices
        append!(records,slice.step_records)
        for (ix,adds) in slice.contributions
            used[ix].+=adds
        end
    end
    all(isapprox(used[i],z.rate;rtol=1e-12) for (i,z) in pairs(plan.nodes)) ||
        throw(ArgumentError("basis weights differ from actual births"))
    columns=[Neutronics.timed_transport_column(filter(r->r.raw.source_shell==i,samples),rate)
        for (i,rate) in pairs(rates)]
    summary=[(;shell=i,rate_s=rates[i],energy_eV=r.mean[1],tritons_per_birth=r.mean[7],
        sampling_error=r.standard_error[7],blanket_lithium_per_birth=r.mean[fuel_index],
        blanket_sampling_error=r.standard_error[fuel_index],heat_eV=sum(r.mean[3:4]),nuclear_Q_eV=r.mean[2],
        escape_eV=sum(r.mean[5:6]),histories=r.histories,heat_variance_eV2=sum(r.covariance_of_mean[3:4,3:4]),
        maximum_relative_energy_span=maximum(p.relative_span for p in plan.nodes if p.shell==i)) for (i,r) in pairs(columns)]
    (;columns,response,records,summary)
end

function burn_source_declaration(w,moments)
    d=Dict{String,Any}("mean_neutron_energy_eV"=>w.mean_neutron_energy_eV,
        "source_rate_s"=>w.source_rate_s,"duration_s"=>w.duration_s)
    if moments!==nothing
        d["shell_neutron_energies_eV"]=moments.energies_eV
        d["shell_neutron_rates_s"]=moments.rates_s
    end
    d
end


"""Bind the measured burn to the actual emitting mesh volumes.

The source energy preserves the measured neutron power exactly. It is the
emitting shell's time-mean neutron energy, not a resolved Doppler/reaction-product spectrum.
A lumped diagnostic alone uses spatially uniform emissivity.
"""
function burn_neutron_sources(assembly,window;volume_m3)
    volumes=reactor_source_volumes(assembly)
    isapprox(sum(volumes),volume_m3;rtol=1e-12,atol=0) ||
        throw(DomainError((sum(volumes),volume_m3),"burn and neutron source volumes disagree"))
    spatial=get(window,:shell_neutron_rates_s,nothing)
    rates=spatial===nothing ? window.source_rate_s.*(volumes/sum(volumes)) : spatial
    length(rates)==length(volumes) && all(x->isfinite(x) && x>=0,rates) &&
        isapprox(sum(rates),window.source_rate_s;rtol=1e-12,atol=0) ||
        throw(DomainError(rates,"reaction counts differ from the resolved emission regions"))
    energy=window.mean_neutron_energy_eV
    isapprox(sum(rates)*energy*FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C,
        window.neutron_power_W;rtol=1e-12,atol=0) || error("burn-to-neutron power transfer failed")
    moments=burn_shell_neutron_moments(window,volumes)
    shell_energies_eV=moments===nothing ? fill(energy,length(rates)) : moments.energies_eV
    sources=[Neutronics.VolumeNeutronSource(assembly.geometry,[r],reshape([rate],1,1),[E])
        for (r,rate,E) in zip(assembly.source_shells,rates,shell_energies_eV)]
    (;sources,shell_energies_eV,moments,rates_s=rates,volumes_m3=volumes,mean_neutron_energy_eV=energy,
        neutron_power_W=window.neutron_power_W,spectrum_resolved=false,
        emissivity_model=spatial===nothing ? "uniform in the actual emitting volume of the lumped burn solve" :
            "time-integrated D-T reactions per nested transport region")
end

"""Transfer declared outgoing burn heat ports to actual thermal boundary faces.

Target heat uses the upstream SOL footprint check. Other ports use an
explicit uniform-on-selected-faces approximation and retain that limitation.
No unassigned photon/particle loss is silently converted to recovered heat.
"""
function reactor_surface_heat(window,grid,target_faces,wall_power_ports)
    by_face=Dict(burn_target_surface_fluxes(window,grid,target_faces))
    transfers=Dict("target_heat"=>window.target_heat_W)
    for (name,faces) in wall_power_ports
        name!="target_heat" && name!="escaping_neutrons" && haskey(window.signed_boundary_powers_W,name) ||
            throw(ArgumentError("unknown or duplicate wall-power port"))
        power=-window.signed_boundary_powers_W[name]
        power>=0 && !isempty(faces) || throw(ArgumentError("wall recovery requires an outgoing heat port and actual faces"))
        patches=if first(faces) isa Pair
            faces
        else
            all(i->1<=i<=length(grid.boundary),faces) || throw(ArgumentError("wall heat face is outside the thermal grid"))
            [i=>grid.boundary[i].area_m2 for i in faces]
        end
        area=sum(last,patches)
        target_footprint_areas(grid,patches,area)
        for (i,weight) in patches
            by_face[i]=get(by_face,i,0.)+power*weight/(area*grid.boundary[i].area_m2)
        end
        transfers[name]=power
    end
    fluxes=[(i,by_face[i]) for i in sort!(collect(keys(by_face)))]
    (;fluxes,transferred_powers_W=transfers,
        footprint_scope="uniform physical SOL footprint transferred by patch area; other declared ports uniform on selected faces")
end

# Use the actual loss spectrum and the heat already included in the thermal
# solve. A named plant surface and a collector cannot own the same port.
function reactor_loss_routing(window,surface,dec;open_geometry,dec_declared)
    heat=surface.transferred_powers_W
    passive=haskey(heat,"fast_alpha_wall")
    passive && dec_declared && throw(ArgumentError("duplicate fast-alpha wall and direct conversion routes"))
    losses=window.signed_boundary_powers_W
    spectrum=window.fast_alpha_loss_spectrum
    spectrum.alpha_electron_drag==window.alpha_electron_drag || throw(ArgumentError("mixed alpha spectrum"))
    alpha_W=-losses["fast_alpha_wall"]
    isfinite(alpha_W) && alpha_W>=0 && isapprox(alpha_W,spectrum.power_W;rtol=1e-12,atol=0) ||
        throw(ArgumentError("alpha spectrum and outgoing energy differ"))
    transferred=dec===nothing ? 0. : dec.lower.incident_ion_power_W
    passive && !isapprox(heat["fast_alpha_wall"],alpha_W;rtol=1e-12,atol=0) &&
        throw(ArgumentError("incomplete alpha heat transfer"))
    external=Dict(k=>-p for (k,p) in losses if p<0 && !haskey(heat,k) &&
        k!="escaping_neutrons" && k!="fast_alpha_wall")
    remainder=alpha_W-get(heat,"fast_alpha_wall",0.)-transferred
    remainder>=0 || throw(ArgumentError("alpha spectrum transferred more than once"))
    external["fast_alpha_wall"]=remainder
    route=passive ? "passive_surface" : dec!==nothing ? "electrostatic" :
        open_geometry ? "unresolved" : "external_loss"
    Dict{String,Any}("alpha_electron_drag"=>window.alpha_electron_drag,
        "edge_alpha_coulomb_log"=>window.alpha_coulomb_log,
        "hybrid_alpha_coulomb_log"=>something(window.hybrid_coulomb_log,"no_hybrid"),
        "alpha_route"=>route,"alpha_loss_W"=>alpha_W,"thermal_transfers_W"=>copy(heat),
        "alpha_direct_input_W"=>transferred,"unrecovered_burn_losses_W"=>external,
        "alpha_direct_generation_W"=>dec===nothing ? 0. : dec.lower.gross_electric_W,
        "footprint_scope"=>surface.footprint_scope)
end

const PHYSICAL_RECEIVER_TAG = 4
const CONTIGUOUS_RECEIVER_TAG = 5
const HEAT_RELOCATION_INDEX_RINGS = 3

function physical_heat_receivers(grid,cell_regions)
    origin=first.(grid.edges_m)
    # Match the maximum possible physical displacement of the original ring
    # search, even when small duct cells crowd the intervening index positions.
    radius=(HEAT_RELOCATION_INDEX_RINGS+.5)*norm(map(axis->maximum(diff(axis)),grid.edges_m))
    block(point)=ntuple(a->floor(Int,(point[a]-origin[a])/radius),3)
    bins=Dict{NTuple{4,Int},Vector{Int}}()
    for (cell,region) in enumerate(cell_regions)
        key=(region,block(view(grid.centres_m,:,cell))...)
        push!(get!(Vector{Int},bins,key),cell)
    end
    function nearest(point,region)
        x,y,z=block(point)
        best=0;best_distance=radius^2
        for k in z-1:z+1,j in y-1:y+1,i in x-1:x+1
            for cell in get(bins,(region,i,j,k),())
                distance=sum(a->abs2(grid.centres_m[a,cell]-point[a]),1:3)
                if distance<best_distance
                    best=cell;best_distance=distance
                end
            end
        end
        best
    end
    (;nearest,radius_m=radius)
end

"""Tag heat by both transport material and the receiving warm or cold cell."""
function reactor_heat_voxels(assembly,grid;cell_regions=nothing,reference_projection=false)
    N=Neutronics;P=Plant
    grid=P.shared_thermal_grid(grid)
    n=length(grid.volumes_m3)
    cell_count=n+length(assembly.winding_regions)
    region_count=length(assembly.region_roles)
    relocated_tag_offset=cell_regions===nothing ? 0 : region_count*cell_count
    if cell_regions!==nothing
        length(cell_regions)==n && all(r->1<=r<=region_count && r ∉ assembly.winding_regions,cell_regions) ||
            throw(ArgumentError("warm thermal cells need their physical transport region identities"))
    end
    contiguous=Dict{Int,Vector{Int}}()
    if reference_projection
        # A layer cut by the Cartesian grid may lack a nearby centre. Only
        # identical, touching warm solids can share a receiver. Keep the
        # original irradiation region in the score and audit this projection.
        for (a,b) in zip(assembly.layer_records[1:end-1],assembly.layer_records[2:end])
            a.region>0 && b.region>0 && a.outer==b.inner && a.material==b.material || continue
            push!(get!(Vector{Int},contiguous,a.region),b.region)
            push!(get!(Vector{Int},contiguous,b.region),a.region)
        end
    end
    function make_receiver(part,regions,offset)
        physical=regions===nothing ? nothing : physical_heat_receivers(part,regions)
        function locate(point,region)
            cell=P.thermal_cell_index(part,point)
            regions===nothing && return cell>0 ? offset+cell : 0
            cell>0 && regions[cell]==region && isempty(part.components) && return offset+cell
            all(a->first(part.edges_m[a])<=point[a]<=last(part.edges_m[a]),1:3) || return 0
            # Track a cut-cell deposit at a nearby centre of the same scored material.
            ijk=ntuple(3) do axis
                edges=part.edges_m[axis]
                clamp(searchsortedlast(edges,point[axis]),1,part.shape[axis])
            end
            key=(LinearIndices(part.cell_index)[ijk...],region)
            if haskey(part.components,key)
                cells=part.components[key]
                return offset+argmin(c->sum(abs2(part.centres_m[a,c]-point[a]) for a in 1:3),cells)
            end
            cell>0 && regions[cell]==region && return offset+cell
            owner=get(part.material_owner,key,0)
            owner>0 && return offset+owner
            for ring in 1:HEAT_RELOCATION_INDEX_RINGS
                range_for(a)=max(1,ijk[a]-ring):min(part.shape[a],ijk[a]+ring)
                best=0;distance=Inf
                for k in range_for(3),j in range_for(2),i in range_for(1)
                    neighbour=part.cell_index[i,j,k]
                    neighbour>0 && regions[neighbour]==region || continue
                    d=sum((part.centres_m[a,neighbour]-point[a])^2 for a in 1:3)
                    if d<distance
                        best=neighbour;distance=d
                    end
                end
                best>0 && return ring*relocated_tag_offset+offset+best
            end
            # Fine duct interfaces can crowd index rows without changing distance.
            receiver=physical.nearest(point,region)
            receiver>0 && return PHYSICAL_RECEIVER_TAG*relocated_tag_offset+offset+receiver
            best=0;distance=Inf
            for neighbour in get(contiguous,region,Int[])
                candidate=physical.nearest(point,neighbour)
                candidate>0 || continue
                d=sum(a->abs2(part.centres_m[a,candidate]-point[a]),1:3)
                if d<distance
                    best=candidate;distance=d
                end
            end
            best>0 ? CONTIGUOUS_RECEIVER_TAG*relocated_tag_offset+offset+best : 0
        end
        (;locate,radius=physical===nothing ? 0. : physical.radius_m)
    end
    if grid isa P.PartitionedThermalGrid
        cell_regions===nothing && throw(ArgumentError("partitioned deposition requires physical region ownership"))
        owners=zeros(Int,region_count)
        receivers=map(eachindex(grid.parts)) do i
            regions=view(cell_regions,P.thermal_part_cells(grid,i))
            for region in unique(regions)
                owners[region]==0 || throw(ArgumentError("a thermal region crosses isolated parts"))
                owners[region]=i
            end
            make_receiver(grid.parts[i],regions,grid.cell_offsets[i])
        end
    else
        owners=ones(Int,region_count)
        receivers=[make_receiver(grid,cell_regions,0)]
    end
    geometry=assembly.geometry
    windings=assembly.winding_regions
    function tagged(point,region=N.material_region(geometry,point))
        region>0 || return 0
        offset=(region-1)*cell_count
        winding=findfirst(==(region),windings)
        winding===nothing || return offset+n+winding
        owner=owners[region]
        owner>0 || return 0
        receiver=receivers[owner].locate(point,region)
        receiver>0 ? offset+receiver : 0
    end
    (;voxel_index=tagged,cell_count,relocated_tag_offset,
        physical_receiver_radius_m=maximum(r->r.radius,receivers))
end

"""Apply the Benchmark I bounded regional estimator to the shared thermal mesh.

Heat tallies retain their original regional label even where a thermal cell
straddles a material boundary. For inclusive Q, only regional covariance is
available. Preserve each region's measured within-region deposition shape
while transferring its conditioned power, and retain a correlated envelope.
"""
function bounded_reactor_transport(raw,materials,inventory,cell_count;aggregate_reactions=Dict(),relocated_tag_offset=0)
    N=Neutronics
    evidence=N.transport_reaction_evidence([raw],materials;initial_nuclear_mass_energy_J=[inventory],
        aggregate_reactions,bounded_inclusive=true)
    result=N.conservation_conditioned_transport(raw;maximum_raw_z=N.BENCHMARK_I_RAW_ENERGY_Z_LIMIT,reaction_evidence=evidence)
    before=vec(sum(raw.regional_mean[1:2,:];dims=1))
    after=vec(sum(result.regional_mean[1:2,:];dims=1))
    totals=zeros(length(before));heat=Dict{Int,Float64}();band=Dict{Int,Float64}()
    relocated=0.;physical_heat=0.;contiguous_heat=0.;largest_ring=0
    for (tag,value) in raw.voxel_heat_eV_per_source
        tag>0 || throw(ArgumentError("unmapped neutron heat cannot supply the reactor thermal mesh"))
        ring=relocated_tag_offset>0 ? fld(tag-1,relocated_tag_offset) : 0
        canonical=tag-ring*relocated_tag_offset
        region=fld(canonical-1,cell_count)+1;cell=mod1(canonical,cell_count)
        standard_error=raw.voxel_heat_standard_error_eV[tag]
        if iszero(before[region]) && iszero(after[region]) && iszero(value) && iszero(standard_error)
            continue
        end
        before[region]>0 || throw(DomainError((;region,cell,ring,cell_heat_eV=value,cell_standard_error_eV=standard_error,
            regional_heat_eV=before[region],conditioned_regional_heat_eV=after[region]),
            "source tile has heat or uncertainty without a positive regional tally"))
        totals[region]+=value
        fraction=value/before[region]
        ratio=after[region]/before[region]
        if ring>0
            relocated+=value*ratio
            if ring==PHYSICAL_RECEIVER_TAG
                physical_heat+=value*ratio
            elseif ring==CONTIGUOUS_RECEIVER_TAG
                contiguous_heat+=value*ratio
            else
                largest_ring=max(largest_ring,ring)
            end
        end
        heat[cell]=get(heat,cell,0.)+value*ratio
        # This L1 envelope includes the regional adjustment as a systematic term.
        band[cell]=get(band,cell,0.)+3ratio*standard_error+fraction*abs(after[region]-before[region])
    end
    missing=findfirst(i->!isapprox(totals[i],before[i];rtol=1e-12,atol=0),eachindex(before))
    missing===nothing || throw(DomainError((;region=missing,tiled_eV=totals[missing],regional_eV=before[missing]),
        "thermal tiles do not cover all recorded regional heat"))
    isapprox(sum(values(heat)),sum(result.mean[3:4]);rtol=1e-12,atol=0) ||
        throw(ArgumentError("conditioned regional power was not conserved during thermal transfer"))
    limits=vcat(result.limitations,["bounded regional covariance; conditional heat redistributed in the measured within-region proportions",
        "correlated cell bands use an L1 envelope; no inclusive joint spatial covariance"])
    largest_ring>0 && push!(limits,"some cut-cell heat uses an adjacent centre of the same transport material")
    physical_heat>0 && push!(limits,"additional cut-cell heat uses the nearest same-region centre within the recorded coarse-grid distance bound")
    contiguous_heat>0 && push!(limits,"reference-only cut-cell heat projects to a nearby cell in an identical contiguous solid; original irradiation region retained")
    merge(result,(;voxel_heat_eV_per_source=heat,voxel_heat_standard_error_eV=Dict(k=>v/3 for (k,v) in band),
        relocated_heat_eV_per_source=relocated,largest_heat_relocation_ring=largest_ring,
        physical_receiver_heat_eV_per_source=physical_heat,contiguous_receiver_heat_eV_per_source=contiguous_heat,
        spatial_heat_conditioned=true,bounded_nuclear_Q=true,limitations=limits))
end

function quasi_stationary_burn_evidence(window)
    drift=window.window_port_drift_W
    balance_ports=("nuclear_release_and_transmutation","auxiliary_heating","target_heat","fast_alpha_wall")
    all(p->haskey(drift,p),balance_ports) && window.window_throughput_W>0 || return nothing
    all(isfinite,values(drift)) && window.balance.independent_balance<1e-6 &&
        iszero(window.balance.numerical_floor_injection_J) || return nothing
    relative=maximum(p -> drift[p]/max(abs(window.signed_boundary_powers_W[p]),1e-6window.window_throughput_W),balance_ports)
    relative_storage=window.stored_energy_drift_W/window.window_throughput_W
    max(relative,relative_storage)<=.1 || return nothing
    Dict("status"=>"within_tolerance","relative_defect"=>window.balance.independent_balance,
        "operating_regime"=>"quasi_stationary_burn_window","scope"=>"mean electrical plant ports of the measured finite burn window",
        "window_duration_s"=>window.duration_s,
        "relative_power_drift"=>relative,"relative_storage_drift"=>relative_storage,
        "port_drift_W"=>drift,"stored_energy_drift_W"=>window.stored_energy_drift_W)
end

function reactor_burn_external_inputs(window)
    auxiliary=window.signed_boundary_powers_W["auxiliary_heating"]
    auxiliary>=0 || throw(DomainError(auxiliary,"negative auxiliary work needs a cooling actuator model"))
    fuel_feed=sum(window.signed_boundary_powers_W[k] for k in ("quasineutral_fuel","edge_neutral_gas"))
    fuel_feed>=0 || throw(DomainError(fuel_feed,"negative fuel-feed work needs a recovery model"))
    ports=window.signed_particle_ports_s
    core_T=ports["quasineutral_fuel"][2]
    edge_T=ports["edge_neutral_gas"][2]
    d=sum(ports[k][1] for k in ("quasineutral_fuel","edge_neutral_gas"))
    exchange=get(ports,"neutral_cx_transfer",nothing)
    if exchange!==nothing
        exchange[1]==-exchange[2] || throw(ArgumentError("unbalanced plasma isotope exchange"))
        d+=exchange[1]
        edge_T+=exchange[2]
    end
    if haskey(ports,"beam_particles_in")
        beam=ports["beam_particles_in"]
        iszero(beam[2]) && iszero(beam[6]) && beam[1]>=0 ||
            throw(ArgumentError("the resolved atomic beam must be neutral deuterium"))
        d+=beam[1]
    end
    all(x->isfinite(x)&&x>=0,(auxiliary,fuel_feed,d,core_T,core_T+edge_T)) ||
        throw(ArgumentError("invalid burn input power or fuel influx"))
    (;auxiliary_deposited_W=auxiliary,fuel_feed_enthalpy_W=fuel_feed,
        injected_deuterium_atoms_s=d,injected_tritium_atoms_s=core_T+edge_T,
        core_feed_atoms_s=core_T,edge_feed_atoms_s=edge_T)
end

# Plasma ports contain only ionized atoms. Reconcile the external valve
# separately, including wall retention and sustained discharge after closing.
function neutral_transfer(w)
    feed=get(w,:fuel_input,nothing)
    gas=feed isa AbstractDict ? get(feed,"atomic_gas",nothing) : nothing
    gas isa AbstractDict && get(gas,"model","")=="finite_neutral_inventory" || return nothing
    card=feed["drives"]["atomic_gas"]
    rows=w.step_observations
    length(rows)==length(gas["trajectory"])>0 || throw(ArgumentError("missing neutral trajectory"))
    same(a,b)=isapprox(a,b;rtol=1e-10,atol=0)
    steps=map(eachindex(rows)) do j
        row=rows[j]
        z=last(row.shell_observations).neutral
        admitted=card["peak_pairs_s"]*rf_exposure(card["schedule"],row.time_start_s,row.time_end_s)
        for i=1:2
            r=z[i]
            old=sum(r.before[1:3]);new=sum(r.after[1:3])
            hasproperty(r,:wall_adsorbed) && hasproperty(r,:wall_released) &&
                same(r.before[3]+r.wall_adsorbed,r.after[3]+r.wall_released) &&
                all(x->isfinite(x)&&x>=0,(r.wall_adsorbed,r.wall_released)) &&
                same(r.admitted,admitted) && same(r.ionized,row.particle_ports["edge_neutral_gas"][i]) &&
                same(neutral_swap(r),row.particle_ports["neutral_cx_transfer"][i]) &&
                same(old+admitted,new+r.ionized+neutral_swap(r)+r.pump+r.escape) &&
                (j==1 || r.before==last(rows[j-1].shell_observations).neutral[i].after) &&
                all(x->isfinite(x)&&x>=0,(r.before...,r.after...,r.pump,r.escape,r.ionized)) ||
                throw(ArgumentError("neutral isotope balance failed at step $j isotope $i"))
        end
        z
    end
    total(key,i)=sum(getproperty(s[i],key) for s in steps)
    admitted=total(:admitted,2)
    initial=card["initial_pairs"]-(iszero(w.time_start_s) ? 0. :
        card["peak_pairs_s"]*rf_exposure(card["schedule"],0.,w.time_start_s))
    same(initial,gas["initial_pairs"]) && same(admitted,gas["admitted_pairs"]) && gas["remaining_pairs"]>=0 &&
        same(initial,gas["remaining_pairs"]+admitted) || throw(ArgumentError("valve depletion mismatch"))
    swap=[sum(neutral_swap(s[i]) for s in steps) for i=1:2]
    (;admitted,cx_net_ions=swap,effective_ions=[total(:ionized,i)+swap[i] for i=1:2],
        ionized=[total(:ionized,i) for i=1:2],pumped=[total(:pump,i) for i=1:2],
        escaped=[total(:escape,i) for i=1:2],initial=[first(steps)[i].before for i=1:2],
        final=[last(steps)[i].after for i=1:2],species=["D","T"])
end

function reactor_ionized_edge_feed(w)
    feed=get(w,:fuel_input,nothing)
    declared=feed isa AbstractDict && haskey(get(feed,"drives",Dict()),"atomic_gas")
    resolved=feed isa AbstractDict && haskey(feed,"atomic_gas")
    declared==resolved==haskey(w.signed_boundary_powers_W,"external_SOL_ionization") ||
        throw(ArgumentError("inconsistent atomic gas and ionization ports"))
    resolved || return false
    gas=feed["atomic_gas"]
    card=feed["drives"]["atomic_gas"]
    edge=w.signed_particle_ports_s["edge_neutral_gas"]
    cost=get(feed,"electron_ionization_J_per_pair",NaN)
    loss=-w.signed_boundary_powers_W["external_SOL_ionization"]
    same(a,b)=isfinite(a) && isfinite(b) && isapprox(a,b;rtol=1e-10,atol=0)
    if get(card,"model","")=="finite_neutral_inventory"
        atoms=gas["ionized_atoms"]
        all(same.(edge[1:2].*w.duration_s,atoms)) && same(loss,sum(edge[1:2])*cost/2) &&
            same(-loss,gas["electron_ionization_W"]) && same(-w.signed_boundary_powers_W["neutral_cx_transfer"],gas["cx_W"]) &&
            gas["maximum_defect"]<1e-10 || throw(ArgumentError("finite neutral ledger differs from ionized fuel"))
        return true
    end
    get(card,"model","")=="outer_shell_atomic_DT_complete_ionization" &&
        isfinite(cost) && cost>0 && same(edge[1],edge[2]) &&
        same(edge[2]*w.duration_s,get(gas,"injected_pairs",NaN)) &&
        same(loss,edge[2]*cost) && same(-loss,get(gas,"electron_ionization_W",NaN)) ||
        throw(ArgumentError("atomic feed differs from the measured ionization and particle ports"))
    resolved
end

"""Use the actual signed burn window to set auxiliary work and fuel throughput."""
function reactor_burn_plant_source(window)
    inputs=reactor_burn_external_inputs(window)
    if reactor_ionized_edge_feed(window)
        inputs=merge(inputs,(;core_feed_atoms_s=inputs.injected_tritium_atoms_s,edge_feed_atoms_s=0.))
    end
    neutral=neutral_transfer(window)
    ports=window.signed_particle_ports_s
    neutral_T=-ports["neutral_pump"][2]
    pump_T=window.neutral_exhaust_particles_s.pumped.tritium_atoms_s
    escaped_T=window.neutral_exhaust_particles_s.cold_escape.tritium_atoms_s
    cx_T=-ports["cx_neutrals"][2]
    all(x->isfinite(x) && x>=0,(neutral_T,pump_T,escaped_T,cx_T)) &&
        isapprox(pump_T+escaped_T,neutral_T;rtol=1e-12,atol=0) ||
        throw(ArgumentError("core, SOL and resolved tritium exhaust ports are inconsistent"))
    injected_T=inputs.injected_tritium_atoms_s
    burn_fraction=iszero(injected_T) ? nothing : window.source_rate_s/injected_T
    start=window.initial_moments;stop=window.terminal_inventory_moments
    initial_T=start["volume_m3"]*start["density_m3"][2]
    final_T=stop["volume_m3"]*stop["density_m3"][2]
    flows=Dict(k=>values[2]*window.duration_s for (k,values) in ports)
    defect=abs(final_T-initial_T-sum(values(flows)))/max(initial_T,final_T,sum(abs,values(flows)),floatmin(Float64))
    isfinite(defect) && defect<1e-6 || throw(ArgumentError("independent finite-window tritium atom balance failed"))
    inventory=(;initial_atoms=initial_T,final_atoms=final_T,mean_atoms=window.mean_core_tritium_atoms,
        storage_rate_atoms_s=(final_T-initial_T)/window.duration_s,signed_transfer_atoms=flows,relative_defect=defect)
    if neutral!==nothing
        inventory=merge(inventory,(;neutral))
        inputs=merge(inputs,(;neutral_bypass_atoms_s=(neutral.pumped[2]+neutral.escaped[2])/window.duration_s,
            reserve_feed_atoms_s=ports["quasineutral_fuel"][2]+neutral.admitted/window.duration_s))
        pump_T+=neutral.pumped[2]/window.duration_s
        escaped_T+=neutral.escaped[2]/window.duration_s
    end
    # The fourth neutral coordinate is energy. Only the first three
    # compartments carry atoms. The valve and the SOL return are distinct.
    valve=get(inputs,:reserve_feed_atoms_s,injected_T)
    hold=neutral===nothing ? 0. :
        (sum(neutral.final[2][1:3])-sum(neutral.initial[2][1:3]))/window.duration_s
    lost=escaped_T+cx_T
    burn=window.source_rate_s
    fraction(a,b)=iszero(b) ? "undefined_zero_denominator" : a/b
    partition=(;external_feed_atoms_s=valve,neutral_storage_atoms_s=hold,
        plasma_storage_atoms_s=inventory.storage_rate_atoms_s,pumped_atoms_s=pump_T,lost_atoms_s=lost,
        burn_atoms_s=burn,plasma_storage_fraction=fraction(inventory.storage_rate_atoms_s,valve),
        neutral_storage_fraction=fraction(hold,valve),pumped_exhaust_fraction=fraction(pump_T,pump_T+lost),
        ideal_reset_required_bred_atoms_s=burn+lost,ideal_reset_required_TBR=fraction(burn+lost,burn),
        scope="measured window only; hypothetical reset at fixed loss and burn with perfect pump processing")
    inventory=merge(inventory,(;partition))
    (;inputs...,burn_fraction,pumped_tritium_atoms_s=pump_T,
        escaped_cold_tritium_atoms_s=escaped_T,charge_exchange_tritium_atoms_s=cx_T,burn_atoms_s=window.source_rate_s,inventory)
end

function reactor_fuel_cycle_parameters(source,parameters)
    # The model's burn_fraction multiplies the plasma residence-time outflow.
    # Decay and permeation also debit the plasma, but bypass that outflow.
    lambda=log(2)/get(parameters,:half_life_s,12.32Plant.FUEL_YEAR_S)
    loss=lambda+first(get(parameters,:permeation_s_inv,(0.,0.,0.,0.,0.)))
    total=source.pumped_tritium_atoms_s+source.escaped_cold_tritium_atoms_s+source.charge_exchange_tritium_atoms_s
    min(source.core_feed_atoms_s,total)>0 || return nothing
    fraction=source.burn_atoms_s*(1+loss*first(parameters.residence_s))/source.core_feed_atoms_s
    0<fraction<=1 || return nothing
    if hasproperty(source,:reserve_feed_atoms_s)
        n=source.inventory.neutral
        # Only pumped/escaped atoms bypass the plasma in the stationary
        # projection. Stored atoms are never a recoverable exhaust credit.
        if iszero(n.admitted)
            iszero(n.pumped[2]+n.escaped[2]) || return nothing
        else
            source=merge(source,(;edge_feed_atoms_s=source.neutral_bypass_atoms_s))
        end
    end
    recovered=source.pumped_tritium_atoms_s/total
    merge(parameters,(;burn_fraction=fraction,source.edge_feed_atoms_s,exhaust_recovery_fraction=recovered))
end

function anchored_fuel_trace(window,config,parameters,breeding)
    tasks=reactor_cycle_requests(config)
    overlap=get(get(config,"l5_verification",Dict()),"steady_overlap",nothing)
    warm=overlap===nothing ? (isempty(tasks) ? nothing : preheat_boundary(first(tasks))) :
        get(overlap,"preheat_end_s",nothing)
    warm===nothing && return nothing
    observed=kinetic_observation(window,warm)
    rates=reactor_tritium_steps(window,breeding)
    first_step=length(rates)-length(observed.step_observations)+1
    model=reactor_duty_model(parameters,view(rates,first_step:length(rates)))
    (;model,breeding,projection_scope="post_preheat")
end

function reactor_refinement_observations(plant,window;geometry_sha256=nothing)
    observation=(;coolant_heat_W=plant.thermal.outlet_enthalpy_rise_W, gross_W=plant.power.gross_electric_W,
        recirculating_W=plant.power.recirculating_electric_W, target_heat_W=window.target_heat_W,
        neutron_power_W=window.neutron_power_W,fusion_power_W=window.fusion_power_W)
    geometry_sha256===nothing && return observation
    merge(observation,(;geometry_sha256,winding_loads=[(;
        support_stress_Pa=w.support_peak_von_mises_Pa,elastic_strain=w.winding_elastic_strain_peak)
        for w in plant.windings]))
end

function reactor_wall_stress_evidence(wall,assembly,cell_regions)
    function label(state)
        cell_regions===nothing && return state
        region=cell_regions[state.thermal_cell]
        merge(state,(;region=assembly.geometry.regions[region].name,role=string(assembly.region_roles[region])))
    end
    if hasproperty(wall,:observations)
        (;peak,worst_yield)=wall.observations
        free_equilibrium_relative_defect=wall.free_equilibrium_relative_defect
        solver=(;)
    else
        peak=Plant.wall_point_observation(wall,wall.stress.peak_point)
        worst_yield=Plant.wall_point_observation(wall,wall.stress.worst_margin_point)
        free_equilibrium_relative_defect=max(wall.solution.relative_equilibrium_residual,wall.stress_equilibrium_relative_defect)
        factor=wall.solution.factor
        method=factor===nothing ? "fully_prescribed" : factor isa Plant.ElasticPCG ? "pcg" : "sparse_cholesky"
        solver=(;linear_solver=method,free_dofs=length(wall.solution.free),
            linear_equilibrium_relative_defect=wall.solution.relative_equilibrium_residual,
            integrated_stress_relative_defect=wall.stress_equilibrium_relative_defect)
    end
    (;solver...,geometry_sha256=assembly.geometry_sha256,peak=label(peak),worst_yield=label(worst_yield),
        free_equilibrium_relative_defect,net_force_relative_defect=wall.net_force_relative_defect)
end

function reactor_winding_refinement(plant,reference,geometry_sha256)
    reference===nothing && return nothing
    prior=get(reference,:winding_loads,nothing)
    prior===nothing && return nothing
    reference.geometry_sha256==geometry_sha256 && length(prior)==length(plant.windings) ||
        throw(ArgumentError("winding refinement observations use a different physical reactor"))
    [begin
        stress=w.support_peak_von_mises_Pa
        strain=w.winding_elastic_strain_peak
        stress_delta=abs(stress-coarse.support_stress_Pa)
        strain_delta=abs(strain-coarse.elastic_strain)
        support_index=findfirst(==(:support),w.sweep.region)
        (;support_stress_Pa=stress,support_stress_grid_delta_Pa=stress_delta,support_stress_upper_Pa=stress+stress_delta,
            support_limit_Pa=w.materials[support_index].yield_Pa,elastic_strain=strain,elastic_strain_grid_delta=strain_delta,
            elastic_strain_upper=strain+strain_delta,elastic_strain_limit=strain+w.strain_margin,
            net_force_relative_defect=w.net_force_relative_defect)
    end for (w,coarse) in zip(plant.windings,prior)]
end

"""Use the installed fixed-current lead operating point, never a fraction of an aggregate load."""
function reactor_lead_services(s,mapping)
    m=mapping===nothing ? nothing : get(mapping,:magnet,nothing)
    declared=get(s,:lead_electric_W,0.)
    FusionConceptStage01.card_number(declared) && declared>=0 ||
        throw(ArgumentError("invalid lead electric service declaration"))
    m===nothing || FusionConceptStage01.fixed_lead_service_W(m)
    if m===nothing || !hasproperty(m,:lead_W)
        iszero(declared) || throw(ArgumentError("positive lead service without a mapped lead model"))
        return s
    end
    same(a,b)=FusionConceptStage01.card_number(a) && FusionConceptStage01.card_number(b) &&
        isapprox(a,b;rtol=1e-12,atol=0.)
    lead=get(m,:lead_electric_W,nothing)
    same(lead,m.lead_W) && lead>=0 && same(m.cold_static_W,m.static_W+lead) &&
        same(s.cold_static_heat_W,m.cold_static_W) && same(s.cold_temperature_K,m.lead_cold_K) &&
        same(s.ambient_temperature_K,m.lead_warm_K) &&
        same(get(m,:refrigeration_ratio,nothing),(s.ambient_temperature_K/s.cold_temperature_K-1)/s.cryogenic_second_law_efficiency) &&
        same(get(s,:winding_ohmic_W,0.),m.ohmic) &&
        (!hasproperty(s,:lead_electric_W) || same(declared,lead)) ||
        throw(ArgumentError("installed current leads disagree with winding, electric or cold service boundary"))
    merge(s,(;lead_electric_W=lead))
end


function reactor_plant_gain_bound(plant,window,transports,rates,parameters,services,window_evidence,reference,dec;
    external_hydraulic_allowance_W=0.,recovered_heat_ports=("target_heat",),kinetic_allowance=nothing)
    (window_evidence===nothing || reference===nothing) && return nothing
    e=FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
    nuclear_band=sum(rate*e*(3sum(r.standard_error[3:4])+r.evaluation_kerma_bound_eV+r.aggregate_MT5_Q_bound_eV)
        for (r,rate) in zip(transports,rates))
    observed=reactor_refinement_observations(plant,window)
    refinement_heat=abs(observed.coolant_heat_W-reference.coolant_heat_W)+
        abs(observed.target_heat_W-reference.target_heat_W)+abs(observed.neutron_power_W-reference.neutron_power_W)
    drift=window_evidence["port_drift_W"]
    all(port->haskey(drift,port),recovered_heat_ports) ||
        throw(ArgumentError("recovered wall heat requires a same-window drift measurement"))
    # Exclude recoverable heat from unvalidated non-target footprints in
    # the adverse case. The nominal loads still heat the real mesh.
    wall_heat_band=sum(drift[port] for port in recovered_heat_ports;init=0.)
    footprint_band=sum(abs(window.signed_boundary_powers_W[port]) for port in recovered_heat_ports
        if port!="target_heat";init=0.)
    deposition_W=sum(rate*e*sum(r.mean[3:4]) for (r,rate) in zip(transports,rates))
    neutron_heat_band=drift["escaping_neutrons"]*deposition_W/window.neutron_power_W
    window_heat=wall_heat_band+neutron_heat_band+drift["nuclear_release_and_transmutation"]+
        window_evidence["stored_energy_drift_W"]
    kinetic_heat=kinetic_allowance===nothing ? 0. : kinetic_allowance.conductive_W
    kinetic_advected=kinetic_allowance===nothing ? 0. : kinetic_allowance.particle_enthalpy_W
    kinetic_relative=kinetic_allowance===nothing ? 0. : kinetic_allowance.relative_allowance
    beam=beam_power_allowance(window;unrestricted_absorption=true)
    beam===nothing && return nothing
    heat_band=beam.capture_W+nuclear_band+window_heat+refinement_heat+kinetic_heat+kinetic_advected+footprint_band
    gross_grid=abs(observed.gross_W-reference.gross_W)
    gross_low=0.;gross_high=0.
    for (stream,measurement) in zip(parameters.primary_streams,plant.stream_measurements)
        nominal=measurement.heat_W
        capacity=nominal/(measurement.outlet_K-measurement.inlet_K)
        lower=max(0.,nominal-heat_band)
        adverse_outlet=measurement.inlet_K+lower/capacity
        if adverse_outlet>measurement.inlet_K
            cycle=Plant.co2_brayton_cycle(;heat_input_W=lower,source_hot_K=adverse_outlet,
                source_return_K=measurement.inlet_K,stream.cycle_parameters...)
            cycle.feasible && (gross_low+=cycle.gross_electric_W)
        end
        gross_high+=nominal+heat_band
    end
    gross_low=max(0.,gross_low-gross_grid)
    gross_high+=gross_grid+(dec===nothing ? 0. : last(dec.gross_electric_interval_W)+drift["fast_alpha_wall"])
    recirc_grid=abs(observed.recirculating_W-reference.recirculating_W)
    cold_factor=(services.ambient_temperature_K/services.cold_temperature_K-1)/services.cryogenic_second_law_efficiency
    fuel_feed=reactor_burn_plant_source(window).fuel_feed_enthalpy_W
    fuel_heater_band=fuel_feed>0 ?
        (drift["quasineutral_fuel"]+drift["edge_neutral_gas"])/services.fuel_feed_heater_efficiency : 0.
    pipe_band=external_hydraulic_allowance_W/services.pump_efficiency
    kinetic_electric=kinetic_allowance===nothing ? 0. : kinetic_heat/services.wall_plug_efficiency+
        kinetic_advected/min(services.wall_plug_efficiency,services.fuel_feed_heater_efficiency)
    recirc_band=beam.electric_W+recirc_grid+drift["auxiliary_heating"]/services.wall_plug_efficiency+cold_factor*nuclear_band+
        fuel_heater_band+pipe_band+kinetic_electric
    recirc_upper=observed.recirculating_W+recirc_band
    recirc_upper>0 || throw(ArgumentError("engineering gain requires positive plant recirculation"))
    uncertainty=max(heat_band/max(observed.coolant_heat_W,floatmin()),recirc_band/recirc_upper,
        window_evidence["relative_power_drift"],kinetic_relative)
    (;Q_eng_lower=(gross_low-recirc_upper)/recirc_upper,gross_electric_interval_W=(gross_low,gross_high),
        recirculating_upper_W=recirc_upper,nuclear_heat_band_W=nuclear_band,burn_window_heat_band_W=window_heat,
        wall_recovery_drift_band_W=wall_heat_band,unresolved_footprint_band_W=footprint_band,neutron_source_drift_band_W=neutron_heat_band,
        refinement_heat_band_W=refinement_heat,refinement_gross_band_W=gross_grid,
        refinement_recirc_band_W=recirc_grid,burn_window_fuel_heater_band_W=fuel_heater_band,
        external_pipe_electric_band_W=pipe_band,kinetic_conductive_band_W=kinetic_heat,
        kinetic_particle_enthalpy_band_W=kinetic_advected,kinetic_electric_band_W=kinetic_electric,
        kinetic_total_flux_relative_band=kinetic_relative,
        maximum_model_uncertainty=uncertainty)
end

function reactor_kinetic_allowance(bound,support)
    bound===nothing && return nothing
    area=support.area
    particle_s=area*sum(bound.particle_m2_s.allowance)
    # Use the largest resolved thermal energy for every uncertain particle,
    # including electrons. The measured nominal burn retains its own ports.
    particle_enthalpy_W=particle_s*last(support.g.energy)*Edge.keV_J
    (;conductive_W=area*sum(bound.conductive_W_m2.allowance),particle_s,particle_enthalpy_W,
        bound.relative_allowance)
end

function reactor_external_target_pipes(assembly,channels,piping)
    groups=piping.channel_indices_by_port
    length(groups)==2 && all(!isempty,groups) || throw(ArgumentError("two physical target channel banks required"))
    indices=vcat(collect.(groups)...)
    allunique(indices) && all(i->i isa Integer && !(i isa Bool) && 1<=i<=length(channels),indices) ||
        throw(ArgumentError("target pipe banks need distinct physical coolant channels"))
    ports=[Dict("z_m"=>patch.z_m) for patch in open_bore_footprint(assembly).patches]
    # Require the declared channels to lie at the matching end of the machine.
    for (port,group) in zip(ports,groups)
        for i in group
            all(s->sign(port["z_m"])*s.middle_m[3]>0,channels[i].segments) ||
                throw(ArgumentError("target pipe bank includes a channel on the other end"))
        end
    end
    mass=[sum(channels[i].mass_flow_kg_s for i in group) for group in groups]
    banks=open_target_external_pipes(shared_reactor_field(assembly),assembly,ports,mass;piping.parameters...)
    nominal=sum(b.supply.nominal_hydraulic_W+b.return_pipe.nominal_hydraulic_W for b in banks)
    allowance=sum(b.supply.magnetic_allowance_W+b.return_pipe.magnetic_allowance_W for b in banks)
    (;banks,nominal_hydraulic_W=nominal,magnetic_allowance_W=allowance)
end

function reactor_burn_neutron_declaration(mapping,window;irradiation_time_s=get(mapping.declaration,"irradiation_time_s",nothing))
    FusionConceptStage01._neutron_source_energy_matches(get(mapping.row,"source_neutron_energy_eV",nothing),
        window.mean_neutron_energy_eV) ||
        throw(ArgumentError("mainline neutron response differs from the coupled burn source"))
    config=deepcopy(mapping.declaration)
    moments=burn_shell_neutron_moments(window)
    measured=burn_source_declaration(window,moments)
    FusionConceptStage01.neutron_column_energies(mapping.row,measured,
        moments===nothing ? 1 : length(moments.rates_s),window.mean_neutron_energy_eV)
    config["dt_finite_burn_source"]=measured
    if irradiation_time_s!==nothing
        irradiation_time_s isa Real && !(irradiation_time_s isa Bool) && isfinite(irradiation_time_s) &&
            irradiation_time_s>0 || throw(ArgumentError("mainline winding exposure must be a positive physical time"))
        config["irradiation_time_s"]=Float64(irradiation_time_s)
    end
    config
end

function mainline_burn_release_evidence(account,window,reference)
    native_J=account["release_terms"]["dt_reaction"]
    modeled_J=window.fusion_power_W*window.duration_s
    drift_J=window.window_port_drift_W["nuclear_release_and_transmutation"]*window.duration_s
    refinement_J=abs(window.fusion_power_W-reference.fusion_power_W)*window.duration_s
    balance_J=abs(account["balance_defect_J"])
    defect_J=abs(native_J-modeled_J)
    allowance_J=drift_J+refinement_J+balance_J
    Dict("native_DT_release_J"=>native_J,"coupled_DT_release_J"=>modeled_J,
        "absolute_difference_J"=>defect_J,"window_drift_allowance_J"=>drift_J,
        "refinement_allowance_J"=>refinement_J,"native_balance_defect_J"=>balance_J,
        "within_observed_allowances"=>0<native_J && defect_J<=allowance_J)
end

function reactor_topology_evidence(config,design,field,beta_feedback,limitations)
    g=config["geometry"]
    topology=Dict{String,Any}()
    field===nothing && return topology
    hasproperty(design,:assembly) || return topology
    if g["metric"]=="toroidal" && haskey(g,"toroidal_equilibrium") &&
            beta_feedback!==nothing && beta_feedback.converged && hasproperty(design,:axis_seed_RZ_m)
        try
            core=closed_finite_beta_core(design,field)
            if core["usable_at_declared_core_radius"]
                row=first(core["trials"])
                equilibrium=copy(g["toroidal_equilibrium"])
                equilibrium["l5_finite_beta_nested_surfaces"]=Dict("iota_profile"=>row["refined_iota"],
                    "radii_m"=>row["profile_radii_m"],"field_scope"=>field.scope,"status"=>"computed")
                topology["toroidal_equilibrium"]=equilibrium
            end
        catch err
            err isa Union{ArgumentError,DomainError} || rethrow()
            push!(limitations,"L5 nested-surface trace: "*sprint(showerror,err))
        end
    elseif g["metric"]=="cylindrical" && haskey(config,"sol_two_zone")
        a,L=g["radius_m"],g["length_m"]
        launches=[(r*a*cos(θ),r*a*sin(θ),0.) for r in (.25,.55) for θ in (0.,π/2)]
        try
            function traces(step)
                shared_wall_connections(design.assembly,launches;field,arc_limit_m=2L,
                    maximum_step_m=step,trace_end_apertures=true)
            end
            step=min(.02a,.025)
            coarse,fine=traces(step),traces(step/2)
            hits(rows)=[p for r in rows for p in (r.forward,r.backward)]
            A,B=hits(coarse),hits(fine)
            resolved=all(p->p.status==:material_wall && abs(p.position_m[3])>=L/2,B)
            if resolved && all(x->x[1].status==x[2].status,zip(A,B))
                difference=maximum(abs(p.arc_m-q.arc_m) for (p,q) in zip(A,B))
                lengths=getproperty.(B,:arc_m)
                if difference<.01minimum(lengths)
                    topology["vacuum_open_connection"]=Dict("method"=>"l5_axial_wall_connections_v1",
                        "connection_length_m"=>sum(lengths)/length(lengths),
                        "sampled_length_range_m"=>collect(extrema(lengths)),
                        "maximum_refinement_difference_m"=>difference,"field_scope"=>field.scope)
                end
            end
        catch err
            err isa Union{ArgumentError,DomainError} || rethrow()
            push!(limitations,"L5 axial connection trace: "*sprint(showerror,err))
        end
    end
    topology
end

function matched_thermal_window(config,task,moments,shell_volume,check_deadline;
        shell_moments=nothing,shell_volumes=nothing)
    F=FusionConceptStage01
    g=config["geometry"];fuel=get(config,"dt_fuel",nothing)
    if fuel===nothing || haskey(config,"fuel_mixture") || get(g,"closed_radius_m",g["radius_m"])!=g["radius_m"] ||
            haskey(fuel,"annular_closed_fueling") || haskey(config["plasma"],"initial_closed_pressure_shape")
        return Dict("status"=>"unsupported","reason"=>"uniform thermal projection is incompatible with the declared fuel or radial profiles")
    end
    projected=deepcopy(config)
    try
        check_deadline()
        initial=project_open_burn_shell_start!(projected,moments,shell_volume;shell_moments,shell_volumes)
        model=F.plasma_concept(projected,task)
        replay=mainline_finite_window_assessment(model,task;check_deadline)
        replay.assessment===nothing && return Dict("status"=>"unresolved","reason"=>replay.snapshot["reason"])
        return merge(replay.snapshot["coupled_burn_source_comparison"],Dict(
            "initial_state_projection"=>initial,"evaluated_window_fingerprint"=>F.discovery_contract_digest(model.config),
            "independent_conservation_defect"=>replay.snapshot["independent_conservation_defect"]))
    catch err
        err isa L5VerificationDeadlineExceeded && return Dict("status"=>"deferred","reason"=>"verification deadline reached")
        err isa Union{ArgumentError,DomainError} || rethrow()
        return Dict("status"=>"unresolved","reason"=>sprint(showerror,err))
    end
end

# A full solve on the exact declared endpoint can differ by one ULP
# when elapsed duration is reconstructed as n*(duration/n).
function mainline_review_duration(window,mission)
    elapsed=window.duration_s
    if mission!==nothing && iszero(window.time_start_s) &&
            get(window,:time_end_s,nothing)===mission.duration_s &&
            abs(elapsed-mission.duration_s)<=eps(mission.duration_s)
        return mission.duration_s
    end
    elapsed
end

function reactor_mainline_hifi(declaration,assembly,mapping,window,plant,field,design,limitations;
        winding_refinement=nothing,beta_feedback=nothing,screening_review=false,
        l5_gain_lower=nothing,l5_power_bound=nothing,l5_operating_regime="unverified",check_deadline=()->nothing)
    F=FusionConceptStage01;E=Edge
    config=deepcopy(declaration.config)
    geometry=config["geometry"]
    coils=F.shell_curve_coils(geometry)
    F.winding_geometry_identity(F.canonical_winding.(coils))==
        F.winding_geometry_identity(F.canonical_winding.(assembly.mainline_coils)) ||
        throw(ArgumentError("mainline verification uses different physical coils"))
    irradiation_time_s=get(get(geometry,"neutron_transport",Dict()),"irradiation_time_s",
        get(mapping.declaration,"irradiation_time_s",nothing))
    irradiation_time_s!==nothing || throw(ArgumentError("physical winding irradiation time is required for the mainline HiFi assessment"))
    response=reactor_burn_neutron_declaration(mapping,window;irradiation_time_s)
    declared_neutronics=get(geometry,"neutron_transport",Dict())
    for key in ("end_aperture_radius_m","apertures")
        haskey(declared_neutronics,key) && (response[key]=declared_neutronics[key])
    end
    geometry["neutron_transport"]=response
    if haskey(config,"dt_fuel")
        fuel_data=get!(config,"dt_fuel",Dict{String,Any}())
        fuel_data["l5_measured_DT_fusion_power_W"]=window.fusion_power_W
        fuel_data["l5_measured_neutron_source_rate_s"]=window.source_rate_s
        fuel_data["l5_window_duration_s"]=window.duration_s
    end
    manifest_path=declaration.oracle_manifest_path
    manifest=declaration.oracle_manifest
    if !get(declaration,:synthetic_projection,false)
        all(k->haskey(config,k),("case","plasma","run","transport","plant")) ||
            throw(ArgumentError("live mainline verification needs a complete shell configuration"))
        initial_projection=get(declaration,:bind_burn_window,false) ?
            benchmark_k_bind_mainline_window!(config,window,design.mapping.shell_geometry) : nothing
        topology=reactor_topology_evidence(config,design,field,beta_feedback,limitations)
        haskey(topology,"toroidal_equilibrium") && (geometry["toroidal_equilibrium"]=topology["toroidal_equilibrium"])
        haskey(topology,"vacuum_open_connection") &&
            (config["sol_two_zone"]["vacuum_open_connection"]=topology["vacuum_open_connection"])
        task=get(declaration,:task) do
            mission=get(declaration,:comparison_task,nothing)
            duration_s=mainline_review_duration(window,mission)
            if mission===nothing
                declared_step=get(declaration,:mainline_step_s,nothing)
                F.ConceptTask(;duration_s,step_s=min(something(declared_step,duration_s/10),duration_s))
            else
                F.concept_review_task(mission,duration_s)
            end
        end
        check_deadline()
        model=F.plasma_concept(config,task)
        # Request accepted states at the kinetic valve boundaries. Neither
        # solver supplies states, rates or interpolation weights to the other.
        valve=get(get(model.config,"dt_fuel",Dict()),"external_SOL_neutral_source",Dict())
        sample_times_s=get(valve,"model","")=="finite_neutral_inventory" ?
            Float64[r.time_end_s for r in window.step_observations[1:end-1]] : Float64[]
        replay=mainline_finite_window_assessment(model,task;check_deadline,sample_times_s,
            observation_start_s=window.time_start_s,projected_start=initial_projection!==nothing,
            measure_stability=!screening_review || haskey(config,"l5_verification"))
        assessment=replay.assessment
        assessment===nothing && throw(ArgumentError(get(replay.snapshot,"reason","live mainline window is unresolved")))
        comparison=replay.snapshot["coupled_burn_source_comparison"]
        comparison["window_differences"]=mainline_window_differences(replay.snapshot,window,model.config,plant)
        if haskey(mapping.row,"tritium_origins")
            for key in ("tritium_origins","tritium_origins_sha256","transport_mesh_sha256")
                comparison[key]=mapping.row[key]
            end
        end
        if hasproperty(mapping,:timed_neutron_response)
            comparison["timed_neutron_response"]=mapping.timed_neutron_response
            comparison["timed_neutron_columns"]=mapping.timed_neutron_columns
        end
        comparison["source_rate_comparison_passed"]=comparison["passed"]
        neutral=get(comparison["window_differences"],"neutral_inventory",nothing)
        if neutral!==nothing && !neutral["passed"]
            comparison["passed"]=false
            comparison["neutral_failure"]=get(neutral,"reason","inconsistent neutral inventory or valve history")
        end
        profile=comparison["window_differences"]["reaction_profile"]
        if get(window,:initial_shell_moments,nothing)!==nothing && !get(profile,"passed",false)
            comparison["passed"]=false
            comparison["profile_failure"]=get(profile,"reason","shell D-T source outside comparison tolerance")
        end
        dynamic=comparison["window_differences"]["dynamic_inventory"]
        if !dynamic["passed"]
            comparison["passed"]=false
            comparison["inventory_failure"]=dynamic["status"]=="computed" ?
                "kinetic_inventory_unmatched" : dynamic["status"]
        end
        input_evidence=get(window,:fuel_input,nothing)
        if input_evidence!==nothing
            comparison["original_shell_fuel_input"]=input_evidence
            if !input_evidence["same_task_inputs_verified"]
                comparison["passed"]=false
                comparison["status"]="original_task_drives_unmatched"
            end
        end
        if get(window,:initial_projection,nothing)!==nothing
            comparison["forward_initial_state_projection"]=window.initial_projection
            if window.initial_projection["status"]!="computed"
                comparison["passed"]=false
                comparison["status"]="original_initial_state_unresolved"
            end
        end
        if screening_review && get(declaration,:review_finite_window,false) && !comparison["passed"] && initial_projection===nothing
            # The diagnostic starts from the downstream kinetic populations.
            # Its comparison cannot qualify the original candidate.
            comparison["matched_thermal_window"]=matched_thermal_window(config,task,window.initial_moments,
                sum(design.mapping.shell_geometry.volumes_m3),check_deadline;
                shell_moments=get(window,:initial_shell_moments,nothing),
                shell_volumes=design.mapping.shell_geometry.volumes_m3)
        end
        assessment_mode=screening_review ? "mainline_finite_window_review" : "mainline_live_solve"
        requested=get(declaration,:comparison_task,get(declaration,:task,nothing))
        matched=reactor_review_clock(requested,declaration.config,window,F.concept_task_digest(task,model.config))
        assessment["hifi_review"]=Dict{String,Any}("assessment_mode"=>assessment_mode,
            "mainline_task_sha256"=>F.concept_task_digest(task,model.config),
            "requested_mainline_task_sha256"=>(requested===nothing ? "unbound" : F.concept_task_digest(requested,declaration.config)),
            "l5_Q_eng_lower"=>"unknown",
            "candidate_Q_eng_lower"=>(matched && !screening_review && comparison["passed"]===true &&
                l5_operating_regime in ("steady","closed_cycle") ? something(l5_gain_lower,"unknown") : "unknown"),
            "l5_operating_regime"=>l5_operating_regime,
            "mainline_l5_roundtrip_passed"=>comparison["passed"],
            "l5_full_all_physics_pillars_closed"=>false)
        if F.candidate_net_gain_evidence(true,assessment["capabilities"],assessment["hifi_review"];candidate_only=true)
            scoped=F.assess_plasma_concept(model,task)
            assessment["model_scope_net_gain"]=scoped["model_scope_net_gain"]
        end
        assessment["full_physics_verified_net_gain"]=F.compute_expected_manifest_net_gain(assessment)
        bundle=F.export_hifi_verification_bundle(model.config,assessment)
        bundle["assessment_mode"]=assessment_mode
        bundle["coupled_burn_source_comparison"]=comparison
        bundle["mainline_finite_window"]=replay.snapshot
        if !screening_review && matched && l5_power_bound!==nothing
            meter=reactor_review_power(l5_power_bound)
            if meter!==nothing
                bundle["candidate_meter"]=meter
                bind_reactor_sources!(bundle,l5_power_bound,reactor_electric_subject(declaration.config),
                    assembly.geometry_sha256)
            end
        end
        initial_projection===nothing || (bundle["mainline_finite_window"]["initial_state_projection"]=initial_projection)
        if beta_feedback!==nothing
            bundle["equilibrium"]["finite_beta_equilibrium_feedback_converged"]=beta_feedback.converged
            bundle["equilibrium"]["beta_residual"]=isfinite(beta_feedback.beta_residual) ? beta_feedback.beta_residual : "unknown"
        end
        bind_l5_full_review!(bundle,manifest,manifest_path)
        assessment["full_physics_verified_net_gain"]=bundle["full_physics_verified_net_gain"]
        return (;bundle,config=model.config,assessment,topology_evidence=topology)
    end
    state=Dict{String,Any}("field_scope"=>field.scope,
        "finite_beta_equilibrium_feedback_converged"=>beta_feedback!==nothing && beta_feedback.converged)
    if geometry["metric"]=="toroidal"
        topology=closed_finite_beta_core(design,field)
        topology["usable_at_declared_core_radius"] || throw(ArgumentError("finite-beta nested contours do not cover the declared closed core"))
        measured=first(topology["trials"])
        state["iota_profile"]=measured["refined_iota"]
        state["iota_profile_radii_m"]=measured["profile_radii_m"]
        state["finite_beta_contours"]=measured["poincare_contours"]
    end
    support=window.terminal_inventory_moments
    densities=support["density_m3"]
    energy=support["kinetic_energy_J_m3"]
    electron_keV=2energy[4]/(3densities[4]*E.keV_J)
    ion_keV=2sum(energy[i] for i in (1,2,3,5,6,7))/(3sum(densities[i] for i in (1,2,3,5,6,7))*E.keV_J)
    profiles=Dict("sampling_scope"=>"L5 volume-averaged terminal kinetic moments", "volume_m3"=>support["volume_m3"],
        "pressure_Pa"=>[2sum(energy)/3],"electron_density_m3"=>[densities[4]])
    support_limit=argmin(w->w.support_yield_margin,plant.windings)
    winding_limit=argmin(w->w.strain_margin/(w.winding_elastic_strain_peak+w.strain_margin),plant.windings)
    stress=support_limit.support_peak_von_mises_Pa
    yield_limit=stress*(1+support_limit.support_yield_margin)
    strain=winding_limit.winding_elastic_strain_peak
    strain_limit=strain+winding_limit.strain_margin
    if winding_refinement!==nothing
        stress_row=argmax(w->w.support_stress_upper_Pa/w.support_limit_Pa,winding_refinement)
        strain_row=argmax(w->w.elastic_strain_upper/w.elastic_strain_limit,winding_refinement)
        stress=stress_row.support_stress_upper_Pa;yield_limit=stress_row.support_limit_Pa
        strain=strain_row.elastic_strain_upper;strain_limit=strain_row.elastic_strain_limit
    end
    constraints=Dict("magnet_support_von_mises_Pa"=>Dict("threshold"=>yield_limit,"worst_value"=>stress,"margin"=>yield_limit-stress),
        "magnet_winding_elastic_strain"=>Dict("threshold"=>strain_limit,"worst_value"=>strain,"margin"=>strain_limit-strain))
    sol=Dict("peak_heat_flux_W_m2"=>window.target_heat_flux_W_m2,"exhaust_power_W"=>window.target_heat_W,
        "target_temperature_eV"=>window.final_edge.target_eV,"target_area_m2"=>window.target_area_m2,
        "target_footprint"=>window.target_footprint)
    row=Dict("status"=>"computed","magnetic"=>[state],"equilibrium_inputs"=>profiles,"sol"=>sol,
        "temperatures"=>Dict("electron_keV"=>[electron_keV],"ion_keV"=>[ion_keV]))
    gaps=unique(vcat(get(config["case"],"model_gaps",String[]),limitations,
        ["HiFi export carries solved L5 kinetic and engineering data; reduced mainline shell trajectories use a different fidelity"]))
    assessment=Dict("id"=>config["case"]["id"],"task"=>["L5 quasi-stationary finite burn window",string(window.duration_s)],
        "support"=>[row],"constraints"=>constraints,"model_gaps"=>gaps)
    assessment["hifi_review"]=Dict("assessment_mode"=>"l5_synthetic_projection","mainline_l5_roundtrip_passed"=>false)
    bundle=F.export_hifi_verification_bundle(config,assessment)
    bundle["assessment_mode"]="l5_synthetic_projection"
    bind_l5_full_review!(bundle,manifest,manifest_path)
    hasproperty(declaration,:prior_shell_comparison) &&
        (bundle["coupled_burn_source_comparison"]=declaration.prior_shell_comparison)
    (;bundle,config,assessment)
end

function reactor_burn_window_inputs(burn,support,transport)
    window=burn.window
    impurities=get(burn,:terminal_impurities,nothing)
    inventory=get(burn,:original_inventory,nothing)
    if inventory!==nothing && inventory.status=="computed"
        get(window,:initial_population,nothing)===nothing || throw(ArgumentError("conflicting burn initial state"))
        spatial=inventory.cold_fuel.status=="computed" && get(support,:auxiliary_heater,nothing)!==nothing
        zone_volumes=spatial ? get(support,:zone_volumes,nothing) : nothing
        seed=project_shell_burn_population(inventory,support.g,support.volume;zone_volumes)
        if hasproperty(burn,:kinetic_initialization)
            seed.initial_projection["kinetic_initialization"]=burn.kinetic_initialization
        end
        window=merge(window,seed)
    elseif impurities!==nothing
        get(window,:initial_population,nothing)===nothing ||
            throw(ArgumentError("burn initial population is both declared and sampled from the terminal species"))
        initial_population=k_open_burn_population(support.g,transport.physical_species;impurities...)
        window=merge(window,(;initial_population))
        if inventory!==nothing
            window=merge(window,(;initial_projection=Dict("status"=>inventory.status,"reason"=>inventory.reason)))
        end
    end
    start=get(burn,:measurement_start_s,nothing)
    if start!==nothing
        !hasproperty(window,:first_window_step) && isfinite(start) && 0<=start<window.duration ||
            throw(ArgumentError("declare one valid start for the measured burn window"))
        steps=ceil(Int,window.duration/support.dt)
        first_window_step=1+min(steps-1,round(Int,steps*(start/window.duration)))
        window=merge(window,(;first_window_step))
    end
    window
end

const fuel_applicability=GK.MHD3D.M.fuel_applicability

function reactor_alpha_drag(design,fidelity)
    H=GK.L5Hybrid
    modes=Symbol[]
    for part in (design.mhd,get(design,:hybrid,(;)),get(fidelity,:mhd,(;)),get(fidelity,:hybrid,(;)))
        hasproperty(part,:collisions) && push!(modes,part.collisions.electron_drag)
    end
    for part in (get(get(design,:burn,(;)),:support,(;)),get(fidelity,:burn,(;)),get(fidelity,:closed_burn,(;)))
        hasproperty(part,:alpha_electron_drag) && push!(modes,H.electron_drag_model(part.alpha_electron_drag))
    end
    isempty(modes) && return H.STIX_LOW_SPEED
    all(==(first(modes)),modes) || throw(ArgumentError("different Hybrid, burn or refinement alpha drag declarations"))
    first(modes)
end

function reactor_trajectory_inputs(design,fidelity,fuel_spec)
    inputs=merge(design.mhd,get(fidelity,:mhd,NamedTuple()))
    if hasproperty(design,:hybrid)
        inputs=merge(inputs,design.hybrid,get(fidelity,:hybrid,NamedTuple()))
        H=GK.L5Hybrid
        mode=reactor_alpha_drag(design,fidelity)
        collisions=get(inputs,:collisions,H.Collisions(;fuel=fuel_spec,electron_drag=mode))
        collisions.fuel==fuel_spec || throw(ArgumentError("explicit alpha collision fuel differs from reactor"))
        inputs=merge(inputs,(;collisions=H.Collisions(collisions.slowing,collisions.scattering,fuel_spec,mode)))
    end
    M=GK.MHD3D
    physics=inputs.physics
    merge(inputs,(;physics=M.TwoFluidPhysics(M.M.with_fuel(physics.transport,fuel_spec);
        hall=physics.hall,electron_pressure=physics.electron_pressure)))
end

function reactor_thermal_components(state,grid;thermal_weights=nothing)
    M=GK.MHD3D
    electron=ions=volume=0.0
    for index in CartesianIndices(grid.cells)
        i,j,k=Tuple(index)
        q=M.primitive_3d(state,grid,i,j,k,Val(false))
        v=thermal_weights===nothing ? grid.volume[i] : thermal_weights[index]
        electron+=v*q.ee;ions+=v*q.ei;volume+=v
    end
    (electron/volume,ions/volume)
end

function reactor_beta_feedback_step(initial,terminal,grid,window,previous;damping,rtol,thermal_weights=nothing)
    M=GK.MHD3D
    target=window.terminal_inventory_moments["kinetic_energy_J_m3"]
    desired=(target[4],sum(target[i] for i in (1,2,3,5,6,7)))
    actual=reactor_thermal_components(terminal,grid;thermal_weights)
    all(x->isfinite(x)&&x>0,(desired...,actual...)) ||
        throw(DomainError((desired,actual),"finite-beta feedback needs positive thermal densities"))
    pressure_residual=maximum(abs(a-b)/max(a,b) for (a,b) in zip(actual,desired))
    field_residual=if previous===nothing
        Inf
    else
        fields=M.M.face_arrays(terminal.field)
        old=M.M.face_arrays(previous.field)
        max(maximum(norm(a-b) for (a,b) in zip(fields,old)),0.0)/
            max(maximum(norm,fields),maximum(norm,old),floatmin(Float64))
    end
    beta_residual=max(pressure_residual,field_residual)
    updated=M.M.copy_state!(M.MHDState(grid),initial)
    e_scale=1+damping*(desired[1]/actual[1]-1)
    i_scale=1+damping*(desired[2]/actual[2]-1)
    for index in CartesianIndices(grid.cells)
        q=M.primitive_3d(initial,grid,Tuple(index)...,Val(false))
        fraction=thermal_weights===nothing ? 1.0 : thermal_weights[index]/grid.volume[index[1]]
        updated.ion_energy[index]=(thermal_weights===nothing ? i_scale : 1+fraction*(i_scale-1))*q.ei
        updated.energy[index]+=fraction*((e_scale-1)*q.ee+(i_scale-1)*q.ei)
    end
    (;updated,beta_residual,pressure_residual,field_residual,converged=beta_residual<=rtol)
end

function reactor_beta_feedback(coupled_window,mhd_inputs;max_iters,damping,rtol,thermal_weights=nothing,
        max_backtracks::Int=0,progress=(iteration,data)->nothing,on_backtrack=(data)->nothing)
    max_iters>=1 && 0<damping<=1 && 0<rtol<1 && max_backtracks>=0 ||
        throw(ArgumentError("invalid finite-beta feedback controls"))
    previous=nothing
    preceding_inputs=nothing
    preceding_window=nothing
    preceding_pressure=Inf
    used_damping=damping
    backtracks=0
    for iteration in 1:max_iters
        local result,terminal,update
        while true
            rejected=try
                result=coupled_window(mhd_inputs)
                terminal=result.hybrid===nothing ? result.mhd.final : result.hybrid.state
                update=reactor_beta_feedback_step(mhd_inputs.initial,terminal,mhd_inputs.grid,
                    result.window,previous;damping=used_damping,rtol,thermal_weights)
                if max_backtracks>0 && !update.converged && update.pressure_residual>preceding_pressure
                    backtracks<max_backtracks || throw(DomainError(
                        (preceding_pressure,update.pressure_residual),"finite-beta pressure backtracking exhausted"))
                    (;reason="pressure_residual_increased",preceding_pressure,trial_pressure=update.pressure_residual)
                else
                    nothing
                end
            catch err
                err isa DomainError && previous!==nothing && backtracks<max_backtracks || rethrow()
                if err.msg==KINETIC_BURN_INWARD_REASON
                    (;reason="inward_kinetic_flux",failed_rates_s_inv=err.val)
                elseif err.msg in (SOL_RETURN_CAPACITY_REASON,SOL_RETURN_GRID_REASON,Edge.CORE_SHELL_CAPACITY_REASON,Edge.SOL_SHELL_CAPACITY_REASON)
                    (;reason=err.msg,failed_measurement=err.val)
                else
                    rethrow()
                end
            end
            rejected===nothing && break
            used_damping/=2
            backtracks+=1
            on_backtrack((;iteration,backtracks,damping=used_damping,rejected...))
            fallback=reactor_beta_feedback_step(preceding_inputs.initial,previous,preceding_inputs.grid,
                preceding_window,nothing;damping=used_damping,rtol,thermal_weights)
            mhd_inputs=merge(preceding_inputs,(;initial=fallback.updated))
        end
        progress(iteration,(;update.pressure_residual,update.field_residual,update.beta_residual,
            update.converged,damping=used_damping))
        if update.converged || iteration==max_iters
            return result,(;update.converged,update.beta_residual,update.pressure_residual,
                update.field_residual,iterations=iteration,backtracks)
        end
        previous=terminal
        preceding_inputs=mhd_inputs
        preceding_window=result.window
        preceding_pressure=update.pressure_residual
        mhd_inputs=merge(mhd_inputs,(;initial=update.updated))
    end
end

function reactor_coupled_burn(design,fidelity,fuel_spec;trace_end_apertures,progress,measured,
        finite_beta_feedback,max_beta_iters,beta_damping,beta_rtol,thermal_weights=nothing,max_beta_backtracks=0,
        check_deadline=stage->nothing)
    F=FusionConceptStage01;N=Neutronics
    assembly=design.assembly
    volumes=reactor_source_volumes(assembly)
    closed_target=get(assembly,:closed_target,nothing)
    mapping_inputs=get(design,:mapping,nothing)
    controls=design.burn.controls
    mode=reactor_alpha_drag(design,fidelity)
    if mode==GK.L5Hybrid.MAXWELLIAN_SPEED
        hasproperty(design,:hybrid) && fuel_spec==GK.L5Hybrid.MHD.DT_FUEL ||
            throw(ArgumentError("finite-speed coupled alpha drag needs Hybrid and equimolar D-T"))
    end
    base_burn_settings=merge(design.burn.support,get(fidelity,:burn,NamedTuple()),(;alpha_electron_drag=mode))
    mhd_inputs=reactor_trajectory_inputs(design,fidelity,fuel_spec)
    terminal_card=get(merge(design.kinetics,get(fidelity,:kinetics,(;))),:terminal_hybrid,nothing)
    if thermal_weights===nothing && finite_beta_feedback && terminal_card!==nothing &&
            hasproperty(terminal_card,:surface_angular_cells) && mapping_inputs!==nothing && mapping_inputs.geometry["metric"]=="toroidal"
        thermal_weights=measured("closed_core_pressure_quadrature") do
            closed_burn_thermal_weights(assembly,mhd_inputs.grid)
        end
    end
    if thermal_weights===nothing && finite_beta_feedback && mapping_inputs!==nothing &&
            get(design.burn,:kinetic_initialization,nothing)=="original_shell_moments" &&
            mapping_inputs.geometry["metric"]=="cylindrical"
        # The exterior numerical atmosphere is not a part of the burn
        # volume. Integrate intersections with the same transport surface.
        thermal_weights=measured("open_core_pressure_quadrature") do
            closed_burn_thermal_weights(assembly,mhd_inputs.grid)
        end
        sum(thermal_weights)>0 || throw(ArgumentError("no resolved open plasma volume"))
    end
    case_evidence=get(design,:case_evidence,(stage,data)->nothing)
    settings(name,base)=merge(base,get(fidelity,name,NamedTuple()))
    config=get(get(design,:mainline_verification,NamedTuple()),:config,Dict())
    requests=reactor_cycle_requests(config)
    cycle_task=isempty(requests) || !all(==(first(requests)),requests) ? nothing : first(requests)
    overlap=get(get(config,"l5_verification",Dict()),"steady_overlap",Dict())
    preheat_end_s=get(overlap,"preheat_end_s",nothing)
    if preheat_end_s!==nothing
        isempty(requests) && F.card_number(preheat_end_s) && 0<preheat_end_s<config["run"]["duration_s"] ||
            throw(ArgumentError("steady preheat requires an internal boundary and no periodic declaration"))
    end
    fast_periodic=get(get(config,"l5_verification",Dict()),"fast_periodic_initialization",false)
    fast_periodic isa Bool || throw(ArgumentError("fast_periodic_initialization must be boolean"))
    if fast_periodic
        cycle_task!==nothing && hasproperty(design,:hybrid) && reactor_periodic_mode(config) ||
            throw(ArgumentError("fast periodic initialization requires coupled Hybrid and a periodic task"))
    end
    live_births=get(get(config,"l5_verification",Dict()),"live_alpha_births",fast_periodic)
    live_births isa Bool && (!fast_periodic || live_births) ||
        throw(ArgumentError("live alpha births must be boolean and cannot be disabled for fast periodic initialization"))
    if live_births
        hasproperty(design,:hybrid) && isapprox(mhd_inputs.duration_s,design.burn.window.duration;rtol=1e-12,atol=0) &&
            iszero(get(design.burn,:measurement_start_s,0.)) ||
            throw(ArgumentError("live alpha births require the entire Hybrid and shell startup window"))
    end
    function advance_window(mhd_inputs)
        hybrid=nothing;mhd=nothing
        if hasproperty(design,:hybrid)
            hybrid=measured("MHD_fast_alpha_feedback") do
                shared_hybrid_trajectory(assembly;mhd_inputs...,cycle_task,preheat_end_s,check_deadline=()->check_deadline("MHD_fast_alpha_feedback"))
            end
        else
            mhd=measured("mhd") do
                shared_mhd_trajectory(assembly;mhd_inputs...)
            end
        end
        field=shared_reactor_field(assembly;mhd_run=mhd,hybrid_run=hybrid)
        kinetic_settings=settings(:kinetics,design.kinetics)
        terminal_control=get(kinetic_settings,:terminal_hybrid,nothing)
        terminal_input=nothing
        transport=measured("kinetic_transport") do
            if terminal_control===nothing
                if get(kinetic_settings,:parallel_boundary,nothing)==:closed && get(kinetic_settings,:flux_energy_edges_J,nothing)===nothing
                    levels=merge(base_burn_settings,get(fidelity,:closed_burn,(;)))
                    kinetic_settings=merge(kinetic_settings,(;flux_energy_edges_J=Edge.burn_energy_nodes_keV(levels.burn_energy_cells).*Edge.keV_J))
                end
                return shared_kinetic_transport(assembly;field,kinetic_settings...)
            end
            hybrid!==nothing && mapping_inputs!==nothing ||
                throw(ArgumentError("terminal kinetic binding requires the candidate Hybrid and physical geometry"))
            terminal_input=benchmark_k_terminal_kinetic_inputs(design,hybrid,field,terminal_control;progress)
            numerical=(; (key=>value for (key,value) in pairs(kinetic_settings) if key != :terminal_hybrid)...)
            if get(numerical,:flux_energy_edges_J,nothing)===nothing
                levels=terminal_input.settings.parallel_boundary==:closed ? merge(base_burn_settings,get(fidelity,:closed_burn,(;))) : base_burn_settings
                numerical=merge(numerical,(;flux_energy_edges_J=Edge.burn_energy_nodes_keV(levels.burn_energy_cells).*Edge.keV_J))
            end
            if get(terminal_control,:surface_angular_cells,nothing)!==nothing
                return closed_emitting_surface_transport(design,hybrid,terminal_input,numerical,terminal_control,
                    get(design,:on_flux_rejection,nothing))
            end
            shared_kinetic_transport(assembly;field=terminal_input.field,merge(numerical,terminal_input.settings)...)
        end
        levels=closed_target===nothing ? base_burn_settings : merge(base_burn_settings,get(fidelity,:closed_burn,(;)))
        weights=orbit_source_weights(design.burn,levels,volumes,fuel_spec)
        seed_source=N.VolumeNeutronSource(assembly.geometry,assembly.source_shells,
            reshape(weights, :,1),[F.BENCHMARK_DT_NEUTRON_EV])
        orbit=measured("fast_alpha_orbits") do
            orbit_settings=merge(settings(:orbit,design.orbit),(;trace_end_apertures))
            orbit_field=thermal_weights===nothing || terminal_input===nothing ? field : terminal_input.field
            shared_geometry_orbit_support(assembly,seed_source;field=orbit_field,orbit_settings...)
        end
        burn_settings=base_burn_settings
        if terminal_input!==nothing && terminal_input.connection_length_m!==nothing
            burn_settings=merge(burn_settings,(;connection_length_m=terminal_input.connection_length_m))
        end
        closed_sol=nothing
        if closed_target!==nothing
            trace_card=get(design.burn,:closed_sol,nothing)
            trace_card!==nothing || throw(ArgumentError("toroidal limiter bays require declared SOL launch points"))
            trace_field=terminal_input===nothing ? field : terminal_input.field
            closed_sol=measured("closed_limiter_SOL_connections") do
                benchmark_k_closed_sol_connections(assembly,trace_field,trace_card)
            end
            burn_settings=merge(burn_settings,get(fidelity,:closed_burn,NamedTuple()),
                (;connection_length_m=closed_sol.connection_length_m))
        end
        verification=get(design,:mainline_verification,(;))
        source=get(burn_settings,:shell_cold_fuel,nothing)
        resolved_inlet=source!==nothing && source.status=="computed" && source.drives.closed_valve
        allow_return_adjustment=get(verification,:review_finite_window,false) &&
            get(verification,:allow_supply_limited_screening,false)
        finite_return_screening=allow_return_adjustment && !resolved_inlet &&
            terminal_control===nothing && !finite_beta_feedback && !hasproperty(design.burn,:maximum_inventory_fraction)
        if hasproperty(transport,:radial_area_m2)
            burn_settings=merge(burn_settings,(;transport.radial_area_m2))
        end
        support=measured("kinetic_burn_interface") do
            coupled=kinetic_burn_support(transport,orbit;volume_m3=sum(volumes),sol_controls=controls,
                on_flux_rejection=get(design,:on_flux_rejection,nothing),finite_return_screening,allow_return_adjustment,
                merge(burn_settings,(;fuel=fuel_spec))...)
            limit_burn_inventory_step(merge(coupled,(;zone_volumes=volumes)),design.burn)
        end
        window=measured("burn_SOL") do
            try
                inputs=reactor_burn_window_inputs(design.burn,support,transport)
                burn_support=finite_return_screening ? screen_finite_radial_return(support,inputs,controls) : support
                burn_operating_window(burn_support,controls;inputs...,preheat_end_s,fast_periodic_initialization=fast_periodic)
            catch err
                err isa ErrorException && err.msg=="net mirror outflow reversed" || rethrow()
                throw(DomainError((;particle_rate_s_inv=Float64(support.particle_rate),
                    ion_cooling_s_inv=support.ion_cooling,electron_cooling_s_inv=support.electron_cooling,loss_cone=transport.loss_cone,
                    dt_s=support.dt),err.msg))
            end
        end
        window=merge(window,(;alpha_coulomb_log=16.,hybrid_coulomb_log=hybrid===nothing ? nothing : hybrid.alpha_coulomb_log))
        hybrid===nothing || hybrid.alpha_electron_drag==window.alpha_electron_drag ||
            throw(ArgumentError("Hybrid and Edge drag differ"))
        # Preserve the actual pre-qualification trial, including its gross
        # debits and donor corrections, even if a later feedback step fails.
        # This is diagnostic evidence, not a converged grid measurement.
        if hasproperty(transport,:surface_quadrature) && window.radial_boundary_transfer!==nothing
            case_evidence("closed_radial_trial",(;window.radial_boundary_transfer,
                window.terminal_inventory_moments,window.target_heat_flux_W_m2,
                window=(;start_s=window.time_start_s,end_s=window.time_end_s,
                    step_s=window.integration_step_s,steps=window.steps),
                resolution=(;burn_energy_cells=length(support.g.energy)),
                spectrum_domain=(;horizon_s=transport.fixed_spectrum_horizon_s-transport.settling_duration_s,
                    transport.settling_duration_s)))
        end
        (;mhd,hybrid,field,terminal_input,transport,orbit,closed_sol,support,window)
    end
    function coupled_window(inputs)
        # The original prompt cohort supplies only the field predictor.
        # No predictor phase, inventory or port enters the accepted history.
        predicted=advance_window(inputs)
        live_births || return predicted
        coordinates(w)=vcat(w.fast_start===nothing ? Float64[] : reduce(vcat,w.fast_start.spectra),
            [x.alpha_count for r in w.step_observations for x in r.shell_observations],
            [x.alpha_energy_J for r in w.step_observations for x in r.shell_observations])
        tolerance=fast_periodic ? min(beta_rtol,cycle_task["reset_tolerance"]) : min(beta_rtol,1e-12)
        for pass in 1:max_beta_iters
            live=live_alpha_markers(assembly,predicted.window,inputs)
            next=advance_window(merge(inputs,live))
            left,right=predicted.window.step_observations,next.window.step_observations
            length(left)==length(right) && all(a.time_start_s==b.time_start_s && a.time_end_s==b.time_end_s
                for (a,b) in zip(left,right)) || throw(ArgumentError("alpha feedback changed the burn clock"))
            old,new=coordinates(predicted.window),coordinates(next.window)
            defect=maximum(abs.(new.-old)./max.(abs.(new),abs.(old),floatmin(Float64)))
            receipt=(;pass,defect,tolerance,markers=length(live.injections),
                birth_count=sum(r.number for r in live.injections),birth_energy_J=next.hybrid.birth_injection_totals[4],
                maximum_birth_time_error_s=inputs.duration_s/inputs.steps)
            case_evidence("fast_alpha_feedback_$pass",fast_periodic ? merge(receipt,(;next.window.fast_start.evidence)) : receipt)
            if defect<=tolerance
                return merge(next,(;hybrid=merge(next.hybrid,(;birth_feedback=receipt))))
            end
            predicted=next
        end
        throw(DomainError(max_beta_iters,"fast alpha feedback did not converge"))
    end
    result,feedback=if finite_beta_feedback
        log_beta=(i,data)->case_evidence("finite_beta_iteration_$i",data)
        log_backtrack=data->case_evidence("finite_beta_backtrack_$(data.backtracks)",data)
        solved=reactor_beta_feedback(coupled_window,mhd_inputs;max_iters=max_beta_iters,damping=beta_damping,
            rtol=beta_rtol,thermal_weights,progress=log_beta,max_backtracks=max_beta_backtracks,on_backtrack=log_backtrack)
        case_evidence("finite_beta_equilibrium_feedback",last(solved))
        solved
    else
        coupled_window(mhd_inputs),(;converged=false,beta_residual=Inf,pressure_residual=Inf,field_residual=Inf,iterations=0)
    end
    result,feedback
end

function reactor_coolant_channels(channels,magnetic_field;threaded=true)
    Plant.independent_plant_map(channels;threaded) do c
        Plant.liquid_metal_channel(c.path_m,c.x_edges,c.y_edges,c.fluid_mask;magnetic_field,c.parameters...)
    end
end

function reactor_periodic_mode(config)
    data=get(config,"l5_verification",Dict())
    mode=get(data,"periodic_initialization",false)
    mode isa Bool || throw(ArgumentError("periodic_initialization must be boolean"))
    haskey(data,"periodic_dispatch") && !mode && throw(ArgumentError("periodic dispatch needs periodic initialization"))
    mode || return false
    get(data,"neutron_time_strata",true)===true && haskey(data,"neutron_breaks_eV") ||
        throw(ArgumentError("periodic closure requires time- and energy-resolved MC"))
    tasks=reactor_cycle_requests(config)
    length(tasks)==1 && preheat_boundary(only(tasks))!==nothing &&
        !haskey(data,"steady_overlap") && haskey(data,"thermal_initialization") &&
        (haskey(data,"service_response") || haskey(data,"nominal_secondary")) && haskey(data,"service_initialization") &&
        haskey(data["service_initialization"],"phase_controls") ||
        throw(ArgumentError("periodic initialization requires one warmup clock and explicit thermal and shaft controls"))
    fuel=data["fuel_cycle"]
    all(k->haskey(fuel,k),("initial_inventory_kg","initial_pumped_kg")) ||
        throw(ArgumentError("periodic operation needs independent installed fuel inventories and pump partition"))
    true
end

"""Run all seven existing physics components on shared inputs and retain their gaps.

`design` holds the assembly plus physical `mhd`, `kinetics`, `orbit`, `burn`,
`neutronics` and `plant` inputs. `fidelity` contains numerical overrides for
the corresponding stages. It never changes materials, powers or acceptance
thresholds. Burn input has `controls`, `support` and `window` fields; plant
input has `parameters`, `channels`, `target_faces`, `wall_power_ports` and
`coolant_field` (:total or an explicitly approximate :vacuum). Target faces
may carry physical patch areas where the thermal and physical meshes differ.
Alternatively `plant.warm_layout` supplies an embedded physical coolant
layout, solid and winding cards, and planar receiver patches. Each numerical
`fidelity.plant` then rebuilds all dependent fields on the same new grid.
Open geometry can declare external target pipes with physical channel indices
for each end and the parameters of the validated pipe model.
Embedded passages can declare `external_loops` keyed by primary loop for
shared supply/return losses and the return head on the warm structure.
An optional `hybrid` input supplies the physical initial alpha cohort and
collision settings for the two-way Hybrid evolution of the same MHD state.
The burn window must supply its own explicit initial populations.
Alternatively, `burn.terminal_impurities` sets trace plasma impurities for a
population sampled from the candidate Hybrid species. `kinetics.terminal_hybrid`
traces the live Hybrid field before building GK inputs.

The actual integrated burn supplies neutron rate/mean energy, auxiliary
work, tritium throughput and the energy spectrum of recorded fast-alpha
losses. The mean-energy neutron source, frozen MHD/GK response and unresolved
direction and collector acceptance of the DEC source remain approximations.
"""
function evaluate_l5_full_reactor(design;kwargs...)
    config=get(get(design,:mainline_verification,NamedTuple()),:config,Dict())
    reactor_periodic_mode(config)
    steady=get(get(config,"l5_verification",Dict()),"steady_overlap",Dict())
    scope=(;owner=current_task(),originals=Dict{String,Any}(),cycles=deepcopy(reactor_cycle_requests(config)),
        warm=get(steady,"preheat_end_s",nothing))
    task_local_storage(:reactor_preheat_originals,scope) do
        evaluate_reactor_trajectory(design;kwargs...)
    end
end

function evaluate_reactor_trajectory(design;fidelity,progress=(stage,seconds)->nothing,refinement_reference=nothing,
        check_deadline=stage->nothing,screening_mode::Bool=true,finite_beta_feedback::Bool=get(design,:finite_beta_feedback,false),
        max_beta_iters::Int=get(design,:max_beta_iters,4),max_beta_backtracks::Int=get(design,:max_beta_backtracks,0),
        beta_damping::Real=0.5,beta_rtol::Real=1e-2)
    F=FusionConceptStage01;N=Neutronics;P=Plant
    verification_config=get(get(design,:mainline_verification,NamedTuple()),:config,Dict())
    declared_fuel=get(design,:fuel,get(verification_config,"fuel_mixture",get(verification_config,"dt_fuel",nothing)))
    applicability=fuel_applicability(declared_fuel)
    applicability.applicable || return (;applicability...,all_seven_components_computed=false,
        full_physics_verified_net_gain=false,limitations=[applicability.reason])
    fuel_spec=applicability.fuel
    max_beta_iters>=1 && max_beta_backtracks>=0 && 0<beta_damping<=1 && 0<beta_rtol<1 ||
        throw(ArgumentError("invalid finite-beta feedback controls"))
    assembly=design.assembly;volumes=reactor_source_volumes(assembly)
    case_evidence=get(design,:case_evidence,(stage,data)->nothing)
    settings(name,base)=merge(base,get(fidelity,name,NamedTuple()))
    elapsed=Dict{String,Float64}()
    function measured(work,stage)
        check_deadline(stage)
        started=time_ns()
        try
            result=work()
            check_deadline(stage)
            result
        finally
            seconds=(time_ns()-started)*1e-9
            elapsed[stage]=get(elapsed,stage,0.)+seconds
            progress(stage,seconds)
        end
    end
    (get(design.burn.window,:initial_population,nothing)!==nothing ||
        get(design.burn,:terminal_impurities,nothing)!==nothing) ||
        throw(ArgumentError("a full reactor evaluation requires an explicit initial burn population"))
    burn_settings=settings(:burn,design.burn.support)
    mapping_inputs=get(design,:mapping,nothing)
    physical_topology=mapping_inputs===nothing ? nothing : get(mapping_inputs.geometry,"metric",nothing)
    open_geometry=physical_topology=="cylindrical"
    dec_declaration=get(design.plant,:dec_stages,nothing)
    axial_target=get(assembly,:axial_target,nothing)
    closed_target=get(assembly,:closed_target,nothing)
    dec_declaration===nothing || open_geometry || throw(ArgumentError("axial DEC requires the mapped open-cylinder geometry"))
    controls=design.burn.controls
    length(controls)==6 && all(v->isfinite(v)&&0<=v<=1,controls) ||
        throw(ArgumentError("six bounded burn controls required"))
    target_area=burn_settings.target_area_m2*(1+16controls[4])
    if axial_target!==nothing
        open_geometry && isapprox(target_area,axial_target.projected_area_m2;rtol=1e-12,atol=0) ||
            throw(ArgumentError("the burn target area must match the installed axial target bays"))
    end
    if closed_target!==nothing
        physical_topology=="toroidal" && isapprox(target_area,closed_target.area_m2;rtol=1e-12,atol=0) ||
            throw(ArgumentError("the burn target area must match the installed toroidal limiter bays"))
    end
    closed_refinement=nothing
    qualify_closed=get(fidelity,:qualify_closed_surface,get(design,:qualify_closed_surface,false))
    result,feedback=if physical_topology=="toroidal" && qualify_closed && hasproperty(design,:closed_refinement_design)
        resolved=measured("same_candidate_closed_burn_refinement") do
            closed_candidate_refinement(design;progress,check_deadline)
        end
        closed_refinement=resolved.evidence
        resolved.coupled,resolved.feedback
    else
        reactor_coupled_burn(design,fidelity,fuel_spec;trace_end_apertures=dec_declaration!==nothing,
            progress,measured,finite_beta_feedback,max_beta_iters,max_beta_backtracks,beta_damping,beta_rtol,check_deadline)
    end
    (;mhd,hybrid,field,terminal_input,transport,orbit,closed_sol,support,window)=result
    radial_transfer=window.radial_boundary_transfer
    if radial_transfer!==nothing && hasproperty(radial_transfer.face,:open_current_windows)
        diagnostic=Dict{String,Any}()
        replayed=open_radial_exchange_replayed(window,support,transport;diagnostic)
        case_evidence("open_radial_exchange",(;radial_transfer,replayed,diagnostic))
    end
    return_limitation=radial_transfer===nothing ? nothing : get(radial_transfer.face,:return_limitation,nothing)
    screened_return=get(something(return_limitation,(;)),:finite_screening_only,false)
    if radial_transfer!==nothing && hasproperty(radial_transfer.face,:open_current_windows) && !screened_return
        replayed || throw(DomainError(diagnostic,"open radial transfer did not replay"))
    end
    window_evidence=screened_return ? nothing : quasi_stationary_burn_evidence(window)
    case_evidence("burn_SOL",(;target_heat_flux_W_m2=window.target_heat_flux_W_m2,
        fusion_power_W=window.fusion_power_W,quasi_stationary=window_evidence!==nothing,
        integration_steps=window.steps,integration_step_s=window.integration_step_s,
        sol_boundary_continuations=window.sol_boundary_continuations,maximum_sol_iterations=window.maximum_sol_iterations,
        measurement_start_s=window.time_start_s,measurement_end_s=window.time_end_s,
        independent_balance=window.balance.independent_balance,
        numerical_floor_injection_J=window.balance.numerical_floor_injection_J))
    warm_layout=get(design.plant,:warm_layout,nothing)
    plant_fidelity=get(fidelity,:plant,NamedTuple())
    plant_input=if warm_layout===nothing
        merge(design.plant,(;parameters=merge(design.plant.parameters,plant_fidelity)))
    else
        measured("warm_plant_discretization") do
            benchmark_k_warm_plant(assembly,design.plant;mapping=get(design,:mapping,nothing),plant_fidelity...)
        end
    end
    if hasproperty(plant_input,:spatial_discretization) && get(design,:case_evidence,nothing)!==nothing
        case_evidence("warm_mesh",plant_input.spatial_discretization)
    end
    plant_parameters=plant_input.parameters
    grid=plant_parameters.grid;n=length(grid.volumes_m3)
    get(plant_input,:dec_stages,nothing)==dec_declaration || throw(ArgumentError("thermal discretization changed the DEC boundary"))
    get(plant_parameters,:dec,nothing)===nothing || throw(ArgumentError("declare DEC stages at the burn-window boundary"))
    target_footprint_areas(grid,plant_input.target_faces,target_area)
    source_powers=reactor_burn_plant_source(window)
    # A necessary mean balance is available before sampling any neutrons.
    # The measured plasma stock is a separate conditional requirement,
    # never an assumed equilibrium or a prescribed initial reserve.
    if plant_parameters.fuel_parameters!==nothing
        ports=(;burn_s=source_powers.burn_atoms_s,pump_s=source_powers.pumped_tritium_atoms_s,
            cold_escape_s=source_powers.escaped_cold_tritium_atoms_s,cx_s=source_powers.charge_exchange_tritium_atoms_s,
            feed_s=source_powers.inventory.partition.external_feed_atoms_s)
        required(floor)=P.tritium_recovery_screen(plant_parameters.fuel_parameters;ports...,plasma_floor_kg=floor)
        pump_handoff=nothing
        periods=if reactor_periodic_mode(verification_config)
            rates=reactor_tritium_steps(window,nothing)
            clock=[window.time_start_s;[r.time_end_s for r in window.step_observations]]
            cycle_task=only(reactor_cycle_requests(verification_config))
            phase_grid=F.Accounting.cycle_sample_grid(cycle_task,clock)
            observed=F.Accounting.first_observed_cycle(cycle_task)
            ix=phase_grid.indexes[observed]
            installed=verification_config["l5_verification"]["fuel_cycle"]
            pump_handoff=P.periodic_pump_reachability(plant_parameters.fuel_parameters,
                view(rates,1:first(ix)-1),view(rates,first(ix):last(ix)-1),installed["initial_pumped_kg"])
            [merge((;cycle=i),P.periodic_port_requirement(plant_parameters.fuel_parameters,
                view(rates,first(phase_grid.indexes[i]):last(phase_grid.indexes[i])-1))) for i in observed:phase_grid.count]
        else
            ()
        end
        periodic=isempty(periods) ? (;) : (;periods,pump_handoff)
        if !isempty(periods) && get(window,:fast_start,nothing)!==nothing
            shooting=window.fast_start.evidence
            periodic=merge(periodic,(;compiled_pairs_s=shooting.compiled_pairs_s,
                solved_pairs_s=shooting.solved_pairs_s,periodic_handoff_defect=window.fuel_input["periodic_handoff_defect"]))
        end
        case_evidence("tritium_demand",(;ports,exhaust=reactor_isotope_exhaust(window.step_observations),
            duration_s=window.duration_s,partition=source_powers.inventory.partition,periodic...,
            optimistic=required(0.),at_measured_mean=required(source_powers.inventory.mean_atoms*P.TRITIUM_ATOM_KG)))
        for (i,demand) in pairs(periods)
            demand.status=="breeding_response_required" ||
                throw(DomainError(demand,"period $(demand.cycle) cannot establish positive periodic fuel inventories before transport"))
        end
        pump_handoff!==nothing && pump_handoff.excluded &&
            throw(DomainError(pump_handoff,"installed warmup cannot reach the periodic pumped inventory"))
    end
    sources=burn_neutron_sources(assembly,window;volume_m3=support.volume)
    sources.moments===nothing || case_evidence("neutron_shell_source",
        (;sources.moments...,spectrum_resolved=false,response_uncertainty="unverified"))
    surface=reactor_surface_heat(window,grid,plant_input.target_faces,plant_input.wall_power_ports)
    dec=dec_declaration===nothing ? nothing : measured("burn_window_DEC") do
        burn_window_dec(window,dec_declaration,orbit)
    end
    loss_routing=reactor_loss_routing(window,surface,dec;open_geometry,dec_declared=dec_declaration!==nothing)
    # Warm material heat and each cold winding have distinct MC bins. Gaps
    # in their combined coverage are rejected by evaluate_plant_3d.
    voxels=reactor_heat_voxels(assembly,grid;cell_regions=get(plant_input,:thermal_cell_regions,nothing),
        reference_projection=hasproperty(design,:envelope_provenance))
    neutron_settings=settings(:neutronics,design.neutronics.settings)
    all(k->!(k in (:seed,:voxel_index,:retain_events,:regional_covariance,:spatial_covariance,
                  :receiver_count,:primary_receiver)),keys(neutron_settings)) ||
        throw(ArgumentError("the coupled evaluator owns shared heat bins and reaction evidence"))
    inventory=get(design.neutronics,:initial_nuclear_mass_energy_J,
        mapping_inputs===nothing ? nothing : get(mapping_inputs.parameters,:initial_nuclear_mass_energy_J,nothing))
    inventory===nothing && throw(ArgumentError("declare the physical nuclear inventory for the same assembly"))
    length(inventory)==length(sources.sources) || throw(DimensionMismatch("source-bin nuclear inventories"))
    mapping_inputs===nothing || length(mapping_inputs.shell_geometry.centers)==length(sources.sources) ||
        throw(DimensionMismatch("mainline and sampled source shells differ"))
    receivers=mapping_inputs===nothing ? nothing : N.benchmark_i_receivers(assembly)
    receive=receivers===nothing ? NamedTuple() :
        (;receiver_count=length(assembly.region_roles),primary_receiver=reactor_primary_region)
    spatial_covariance=isempty(get(neutron_settings,:winding_nextflight_regions,()))
    timed=get(get(verification_config,"l5_verification",Dict()),"neutron_time_strata",reactor_periodic_mode(verification_config))
    timed isa Bool || throw(ArgumentError("neutron_time_strata must be boolean"))
    timed && sources.moments===nothing && throw(ArgumentError("timed transport requires measured shell sources"))
    if haskey(get(verification_config,"l5_verification",Dict()),"neutron_breaks_eV")
        timed && all(hasproperty(s,:neutron_spectrum) for row in window.step_observations for s in row.shell_observations) ||
            throw(ArgumentError("requested birth spectrum missing"))
    end
    plan=timed ? neutron_basis_plan(window,sources.rates_s,neutron_settings.histories) : nothing
    bins=timed ? timed_neutron_sources(assembly,plan) :
        [(;shell=i,group=1,source) for (i,source) in enumerate(sources.sources)]
    raw=measured("neutron_photon_transport") do
        map(enumerate(bins)) do (i,bin)
            source=bin.source
            i==1 || check_deadline("neutron_photon_transport")
            settings_for_bin=timed ? merge(neutron_settings,(;bin.histories,
                batch_size=min(neutron_settings.batch_size,cld(bin.histories,Threads.nthreads())))) : neutron_settings
            response=N.run_neutron_photon_transport(assembly.geometry,design.neutronics.materials,source;
                settings_for_bin...,receive...,blanket_regions=findall(==(:blanket),assembly.region_roles),seed=design.neutronics.seed+i-1,voxel_index=voxels.voxel_index,retain_events=true,
                regional_covariance=:energy_conditioning,spatial_covariance,
                check_deadline=ReactorCheckpoint(()->check_deadline("neutron_photon_transport")))
            merge(response,(;source_shell=bin.shell,source_group=bin.group,source_rate_s=source.total_rate_s,source_energy_eV=only(source.energies_eV)))
        end
    end
    if receivers!==nothing
        all(r->isempty(setdiff(findall(>(0),r.primary_incidence_per_source),receivers.regions)),raw) ||
            throw(ArgumentError("observed primary incidence includes unresolved receiver areas"))
        raw=[merge(r,(;primary_incidence_per_source=r.primary_incidence_per_source[receivers.regions],
            primary_incidence_standard_error=r.primary_incidence_standard_error[receivers.regions])) for r in raw]
    end
    aggregate_reactions=get(design.neutronics,:aggregate_reactions,Dict())
    samples=[bounded_reactor_transport(r,design.neutronics.materials,inventory[r.source_shell],voxels.cell_count;
            aggregate_reactions,voxels.relocated_tag_offset) for r in raw]
    strata=timed ? timed_neutron_response(window,samples,sources.rates_s,plan) : nothing
    transports=timed ? strata.columns : samples
    all(FusionConceptStage01._neutron_source_energy_matches(r.mean[1],E)
        for (r,E) in zip(transports,sources.shell_energies_eV)) ||
        throw(ArgumentError("neutron transport changed source-shell birth energy"))
    breeding=reactor_breeding_response(assembly,raw,transports,sources.rates_s)
    (;TBR,TBR_error)=breeding
    TBR_sampling_lower=TBR-3TBR_error
    neutron_audit=max(maximum(r.balance.relative_defect for r in transports),maximum(r.balance.relative_defect for r in samples))
    eV_J=F.Types.SI_ELEMENTARY_CHARGE_C
    heat_transfer=(;physical_receiver_radius_m=voxels.physical_receiver_radius_m,
        physically_located_fallback_W=sum(r.physical_receiver_heat_eV_per_source*rate*eV_J
            for (r,rate) in zip(transports,sources.rates_s)),
        contiguous_material_fallback_W=sum(r.contiguous_receiver_heat_eV_per_source*rate*eV_J
            for (r,rate) in zip(transports,sources.rates_s)),
        relocated_heat_W=sum(r.relocated_heat_eV_per_source*rate*eV_J for (r,rate) in zip(transports,sources.rates_s)),
        largest_index_relocation_ring=maximum(r.largest_heat_relocation_ring for r in transports))
    case_evidence("neutron_photon_transport",(;minimum_histories=minimum(r.histories for r in raw),
        time_basis=timed,independent_sources=length(samples),total_histories=sum(r.histories for r in samples),
        maximum_conservation_defect=neutron_audit,TBR,TBR_standard_error=TBR_error,TBR_sampling_lower,source_partition=breeding.source,heat_transfer))
    plant_input.coolant_field in (:total,:vacuum) || throw(ArgumentError("unknown coolant field boundary"))
    coolant_field=plant_input.coolant_field==:total ? field : shared_reactor_field(assembly)
    embedded=get(plant_input,:embedded_coolant,nothing)
    embedded===nothing || embedded.geometry_sha256==assembly.geometry_sha256 ||
        throw(ArgumentError("coolant paths belong to a different physical irradiation geometry"))
    channel_inputs=embedded===nothing ? plant_input.channels : [plant_input.channels;embedded.channels]
    channels=measured("coolant_hydraulics") do
        reactor_coolant_channels(channel_inputs,x->first(coolant_field.sample(x)))
    end
    warm_coolant_loops=nothing
    if embedded!==nothing
        base=plant_parameters.thermal_connections
        embedded_channels=channels[length(plant_input.channels)+1:end]
        loop_cards=get(embedded,:external_loops,nothing)
        if loop_cards!==nothing
            get(embedded,:external_hydraulic,nothing)===nothing ||
                throw(ArgumentError("warm external pipe work is both calculated and declared"))
            warm_coolant_loops=measured("warm_coolant_supply_return") do
                benchmark_k_external_coolant_loops(embedded.maps,embedded_channels,loop_cards)
            end
        end
        if warm_layout!==nothing && get(design,:case_evidence,nothing)!==nothing
            vessel_regions=Set(p.region for p in warm_layout.layout.passages if assembly.region_roles[p.host_region]==:vessel)
            if !isempty(vessel_regions)
                vessels=[(;p.name,p.primary_loop,h.pressure_drop_Pa,h.hydraulic_power_W,h.flow_m3_s,
                        flow_segment_lengths_m=vec(sum(abs,diff(p.channel.path_m;dims=2);dims=1)))
                    for (p,h) in zip(embedded.maps,embedded_channels) if p.region in vessel_regions]
                power_W=sum(v.hydraulic_power_W for v in vessels)
                loop_names=Set(v.primary_loop for v in vessels)
                loops=warm_coolant_loops===nothing ? NamedTuple[] : filter(l->l.name in loop_names,warm_coolant_loops.loops)
                case_evidence("vessel_coolant_hydraulics",(;passages=vessels,hydraulic_power_W=power_W,grid_shape=Plant.thermal_grid_shape(grid),
                    electrical_pump_power_W=power_W/plant_parameters.power_services.pump_efficiency,shared_loops=loops))
            end
        end
        return_drop=warm_coolant_loops===nothing ? Dict{String,Float64}() : warm_coolant_loops.upper_return_drop_Pa
        supply=benchmark_k_coolant_connections(embedded.maps,embedded_channels;upper_return_drop_Pa=return_drop)
        inside=supply.thermal_connections
        inlet_offset=length(get(base,:inlets,Tuple[]));outlet_offset=length(get(base,:outlets,Tuple[]))
        circuits=[merge(s,(;inlet=s.inlet .+ inlet_offset,outlet=s.outlet .+ outlet_offset)) for s in supply.primary_streams]
        thermal_connections=merge(base,(;flows=[get(base,:flows,Tuple[]);inside.flows],
            inlets=[get(base,:inlets,Tuple[]);inside.inlets],outlets=[get(base,:outlets,Tuple[]);inside.outlets]))
        wall_model=benchmark_k_coolant_wall_load(plant_parameters.wall_model,supply.fluid_pressure,grid)
        plant_parameters=merge(plant_parameters,(;thermal_connections,wall_model,
            primary_streams=[plant_parameters.primary_streams;circuits]))
    end
    piping=get(plant_input,:external_target_pipes,nothing)
    piping===nothing || open_geometry || throw(ArgumentError("external target pipe model requires mapped open geometry"))
    external_pipes=piping===nothing ? nothing : measured("external_target_pipes") do
        reactor_external_target_pipes(assembly,channels,piping)
    end
    external_hydraulic_W=external_pipes===nothing ? get(plant_parameters,:external_hydraulic_power_W,0.) :
        external_pipes.nominal_hydraulic_W
    external_hydraulic_allowance_W=external_pipes===nothing ? 0. : external_pipes.magnetic_allowance_W
    coolant_return=embedded===nothing ? nothing :
        (warm_coolant_loops===nothing ? get(embedded,:external_hydraulic,nothing) : warm_coolant_loops)
    if coolant_return!==nothing
        all(x->isfinite(x) && x>=0,(coolant_return.nominal_W,coolant_return.allowance_W)) ||
            throw(ArgumentError("finite nonnegative exterior coolant work and uncertainty required"))
        external_hydraulic_W+=coolant_return.nominal_W
        external_hydraulic_allowance_W+=coolant_return.allowance_W
    end
    !hasproperty(plant_parameters.power_services,:fuel_feed_enthalpy_W) ||
        throw(ArgumentError("the coupled plant fuel enthalpy comes from the measured burn window"))
    service_inputs=reactor_lead_services(plant_parameters.power_services,mapping_inputs)
    separate_fuel_supply=hasproperty(service_inputs,:fuel_feed_heater_efficiency)
    heater_efficiency=get(service_inputs,:fuel_feed_heater_efficiency,service_inputs.wall_plug_efficiency)
    services=merge(service_inputs,(;source_powers.auxiliary_deposited_W,source_powers.fuel_feed_enthalpy_W,
        fuel_feed_heater_efficiency=heater_efficiency))
    fuel=reactor_fuel_cycle_parameters(source_powers,plant_parameters.fuel_parameters)
    cell_map=Dict(i=>(i<=n ? i : 0) for i in 1:n+length(assembly.winding_regions))
    plant=measured("thermal_FEA_fuel_electric") do
        P.evaluate_plant_3d(transports,sources.rates_s;merge(plant_parameters,
            (;breeding_observable=breeding.observable,surface_fluxes=surface.fluxes,hydraulic_channels=channels,winding_regions=assembly.winding_regions,
                all_coils=assembly.mainline_coils,power_services=services,fuel_parameters=fuel,
                finite_fuel_inventory=source_powers.inventory,
                external_hydraulic_power_W=external_hydraulic_W,
                checkpoint=ReactorCheckpoint(name->check_deadline("thermal_FEA_fuel_electric/"*name)),
                thermal_evidence=data->begin
                    regions=get(plant_input,:thermal_cell_regions,nothing)
                    hotspots=regions===nothing ? data.hotspots : map(data.hotspots) do spot
                        region=regions[spot.cell]
                        material_region=assembly.geometry.regions[region]
                        conductive_faces=map(spot.conductive_faces) do face
                            neighbour=assembly.geometry.regions[regions[face.cell]]
                            merge(face,(;region=neighbour.name,material=neighbour.material))
                        end
                        merge(spot,(;region=material_region.name,region_index=region,material=material_region.material,
                            conductive_faces))
                    end
                    case_evidence("warm_thermal_balance",merge(data,(;hotspots)))
                end,
                thermal_field_evidence=get(design,:warm_thermal_field_evidence,nothing)===nothing ? nothing :
                    (thermal,nuclear)->design.warm_thermal_field_evidence(thermal,nuclear,
                        get(plant_input,:thermal_cell_regions,nothing)),
                wall_evidence=wall->case_evidence("wall_HEX8",reactor_wall_stress_evidence(wall,assembly,
                    get(plant_input,:thermal_cell_regions,nothing))),
                transport_cell_map=cell_map,operating_evidence=window_evidence,dec=dec===nothing ? nothing : dec.lower,
                screening_mode))...)
    end
    mapping=nothing
    if mapping_inputs!==nothing
        m=mapping_inputs
        roles=map(r -> r==:first_wall ? :wall : r in (:blanket,:winding) ? r : :other,assembly.region_roles)
        parameters=merge(m.parameters,(;initial_nuclear_mass_energy_J=inventory,aggregate_reactions,bounded_inclusive=true,
            breeding_observable=breeding.observable,tritium_origins=Receipts.portable_mhd(breeding.origins),
            burn_source=burn_source_declaration(window,sources.moments),region_roles=roles,receiver_area_m2=receivers.area_m2,winding_regions=assembly.winding_regions))
        mapping=N.mapped_transport_response(m.geometry,m.shell_geometry,m.magnet,m.surfaces,
            assembly.geometry,transports,design.neutronics.materials;parameters...)
        mapping.mapped.tritium_yield==breeding.shells ||
            throw(ArgumentError("mapped and six-pool tritium sources differ"))
    end
    if timed
        timed_neutron_response_rows=Receipts.portable_mhd(strata.records)
        timed_neutron_columns=Receipts.portable_mhd(strata.summary)
        # Keep the per-step record with the measured comparison, separate
        # from the material declaration consumed by the mainline solver.
        mapping===nothing || (mapping=merge(mapping,(;timed_neutron_response=timed_neutron_response_rows,timed_neutron_columns)))
    end
    fuel_sensitivity=fuel!==nothing && TBR_sampling_lower>=0 ? P.tritium_stationary_inventory(
        P.TritiumFuelCycle(;burn_atoms_s=source_powers.burn_atoms_s,TBR=TBR_sampling_lower,fuel...)) : nothing
    plasma_projection=if fuel!==nothing
        mean_atoms=source_powers.inventory.mean_atoms
        projected=plant.fuel.plasma_inventory_kg/P.TRITIUM_ATOM_KG
        (;measured_mean_atoms=mean_atoms,constant_duty_atoms=projected,
            relative_difference=abs(projected-mean_atoms)/max(mean_atoms,projected,floatmin(Float64)))
    end
    complete_coolant_power=embedded===nothing || coolant_return!==nothing
    plant.breeding_observable==breeding.observable && isapprox(plant.TBR,TBR;rtol=1e-12) ||
        throw(ArgumentError("plant and fuel cycle read different tritium sources"))
    breeding_trace=(;mean=TBR,geometry_sha256=assembly.geometry_sha256,
            breeding.fuel_index,source_partition=breeding.partition,
            mean_neutron_energy_eV=sources.mean_neutron_energy_eV,spectrum_resolved=sources.spectrum_resolved,
            shell_energies_eV=sources.shell_energies_eV,
            rates_s=collect(sources.rates_s),breeding.shells,
            standard_error=TBR_error,breeding.shell_errors,
            timed_response=timed ? strata.response : nothing,
            spectral_records=timed ? [merge(z,(;tritons_per_birth=z.blanket_lithium_per_birth,
                sampling_error=z.blanket_sampling_error)) for z in strata.records] : nothing)
    fuel_trace=if fuel!==nothing
        (;model=P.TritiumFuelCycle(;burn_atoms_s=source_powers.burn_atoms_s,TBR,fuel...),
            breeding=breeding_trace,projection_scope="full_window")
    else
        # A nonstationary startup can lack a constant-duty representation.
        # The driven operator uses installed times and losses and actual
        # step ports, independent of the stationary reference duty.
        try
            anchored_fuel_trace(window,verification_config,plant_parameters.fuel_parameters,breeding_trace)
        catch err
            err isa Union{ArgumentError,DomainError} || rethrow()
            case_evidence===nothing || case_evidence("observed_fuel_projection_gap",sprint(showerror,err))
            nothing
        end
    end
    requested_s=get(get(verification_config,"run",Dict()),"duration_s",nothing)
    perturbation=if hybrid!==nothing && requested_s!==nothing && finite_beta_feedback &&
            get(design.burn,:kinetic_initialization,nothing)=="original_shell_moments"
        # Evaluate the actual terminal feedback iteration, without reusing
        # the mainline tangent, its sign or its time coverage.
        measured("hybrid_perturbation") do
            hybrid_perturbation_window(hybrid,requested_s;check_deadline=()->check_deadline("hybrid_perturbation"))
        end
    end
    thermal_data=get(verification_config,"l5_verification",Dict())
    fuel_observation=nothing
    if fuel_trace!==nothing && haskey(thermal_data,"steady_overlap")
        cut=get(thermal_data["steady_overlap"],"preheat_end_s",window.time_start_s)
        fuel_observation=reactor_fuel_observation(window,reactor_tritium_steps(window,fuel_trace.breeding),
            reactor_electric_subject(verification_config),assembly.geometry_sha256,cut;
            declared_duration=get(thermal_data["steady_overlap"],"duration_s",nothing))
        ref=refinement_reference===nothing ? nothing : get(refinement_reference,:fuel_observation,nothing)
        port_discrepancy=ref===nothing ? nothing : reactor_fuel_discrepancy(fuel_observation,ref)
        fuel_trace=merge(fuel_trace,(;port_discrepancy))
    end
    thermal_trace=if haskey(thermal_data,"thermal_initialization")
        regions=get(plant_input,:thermal_cell_regions,nothing)
        regions===nothing && throw(ArgumentError("thermal initialization requires physical material ownership"))
        material=[assembly.geometry.regions[i].material for i in regions]
        thermal_cycle_cells(thermal_data,material,grid.volumes_m3)
        (;plant,data=thermal_data,material,transports,timed_response=timed ? strata.response : nothing,
            reduce_thermal_fill=get(plant_parameters,:reduce_thermal_fill,false),
            grid,cell_map,assembly.winding_regions,
            plant_input.target_faces,plant_input.wall_power_ports,services,channels,plant_parameters.primary_streams,
            has_dec=dec!==nothing,check_deadline=()->check_deadline("thermal_phase_history"))
    end
    operation=(;plant,hybrid,case_evidence,config=verification_config,feedback,fuel_lower=fuel_sensitivity,plasma_projection,
        fuel_trace,perturbation,thermal_trace,
        screened=screened_return || hasproperty(design,:envelope_provenance),complete_coolant=complete_coolant_power)
    energy_audit=reactor_energy_audit(window,transports,sources.rates_s,surface.transferred_powers_W,plant.balance;
        operation,dec_transfer_W=dec===nothing ? 0. : dec.lower.incident_ion_power_W)
    metered=reactor_measured_power(energy_audit,plant)
    gain=reactor_engineering_gain(energy_audit,plant;p=metered)
    review_plant=merge(plant,(;power=merge(metered,(;Q_eng=gain))))
    domains=Dict{String,Any}("plasma_core"=>window.balance.domains[1].maximum_error,
        "fast_alpha"=>window.balance.domains[2].maximum_error,"sol_edge"=>window.balance.domains[3].maximum_error,
        "neutronics_blanket_shield"=>neutron_audit,"plant_thermal_electric"=>plant.balance.relative_defect)
    all_five=all(x->x!==nothing&&x<1e-6,values(domains)) && energy_audit!==nothing &&
        energy_audit.balance.relative_defect<1e-6
    fine_exchange_sha256=closed_refinement===nothing || radial_transfer===nothing ? nothing :
        Receipts.payload_sha256(Receipts.portable_mhd(radial_transfer))
    mainline_fingerprint=get(design,:qualify_closed_surface,false) ? F.discovery_contract_digest(verification_config) : nothing
    radial_diagnostic=Dict{String,Any}()
    radial_valid=open_geometry ? open_radial_exchange_replayed(window,support,transport;diagnostic=radial_diagnostic) : (closed_refinement!==nothing && fine_exchange_sha256!==nothing &&
        closed_candidate_evidence_pass(closed_refinement,assembly.geometry_sha256,collect(design.closed_refinement_coordinates),
            fine_exchange_sha256;mainline_fingerprint))
    if open_geometry
        radial_diagnostic["replayed"]=radial_valid
        energy_audit.operation_evidence["open_radial_exchange"]=radial_diagnostic
    end
    kinetic_allowance=closed_grid_power_allowance(reactor_kinetic_allowance(transport.turbulence_bound,support),closed_refinement,support)
    if haskey(radial_diagnostic,"tail_quantization_atoms") && kinetic_allowance!==nothing
        tail=radial_diagnostic["tail_quantization_atoms"]/window.duration_s
        adverse=tail*last(support.g.energy)*Edge.keV_J
        radial_diagnostic["tail_quantization_W"]=adverse
        kinetic_allowance=merge(kinetic_allowance,(;
            particle_s=nextfloat(kinetic_allowance.particle_s+tail),
            particle_enthalpy_W=nextfloat(kinetic_allowance.particle_enthalpy_W+adverse)))
    end
    if return_limitation!==nothing && kinetic_allowance!==nothing
        return_power=get(return_limitation,:allowance_W,support.area*sum(return_limitation.unsupplied_energy_W_m2))
        return_particles=support.area*sum(return_limitation.unsupplied_particles_m2_s)
        return_particles+=support.area*sum(get(return_limitation,:reflected_particles_m2_s,());init=0.)
        return_enthalpy=return_particles*last(support.g.energy)*Edge.keV_J
        relative=max(return_power/max(sum(abs,radial_transfer.power_W),floatmin(Float64)),
            return_particles/max(sum(abs,radial_transfer.particles_s),floatmin(Float64)))
        kinetic_allowance=merge(kinetic_allowance,(;conductive_W=kinetic_allowance.conductive_W+return_power,
            particle_s=kinetic_allowance.particle_s+return_particles,
            particle_enthalpy_W=kinetic_allowance.particle_enthalpy_W+return_enthalpy,
            relative_allowance=kinetic_allowance.relative_allowance+relative))
    end
    beam_allowance=beam_power_allowance(window;unrestricted_absorption=true)
    bounded_transport=radial_valid && kinetic_allowance!==nothing && beam_allowance!==nothing
    trace=thermal_trace===nothing ? nothing : reactor_trace_observation(energy_audit,window,
        reactor_electric_subject(verification_config),assembly.geometry_sha256)
    if trace!==nothing && fuel_observation!==nothing
        trace=merge(trace,(;fuel_observation,fuel_discrepancy=fuel_trace.port_discrepancy))
    end
    refinement=reactor_refinement_observations(plant,window;assembly.geometry_sha256)
    trace===nothing || (refinement=merge(refinement,(;electric_trace=trace)))
    if trace!==nothing && refinement_reference!==nothing
        parent=get(refinement_reference,:electric_trace,nothing)
        parent===nothing || (refinement=merge(refinement,(;coarse_electric_trace=reactor_meter_source(parent))))
    end
    fuel_observation===nothing || (refinement=merge(refinement,(;fuel_observation)))
    bound_gap=if thermal_trace!==nothing
        !complete_coolant_power ? "incomplete plant supply and return metering" :
        !plant.power.bop_feasible ? plant.power.failure_reason :
        !radial_valid ? "unreconciled radial energy and particle exchange" :
        kinetic_allowance===nothing ? "missing transport envelope" :
        beam_allowance===nothing ? "missing beam envelope" : nothing
    end
    # A static plant estimate cannot measure warmup, service inventory or
    # bidirectional exchange. Only paired integrated meters can issue a bound.
    power_bound=if complete_coolant_power && plant.power.bop_feasible && bounded_transport
        if thermal_trace===nothing
            bound_gap="no integrated same-window thermal and electric history"
            nothing
        else
            try
                reactor_trace_gain_bound(trace,refinement_reference,energy_audit,thermal_data,metered,
                    transports,sources.rates_s,services,kinetic_allowance,external_hydraulic_allowance_W,
                    surface.transferred_powers_W;beam_allowance)
            catch err
                err isa ArgumentError || rethrow()
                bound_gap=sprint(showerror,err)
                nothing
            end
        end
    end
    # Retain the actual controls and component powers even when the finite
    # window cannot establish a stationary gain or a joint error enclosure.
    pump=reactor_pump_measurements(plant.hydraulic,plant.external_hydraulic_power_W,
        external_hydraulic_allowance_W,services.pump_efficiency,metered.loads["coolant_pumping"],
        warm_coolant_loops;complete_supply_return=complete_coolant_power)
    service_evidence=Dict{String,Any}("start_s"=>window.time_start_s,"end_s"=>window.time_start_s+window.duration_s,
        "pump"=>pump,"wall_plug_efficiency"=>services.wall_plug_efficiency,
        "fuel_feed_heater_efficiency"=>services.fuel_feed_heater_efficiency,
        "cold_static_heat_W"=>services.cold_static_heat_W,"cold_temperature_K"=>services.cold_temperature_K,
        "ambient_temperature_K"=>services.ambient_temperature_K,
        "cryogenic_second_law_efficiency"=>services.cryogenic_second_law_efficiency)
    if get(services,:lead_electric_W,0.)>0
        isapprox(get(metered.loads,"current_leads",NaN),services.lead_electric_W;rtol=1e-12,atol=0.) ||
            throw(ArgumentError("current-lead power missing from integrated service meters"))
        service_evidence["lead_electric_W"]=services.lead_electric_W
        service_evidence["lead_warm_K"]=mapping_inputs.magnet.lead_warm_K
        service_evidence["lead_cold_K"]=mapping_inputs.magnet.lead_cold_K
        service_evidence["lead_warm_matches_refrigerator_sink"]=mapping_inputs.magnet.lead_warm_K==services.ambient_temperature_K
        service_evidence["lead_scope"]="fixed optimized normal-metal pair per declared supply circuit; no ramp or intercept model"
    end
    if window.fuel_input isa AbstractDict && haskey(window.fuel_input,"atomic_beam")
        service_evidence["atomic_beam"]=window.fuel_input["atomic_beam"]
        if beam_allowance!==nothing
            service_evidence["beam_only_adverse_net_W"]=metered.gross_electric_W-sum(values(metered.loads))-
                beam_allowance.electric_W-beam_allowance.capture_W
        end
    end
    cold=get(something(get(plant_input,:spatial_discretization,nothing),(;)),:cold_boundary,nothing)
    cold===nothing || (service_evidence["cold_boundary"]=Receipts.portable_mhd(cold))
    power_bound===nothing || (service_evidence["power_bound"]=Receipts.portable_mhd(power_bound))
    if trace!==nothing && refinement_reference!==nothing && power_bound===nothing
        coarse=get(refinement_reference,:electric_trace,nothing)
        try
            coarse===nothing && throw(ArgumentError("missing coarse electric trace"))
            pair=reactor_meter_pair(trace,coarse,keys(metered.loads))
            service_evidence["finite_meter_difference"]=Dict(
                "scope"=>"Phase-integrated differences only. No reset, model or gain bound.",
                "measured_J"=>pair.measured,"absolute_phase_difference_J"=>pair.grid,
                "coarse_J"=>Dict(k=>sum(r.loads_J[k] for r in coarse.phases) for k in keys(metered.loads)),
                "coarse_gross_J"=>sum(r.gross_J for r in coarse.phases),
                "coarse_step_s"=>coarse.step_s,"fine_step_s"=>trace.step_s,
                "coarse_changes_J"=>coarse.changes_J,"fine_changes_J"=>trace.changes_J)
        catch err
            err isa ArgumentError || rethrow()
            service_evidence["finite_meter_gap"]=sprint(showerror,err)
        end
    end
    if trace!==nothing && power_bound!==nothing
        inventory=energy_audit.operation_evidence["electric_inventory"]
        for key in (:grid_import_interval_J,:grid_export_interval_J,:net_interval_J,:port_intervals_J)
            inventory[String(key)]=Receipts.portable_mhd(getproperty(power_bound,key))
        end
    end
    service_evidence["conditional_power_limits"]=try
        service_power_limits(energy_audit.operation_evidence,thermal_data,services;has_dec=dec!==nothing)
    catch err
        err isa Union{ArgumentError,KeyError,DomainError,DimensionMismatch} || rethrow()
        Dict("status"=>"unsupported","reason"=>sprint(showerror,err))
    end
    energy_audit.operation_evidence["plant_services"]=service_evidence
    energy_audit.operation_evidence["tritium_origins"]=Receipts.portable_mhd(breeding.origins)
    energy_audit.operation_evidence["tritium_partition"]=Receipts.portable_mhd(breeding.source)
    if fuel_trace!==nothing
        rates=reactor_tritium_steps(window,fuel_trace.breeding)
        means=P.tritium_forcing_means(rates)
        isapprox(means.bred,means.burn*TBR;rtol=1e-12) ||
            throw(ArgumentError("time-integrated tritium source differs from the blanket tally"))
        # One correlated whole-window sampling shift, not independent
        # draws per time step. No nuclear-data or interpolation guarantee.
        sampling=TBR_sampling_lower<0 ? "outside_nonnegative_TBR_domain" :
            P.supply_interval_from_means(fuel_trace.model,merge(means,(;bred=means.burn*TBR_sampling_lower)),0.)
        energy_audit.operation_evidence["tritium_supply"]=Receipts.portable_mhd((;
            observed=P.supply_interval_from_means(fuel_trace.model,means,0.),
            at_measured_mean=P.supply_interval_from_means(fuel_trace.model,means,
                source_powers.inventory.mean_atoms*P.TRITIUM_ATOM_KG),
            sampling_only=sampling,nominal_TBR=TBR,standard_error=TBR_error,
            start_s=window.time_start_s,end_s=window.time_end_s,
            scope="full_window measured ports; 3 SE sampling sensitivity only, systematic nuclear data not enclosed"))
    end
    if timed
        evidence=energy_audit.operation_evidence
        evidence["neutron_time_strata"]=timed_neutron_response_rows
        evidence["neutron_columns"]=timed_neutron_columns
        if beam_allowance===nothing
            evidence["beam_power_gap"]="missing beam envelope"
        else
            evidence["beam_power_allowance_W"]=Receipts.portable_mhd(beam_allowance)
        end
        if trace!==nothing && hasproperty(trace,:periodic)
            evidence["periodic_electric_trace"]=Receipts.portable_mhd(trace)
            if power_bound!==nothing
                evidence["periodic_gain_bound"]=Receipts.portable_mhd(power_bound)
            end
        end
    end
    hasproperty(source_powers.inventory,:neutral) &&
        (energy_audit.operation_evidence["neutral_inventory"]=Receipts.portable_mhd(source_powers.inventory.neutral))
    limitations=unique(vcat(plant.upstream_limitations,get(design,:limitations,String[]),
        ["MHD cylindrical boundary is not a conforming shaped-wall cut-cell model",
         (timed ? "static shell/group MC basis, correlated time reuse; energy interpolation bias and group shape unresolved" :
            "neutron spectrum uses the measured mean; emissivity: "*sources.emissivity_model),
         "non-target radiation and charged wall-power footprints require transport resolution",
         (fuel!==nothing ? "whole-window fuel projection uses finite-window averages" :
            fuel_trace===nothing ? "no supported constant-duty fuel projection" :
            "only the observed duty has a stationary reference")]))
    return_limitation===nothing || push!(limitations,
        "the finite upstream SOL supplies an ambipolar part of the measured kinetic return; unserved particles and energy enter the signed net outflow and its power allowance")
    get(something(return_limitation,(;)),:unserved_return_current,nothing)===nothing || push!(limitations,
        "the finite SOL cannot supply the requested return current; the unmatched outward charge is reflected at its measured spectrum and included in the power allowance")
    if open_geometry
        push!(limitations,radial_valid ? "radial transport uses one measured local flux tube extrapolated over the cylindrical side area" :
            "open radial transport lacks a replayed two-window D/T/e spectrum, its applied burn transfers and a finite donor for any returns")
    elseif !radial_valid
        push!(limitations,"closed radial exhaust lacks three qualified whole-surface grids for this candidate and burn window")
    end
    !open_geometry && radial_valid && push!(limitations,"the D/T/e radial spectrum is numerically qualified within this model and its sampled windows; experimental calibration is outstanding")
    fuel_sustainable=if reactor_periodic_mode(verification_config)
        periods=get(energy_audit.operation_evidence,"tritium_periods",[])
        length(periods)>=2 && all(s->s["nominal"]["sustainable"] && s["sampling"]["sustainable"],periods)
    elseif haskey(get(thermal_data,"steady_overlap",Dict()),"preheat_end_s")
        observation=get(energy_audit.operation_evidence,"observed_fuel_duty",nothing)
        observation!==nothing && observed_duty_sustainable(observation)
    else
        fuel_sensitivity!==nothing && plant.fuel.stationary.sustainable && fuel_sensitivity.sustainable
    end
    fuel_sustainable || push!(limitations,"six-pool stationary tritium supply is unresolved at the nominal result or at the lower end of the TBR sampling estimate")
    push!(limitations,"the fuel projection sends measured pumped tritium to processing and treats cold escape and charge-exchange losses as unrecoverable")
    feedback.converged || push!(limitations,"frozen MHD/GK response has no converged burn-pressure-current feedback")
    !transport.qualified && push!(limitations,"kinetic response did not establish a stationary or damped window")
    transport.qualification_basis=="two_window_absolute_negligible" && push!(limitations,
        "turbulence did not independently attain relative stationarity; two measured windows bound its contribution to total flux and electrical performance")
    mapping===nothing && push!(limitations,"same-case mainline neutron response was not exported")
    hybrid===nothing ? push!(limitations,"two-way six-dimensional alpha/MHD response was not computed") :
        append!(limitations,hybrid.omitted_physics)
    window_evidence===nothing && push!(limitations,"finite burn window did not establish a quasi-stationary power boundary")
    power_bound===nothing && push!(limitations,something(bound_gap,"same-candidate numerical refinement or operating-window evidence missing"))
    bound_gap===nothing || (service_evidence["power_bound_gap"]=bound_gap)
    plant.power.bop_feasible || push!(limitations,plant.power.failure_reason)
    source_powers.fuel_feed_enthalpy_W>0 && !separate_fuel_supply &&
        push!(limitations,"fuel-feed heating uses the shared auxiliary wall-plug efficiency in the declared electrical boundary")
    plant_input.coolant_field==:vacuum && push!(limitations,"coolant MHD pressure uses the coil field without the plasma perturbation")
    embedded===nothing || push!(limitations,
        "embedded passages use electrically insulating duct exteriors and length-averaged coolant velocity profiles")
    complete_coolant_power || push!(limitations,"embedded passage distribution and return pumping are outside the represented electric boundary")
    warm_coolant_loops===nothing || push!(limitations,
        "warm supply/return use effective pipes with declared fittings, exchanger losses and transverse field bounds; manifold flow is prescribed and balanced by throttling")
    external_pipes===nothing || push!(limitations,"external target pipes use a sampled vacuum-field magnetic allowance; distribution plates are unresolved")
    dec===nothing || push!(limitations,"DEC prompt routing uses finite orbit samples and a Wilson interval; pitch-scattering direction and collector transport are unresolved")
    dec!==nothing && axial_target!==nothing && push!(limitations,
        "downstream target bays leave a central DEC corridor; the prompt upper scenario uses upstream aperture crossings and includes unresolved downstream interception")
    closed_sol===nothing || push!(limitations,
        "the closed SOL uses the mean one-sided path of measured limiter connections; it distributes power uniformly over the declared target faces")
    winding_refinement=reactor_winding_refinement(plant,refinement_reference,assembly.geometry_sha256)
    winding_refinement===nothing || push!(limitations,
        "winding review adds observed grid differences to peak stress and strain; those estimates are not interval proofs")
    floors=full_floor_evidence((;hybrid,transport,burn=window))
    mapped_balance=mapping!==nothing && receivers.quadrature_relative_error<=.01 &&
        maximum(b.relative_defect for b in mapping.balances)<1e-12
    dec_accounted=loss_routing["alpha_route"]!="unresolved"
    get(transport,:local_closed_trace,false) && push!(limitations,
        "The toroidal trace has no periodic seam. The finite-window GK solve uses a reflecting local response.")
    verification=get(design,:mainline_verification,nothing)
    force_finite=get(something(verification,(;)),:force_finite_window,false) || screened_return
    closure=!force_finite && trace!==nothing && energy_audit.steady_or_cycle_closure_established &&
        hybrid!==nothing && feedback.converged && transport.qualified && all_five && mapped_balance && power_bound!==nothing &&
        radial_valid && fuel_sustainable && dec_accounted &&
        length(floors)==length(L5_FULL_FLOOR_STAGES) && all(iszero,values(floors))
    !dec_accounted && push!(limitations,"open geometry has no same-window direct conversion or measured passive alpha heat transfer")
    kinetic_trace=terminal_input===nothing ? nothing : terminal_input.evidence
    if kinetic_trace!==nothing
        kinetic_trace["neoclassical_trace_points"]=transport.neoclassical_trace_points
        kinetic_trace["gyrokinetic_trace_points"]=transport.gyrokinetic_trace_points
        if hasproperty(transport,:surface_quadrature)
            panels=transport.surface_quadrature.panels
            kinetic_trace["quasi_stationary"]=all(p->p.transport_qualification_basis=="relative_stationary",panels)
            kinetic_trace["flux_window_change"]=maximum(p->p.flux_window_change,panels)
            kinetic_trace["energy_window_change"]=maximum(p->p.energy_window_change,panels)
            kinetic_trace["window_change_basis"]="maximum local change across the emitting-surface panels"
        else
            kinetic_trace["quasi_stationary"]=transport.evolution.quasi_stationary
            kinetic_trace["flux_window_change"]=transport.evolution.flux_window_change
            kinetic_trace["energy_window_change"]=transport.evolution.energy_window_change
        end
        kinetic_trace["qualification_basis"]=transport.qualification_basis
        kinetic_allowance===nothing || merge!(kinetic_trace,Dict("turbulence_absolute_bound"=>transport.turbulence_bound,
            "integrated_turbulence_allowance"=>kinetic_allowance,
            "target_heat_flux_band_W_m2"=>(kinetic_allowance.conductive_W+kinetic_allowance.particle_enthalpy_W)/window.target_area_m2))
    end
    spatial_discretization=get(plant_input,:spatial_discretization,nothing)
    solved=(;applicable=true,fuel_spec,finite_beta_equilibrium_feedback_converged=feedback.converged,
        beta_residual=feedback.beta_residual,beta_feedback=feedback,closed_refinement,fine_exchange_sha256,
        assembly,physical_topology,axial_target,closed_target,closed_sol,mhd,hybrid,field,transport,kinetic_trace,spatial_discretization,orbit,burn=window,neutron_sources=sources,raw_transports=raw,
        transports,mapped_neutronics=mapping,surface,heat_transfer,plant,stage_elapsed_s=elapsed,
        reactor_energy=energy_audit,dec,loss_routing,window_evidence,power_bound,warm_coolant_loops,
        external_target_pipes=external_pipes,mainline_hifi=nothing,winding_refinement,
        refinement_observations=refinement,
        five_domain_relative_defects=domains,five_domain_balances_passed=all_five,
        all_seven_components_computed=hybrid!==nothing,TBR,TBR_standard_error=TBR_error,
        TBR_sampling_lower,tritium_at_sampling_lower=fuel_sensitivity,tritium_plasma_projection=plasma_projection,
        Q_eng=gain,Q_eng_diagnostic=metered.diagnostic_Q_eng,
        Q_eng_lower=power_bound===nothing || !closure ? nothing : power_bound.Q_eng_lower,net_electric_W=metered.net_electric_W,
        worst_fea_margin=plant.worst_fea_margin,operating_regime=energy_audit.operating_regime,
        limitations,whole_gamma1_validated=false,whole_gamma2_validated=false,
        l5_full_all_physics_pillars_closed=false,full_physics_verified_net_gain=false)
    pending=(;solved,review_plant,open_geometry,closure)
    try
        finish_reactor_review(pending,design,check_deadline,progress)
    catch err
        # A time limit in the independent review must not discard a
        # completed physical trajectory. Never save a partial review.
        slot=get(task_local_storage(),:l5_review_slot,nothing)
        if slot!==nothing && slot.owner===current_task() && err isa L5VerificationDeadlineExceeded &&
                err.stage=="mainline_hifi" && all_five && solved.all_seven_components_computed
            slot.pending[]=pending
        end
        rethrow()
    end
end

function reactor_review_clock(requested,config,window,digest)
    requested===nothing && return false
    F=FusionConceptStage01
    iszero(window.time_start_s) && isapprox(requested.duration_s,window.duration_s;rtol=1e-12,atol=0) &&
        F.concept_task_digest(requested,config)==digest
end

function reactor_review_bound_to_request(verification,window,bundle;candidate_only=false)
    review=get(bundle,"hifi_review",Dict())
    requested=get(verification,:comparison_task,get(verification,:task,nothing))
    get(review,"assessment_mode",nothing)=="mainline_live_solve" &&
        get(review,"mainline_l5_roundtrip_passed",false)===true &&
        get(review,"l5_operating_regime",nothing) in ("steady","closed_cycle") &&
        (candidate_only || (get(bundle,"manifest_physics_pillars_closed",false)===true &&
            get(bundle,"l5_full_all_physics_pillars_closed",false)===true &&
            get(review,"l5_full_all_physics_pillars_closed",false)===true)) &&
        get(review,"requested_mainline_task_sha256",nothing)==get(review,"mainline_task_sha256",nothing) &&
        FusionConceptStage01.hifi_review_matches_task(bundle) &&
        reactor_review_clock(requested,verification.config,window,review["mainline_task_sha256"])
end

function finish_reactor_review(pending,design,check_deadline,progress)
    (;solved,review_plant,open_geometry,closure)=pending
    (;assembly,mapped_neutronics,field,hybrid,burn,reactor_energy,beta_feedback,winding_refinement,power_bound)=solved
    mapping=mapped_neutronics
    window=burn
    energy_audit=reactor_energy
    feedback=beta_feedback
    all_five=solved.five_domain_balances_passed
    F=FusionConceptStage01
    verification=get(design,:mainline_verification,nothing)
    limitations=copy(solved.limitations)
    hifi=nothing
    finite_review=verification!==nothing && get(verification,:review_finite_window,false) &&
        hybrid!==nothing && all_five && mapping!==nothing
    if verification!==nothing && (closure || finite_review)
        check_deadline("mainline_hifi")
        started=time_ns()
        try
            hifi=try
                review_field=open_geometry || !closure ? field : conservative_terminal_field(merge(hybrid,(;field)))
                reactor_mainline_hifi(verification,assembly,mapping,window,review_plant,review_field,design,limitations;
                    winding_refinement,beta_feedback=feedback,screening_review=!closure,
                    l5_gain_lower=closure && power_bound!==nothing ? power_bound.Q_eng_lower : nothing,
                    l5_power_bound=closure ? power_bound : nothing,
                    l5_operating_regime=energy_audit.operating_regime,
                    check_deadline=()->check_deadline("mainline_hifi"))
            catch err
                err isa Union{ArgumentError,DomainError} || rethrow()
                push!(limitations,"mainline export: "*sprint(showerror,err))
                nothing
            end
            check_deadline("mainline_hifi")
        finally
            seconds=(time_ns()-started)*1e-9
            solved.stage_elapsed_s["mainline_hifi"]=get(solved.stage_elapsed_s,"mainline_hifi",0.)+seconds
            progress("mainline_hifi",seconds)
        end
    end
    candidate_closed=closure && hifi!==nothing && solved.all_seven_components_computed &&
        reactor_review_bound_to_request(verification,window,hifi.bundle;candidate_only=true) &&
        benchmark_k_measurement(hifi.bundle)!==nothing &&
        F.card_number(solved.Q_eng_lower) && hifi.bundle["hifi_review"]["candidate_Q_eng_lower"]==solved.Q_eng_lower
    pillars_closed=candidate_closed && reactor_review_bound_to_request(verification,window,hifi.bundle) &&
        hifi.bundle["hifi_review"]["l5_Q_eng_lower"]==solved.Q_eng_lower
    verified_net_gain=pillars_closed && F.compute_expected_manifest_net_gain(hifi.bundle)
    if hifi===nothing
        push!(limitations,"same-case mainline verification export is incomplete")
    elseif !candidate_closed
        push!(limitations,"same-case review lacks a closed, conserved, task-matched window")
    elseif !pillars_closed
        push!(limitations,"candidate measurement only, global physics qualification pending")
    end
    merge(solved,(;limitations,mainline_hifi=hifi,Q_eng_lower=pillars_closed ? solved.Q_eng_lower : nothing,
        candidate_Q_eng_lower=candidate_closed ? solved.Q_eng_lower : nothing,
        l5_full_all_physics_pillars_closed=pillars_closed,
        full_physics_verified_net_gain=verified_net_gain))
end
