"""A physical field-line length and its SOL finite-volume resolution."""
struct SOLDiscretization
    cells::Int
    connection_m::Float64
    function SOLDiscretization(cells::Integer,connection_m)
        cells>=3 && isfinite(connection_m) && connection_m>0 ||
            throw(ArgumentError("positive field-line length and at least three SOL cells required"))
        new(Int(cells),Float64(connection_m))
    end
end

# Physical-grid calls may need extra source sweeps at startup on short closed lines.
# The fixed point, damping and residual tolerance are shared with Benchmark H.
function Edge.solve_sol(flux,electron_power,ion_power,puff,expansion,volume,area0,
    grid::SOLDiscretization;recycling=.88,previous=nothing,kwargs...)
    Edge.solve_sol(flux,electron_power,ion_power,puff,expansion,volume,area0,grid.cells;
        recycling,connection_m=grid.connection_m,previous,maximum_iterations=1200,kwargs...)
end

function burn_window_inventory_moments(s,pop,fast)
    density=Edge.density_unit .* Edge.density_moment(pop)
    energy=[Edge.density_unit*Edge.keV_J*dot(s.g.energy,column) for column in eachcol(pop)]
    Dict("species"=>string.(collect(Edge.species_ids)),"density_m3"=>density,"kinetic_energy_J_m3"=>energy,
        "fast_alpha_density_m3"=>Edge.density_unit*sum(fast),
        "fast_alpha_energy_J_m3"=>Edge.density_unit*Edge.keV_J*dot(s.fast_energy,fast),"volume_m3"=>s.volume)
end

"""Retain physical ports over a window of the existing seven-species solve.

The frozen burn/SOL equations are advanced through their public step function.
`first_window_step` selects an actual time-step boundary; no terminal power is
silently treated as the time average. Neutron counts and energies include the
reactants' kinetic work. Reservoir changes remain in the independent audit.

The neutron bins retain each step's rate and mean energy. They do not resolve
the reaction-product spectrum, spatial emissivity or its angular correlations.
The existing uniform SOL footprint is exposed explicitly and is not a measured
three-dimensional target peak. This finite window cannot establish steady
whole-reactor operation, even when its time-averaged flows conserve energy.
"""
function burn_operating_window(s,controls;duration,first_window_step=1,
    initial_population=nothing,initial_fast_population=nothing,initial_edge=nothing)
    x=Float64.(controls)
    length(x)==6 && all(v->isfinite(v)&&0<=v<=1,x) && isfinite(duration)&&duration>0 ||
        throw(ArgumentError("finite positive burn window and six bounded controls required"))
    steps=ceil(Int,duration/s.dt);dt=duration/steps
    1<=first_window_step<=steps || throw(ArgumentError("window starts outside the integrated trajectory"))
    pop=initial_population===nothing ? Edge.initial_burn(s,Float64) : Float64.(initial_population)
    fast=initial_fast_population===nothing ? zeros(length(s.fast_energy)) : Float64.(initial_fast_population)
    size(pop)==(length(s.g.energy),7) && length(fast)==length(s.fast_energy) &&
        all(isfinite,pop) && all(isfinite,fast) && minimum(pop)>=0 && minimum(fast)>=0 &&
        all(>(0),vec(sum(pop;dims=1))) || throw(ArgumentError("invalid initial kinetic inventories"))
    charges=vec(sum(pop;dims=1)).*collect(Edge.charge_numbers)
    abs(sum(charges)+2sum(fast))<=1e-12*(sum(abs,charges)+2sum(fast)) ||
        throw(ArgumentError("initial thermal and fast populations are not quasineutral"))
    edge=initial_edge
    initial=nothing;initial_fast=nothing;initial_moments=nothing;book=Dict{String,Vector{Float64}}()
    domains=ntuple(_->Dict{String,Vector{Float64}}(),3)
    fast_error=sol_error=0.;last_result=nothing
    bins=NamedTuple[];metrics=NamedTuple[];alpha_bins=NamedTuple[]
    split=(steps-first_window_step+1)÷2
    half_energy=(Dict{String,Float64}(),Dict{String,Float64}())
    sol_grid=s.sol_cells
    recorded=SpectralBurnSupport(s,NamedTuple[],NamedTuple[],sol_grid)
    extended_sol_steps=maximum_sol_iterations=0
    number_unit=s.volume*Edge.density_unit
    energy_unit=number_unit*Edge.keV_J
    eV_J=FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
    for step in 1:steps
        if step==first_window_step
            initial=Edge.core_inventory(s.g,pop,fast,s.fast_energy)
            initial_fast=(;baryons=4sum(fast),charge=2sum(fast),energy=sum(s.fast_energy.*fast))
            initial_moments=burn_window_inventory_moments(s,pop,fast)
        end
        active=step>=first_window_step
        local_book=active ? Dict{String,Vector{Float64}}() : nothing
        empty!(recorded.losses)
        empty!(recorded.births)
        result=Edge.core_step!(pop,fast,recorded,x,edge,local_book,dt;
            compare=step==steps,domains=active ? domains : nothing)
        edge=result.edge;last_result=result
        extended_sol_steps+=edge.iteration>360
        maximum_sol_iterations=max(maximum_sol_iterations,edge.iteration)
        if active
            for (name,value) in local_book
                Edge.record!(book,name,value)
            end
            fast_error=max(fast_error,result.fast_error);sol_error=max(sol_error,result.sol_error)
            source=local_book["escaping_neutrons"]
            count=-source[5]*number_unit;neutron_energy=-source[7]*energy_unit
            alpha_birth=only(recorded.births)
            isapprox(alpha_birth.count*number_unit,count;rtol=1e-12,atol=0) || error("DT birth counts differ")
            count>0 && neutron_energy>0 || throw(DomainError(source,"burn window has no positive neutron source"))
            rate=count/dt
            push!(bins,(;time_start_s=(step-1)*dt,time_end_s=step*dt,
                neutron_count=count,neutron_rate_s=rate,neutron_energy_J=neutron_energy,
                alpha_count=count,alpha_energy_J=alpha_birth.count*alpha_birth.energy_keV*energy_unit,
                mean_alpha_energy_eV=1000alpha_birth.energy_keV,
                mean_neutron_energy_eV=neutron_energy/(count*eV_J)))
            push!(metrics,result.metrics)
            append!(alpha_bins,recorded.losses)
            half=step-first_window_step<split ? first(half_energy) : last(half_energy)
            for (port,values) in local_book
                half[port]=get(half,port,0.)+values[7]*energy_unit
            end
        end
    end
    elapsed=(steps-first_window_step+1)*dt
    final=Edge.core_inventory(s.g,pop,fast,s.fast_energy)
    base_balance=Edge.material_audit(initial,final,book,s,fast_error,sol_error,fast,domains)
    # A window may begin with a populated fast-alpha pool. The older audit
    # assumes an empty fast pool, so replace only its domain-specific
    # initial inventories with the values captured at this window boundary.
    # Whole-population rows above already use the actual initial inventory.
    initial_thermal=(;baryons=initial.baryons-initial_fast.baryons,
        charge=initial.charge-initial_fast.charge,energy=initial.energy-initial_fast.energy)
    final_fast=(;baryons=4sum(fast),charge=2sum(fast),energy=sum(s.fast_energy.*fast))
    final_thermal=(;baryons=final.baryons-final_fast.baryons,
        charge=final.charge-final_fast.charge,energy=final.energy-final_fast.energy)
    empty=(;baryons=0.,charge=0.,energy=0.)
    domain_results=map(("thermal_core","fast_alpha","SOL_neutrals_wall"),
        (initial_thermal,initial_fast,empty),(final_thermal,final_fast,empty),domains) do domain,a,b,terms
        checks=Edge.balance_rows(a,b,terms,s,(:baryons,:charge,:energy),("kg","C","J"),
            (Edge.SI.SI_ATOMIC_MASS_KG,Edge.e_C,Edge.keV_J))
        (;domain,checks,maximum_error=maximum(r->r.relative_defect,checks))
    end
    balance=merge(base_balance,(;domains=collect(domain_results),
        independent_balance=max(fast_error,sol_error,maximum(r->r.relative_defect,base_balance.rows),
            maximum(r->r.maximum_error,domain_results))))
    average=NamedTuple{keys(first(metrics))}(Tuple(sum(getproperty(m,k) for m in metrics)/length(metrics)
        for k in keys(first(metrics))))
    powers=Dict(name=>value[7]*energy_unit/elapsed for (name,value) in book)
    particle_ports=Dict(name=>value[1:6].*(number_unit/elapsed) for (name,value) in book)
    source_count=sum(b.neutron_count for b in bins);source_energy=sum(b.neutron_energy_J for b in bins)
    burn_rate=source_count/elapsed
    fusion_W=powers["nuclear_release_and_transmutation"]
    isapprox(fusion_W,burn_rate*(FusionConceptStage01.DT_ALPHA_ENERGY_J+
        FusionConceptStage01.DT_NEUTRON_ENERGY_J);rtol=1e-12,atol=0) || error("burn count and nuclear release differ")
    target_area=s.area0*(1+16x[4]);target_power=-powers["target_heat"]
    isapprox(target_power/target_area,average.q_target_MW_m2*1e6;rtol=1e-12,atol=0) ||
        error("kinetic target power and its declared footprint disagree")
    neutron_power=source_energy/elapsed
    isapprox(neutron_power,-powers["escaping_neutrons"];rtol=1e-12,atol=0) ||
        error("neutron energy and integrated burn port disagree")
    alpha_spectrum=alpha_loss_spectrum(alpha_bins,number_unit,elapsed)
    isapprox(alpha_spectrum.power_W,-powers["fast_alpha_wall"];rtol=1e-12,atol=0) &&
        isapprox(alpha_spectrum.particle_rate_s,-particle_ports["fast_alpha_wall"][3];rtol=1e-12,atol=0) ||
        error("window alpha spectrum and measured energy/particle ports disagree")
    drift=Dict{String,Float64}()
    if split>0
        for port in keys(powers)
            earlier=get(first(half_energy),port,0.)/(split*dt)
            later=get(last(half_energy),port,0.)/(elapsed-split*dt)
            drift[port]=abs(later-earlier)
        end
    end
    stored_change_W=abs(final.energy-initial.energy)*energy_unit/elapsed
    throughput_W=sum(abs,values(powers))
    (;initial,final,initial_moments,terminal_inventory_moments=burn_window_inventory_moments(s,pop,fast),
        population=pop,fast_population=fast,final_edge=edge,
        initial_stored_energy_J=initial.energy*energy_unit,final_stored_energy_J=final.energy*energy_unit,
        terminal_metrics=last_result.metrics,mean_metrics=average,balance,
        time_start_s=(first_window_step-1)*dt,time_end_s=Float64(duration),duration_s=elapsed,steps,integration_step_s=dt,
        sol_connection_m=sol_grid isa SOLDiscretization ? sol_grid.connection_m : 14.,
        sol_cells=sol_grid isa SOLDiscretization ? sol_grid.cells : sol_grid,
        sol_boundary_continuations=extended_sol_steps,maximum_sol_iterations,
        source_bins=bins,source_rate_s=burn_rate,neutron_power_W=neutron_power,fusion_power_W=fusion_W,
        alpha_birth_power_W=sum(b.alpha_energy_J for b in bins)/elapsed,
        mean_neutron_energy_eV=source_energy/(source_count*eV_J),signed_boundary_powers_W=powers,
        signed_particle_ports_s=particle_ports,
        target_heat_W=target_power,target_area_m2=target_area,
        target_heat_flux_W_m2=target_power/target_area,
        fast_alpha_loss_spectrum=alpha_spectrum,window_port_drift_W=drift,
        stored_energy_drift_W=stored_change_W,window_throughput_W=throughput_W,
        neutron_spectrum_resolved=false,spatial_emissivity_resolved=false,
        target_footprint="uniform footprint of the existing one-dimensional SOL model",
        operating_regime="finite_window",whole_closed_toroidal_burn_validated=false,
        l5_full_all_physics_pillars_closed=false,full_physics_verified_net_gain=false)
end

function target_footprint_areas(grid,faces,target_area_m2)
    !isempty(faces) && allunique(faces) && all(i->1<=i<=length(grid.boundary),faces) ||
        throw(ArgumentError("distinct physical target boundary faces required"))
    target_footprint_areas(grid,[i=>grid.boundary[i].area_m2 for i in faces],target_area_m2)
end

function target_footprint_areas(grid,patches::AbstractVector{<:Pair{<:Integer,<:Real}},target_area_m2)
    !isempty(patches) && allunique(first.(patches)) &&
        all(p->1<=first(p)<=length(grid.boundary) && isfinite(last(p)) && last(p)>0,patches) ||
        throw(ArgumentError("distinct thermal target faces with positive physical footprint areas required"))
    area=sum(last,patches)
    isapprox(area,target_area_m2;rtol=1e-12,atol=0) ||
        throw(DomainError((area,target_area_m2),"thermal target and kinetic footprint areas disagree"))
    patches
end

"""Transfer uniform physical SOL heat flux to the thermal boundary.

Pass face indices for matching physical and thermal faces. For a curved or
partially covered target, pass one `face => physical_area_m2` per receiving
face. Each physical patch supplies its share of the SOL power to the stated
thermal face. The SOL flux remains a physical flux on the upstream footprint.
"""
function burn_target_surface_fluxes(window,grid,faces)
    patches=target_footprint_areas(grid,faces,window.target_area_m2)
    [(i,window.target_heat_flux_W_m2*area/grid.boundary[i].area_m2) for (i,area) in patches]
end
