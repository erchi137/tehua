"""Downstream interception of escaping cold neutrals only.

The pump and duct are in series. The escape aperture is in parallel.
Effective speeds refer to the same mixed gas at the collection plane.
This is a zero-holdup boundary, not an extra source or a CX collector.
"""
function cold_exhaust_collector(boundary)
    (boundary===nothing || !haskey(boundary,"cold_collector")) && return nothing
    c=boundary["cold_collector"]
    names=("pump_speed_m3_s","duct_conductance_m3_s","escape_conductance_m3_s",
        "rated_atoms_s","electric_W")
    c isa AbstractDict && setdiff(Set(keys(c)),Set(["overflow"]))==Set(names) &&
        get(c,"overflow","reject") in ("reject","cold_escape") &&
        all(k->FusionConceptStage01.card_number(c[k]) && c[k]>0,names) ||
        throw(ArgumentError("incomplete cold exhaust pump rating"))
    speed=inv(inv(c["pump_speed_m3_s"])+inv(c["duct_conductance_m3_s"]))
    fraction=speed/(speed+c["escape_conductance_m3_s"])
    0<fraction<1 || throw(ArgumentError("unresolved cold collection fraction"))
    (;fraction,effective_speed_m3_s=speed,rated_atoms_s=c["rated_atoms_s"],electric_W=c["electric_W"],
        overflow=get(c,"overflow","reject"))
end

function collect_cold_exhaust(pump,escape,collector,atoms_per_second)
    all(x->isfinite(x)&&x>=0,escape) && isfinite(atoms_per_second) && atoms_per_second>0 ||
        throw(ArgumentError("invalid cold exhaust input"))
    inlet=sum(escape)*atoms_per_second
    requested=collector.fraction*inlet
    limited=requested>collector.rated_atoms_s
    limited && get(collector,:overflow,"reject")!="cold_escape" &&
        throw(DomainError(requested,"cold exhaust collector exceeds throughput rating"))
    # A rated manifold shares throughput in proportion to incident
    # isotope counts. Every uncollected atom stays on the loss port.
    fraction=limited ? collector.rated_atoms_s/inlet : collector.fraction
    caught=fraction.*escape
    (;pump=pump.+caught,escape=escape.-caught,caught,fraction,limited,requested)
end

"""A physical field-line length and its SOL finite-volume resolution."""
struct SOLDiscretization
    cells::Int
    connection_m::Float64
    edge_impurity::Union{Nothing,NamedTuple}
    recycling::Float64
    function SOLDiscretization(cells::Integer,connection_m,edge_impurity=nothing,recycling=.88)
        0<=recycling<1 || throw(ArgumentError("invalid target recycling"))
        cells>=3 && isfinite(connection_m) && connection_m>0 ||
            throw(ArgumentError("positive field-line length and at least three SOL cells required"))
        new(Int(cells),Float64(connection_m),edge_impurity,Float64(recycling))
    end
end

# The core sees the prescribed dilute seed as well as the independent
# sputtered W populations. Reuse the declared atomic table strictly in-domain.
function Edge.prescribed_core_radiation(grid::SOLDiscretization,T_eV,electrons)
    trace=grid.edge_impurity
    trace===nothing && return (zero(T_eV),zero(T_eV))
    F=FusionConceptStage01
    kelvin=T_eV*F.BENCHMARK_EV/F.BENCHMARK_KB
    density=electrons*trace.fraction*trace.penetration
    if !hasproperty(trace,:densities_m3)
        first(trace.knots_K)<=kelvin<=last(trace.knots_K) ||
            throw(DomainError((;T_eV,kelvin,lower_K=first(trace.knots_K),upper_K=last(trace.knots_K)),
                "electron temperature is outside the impurity cooling table"))
    end
    power_W_m3=if hasproperty(trace,:densities_m3)
        table=F.Physics.density_line_table(trace.knots_K,trace.coefficients_W_m3,trace.densities_m3)
        ne=electrons*Edge.density_unit
        ne*density*Edge.density_unit*F.Physics.density_line_value(kelvin,ne,table)
    else
        only(F.Physics._optically_thin_impurity_lines([kelvin],[electrons*Edge.density_unit],
            [density*Edge.density_unit],trace.knots_K,trace.coefficients_W_m3))
    end
    (power_W_m3/(Edge.density_unit*Edge.keV_J),density*trace.mean_charge^2)
end

function density_sol_emission(trace,mass,cells,volume)
    F=FusionConceptStage01
    table=F.Physics.density_line_table(trace.knots_K,trace.coefficients_W_m3,trace.densities_m3)
    0<trace.fraction<1 && 0<trace.radiating_length_fraction<=1 ||
        throw(ArgumentError("invalid density-dependent SOL emitter"))
    function emission(i,te,ti,flux,area,ds,unit_W;trial=false)
        weight=clamp(i-cells*(1-trace.radiating_length_fraction),0.,1.)
        iszero(weight) && return zero(te)
        K=te*F.BENCHMARK_EV/F.BENCHMARK_KB
        mach=.45+.55i/cells
        n=flux*Edge.density_unit*volume/(area*mach*Edge.bohm_sheath(te,ti;mass).sound_m_s)
        # Continuation is only for the internal bracket and Newton probes.
        # The accepted power is recomputed below without this extension.
        factor=one(K)
        if trial
            if real(K)<first(table.T)
                factor=K/first(table.T)
                K=first(table.T)
            elseif real(K)>last(table.T)
                K=last(table.T)
            end
        end
        coordinate=trial && real(n)<first(table.n) ? first(table.n) :
            trial && real(n)>last(table.n) ? last(table.n) : n
        L=F.Physics.density_line_value(K,coordinate,table)
        trace.fraction*n^2*L*factor*area*ds*weight/unit_W
    end
    loss(args...)=emission(args...;trial=true)
    function audit(i,te,ti,returned_ti,flux,area,ds,unit_W,paid)
        actual=emission(i,te,ti,flux,area,ds,unit_W)
        final=emission(i,te,returned_ti,flux,area,ds,unit_W)
        isfinite(actual) && isfinite(final) && real(actual)>=0 && real(final)>=0 &&
            isapprox(actual,paid;rtol=1e-12,atol=0) &&
            isapprox(final,paid;rtol=5e-11,atol=0) ||
            throw(DomainError(i,"accepted SOL cell line energy differs from its returned density"))
        nothing
    end
    (;impurity_radiation=loss,impurity_audit=audit)
end

# Physical-grid calls may need extra source sweeps at startup on short closed lines.
# The fixed point, damping and residual tolerance are shared with Benchmark H.
function Edge.solve_sol(flux,electron_power,ion_power,puff,expansion,volume,area0,
    grid::SOLDiscretization;recycling=grid.recycling,previous=nothing,kwargs...)
    args=(flux,electron_power,ion_power,puff,expansion,volume,area0,grid.cells)
    options=(;recycling,connection_m=grid.connection_m,previous,maximum_iterations=1200,kwargs...)
    trace=grid.edge_impurity
    trace===nothing && return Edge.solve_sol(args...;options...)
    mass=get(options,:fuel_mass_kg,GK.MHD3D.M.DT_FUEL.effective_mass_kg)
    if hasproperty(trace,:densities_m3)
        emission=density_sol_emission(trace,mass,grid.cells,volume)
        return Edge.solve_sol(args...;options...,emission...)
    end
    loss=sol_impurity_emission(trace.fraction,trace.knots_K,trace.coefficients_W_m3,mass,
        grid.cells,trace.radiating_length_fraction,volume)
    result=Edge.solve_sol(args...;options...,impurity_radiation=loss)
    # The nonlinear solver may probe outside the table. Do not accept
    # extrapolated line cooling in any radiating finite volume.
    F=FusionConceptStage01
    for (i,te) in enumerate(result.te)
        i<=grid.cells*(1-trace.radiating_length_fraction) && continue
        K=te*F.BENCHMARK_EV/F.BENCHMARK_KB
        first(trace.knots_K)<=K<=last(trace.knots_K) ||
            throw(DomainError(K,"SOL emission lies outside the declared impurity table"))
    end
    result
end

function burn_window_inventory_moments(s,pop,fast)
    density=Edge.density_unit .* Edge.density_moment(pop)
    energy=[Edge.density_unit*Edge.keV_J*dot(s.g.energy,column) for column in eachcol(pop)]
    Dict("species"=>string.(collect(Edge.species_ids)),"density_m3"=>density,"kinetic_energy_J_m3"=>energy,
        "fast_alpha_density_m3"=>Edge.density_unit*sum(fast),
        "fast_alpha_energy_J_m3"=>Edge.density_unit*Edge.keV_J*dot(s.fast_energy,fast),"volume_m3"=>s.volume)
end

# Exact trapezoids between breakpoints of the compiled piecewise-linear envelope.
function rf_exposure(t,a,b)
    all(isfinite,(a,b)) && 0<=a<b || throw(ArgumentError("invalid RF time interval"))
    if haskey(t,"cycle_edges_s")
        edges=t["cycle_edges_s"]
        length(t)==1 && length(edges)==5 && iszero(first(edges)) && all(isfinite,edges) &&
            all(>(0),diff(edges)) || throw(ArgumentError("invalid cyclic RF phase clock"))
        _,t1,t2,t3,period=edges
        # Integrate the portions of the rising, full and falling intervals
        # separately. A long interval has at most two partial cycles.
        function portion(l,r)
            u,v=min(l,t1),min(r,t1)
            x,y=clamp(l,t2,t3),clamp(r,t2,t3)
            (v-u)*((v+u)/t1)/2 + (clamp(r,t1,t2)-clamp(l,t1,t2)) +
                (y-x)*(((t3-x)+(t3-y))/(t3-t2))/2
        end
        phase=mod(a,period)
        width=b-a
        width<=period-phase && return portion(phase,phase+width)
        rest=width-(period-phase)
        return portion(phase,period)+fld(rest,period)*portion(0.,period)+portion(0.,mod(rest,period))
    end
    if haskey(t,"sin2_period_s")
        period=t["sin2_period_s"]
        length(t)==1 && FusionConceptStage01.card_number(period) && period>0 ||
            throw(ArgumentError("invalid periodic RF envelope"))
        # Exact exposure of the shell periodic envelope. The short-step
        # expansion avoids subtracting almost equal numbers at zero power.
        x=(b-a)/period
        mid=mod(a,period)/period+x/2
        z=abs2(π*x)
        one_minus_sinc=x<1e-3 ? z*(1/6-z*(1/120-z/5040)) : 1-sinc(x)
        return (b-a)*(sinpi(mid)^2+cospi(2mid)*one_minus_sinc/2)
    end
    FusionConceptStage01.linear_drive_exposure(t,a,b)
end

function rf_interval(port,a,b)
    exposure=rf_exposure(port.schedule,a,b)
    incident_J=sum(port.incident_shell_W)*exposure
    coupled=incident_J*(1-port.bypass)
    (;port.key,incident_J,bypass_J=incident_J*port.bypass,
        ion_J=coupled*port.ion_fraction,electron_J=coupled*(1-port.ion_fraction))
end

function rf_step(drives,a,b)
    ports=[rf_interval(p,a,b) for p in drives.rf_ports]
    ion=sum(p.ion_J for p in ports;init=0.)
    electron=sum(p.electron_J for p in ports;init=0.)
    total=ion+electron
    (;ports,ion,electron,heater=(;total_power_W=total/(b-a),ion_fraction=iszero(total) ? 0. : ion/total,bulk_thermal=true))
end

# One rounding of the electron inventory has half an ulp uncertainty in J.
# Never apply this resolution to an explicitly commanded port.
function return_work_status(work_J,roundoff_J,declared)
    iszero(work_J) ? "zero" : declared || abs(work_J)>roundoff_J ? "unmatched" : "below_inventory_resolution"
end

# Check full binned distributions in addition to number and energy moments.
# The normalized L1 norms cannot cancel a transfer between energy bins.
function spectrum_displacement(x,y,energy)
    axes(x)==axes(y)==axes(energy) || throw(DimensionMismatch("different energy grids"))
    nx=ny=ex=ey=dn=de=0.
    for j in eachindex(x,y,energy)
        a=x[j];b=y[j];e=energy[j]
        nx+=abs(a);ny+=abs(b);ex+=abs(e*a);ey+=abs(e*b)
        dn+=abs(a-b);de+=abs(e*(a-b))
    end
    all(isfinite,(nx,ny,ex,ey,dn,de)) || throw(ArgumentError("nonfinite burn spectrum"))
    (iszero(dn) ? 0. : dn/max(nx,ny),iszero(de) ? 0. : de/max(ex,ey))
end

function burn_spectrum_observer(s,pop,fast,spatial,task,first_step,steps,dt;preheat_end_s=nothing)
    populations=spatial===nothing ? (pop,) : spatial.populations
    alphas=spatial===nothing ? (fast,) : spatial.fast
    save()=(map(copy,populations),map(copy,alphas))
    baseline=save()
    species=collect(string.(Edge.species_ids))
    names=[species;"fast_alpha"]
    n=length(names);zones=length(populations)
    # Retain at most the start plus the three internal phase boundaries.
    # Density, heat, inventory rates and port rates are checked at every
    # accepted step separately by reactor_kinetic_cycle_audit.
    initial=Dict(1=>baseline)
    first_boundary=0
    indexes=Dict{Int,Int}()
    steady=zeros(n,2);repeated=zeros(n,2)
    report=Dict{String,Any}("zones"=>zones,"observed_steps"=>0,"species"=>names,
        "scope"=>"L1 difference of binned particles and energy per species, maximum over zones")
    if task!==nothing
        clock=[k*dt for k in first_step-1:steps]
        grid=FusionConceptStage01.Accounting.cycle_sample_grid(task,clock)
        for index in grid.indexes, j in 2:5
            indexes[index[j]-1]=j==5 ? 1 : j
        end
        observed=FusionConceptStage01.Accounting.first_observed_cycle(task)
        first_boundary=first(grid.indexes[observed])-1
        report["first_observed_cycle"]=observed
        report["cycles"]=grid.count
        report["phase_edges_s"]=grid.edges
        report["observed_boundaries"]=0
    end
    function compare!(maxima,ref)
        for z in eachindex(populations), k in eachindex(names)
            count,work=if k==n
                spectrum_displacement(ref[2][z],alphas[z],s.fast_energy)
            else
                spectrum_displacement(view(ref[1][z],:,k),view(populations[z],:,k),s.g.energy)
            end
            maxima[k,1]=max(maxima[k,1],count)
            maxima[k,2]=max(maxima[k,2],work)
        end
    end
    function observe!(step)
        if preheat_end_s!==nothing && isapprox(step*dt,preheat_end_s;rtol=1e-12,atol=0)
            compare!(steady,baseline)
            report["preheat_maximum_drift"]=maximum(steady)
            baseline=save()
            fill!(steady,0.)
            report["observation_start_s"]=step*dt
            report["observation_steps"]=steps-step
        else
            compare!(steady,baseline)
        end
        report["observed_steps"]+=1
        i=step-first_step+1
        if haskey(indexes,i)
            phase=indexes[i]
            if i==first_boundary
                initial[1]=save()
            elseif i>first_boundary
                haskey(initial,phase) ? compare!(repeated,initial[phase]) : (initial[phase]=save())
            end
            report["observed_boundaries"]+=1
        end
        if step==steps
            report["particle_drift"]=steady[:,1]
            report["energy_drift"]=steady[:,2]
            report["maximum_drift"]=maximum(steady)
            if task!==nothing
                report["same_phase_particle_drift"]=repeated[:,1]
                report["same_phase_energy_drift"]=repeated[:,2]
                report["maximum_same_phase_drift"]=maximum(repeated)
            end
        end
    end
    (;observe!,report)
end

# The trial trajectory owns all evolving donors. It cannot spend any
# inventory of the audited trajectory or write to its preheat meters.
function periodic_population_defect(actual,target)
    length(actual.fast)==length(actual.populations)==length(target.fast)==length(target.populations)>0 ||
        throw(DimensionMismatch("different kinetic handoff grids"))
    rel(x,y)=norm(x.-y,1)/max(norm(x,1),norm(y,1),floatmin(Float64))
    maximum(eachindex(actual.fast)) do i
        a,b=actual.populations[i],target.populations[i]
        size(a)==size(b) && size(actual.fast[i])==size(target.fast[i]) ||
            throw(DimensionMismatch("different kinetic handoff bins"))
        max(rel(actual.fast[i],target.fast[i]),maximum(j->rel(view(a,:,j),view(b,:,j)),axes(a,2)))
    end
end

function fast_plasma_start(s,seed,x,dt,nsteps,sol_grid)
    feed=s.shell_cold_fuel
    feed.pairs_s>0 && nsteps>0 || throw(ArgumentError("a positive inlet shape and resolved cycle are required"))
    function evaluate(z)
        rate,ti,te=exp.(z)
        inlet=merge(feed,(;pairs_s=feed.pairs_s*rate,shell_pair_rates_s=feed.shell_pair_rates_s.*rate))
        trial=merge(s,(;shell_cold_fuel=inlet))
        state=shell_burn_state(seed,trial)
        alpha=NamedTuple[]
        pop=zero(first(state.populations))
        fast=zeros(length(s.fast_energy))
        for i in eachindex(state.populations)
            p=state.populations[i]
            for k in 1:4
                n=sum(view(p,:,k))
                iszero(n) && continue
                mean=dot(s.g.energy,view(p,:,k))/n
                p[:,k].=discrete_thermal_population(s.g,k,n,mean*(k==4 ? te : ti))
            end
            electrons=copy(p[:,4])
            ne=sum(electrons)
            for iter in 1:48
                eq=Edge.equilibrium_alphas(trial,p,dt)
                total=ne+2sum(eq.fast)
                if abs(sum(p[:,4])-total)<=1e-13*total
                    push!(alpha,(;eq.birth,eq.wall,eq.thermalized,energy_keV=eq.energy))
                    state.fast[i].=eq.fast
                    break
                end
                iter==48 && throw(DomainError(total,"alpha and electron charge iteration failed"))
                p[:,4].=electrons.*(total/ne)
            end
            pop.+=state.weights[i].*p
            fast.+=state.weights[i].*state.fast[i]
        end
        pp=copy(pop)
        ff=copy(fast)
        probe=deepcopy(trial)
        work=deepcopy(state)
        record=SpectralBurnSupport(probe,NamedTuple[],NamedTuple[],sol_grid)
        book=Dict{String,Vector{Float64}}()
        domains=ntuple(_->Dict{String,Vector{Float64}}(),3)
        collector=get(probe,:cold_collector,nothing)
        pumped=escaped=cx_target=cx_other=0.
        reactions=NamedTuple[]
        for step in 1:nsteps
            row=burn_shell_step!(pp,ff,record,x,book,dt,domains,work,(step-1)*dt,step*dt)
            streams=collector===nothing ? (;pump=row.pumped,escape=row.cold_escape) :
                collect_cold_exhaust(row.pumped,row.cold_escape,collector,Edge.density_unit*s.volume)
            units=dt*Edge.density_unit*s.volume
            push!(reactions,(;step,dt_s=dt,
                cells=row.sol_channels,atoms=Dict(String(k)=>getproperty(row.sol_isotopes,k).*units for k in keys(row.sol_isotopes)),
                to_processing_atoms=streams.pump.*units,cold_escape_atoms=streams.escape.*units))
            pumped+=dt*streams.pump[2]
            escaped+=dt*streams.escape[2]
            cx_target+=dt*row.cx_target_by_species[2]
            cx_other+=dt*row.cx_other_by_species[2]
        end
        delta=pp.-pop
        # A single total flow cannot independently cancel a D-T imbalance.
        # Keep the original T and thermal scales and solve all four rows.
        residual=[sum(delta[:,2]),sum(s.g.energy.*sum(delta[:,1:3];dims=2)),dot(s.g.energy,delta[:,4]),sum(delta[:,1])]
        fuel=sum(abs(r[2]) for r in values(book))
        heat=sum(abs(r[3]) for r in values(first(domains)))
        scale=[fuel,heat,heat,sum(abs(r[1]) for r in values(book))]
        all(>(0),scale) || throw(DomainError(scale,"unresolved fuel or energy throughput"))
        # A closed trial is evaluated over its own period, with no
        # inventory or throughput carried over from a previous probe.
        conversion=Edge.density_unit*s.volume/(dt*nsteps)
        burned=-book["nuclear_release_and_transmutation"][2]*conversion
        exhausted=-(book["neutral_pump"][2]+book["cx_neutrals"][2])*conversion
        ledger=(;burn_T_s=burned,exhaust_T_s=exhausted,admitted_T_s=book["quasineutral_fuel"][2]*conversion,
            pump_T_s=pumped*conversion,escape_T_s=escaped*conversion,cx_T_s=-book["cx_neutrals"][2]*conversion,
            cx_target_T_s=cx_target*conversion,cx_other_T_s=cx_other*conversion,
            ion_net_W=residual[2]*conversion*Edge.keV_J,electron_net_W=residual[3]*conversion*Edge.keV_J,
            burn_over_burn_and_exhaust=burned+exhausted>0 ? burned/(burned+exhausted) : nothing)
        inventory=[sum(view(pop,:,2)),sum(s.g.energy.*sum(pop[:,1:3];dims=2)),dot(s.g.energy,view(pop,:,4)),sum(view(pop,:,1))]
        (;residual,scale,ledger,inventory,reactions,dt_defect=[sum(delta[:,k])/fuel for k in 1:2],pop,fast,state,trial,alpha,
            core=first(domains),book,conversion,delta,final_fast=ff)
    end
    # The core moment and the external boundary count different transfers.
    # Keep the signed powers separate and form them only on rejection.
    function rejected_trial(q)
        watts=q.conversion*Edge.keV_J
        # The three solved moments omit W and the fast population. Report
        # their actual endpoint changes for the core and total energy audits.
        species=[(;charge=Edge.charge_numbers[k],
            number_change_s=sum(view(q.delta,:,k))*q.conversion,
            kinetic_change_W=dot(s.g.energy,view(q.delta,:,k))*watts) for k in axes(q.delta,2)]
        (;period_s=dt*nsteps,steps=nsteps,ports=q.ledger,sol_steps=q.reactions,
            species,ionization_J_per_charge=Edge.W_ionization_keV*Edge.keV_J,
            fast_change_W=dot(s.fast_energy,q.final_fast.-q.fast)*watts,
            core_W=Dict(k=>v[3]*watts for (k,v) in q.core),
            boundary_W=Dict(k=>v[7]*watts for (k,v) in q.book),
            boundary_D_s=Dict(k=>v[1]*q.conversion for (k,v) in q.book),
            inventory_change_D_s=q.residual[4]*q.conversion,
            boundary_T_s=Dict(k=>v[2]*q.conversion for (k,v) in q.book),
            inventory_change_T_s=q.residual[1]*q.conversion)
    end
    # The unperturbed state and accepted iterations must be admissible.
    # A trial outside an atomic or kinetic domain is never extrapolated.
    function probe_at(z)
        try
            evaluate(z)
        catch err
            err isa DomainError || rethrow()
            nothing
        end
    end
    z=zeros(3)
    q=evaluate(z)
    initial=q
    initial_ledger=q.ledger
    # At fixed temperatures the direct inlet term has unit gain. A
    # conservative prediction in physical units avoids a near-zero log
    # derivative when the declared rate is far below the measured loss.
    # Rerun the entire period, including ionization and finite donors.
    inlet=q.ledger.admitted_T_s
    predicted=inlet-q.residual[1]*Edge.density_unit*s.volume/(dt*nsteps)
    if 0<inlet && 0<predicted && isfinite(predicted/inlet) && maximum(abs,q.residual./q.scale)>1e-5
        candidate=[log(predicted/inlet),0.,0.]
        corrected=probe_at(candidate)
        if corrected!==nothing && norm(corrected.residual./q.scale)<norm(q.residual./q.scale)
            z=candidate
            q=corrected
        end
    end
    prediction=q
    predicted_ledger=q.ledger
    rejection(q)=(;initial=rejected_trial(initial),after_inlet=rejected_trial(prediction),last=rejected_trial(q))
    for iteration in 1:32
        residual=q.residual./q.scale
        defect=maximum(abs,residual)
        if defect<=1e-5
            maximum(abs,q.dt_defect)<=1e-5 ||
                throw(DomainError((;q.dt_defect,q.ledger,initial_ledger,predicted_ledger,
                    periodic_plasma_rejection=rejection(q)),"common inlet cannot balance both isotopes"))
            evidence=(;iteration,relative_residual=residual,isotope_defects=q.dt_defect,
                compiled_pairs_s=feed.pairs_s,solved_pairs_s=q.trial.shell_cold_fuel.pairs_s,
                ion_temperature_ratio=exp(z[2]),electron_temperature_ratio=exp(z[3]),
                alpha_rates_per_density_unit_s=q.alpha,period_balance=q.ledger)
            return (;q.pop,q.fast,q.state,q.trial,evidence)
        end
        # Subtracting endpoints over a short physical period amplifies
        # rounding by inventory / throughput. Balance this against the
        # O(h²) error of a centered difference on log variables.
        h0=cbrt(eps()*max(1.,maximum(q.inventory./q.scale)))
        J=zeros(length(q.residual),length(z))
        for i in eachindex(z)
            h=min(1.,h0*max(1.,abs(z[i])))
            for shrink in 0:12
                zp=copy(z);zm=copy(z)
                zp[i]+=h;zm[i]-=h
                plus=probe_at(zp);minus=probe_at(zm)
                if plus!==nothing && minus!==nothing
                    J[:,i].=(plus.residual.-minus.residual)./(2h.*q.scale)
                elseif plus!==nothing || minus!==nothing
                    side=plus===nothing ? minus : plus
                    signed=plus===nothing ? -h : h
                    J[:,i].=(side.residual.-q.residual)./(signed.*q.scale)
                else
                    shrink==12 && throw(DomainError((;i,z,residual,q.ledger,initial_ledger,predicted_ledger,
                        periodic_plasma_rejection=rejection(q)),
                        "no admissible balance derivative"))
                    h/=2
                    continue
                end
                break
            end
        end
        # The SVD provides a regularized descent direction for an
        # ill-conditioned inlet/temperature response. No regularization
        # enters the measured residual or the isotope acceptance checks.
        dec=svd(J)
        rhs=dec.U'*residual
        accepted=false
        for damping in (0.,sqrt(eps()),cbrt(eps()),1.)
            lambda=damping*maximum(dec.S)^2
            gain=[iszero(v) ? 0. : v/(v^2+lambda) for v in dec.S]
            direction=-(dec.V*(gain.*rhs))
            all(isfinite,direction) && !iszero(norm(direction)) || continue
            for backtrack in 0:12
                candidate=z.+direction./(2.0^backtrack*max(1.,maximum(abs,direction)))
                next=probe_at(candidate)
                next===nothing && continue
                norm(next.residual./q.scale)<norm(residual) || continue
                z=candidate
                q=next
                accepted=true
                break
            end
            accepted && break
        end
        accepted || throw(DomainError((;z,residual,q.ledger,initial_ledger,predicted_ledger,
            periodic_plasma_rejection=rejection(q)),"no positive descent for periodic plasma balance"))
    end
    throw(DomainError((;z,residual=q.residual./q.scale,q.ledger,initial_ledger,predicted_ledger,
        periodic_plasma_rejection=rejection(q)),"periodic plasma moments did not converge"))
end

"""Retain physical ports over a window of the existing seven-species solve.

The frozen burn/SOL equations are advanced through their public step function.
`first_window_step` selects an actual time-step boundary; no terminal power is
silently treated as the time average. Neutron counts and energies include the
reactants' kinetic work. Reservoir changes remain in the independent audit.

Each time bin retains the neutron count and energy. Resolved shells can
also retain reaction-weighted birth groups. Angular correlations and
the spectral density inside each group remain unresolved.
The existing uniform SOL footprint is exposed explicitly and is not a measured
three-dimensional target peak. This finite window cannot establish steady
whole-reactor operation, even when its time-averaged flows conserve energy.
"""
function burn_operating_window(s,controls;duration,first_window_step=1,
    initial_population=nothing,initial_fast_population=nothing,initial_edge=nothing,background_charge_m3=0.,
    initial_projection=nothing,shell_state=nothing,grid_multiple::Int=1,spectral_cycle=nothing,preheat_end_s=nothing,fast_periodic_initialization=false)
    drag_model=Edge.alpha_drag_model(s)
    alpha_electron_drag=String(drag_model)
    x=Float64.(controls)
    length(x)==6 && all(v->isfinite(v)&&0<=v<=1,x) && isfinite(duration)&&duration>0 ||
        throw(ArgumentError("finite positive burn window and six bounded controls required"))
    grid_multiple>0 || throw(ArgumentError("invalid burn phase mesh"))
    steps=Base.checked_mul(grid_multiple,cld(ceil(Int,duration/s.dt),grid_multiple))
    dt=duration/steps
    if initial_projection!==nothing && hasproperty(s,:inventory_step_bound)
        initial_projection=merge(initial_projection,Dict("time_step_bound"=>s.inventory_step_bound,
            "actual_integration_step_s"=>dt,"integration_steps"=>steps))
    end
    1<=first_window_step<=steps || throw(ArgumentError("window starts outside the integrated trajectory"))
    pop=initial_population===nothing ? Edge.initial_burn(s,Float64) : Float64.(initial_population)
    fast=initial_fast_population===nothing ? zeros(length(s.fast_energy)) : Float64.(initial_fast_population)
    size(pop)==(length(s.g.energy),7) && length(fast)==length(s.fast_energy) &&
        all(isfinite,pop) && all(isfinite,fast) && minimum(pop)>=0 && minimum(fast)>=0 &&
        all(>(0),vec(sum(pop;dims=1))[[1,2,4]]) || throw(ArgumentError("invalid initial kinetic inventories"))
    isfinite(background_charge_m3) && background_charge_m3>=0 || throw(ArgumentError("invalid fixed positive charge density"))
    charges=vec(sum(pop;dims=1)).*collect(Edge.charge_numbers)
    abs(sum(charges)+2sum(fast)+background_charge_m3/Edge.density_unit)<=1e-12*(sum(abs,charges)+2sum(fast)) ||
        throw(ArgumentError("initial thermal and fast populations are not quasineutral"))
    edge=initial_edge
    initial=nothing;initial_fast=nothing;initial_moments=nothing;book=Dict{String,Vector{Float64}}()
    domains=ntuple(_->Dict{String,Vector{Float64}}(),3)
    fast_error=sol_error=0.;last_result=nothing
    bins=NamedTuple[];metrics=NamedTuple[];alpha_bins=NamedTuple[]
    split=(steps-first_window_step+1)÷2
    half_energy=(Dict{String,Float64}(),Dict{String,Float64}())
    sol_grid=s.sol_cells
    shell_source=get(s,:shell_cold_fuel,nothing)
    drives=shell_source!==nothing && shell_source.status=="computed" ? shell_source.drives : nothing
    trace=drives===nothing ? nothing : get(drives,:edge_impurity,nothing)
    trace!==nothing && hasproperty(trace,:densities_m3) && !(sol_grid isa SOLDiscretization) &&
        throw(ArgumentError("density-dependent radiation needs the physical SOL grid"))
    if trace!==nothing && sol_grid isa SOLDiscretization
        sol_grid=SOLDiscretization(sol_grid.cells,sol_grid.connection_m,trace,sol_grid.recycling)
    end
    frozen=get(s,:radial_moments,nothing)
    if frozen!==nothing && get(frozen,:open_donor,nothing)!==nothing && !hasproperty(frozen.face,:return_limitation)
        s=open_radial_burn_support(s,pop,dt,duration,x)
        frozen=s.radial_moments
    end
    exchange=frozen===nothing ? nothing : get(frozen,:directional_exchange,nothing)
    if exchange!==nothing
        exchange=merge(exchange,(;remaining=copy(exchange.initial)))
        s=merge(s,(;radial_moments=merge(frozen,(;directional_exchange=exchange))))
    end
    recorded=SpectralBurnSupport(s,NamedTuple[],NamedTuple[],sol_grid)
    extended_sol_steps=maximum_sol_iterations=0
    radial_particles=zeros(3);radial_energy=zeros(3)
    radial_face=get(s,:radial_moments,nothing)
    applied_shells=radial_face!==nothing && radial_face.nodal_rates!==nothing ? zeros(size(radial_face.nodal_rates)) : nothing
    donor_projections=NamedTuple[]
    axial_funding=NamedTuple[]
    radial_variance_bounds=zeros(3,2)
    outward_particles=zeros(3)
    pumped_isotopes=zeros(2);cold_escape_isotopes=zeros(2)
    core_tritium_exposure=0.
    supplied_heat=zeros(3)
    circuit=get(s.transport,:open_circuit,nothing)
    circuit_work=circuit===nothing ? Float64[] : zeros(length(circuit.columns))
    number_unit=s.volume*Edge.density_unit
    energy_unit=number_unit*Edge.keV_J
    eV_J=FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
    heater=get(s,:auxiliary_heater,nothing)
    scheduled=drives!==nothing && hasproperty(drives,:rf_ports) && !isempty(drives.rf_ports)
    peak_matches=scheduled && heater!==nothing &&
        isapprox(heater.total_power_W*heater.ion_fraction,drives.ion_W;rtol=1e-10,atol=0) &&
        isapprox(heater.total_power_W*(1-heater.ion_fraction),drives.electron_W;rtol=1e-10,atol=0)
    spatial=if shell_state!==nothing
        initial_fast_population===nothing && initial_edge===nothing ||
            throw(ArgumentError("aggregate initial fast inventory or SOL cannot initialize resolved shells"))
        shell_source!==nothing && shell_source.status=="computed" &&
            heater!==nothing && (peak_matches || (!scheduled && iszero(heater.total_power_W))) ||
            throw(ArgumentError("spatial evolution requires matching shell fuel and RF loads"))
        shell_burn_state(shell_state,s)
    end
    if trace!==nothing && hasproperty(trace,:densities_m3)
        spatial!==nothing && isapprox(sol_grid.connection_m,trace.connection_length_m;rtol=1e-12,atol=0) ||
            throw(ArgumentError("density-dependent radiation requires the matched spatial shell and SOL grid"))
    end
    gas=drives===nothing ? nothing : get(drives,:atomic_gas,nothing)
    beam=drives===nothing ? nothing : get(drives,:atomic_beam,nothing)
    if beam!==nothing
        spatial!==nothing && spatial.open_parallel && duration<=drives.task_duration_s &&
            length(beam.incident_shell_W)==length(spatial.volumes) ||
            throw(ArgumentError("resolved beam needs the original open, spatially resolved shell window"))
    end
    if gas!==nothing
        spatial!==nothing && spatial.open_parallel && duration<=drives.task_duration_s ||
            throw(ArgumentError("atomic gas requires the declared resolved open shell window"))
    end
    fast_start=fast_target=fast_handoff=nothing
    if fast_periodic_initialization
        spatial!==nothing && spectral_cycle!==nothing && first_window_step==1 ||
            throw(ArgumentError("periodic initialization needs the complete resolved shell cycle"))
        length_per_period=last(spectral_cycle["phase_edges_s"])/dt
        nsteps=round(Int,length_per_period)
        isapprox(nsteps,length_per_period;rtol=1e-12) || throw(ArgumentError("cycle is not step aligned"))
        # Shooting is a reference only. Neither the fitted feed nor the
        # equilibrium fast population is an installed initial condition.
        init=fast_plasma_start(deepcopy(s),deepcopy(shell_state),x,dt,nsteps,sol_grid)
        fast_target=init.state
        fast_start=(;init.evidence,energy_keV=copy(s.fast_energy),spectra=deepcopy(spatial.fast),
            volumes_m3=copy(spatial.volumes))
        initial_projection=merge(initial_projection,Dict("periodic_start"=>Receipts.portable_mhd(fast_start),
            "periodic_target_shell_sources"=>Receipts.portable_mhd(Edge.shell_reaction_sources(s.g,fast_target.populations,fast_target.volumes))))
    end
    initial_shell_moments=nothing
    spectra=nothing
    observations=NamedTuple[]
    warm=spectral_cycle===nothing ? preheat_end_s : preheat_boundary(spectral_cycle)
    rounding_J=0.
    for step in 1:steps
        if step==first_window_step
            spectra=burn_spectrum_observer(s,pop,fast,spatial,spectral_cycle,first_window_step,steps,dt;preheat_end_s=warm)
            initial=Edge.core_inventory(s.g,pop,fast,s.fast_energy)
            initial_fast=(;baryons=4sum(fast),charge=2sum(fast),energy=sum(s.fast_energy.*fast))
            initial_moments=burn_window_inventory_moments(s,pop,fast)
            if spatial!==nothing
                initial_shell_moments=[burn_window_inventory_moments(merge(s,(;volume=spatial.volumes[i])),
                    spatial.populations[i],spatial.fast[i]) for i in eachindex(spatial.volumes)]
            end
        end
        active=step>=first_window_step
        core_tritium_before=active ? sum(view(pop,:,2)) : 0.
        local_book=active ? Dict{String,Vector{Float64}}() : nothing
        empty!(recorded.losses)
        empty!(recorded.births)
        a=(step-1)*dt;b=step*dt
        rf=scheduled ? rf_step(drives,a,b) : nothing
        step_support=recorded
        if peak_matches && any(p->!isempty(p.schedule),drives.rf_ports)
            step_support=SpectralBurnSupport(merge(s,(;auxiliary_heater=rf.heater)),recorded.losses,recorded.births,sol_grid)
        end
        active && (rounding_J+=eps(dot(s.g.energy,view(pop,:,4))*energy_unit)/2)
        restart=if warm!==nothing && isapprox(a,warm;rtol=1e-12,atol=0)
            # Copy only changing state. The live support can hold callbacks.
            shell=if spatial!==nothing
                face=spatial.exterior
                pair=face===nothing ? nothing : get(face,:directional_exchange,nothing)
                (;spatial.populations,spatial.fast,spatial.edges,spatial.neutral_stock,
                    remaining=pair===nothing ? nothing : pair.remaining)
            end
            live=(;pop,fast,edge,shell,alpha_electron_drag,
                remaining=exchange===nothing ? nothing : exchange.remaining)
            saved,receipt=restore_preheat("kinetic",a,dt,live)
            if receipt["read_existing"]
                saved.alpha_electron_drag==alpha_electron_drag || error("different kinetic restart drag")
                control=deepcopy(live)
                # Preserve references held by the live observers and support.
                copyto!(pop,saved.pop)
                copyto!(fast,saved.fast)
                edge=saved.edge
                exchange===nothing || copyto!(exchange.remaining,saved.remaining)
                if spatial!==nothing
                    for k in (:populations,:fast,:neutral_stock)
                        foreach(copyto!,getproperty(spatial,k),getproperty(saved.shell,k))
                    end
                    copyto!(spatial.edges,saved.shell.edges)
                    pair===nothing || copyto!(pair.remaining,saved.shell.remaining)
                end
                (control,receipt)
            else
                (saved,receipt)
            end
        end
        if restart!==nothing && fast_target!==nothing
            fast_handoff=periodic_population_defect(spatial,fast_target)
        end
        result=if spatial===nothing
            Edge.core_step!(pop,fast,step_support,x,edge,local_book,dt;
                compare=step==steps,domains=active ? domains : nothing)
        else
            burn_shell_step!(pop,fast,step_support,x,local_book,dt,domains,spatial,a,b;compare=step==steps)
        end
        if restart!==nothing
            q,receipt=restart
            q.alpha_electron_drag==alpha_electron_drag || error("different kinetic restart drag")
            # Replay with a private donor and private diagnostics.
            support=deepcopy(step_support)
            if q.remaining!==nothing
                support.original.radial_moments.directional_exchange.remaining.=q.remaining
            end
            balance=Dict{String,Vector{Float64}}()
            books=ntuple(_->Dict{String,Vector{Float64}}(),3)
            if spatial===nothing
                test=Edge.core_step!(q.pop,q.fast,support,x,q.edge,balance,dt;compare=step==steps,domains=books)
                preheat_overlap!(receipt,(pop,fast,result.edge,local_book),(q.pop,q.fast,test.edge,balance))
            else
                shadow=merge(deepcopy(spatial),q.shell)
                if q.shell.remaining!==nothing
                    shadow.exterior.directional_exchange.remaining.=q.shell.remaining
                end
                burn_shell_step!(q.pop,q.fast,support,x,balance,dt,books,shadow,a,b;compare=step==steps)
                compare_state(y)=(y.populations,y.fast,y.edges,y.neutral_stock)
                preheat_overlap!(receipt,(pop,fast,compare_state(spatial),local_book),
                    (q.pop,q.fast,compare_state(shadow),balance))
            end
            spectra.report["preheat"]=receipt
        end
        if result.radial_outflow!==nothing && hasproperty(result.radial_outflow,:axial_funding)
            push!(axial_funding,merge((;step,dt_s=dt),result.radial_outflow.axial_funding))
        end
        edge=result.edge;last_result=result
        extended_sol_steps+=edge.iteration>360
        maximum_sol_iterations=max(maximum_sol_iterations,edge.iteration)
        if active
            spectra.observe!(step)
            if peak_matches
                # Bill incident power on the common plant meter. Uncoupled
                # RF leaves on an explicit loss port with no heat credit.
                for p in rf.ports
                    iszero(p.bypass_J) && continue
                    loss=p.bypass_J/energy_unit
                    Edge.record!(local_book,"auxiliary_heating",Edge.port(0,0,0,0,0,0,loss))
                    Edge.record!(local_book,p.key*"_outside_core",Edge.port(0,0,0,0,0,0,-loss))
                    Edge.record!(domains[1],"heating",[0.,0.,loss])
                    Edge.record!(domains[1],p.key*"_outside_core",[0.,0.,-loss])
                end
            end
            result.parallel_species_work===nothing || (circuit_work .+= result.parallel_species_work)
            if result.supplied_heat!==nothing
                work=result.supplied_heat
                supplied_heat .+= (work.ion,work.electron,work.return_work)
            end
            core_tritium_exposure+=dt*(core_tritium_before+sum(view(pop,:,2)))/2
            # Both a single outlet and the weighted shell outlets transport
            # isotope labels through the same hot/cold reaction network.
            mix=result.sol_isotopes
            step_incident=dt.*mix.target_incident
            step_return=dt.*mix.recycled
            step_pumped=dt.*mix.pumped
            step_escape=dt.*mix.cold_escape
            step_cx_target=dt.*mix.target_cx
            step_cx_other=dt.*mix.other_cx
            reactions=Dict(String(k)=>getproperty(mix,k).*(dt*number_unit) for k in
                (:upstream,:gas_in,:ionized,:ionized_wall,:ionized_feed,:ionized_recombined,:cx_ions,:recombined,
                 :cx_wall,:cx_feed,:cx_recombined,:escape_wall,:escape_feed,:escape_recombined))
            channel_rows=spatial===nothing ? [sol_cell_channels(edge,mix,dt*number_unit)] : result.sol_channels
            collector=get(s,:cold_collector,nothing)
            collection=(;)
            if collector!==nothing
                capture=collect_cold_exhaust(step_pumped,step_escape,collector,number_unit/dt)
                collection=(;sol_captured_atoms=collect(capture.caught).*number_unit,
                    sol_uncollected_inlet_atoms=collect(step_escape).*number_unit,
                    sol_collection_fraction=capture.fraction,sol_collector_limited=capture.limited,
                    sol_collector_requested_s=capture.requested,sol_collector_rating_s=collector.rated_atoms_s,
                    sol_collector_unlimited_fraction=collector.fraction)
                step_pumped,step_escape=capture.pump,capture.escape
            end
            pumped_isotopes.+=step_pumped
            cold_escape_isotopes.+=step_escape
            if result.radial_outflow!==nothing
                for event in result.radial_outflow.projections
                    fraction=get(result.radial_outflow,:donor_volume_fraction,1.)
                    push!(donor_projections,merge(event,(;step,volume_fraction=fraction)))
                end
                radial_particles.+=result.radial_outflow.counts
                radial_energy.+=result.radial_outflow.energies
                if applied_shells!==nothing
                    for j in axes(applied_shells,2)
                        @views applied_shells[:,j].+=result.radial_outflow.applied_shells[j]
                    end
                end
                for (j,(lo,hi)) in enumerate(result.radial_outflow.variance_bounds)
                    n=exchange===nothing ? result.radial_outflow.counts[j] : dt*sum(view(exchange.outward,:,j))
                    outward_particles[j]+=n
                    radial_variance_bounds[j,1]+=n*lo
                    radial_variance_bounds[j,2]+=n*hi
                end
            end
            for (name,value) in local_book
                Edge.record!(book,name,value)
            end
            fast_error=max(fast_error,result.fast_error);sol_error=max(sol_error,result.sol_error)
            source=local_book["escaping_neutrons"]
            count=-source[5]*number_unit;neutron_energy=-source[7]*energy_unit
            alpha_birth=only(recorded.births)
            alpha_birth.alpha_electron_drag==alpha_electron_drag || error("alpha birth and burn drag differ")
            energy_rate=hasproperty(alpha_birth,:alpha_energy_rate) ? (;alpha_birth.alpha_energy_rate) : (;)
            isapprox(alpha_birth.count*number_unit,count;rtol=1e-12,atol=0) || error("DT birth counts differ")
            count>0 && neutron_energy>0 || throw(DomainError(source,"burn window has no positive neutron source"))
            rate=count/dt
            push!(bins,(;alpha_electron_drag,time_start_s=(step-1)*dt,time_end_s=step*dt,
                neutron_count=count,neutron_rate_s=rate,neutron_energy_J=neutron_energy,
                alpha_count=count,alpha_energy_J=alpha_birth.count*alpha_birth.energy_keV*energy_unit,
                mean_alpha_energy_eV=1000alpha_birth.energy_keV,
                mean_neutron_energy_eV=neutron_energy/(count*eV_J)))
            work=result.supplied_heat
            heat=work===nothing ? "thermostat" : (;ion_J=work.ion*energy_unit,electron_J=work.electron*energy_unit,
                return_J=work.return_work*energy_unit)
            resolved=spatial===nothing ? (;) : (;result.shell_observations,result.face_fluxes)
            push!(observations,(;alpha_electron_drag,energy_rate...,time_start_s=a,time_end_s=b,resolved...,
                rf_inputs=rf===nothing ? NamedTuple[] : rf.ports,heat,
                inventory=burn_window_inventory_moments(s,pop,fast),
                target_incident_atoms=edge.target_incident*dt*number_unit,recycled_atoms=edge.recycled*dt*number_unit,
                collection...,pumped_atoms=sum(step_pumped)*number_unit,cold_escape_atoms=sum(step_escape)*number_unit,
                pumped_tritium_atoms=step_pumped[2]*number_unit,escaped_tritium_atoms=step_escape[2]*number_unit,
                sol_cell_atoms=channel_rows,sol_reactions_atoms=reactions,sol_incident_atoms=collect(step_incident).*number_unit,sol_return_atoms=collect(step_return).*number_unit,
                sol_pumped_atoms=collect(step_pumped).*number_unit,sol_escape_atoms=collect(step_escape).*number_unit,
                sol_cx_target_atoms=collect(step_cx_target).*number_unit,sol_cx_other_atoms=collect(step_cx_other).*number_unit,
                sol_recycling=sol_grid isa SOLDiscretization ? sol_grid.recycling : .88,
                sol_number_error_atoms=edge.number_error*dt*number_unit,
                sol_energy_error_J=(edge.power_out-edge.power_in)*dt*energy_unit,
                parallel_species_work_J=result.parallel_species_work===nothing ? Float64[] : result.parallel_species_work.*energy_unit,
                alpha_electron_J=result.metrics.alpha_e_MW*1e6dt,alpha_ion_J=result.metrics.alpha_i_MW*1e6dt,
                alpha_escape_J=-local_book["fast_alpha_wall"][7]*energy_unit,
                boundary_J=Dict(name=>row[7]*energy_unit for (name,row) in local_book),
                particle_ports=Dict(name=>row[1:6].*number_unit for (name,row) in local_book)))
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
    if !iszero(background_charge_m3)
        fixed=background_charge_m3/Edge.density_unit
        initial=merge(initial,(;charge=initial.charge+fixed))
        final=merge(final,(;charge=final.charge+fixed))
    end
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
    fuel_input=if shell_source!==nothing
        evidence=Dict{String,Any}(Receipts.portable_mhd(shell_source))
        if sol_grid isa SOLDiscretization
            evidence["sol_boundary"]=Dict{String,Any}("installed"=>get(s,:installed_sol_boundary,false),
                "target_recycling_fraction"=>sol_grid.recycling,"impurity_pump_area_m2"=>get(s,:pump_area_m2,.002),
                "target_pump_fraction"=>1-sol_grid.recycling)
            collector=get(s,:cold_collector,nothing)
            collector===nothing || (evidence["sol_boundary"]["cold_collector"]=Receipts.portable_mhd(collector))
        end
        flows=particle_ports["quasineutral_fuel"]
        evidence["measured_D_s"]=flows[1];evidence["measured_T_s"]=flows[2]
        evidence["measured_inlet_enthalpy_W"]=powers["quasineutral_fuel"]
        evidence["measured_electron_ionization_W"]=get(powers,"cold_fuel_ionization",0.)
        evidence["edge_neutral_gas_particles_s"]=sum(particle_ports["edge_neutral_gas"][1:2])
        gaps=shell_source.status=="computed" ? copy(shell_source.drives.unmatched_drives) : [shell_source.reason]
        if fast_start!==nothing
            start=fast_start.evidence
            evidence["periodic_start"]=Receipts.portable_mhd(start)
            fast_handoff===nothing && throw(ArgumentError("missing observed kinetic startup"))
            evidence["periodic_handoff_defect"]=fast_handoff
            fast_handoff<=get(spectral_cycle,"reset_tolerance",1e-3) ||
                push!(gaps,"The evolved shell spectra do not reach the periodic reference")
            isapprox(start.compiled_pairs_s,start.solved_pairs_s;rtol=1e-10,atol=0) ||
                push!(gaps,"Equilibrium feed must be recompiled in the original shell task")
        end
        evidence["unmatched_drives"]=gaps
        if trace!==nothing && !(sol_grid isa SOLDiscretization)
            # An integer Benchmark H resolution does not bind a physical
            # connection length. Keep its measured fuel-only diagnostic.
            push!(gaps,"Impurity radiation requires a declared physical SOL grid")
        elseif trace!==nothing
            radiation=-powers["sol_impurity_line_radiation"]
            isfinite(radiation) && radiation>0 || throw(DomainError(radiation,"missing prescribed SOL line loss"))
            core=-powers["exhaust_seed_core_radiation"]
            isfinite(core) && core>0 || throw(DomainError(core,"missing prescribed core line loss"))
            evidence["edge_impurity_radiation"]=Dict{String,Any}("fraction"=>trace.fraction,
                "core_penetration"=>trace.penetration,"core_line_W"=>core,
                "radiating_length_fraction"=>trace.radiating_length_fraction,
                "table_sha256"=>FusionConceptStage01.discovery_contract_digest(
                    Dict("K"=>trace.knots_K,"W_m3"=>trace.coefficients_W_m3)),
                "radiated_W"=>radiation,"basis"=>"prescribed_trace_radiation_only_no_particle_supply")
            if hasproperty(trace,:densities_m3)
                merge!(evidence["edge_impurity_radiation"],Dict("table_sha256"=>trace.table_sha256,
                    "species"=>trace.species,"mean_charge"=>trace.mean_charge,
                    "temperature_range_K"=>[first(trace.knots_K),last(trace.knots_K)],
                    "electron_densities_m3"=>collect(trace.densities_m3),
                    "connection_length_m"=>sol_grid.connection_m,
                    "interpolation"=>"log_bilinear_temperature_density",
                    "experimental_calibration_status"=>"unverified","model_error"=>"unknown"))
            end
        end
        spatial===nothing || (evidence["shell_energy_contract"]="dt_reactants_ash_alpha_work_v1")
        evidence["alpha_electron_drag"]=alpha_electron_drag
        evidence["step_observations"]=Receipts.portable_mhd(observations)
        evidence["port_columns"]=["D","T","He4","W","nucleons","elementary_charges"]
        if initial_projection!==nothing && !haskey(initial_projection,"initial_shell_sources")
            push!(gaps,"Missing initial shell emission and inventory observations")
        elseif initial_projection!==nothing && length(initial_projection["initial_shell_sources"])>1
            if spatial===nothing
                push!(gaps,get(initial_projection,"spatial_gap",
                    "Only the initial shell sources are resolved. Subsequent transport and deposition are mixed"))
            else
                all(r->length(r.shell_observations)==length(spatial.volumes)==1+length(r.face_fluxes),
                    observations) || error("missing spatial step")
                evidence["spatial_evolution"]="local_fp_and_conservative_shell_exchange"
                if spatial.reservoir_link
                    evidence["outer_thermal_boundary"]=Dict("basis"=>"declared_conducting_reservoir",
                        "reservoir_K"=>spatial.closure.reservoir_K,"metric_m_inv"=>spatial.closure.outer_metric_m_inv,
                        "ion_W"=>-powers["ion_radial_loss"],"electron_W"=>-powers["electron_radial_loss"],
                        "scalar_ion_rate_s_inv"=>s.ion_cooling,"scalar_electron_rate_s_inv"=>s.electron_cooling,
                        "limitation"=>"Scalar GK heat rates are diagnostic. The thermal link shares the declared local diffusivity.")
                elseif spatial.open_parallel && spatial.closure.outer=="bulk_exhaust"
                    # Radial return comes from the resolved upstream SOL, not
                    # from the wall. The net spectrum includes both directions.
                    any(k->haskey(powers,k),("ion_radial_loss","electron_radial_loss")) &&
                        error("bulk exhaust was also charged to the radial wall")
                    evidence["outer_thermal_boundary"]=Dict("basis"=>"bulk_exhaust",
                        "receiver"=>"SOL","spectrum_resolved"=>spatial.exterior!==nothing,
                        "target_W"=>-powers["target_heat"])
                    if spatial.exterior!==nothing
                        evidence["outer_thermal_boundary"]["signed_radial_W"]=sum(radial_energy)*energy_unit/elapsed
                    end
                elseif spatial.exterior!==nothing
                    evidence["outer_thermal_boundary"]=Dict("basis"=>"kinetic_face",
                        "declared_boundary"=>get(spatial.closure,:outer,"undeclared"))
                end
            end
        end
        if !hasproperty(s,:auxiliary_heater) || s.auxiliary_heater===nothing
            push!(evidence["unmatched_drives"],"L5 auxiliary heating uses a kinetic thermostat")
        end
        if shell_source.status=="computed" && shell_source.prescribed_impurity_charge_fraction>0
            push!(evidence["unmatched_drives"],"The varying shell trace-ion charge has no matched kinetic particle source")
        end
        evidence["core_cold_fuel_matched"]=false
        if shell_source.status=="computed"
            expected=shell_source.pairs_s
            measured=(flows[1],flows[2],powers["quasineutral_fuel"],powers["cold_fuel_ionization"])
            inlet_fraction=get(shell_source,:inlet_D_fraction,0.5)
            target=(2inlet_fraction*expected,2(1-inlet_fraction)*expected,expected*shell_source.ion_enthalpy_J_per_pair,
                -expected*shell_source.electron_ionization_J_per_pair)
            all(isapprox.(measured,target;rtol=1e-10,atol=0)) || error("measured cold fuel ports disagree with the shell inputs")
            evidence["core_cold_fuel_matched"]=true
            if shell_source.drives.closed_valve && !iszero(evidence["edge_neutral_gas_particles_s"])
                push!(gaps,"The measured SOL external neutral influx differs from its zero-flow boundary")
            end
            if gas!==nothing
                start=(first_window_step-1)*dt
                before=valve_remaining_pairs(gas.schedule,gas.peak_pairs_s,gas.initial_pairs,0.,start)
                expected_pairs=gas.peak_pairs_s*rf_exposure(gas.schedule,start,duration)
                if hasproperty(gas,:contract)
                    evidence["atomic_gas"]=neutral_evidence!(gaps,gas,shell_source,observations,particle_ports,
                        powers,elapsed,expected_pairs,before)
                else
                    injected=particle_ports["edge_neutral_gas"]
                    heat=powers["edge_neutral_gas"]
                    cost=powers["external_SOL_ionization"]
                    measured=(injected[1],injected[2],injected[5],injected[6],heat,cost)
                    target=(1.,1.,5.,0.,shell_source.ion_enthalpy_J_per_pair,
                        -shell_source.electron_ionization_J_per_pair).*(expected_pairs/elapsed)
                    all(isapprox.(measured,target;rtol=1e-10,atol=0)) ||
                        error("measured atomic gas feed, charge, enthalpy or ionization differs from the valve integral")
                    remaining=valve_remaining_pairs(gas.schedule,gas.peak_pairs_s,gas.initial_pairs,0.,duration)
                    remaining>=0 || throw(DomainError(remaining,"atomic gas reservoir exhausted"))
                    measured_pairs=sum(row.particle_ports["edge_neutral_gas"][2] for row in observations)
                    isapprox(measured_pairs,expected_pairs;rtol=1e-10,atol=0) ||
                        error("atomic gas depletion differs from the measured particle ledger")
                    evidence["atomic_gas"]=Dict("initial_pairs"=>before,"remaining_pairs"=>remaining,
                        "injected_pairs"=>injected[2]*elapsed,"inlet_enthalpy_W"=>heat,
                        "electron_ionization_W"=>cost,"conversion_error"=>gas.conversion_error,
                        "scope"=>"prescribed full conversion at outer shell; no free downstream puff")
                end
            end
            beam_W=0.
            if beam!==nothing
                exposure=rf_exposure(beam.schedule,(first_window_step-1)*dt,duration)
                beam_W=sum(beam.incident_shell_W)*exposure/elapsed
                if hasproperty(beam,:rays)
                    evidence["atomic_beam"]=ray_evidence!(gaps,beam,shell_source,observations,
                        particle_ports,powers,elapsed,supplied_heat[3]*energy_unit)
                else
                    loss=-powers["beam_shine_through"]
                    particles=particle_ports["beam_particles_in"]
                    charge_cost=-powers["beam_ionization"]
                    rate=beam_W*(1-beam.bypass)/beam.energy_J
                    target=(rate,2rate,0.,beam_W*beam.bypass,rate*shell_source.electron_ionization_J_per_pair/2)
                    all(isapprox.((particles[1],particles[5],particles[6],loss,charge_cost),target;rtol=1e-10,atol=0)) ||
                        error("measured beam capture, escape or ionization differs from the incident spectrum")
                    evidence["atomic_beam"]=Dict("incident_W"=>beam_W,"shine_through_W"=>loss,
                        "captured_kinetic_W"=>particles[1]*beam.energy_J,"captured_D_s"=>particles[1],
                        "electron_ionization_W"=>-charge_cost,"wall_plug_W"=>beam_W/beam.wall_plug_efficiency,
                        "scope"=>"common installed auxiliary supply; prescribed instantaneous isotropization",
                        "model_form_error"=>"unknown")
                end
            end
            measured_heat=supplied_heat.*(energy_unit/elapsed)
            evidence["measured_auxiliary_ion_W"]=measured_heat[1]
            evidence["measured_auxiliary_electron_W"]=measured_heat[2]
            evidence["L5_return_current_work_W"]=measured_heat[3]
            declared=get(shell_source.drives,:parallel_circuit,"resistive_return")
            if (declared=="open_circuit")!=(circuit!==nothing)
                push!(gaps,"The declared and solved parallel circuit boundaries differ")
            end
            if circuit!==nothing
                evidence["open_parallel_circuit"]=merge(Receipts.portable_mhd(circuit),
                    Dict("measured_species_work_W"=>circuit_work.*(energy_unit/elapsed),
                        "represented_volume_m3"=>s.volume,"burn_species"=>[string(Edge.species_ids[k]) for k in circuit.columns]))
            end
            current_declared=get(drives,:current_drive_declared,false) || "current_drive" in drives.plasma_input_ports
            status=heater===nothing ? "unmeasured" : return_work_status(supplied_heat[3]*energy_unit,rounding_J,current_declared)
            evidence["return_work_resolution_W"]=rounding_J/elapsed
            evidence["return_work_status"]=status
            status=="unmatched" && push!(gaps,"A separately powered L5 return current has no matching shell actuator")
            ray_bound=get(get(evidence,"atomic_beam",Dict()),"return_work_bounded",false)
            status=="below_inventory_resolution" && !ray_bound && push!(gaps,"Return work is unresolved without independent current error bounds")
            expected_i=shell_source.drives.ion_W;expected_e=shell_source.drives.electron_W
            bypass_W=0.
            if scheduled
                peak_matches || push!(gaps,"Nominal heater differs from compiled coupled RF")
                duration>drives.task_duration_s && push!(gaps,"Burn extends beyond declared RF task")
                requested=rf_step(drives,(first_window_step-1)*dt,duration)
                expected_i=requested.ion/elapsed
                expected_e=requested.electron/elapsed
                for p in requested.ports
                    loss=-get(powers,p.key*"_outside_core",0.)
                    isapprox(loss,p.bypass_J/elapsed;rtol=1e-10,atol=0) ||
                        push!(gaps,"Incident RF bypass disagrees with the measured exterior loss")
                    bypass_W+=loss
                end
                evidence["RF_bypass_W"]=bypass_W
                evidence["RF_incident_W"]=sum(p.incident_J for p in requested.ports)/elapsed
                evidence["RF_kinetic_projection"]=Dict("method"=>"discrete_thermal_increment",
                    "scope"=>"bulk ion and electron energy ports; no resonant or fast-particle spectrum declared",
                    "model_form_error"=>"unknown")
            end
            if !(isapprox(measured_heat[1],expected_i;rtol=1e-10,atol=0) &&
                    isapprox(measured_heat[2],expected_e;rtol=1e-10,atol=0) &&
                    isapprox(powers["auxiliary_heating"],expected_i+expected_e+bypass_W+beam_W;rtol=1e-10,atol=0))
                push!(gaps,"The measured L5 external heating differs from the compiled shell RF input")
            end
        end
        evidence["experimental_calibration_status"]="unverified"
        evidence["same_task_inputs_verified"]=evidence["core_cold_fuel_matched"] && isempty(gaps)
        evidence
    end
    source_count=sum(b.neutron_count for b in bins);source_energy=sum(b.neutron_energy_J for b in bins)
    shell_neutron_rates_s=if spatial!==nothing
        totals=[sum(r.shell_observations[i].neutron_count for r in observations) for i in eachindex(spatial.volumes)]
        isapprox(sum(totals),source_count;rtol=1e-12,atol=0) || error("spatial neutron imbalance")
        totals./elapsed
    end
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
    alpha_spectrum=alpha_loss_spectrum(alpha_bins,number_unit,elapsed,drag_model)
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
    isotope_rates(count)=(;deuterium_atoms_s=count[1]*number_unit/elapsed,
        tritium_atoms_s=count[2]*number_unit/elapsed)
    neutral_exhaust_particles_s=(;pumped=isotope_rates(pumped_isotopes),cold_escape=isotope_rates(cold_escape_isotopes))
    face=get(s,:radial_moments,nothing)
    radial_boundary_transfer=if face!==nothing
        species=["D","T","electron"]
        bounds=Dict(species[j]=>radial_variance_bounds[j,:]./outward_particles[j]
            for j in eachindex(species) if outward_particles[j]>0)
        measured_nodes=applied_shells===nothing ? (;) :
            (;applied_shell_atoms_s=collect.(eachcol(applied_shells.*(number_unit/elapsed))))
        streams=exchange===nothing ? (;) : (;outward_shell_atoms_s=collect.(eachcol(exchange.outward.*number_unit)),
            inward_shell_atoms_s=collect.(eachcol(exchange.inward.*number_unit)),
            remaining_edge_shell_atoms=collect.(eachcol(exchange.remaining.*number_unit)))
        if exchange!==nothing && get(exchange,:axial_funding,false)
            length(axial_funding)==steps || throw(ArgumentError("missing axial replenishment history"))
            streams=merge(streams,(;axial_funding))
        end
        if !isempty(donor_projections)
            # Keep the sampled variance separate from the actual nodal debit.
            # Event populations are normalized by density_unit in the local shell.
            gross=copy(exchange.outward)
            for j in axes(gross,2)
                events=filter(x->x.column==j,donor_projections)
                gross[:,j].*= (steps-first_window_step+1-length(events))*dt/elapsed
                for x in events
                    gross[:,j].+=x.applied.*(x.volume_fraction/elapsed)
                end
            end
            streams=merge(streams,(;donor_projections,outward_shell_atoms_s=collect.(eachcol(gross.*number_unit))))
        end
        model=get(face,:open_parallel,false) ? "open_dt_e_energy_bins_with_passing_loss" :
            face.nodal_rates===nothing ? "closed_dt_e_outward_two_moment" : "closed_dt_e_energy_bins"
        partition=if spatial!==nothing && hasproperty(spatial.exterior,:wall_conductive_W)
            contact=spatial.exterior.wall_conductive_W
            (;passive_wall=(;signed_conductive_W=contact,
                absorbed_W=(;ion=-powers["ion_radial_loss"],electron=-powers["electron_radial_loss"]),
                downstream_W=(;ion=sum(radial_energy[1:2])*energy_unit/elapsed+powers["ion_radial_loss"],
                    electron=radial_energy[3]*energy_unit/elapsed+powers["electron_radial_loss"])))
        else
            (;)
        end
        (;measured_nodes...,streams...,partition...,model,
            uses_measured_energy_bins=face.nodal_rates!==nothing,species,face.face,
            particles_s=radial_particles.*(number_unit/elapsed),power_W=radial_energy.*(energy_unit/elapsed),
            max_particle_relative_error=maximum(abs.(radial_particles./elapsed.-face.particles_per_s)./
                max.(abs.(face.particles_per_s),floatmin(Float64))),
            max_power_relative_error=maximum(abs.(radial_energy./elapsed.-face.energy_keV_per_s)./
                max.(abs.(face.energy_keV_per_s),floatmin(Float64))),
            outgoing_energy_variance_bounds_keV2=bounds,
            variance_bound_scope=exchange===nothing ? "particle-weighted per-step variance bounds conditional on the measured moments and occupied donor energies" :
                "variance of the gross outward kinetic energy measure in the sampled late window",
            face.spectrum_assumption,face.uncertainty,face.spectrum_validated)
    else
        nothing
    end
    (;initial,final,initial_moments,initial_shell_moments,initial_projection,fast_start,fuel_input,terminal_inventory_moments=burn_window_inventory_moments(s,pop,fast),
        population=pop,fast_population=fast,final_edge=edge,radial_boundary_transfer,
        initial_stored_energy_J=initial.energy*energy_unit,final_stored_energy_J=final.energy*energy_unit,
        terminal_metrics=last_result.metrics,mean_metrics=average,balance,
        time_start_s=(first_window_step-1)*dt,time_end_s=Float64(duration),duration_s=elapsed,steps,integration_step_s=dt,
        sol_connection_m=sol_grid isa SOLDiscretization ? sol_grid.connection_m : 14.,
        sol_cells=sol_grid isa SOLDiscretization ? sol_grid.cells : sol_grid,
        sol_boundary_continuations=extended_sol_steps,maximum_sol_iterations,
        step_observations=observations,spectral_history=spectra.report,source_bins=bins,source_rate_s=burn_rate,neutron_power_W=neutron_power,fusion_power_W=fusion_W,
        alpha_birth_power_W=sum(b.alpha_energy_J for b in bins)/elapsed,
        mean_neutron_energy_eV=source_energy/(source_count*eV_J),signed_boundary_powers_W=powers,
        signed_particle_ports_s=particle_ports,neutral_exhaust_particles_s,
        mean_core_tritium_atoms=core_tritium_exposure*number_unit/elapsed,
        target_heat_W=target_power,target_area_m2=target_area,
        target_heat_flux_W_m2=target_power/target_area,
        alpha_electron_drag,fast_alpha_loss_spectrum=alpha_spectrum,window_port_drift_W=drift,
        stored_energy_drift_W=stored_change_W,window_throughput_W=throughput_W,
        neutron_spectrum_resolved=false,spatial_emissivity_resolved=spatial!==nothing,shell_neutron_rates_s,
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
