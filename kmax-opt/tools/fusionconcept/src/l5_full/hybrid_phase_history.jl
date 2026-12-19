# A cycle observer consumes the same accepted Hybrid steps, including births
# and wall losses. Save normalized cells only at the four phase boundaries,
# plus the preceding step for the terminal rate. No extrapolation of a probe.
function hybrid_phase_observer(task,initial,particles,grid,field,magnetic_J,steps,dt)
    task===nothing && return nothing
    F=FusionConceptStage01;H=GK.L5Hybrid;M=H.MHD3D.M
    times=collect(0:steps).*dt
    tol=get(task,"reset_tolerance",1e-3)
    F.card_number(tol) && 0<tol<=1e-2 || throw(ArgumentError("invalid magnetic reset tolerance"))
    clock=F.Accounting.cycle_sample_grid(task,times)
    report=Dict{String,Any}("cycles"=>clock.count,"period_s"=>clock.period,
        "step_s"=>dt,"phases"=>Dict{String,Any}[],"status"=>"incomplete",
        "scope"=>"actual fluid cells, CT face fluxes, alpha inventories and signed Hybrid ports")
    # All scales are frozen before the first step. Fluxes of background
    # and perturbation live on identical faces. The background is fixed.
    acoustic=sqrt.(initial.mass.*initial.energy)
    scales=(initial.mass,acoustic,acoustic,acoustic.*grid.r,initial.energy,initial.ion_energy)
    flux_scale=maximum(a->maximum(abs,a),M.face_arrays(field))
    all(a->all(x->isfinite(x)&&x>0,a),scales) && isfinite(flux_scale) && flux_scale>0 ||
        throw(ArgumentError("invalid magnetic phase reference scale"))
    function cells(s)
        f=map((a,b)->vec(a./b),M.fluid_arrays(s),scales)
        fields=map(a->vec(a./flux_scale),M.face_arrays(s.field))
        y=vcat(f...,fields...)
        all(isfinite,y) || throw(ArgumentError("nonfinite magnetic phase state"))
        y
    end
    origin=prior=cells(initial)
    first_markers=H.particle_inventory(particles)
    saved=Dict{Int,NamedTuple}()
    measured=F.Accounting.first_observed_cycle(task)
    report["first_observed_cycle"]=measured
    ref=clock.indexes[measured]
    for indexes in clock.indexes
        indexes.-first(indexes)==ref.-first(ref) || throw(ArgumentError("different magnetic phase meshes"))
    end
    start=H.hybrid_inventory(initial,particles,grid)
    start_B=first(magnetic_J)
    ledger=H.HybridLedger()
    previous_birth=previous_scale=(0.,0.,0.,0.)
    marker_defect(a,b)=maximum(i->abs(a.total[i]-b.total[i])/max(a.scale[i],b.scale[i],floatmin(Float64)),1:4)
    next=1
    worst_state=worst_rate=worst_port=worst_reset=worst_balance=0.
    function observe!(step,s,p,exchange,birth,birth_scale)
        ledger+=exchange
        cycle,phase=1+div(next-1,4),mod1(next,4)
        indexes=clock.indexes[cycle]
        lo,hi=indexes[phase],indexes[phase+1]
        if step+1==hi-1
            prior=cells(s)
        end
        step+1==hi || return
        terminal=H.hybrid_inventory(s,p,grid)
        delta=map(-,birth,previous_birth)
        audit=injected_hybrid_balance(start,terminal,ledger,delta,map(-,birth_scale,previous_scale))
        audit.passed || throw(DomainError(audit.maximum_error,"Hybrid phase transfer imbalance"))
        ports=copy(audit.receipts[4].transfers)
        ports["alpha_birth_injection"]=delta[4]
        y=cells(s)
        rate=(y.-prior).*(clock.period/dt)
        markers=H.particle_inventory(p)
        if cycle==measured-1 && phase==4
            origin=y
            first_markers=markers
        end
        if cycle<=measured
            saved[phase]=(;y,rate,ports,markers)
        end
        reference=saved[phase]
        keys(ports)==keys(reference.ports) || throw(ArgumentError("Hybrid ledger changed between cycles"))
        state_error=max(maximum(abs,y.-reference.y),marker_defect(markers,reference.markers))
        rate_error=maximum(abs.(rate.-reference.rate)./max.(abs.(reference.rate),1.))
        port_error=maximum(k->abs(ports[k]-reference.ports[k])/
            max(abs(ports[k]),abs(reference.ports[k]),floatmin(Float64)),keys(ports))
        if cycle>=measured && phase==4
            worst_reset=max(worst_reset,maximum(abs,y.-origin),marker_defect(first_markers,markers))
        end
        worst_state=max(worst_state,state_error)
        worst_rate=max(worst_rate,rate_error)
        worst_port=max(worst_port,port_error)
        worst_balance=max(worst_balance,audit.maximum_error)
        push!(report["phases"],Dict("cycle"=>cycle,"phase"=>clock.names[phase],"in_observation"=>cycle>=measured,
            "start_s"=>times[lo],"end_s"=>times[hi],"relative_defect"=>audit.maximum_error,
            "initial_magnetic_J"=>start_B,"final_magnetic_J"=>last(magnetic_J),
            "initial_evolved_energy_J"=>start.total[4],"final_evolved_energy_J"=>terminal.total[4],
            "signed_energy_J"=>ports,"alpha_inventory_J"=>markers.total[4],
            "state_defect"=>state_error,"rate_defect"=>rate_error,"port_defect"=>port_error))
        if step==steps
            merge!(report,Dict("maximum_balance_defect"=>worst_balance,
                "state_defect"=>worst_state,"reset_defect"=>worst_reset,
                "rate_defect"=>worst_rate,"port_defect"=>worst_port,
                "status"=>(max(worst_state,worst_reset,worst_rate,worst_port)<=tol ? "computed" : "not_met")))
        end
        previous_birth,previous_scale=birth,birth_scale
        start=terminal
        start_B=last(magnetic_J)
        prior=y
        ledger=H.HybridLedger()
        next+=1
        nothing
    end
    (;report,observe!)
end
