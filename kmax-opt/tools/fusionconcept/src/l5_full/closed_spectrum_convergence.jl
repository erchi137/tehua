# Independently reconstruct the local three-node transfer and debit its
# additional transport cost to both spectrum error bounds. The original
# directional measurements and the signed charge/energy tests remain intact.
function replay_adjacent_donors(m,t,out,edges,area)
    events=t["donor_projections"]; window=m["window"]
    dt=window["step_s"]; steps=window["steps"]
    first_step=1+round(Int,window["start_s"]/dt)
    count=steps-first_step+1
    unit=t["face"]["volume_m3"]*Edge.density_unit
    count>0 && dt>0 && unit>0 && !isempty(events) &&
        isapprox(window["end_s"],steps*dt;rtol=1e-12) &&
        isapprox(window["start_s"],(first_step-1)*dt;rtol=1e-12) ||
        throw(ArgumentError("invalid donor projection clock"))
    seen=Set{Tuple{Int,Int}}(); rates=zero(out.rates)
    bn=copy(out.particle_bound); bq=copy(out.energy_bound)
    fraction=first(events)["volume_fraction"]
    for event in events
        i=event["step"]; j=event["column"]
        i isa Int && j isa Int && first_step<=i<=steps && 1<=j<=3 && !((i,j) in seen) &&
            0<fraction<=1 && event["volume_fraction"]==fraction || throw(ArgumentError("invalid donor event"))
        push!(seen,(i,j))
        stock,requested,applied=(event[k] for k in ("stock","requested","applied"))
        all(x->length(x)==length(edges) && all(y->isfinite(y)&&y>=0,x),(stock,requested,applied)) &&
            all(applied.<=stock) && any(requested.>stock) || throw(ArgumentError("invalid donor capacity"))
        scale=fraction*unit/(dt*area)
        all(isapprox.(requested.*scale,out.rates[:,j];rtol=1e-10,atol=0)) || throw(ArgumentError("unmatched donor request"))
        expected=min.(requested,stock)
        deficit=requested.-expected
        replaced=zero(deficit)
        for split in event["splits"]
            b,l,h=(split[k] for k in ("node","lower","upper"))
            cold,hot=split["cold"],split["hot"]
            all(x->x isa Int,(l,b,h)) && 1<=l<b<h<=length(edges) && deficit[b]>0 &&
                all(x->isfinite(x)&&x>0,(cold,hot)) || throw(ArgumentError("invalid donor split"))
            lo,mid,hi=edges[l],edges[b],edges[h]
            isapprox(cold*(mid-lo),hot*(hi-mid);rtol=1e-10,atol=0) ||
                throw(ArgumentError("donor split changes energy"))
            replaced[b]+=cold+hot
            expected[l]+=cold; expected[h]+=hot
            bn[j]+=scale/count*((mid-lo)*cold+(hi-mid)*hot)
            bq[j]+=scale/count*((mid-lo)*lo*cold+(hi-mid)*hi*hot)
        end
        all(isapprox.(deficit,replaced;rtol=1e-10,atol=0)) || throw(ArgumentError("unserved nodal deficit"))
        all(isapprox.(expected,applied;rtol=1e-10,atol=0)) || throw(ArgumentError("incorrect adjacent debit"))
        rates[:,j].+=applied.*(scale/count)
    end
    for j in axes(rates,2)
        unchanged=count-sum(x->last(x)==j,seen)
        rates[:,j].+=out.rates[:,j].*(unchanged/count)
    end
    merge(out,(;rates,particle_bound=bn,energy_bound=bq))
end

function replay_directional_exchange(m,t,f,edges,area,order,w,prefix,counts,work,expected_model)
    near(a,b)=isapprox(a,b;rtol=1e-10,atol=0)
    sides=map(("outward","inward")) do name
        side=f["directional_spectrum"][prefix][name]
        n,q,m2=(hcat(side[k]...)[:,order] for k in ("particles","energy","second_energy_moment"))
        nodes=directional_radial_nodes(edges,n,q,m2)
        (;n,q,m2,nodes...)
    end
    out,requested=sides
    matches(x,y,scale)=all(abs.(x.-y).<=1e-10.*max.(scale,floatmin(Float64)))
    matches(counts[:,order],out.n.-requested.n,out.n.+requested.n) &&
        matches(work[:,order],out.q.-requested.q,out.q.+requested.q) ||
        throw(ArgumentError("directional measures differ from the measured signed flux"))
    inc=requested;raw_out=out
    limitation=get(f,"return_limitation",nothing)
    if w==2 && limitation!==nothing
        (expected_model=="open_dt_e_energy_bins_with_passing_loss" || (expected_model=="closed_dt_e_energy_bins" && haskey(f,"surface_quadrature"))) && near(limitation["duration_s"],m["window"]["end_s"]) ||
            throw(ArgumentError("limited return must belong to the measured burn window"))
        applied=limitation["applied"]
        n,q,m2=(hcat(applied[k]...) for k in ("particles","energy","second_energy_moment"))
        excess(a,b)=any((a.<0).|(a.>b))
        any(excess(a,b) for (a,b) in ((n,requested.n),(q,requested.q),(m2,requested.m2))) &&
            throw(ArgumentError("applied return exceeds a measured incoming moment"))
        proportion=n./max.(requested.n,floatmin(Float64))
        matches(q,proportion.*requested.q,requested.q) && matches(m2,proportion.*requested.m2,requested.m2) ||
            throw(ArgumentError("limited return changes the measured energy within a retained bin"))
        net_charge(x)=sum(view(x,:,1:2))-sum(view(x,:,3))
        reflection=get(limitation,"reflection_fraction",zeros(3))
        all(x->0<=x<=1,reflection) && reflection[1]==reflection[2] && iszero(reflection[1]*reflection[3]) ||
            throw(ArgumentError("invalid ambipolar reflection"))
        kept=transpose(1 .-reflection)
        emitted=map(x->x.*kept,(out.n,out.q,out.m2))
        out=(;n=emitted[1],q=emitted[2],m2=emitted[3],directional_radial_nodes(edges,emitted...)...)
        if haskey(limitation,"reflection_fraction")
            near(reflection.*vec(sum(raw_out.n;dims=1)),limitation["reflected_particles_m2_s"]) &&
                near(reflection.*vec(sum(raw_out.q;dims=1)),limitation["reflected_energy_W_m2"]) ||
                throw(ArgumentError("reflected flux does not replay"))
        end
        abs(net_charge(requested.n.-n)-net_charge(raw_out.n.-out.n))<=1e-12*(sum(requested.n)+sum(raw_out.n)) &&
            near(vec(sum(requested.n.-n;dims=1)),limitation["unsupplied_particles_m2_s"]) &&
            near(vec(sum(requested.q.-q;dims=1)),limitation["unsupplied_energy_W_m2"]) ||
            throw(ArgumentError("unserved return does not replay the ambipolar change in boundary flux"))
        inc=(;n,q,m2,directional_radial_nodes(edges,n,q,m2)...)
        if expected_model=="closed_dt_e_energy_bins"
            # The burn stores normalized populations. Project before
            # reflection, then replay both unit conversions in the same
            # order. Subnormal tails need not commute with either operation.
            unit=f["volume_m3"]*Edge.density_unit
            scale=area/unit
            isfinite(scale) && scale>0 || throw(ArgumentError("invalid burn normalization"))
            applied_out=(scale.*raw_out.rates).*kept
            applied_in=scale.*inc.rates
            out=merge(out,(;rates=(applied_out.*unit)./area))
            inc=merge(inc,(;rates=(applied_in.*unit)./area))
        end
    end
    if w==2 && haskey(t,"donor_projections")
        closed=expected_model=="closed_dt_e_energy_bins" && haskey(f,"surface_quadrature")
        axial=expected_model=="open_dt_e_energy_bins_with_passing_loss" &&
            get(f,"radial_boundary_law",nothing)=="axial_funded_effusion" &&
            all(e->e["volume_fraction"]==1,t["donor_projections"])
        closed || axial || throw(ArgumentError("unbound directional donor projection"))
        out=replay_adjacent_donors(m,t,out,edges,area)
    end
    effective=(out,inc)
    if w==2
        for (side,key) in zip(effective,("outward_shell_atoms_s","inward_shell_atoms_s"))
            near(area.*side.rates,hcat(t[key]...)) || throw(ArgumentError("directional spectrum differs from the gross burn exchange"))
        end
        if haskey(f,"radial_boundary_law") || haskey(t,"axial_funding")
            expected_model=="open_dt_e_energy_bins_with_passing_loss" && f["radial_boundary_law"]=="axial_funded_effusion" ||
                throw(ArgumentError("unrecognized return boundary law"))
            rows=t["axial_funding"];clock=m["window"]
            !isempty(rows) && near(length(rows)*clock["step_s"],clock["end_s"]) ||
                throw(ArgumentError("incomplete axial funding clock"))
            for (i,row) in enumerate(rows)
                row["step"]==i && row["dt_s"]==clock["step_s"] || throw(ArgumentError("shifted axial funding step"))
                for (key,totals) in (("s",area.*vec(sum(inc.rates;dims=1))),("W",area.*(inc.rates'*edges)))
                    debit=row["debit_"*key];supply=row["supply_"*key]
                    length(debit)==length(supply)==length(totals)==3 && all(isfinite,supply) &&
                        all(0 .<= debit .<= supply) && all(near.(debit,totals)) ||
                        throw(ArgumentError("gross return lacks same-step axial funding"))
                end
                near(sum(row["supply_s"][1:2]),row["supply_s"][3]) || throw(ArgumentError("axial fuel charge imbalance"))
            end
            if limitation!==nothing
                near(limitation["allowance_W"],area*(sum(limitation["unsupplied_energy_W_m2"])+
                    sum(limitation["reflected_energy_W_m2"]))) || throw(ArgumentError("missing axial return allowance"))
            end
        end
        if expected_model=="closed_dt_e_energy_bins" && haskey(f,"edge_return_supply") &&
                haskey(f["edge_return_supply"],"renewals_per_s")
            ev=f["edge_return_supply"]
            near(ev["passing_s"],area.*vec(sum(out.n.-inc.n;dims=1))) &&
                near(ev["passing_W"],area.*vec(sum(out.q.-inc.q;dims=1))) ||
                throw(ArgumentError("SOL radial replenishment differs from applied net moments"))
            if limitation!==nothing
                near(limitation["allowance_W"],area*(sum(limitation["unsupplied_energy_W_m2"])+
                    sum(limitation["reflected_energy_W_m2"]))) || throw(ArgumentError("invalid return energy allowance"))
            end
        end
        if any(>(0),inc.n)
            closed_return_supply_replayed(f["edge_return_supply"],t["remaining_edge_shell_atoms"],
                inc,edges,[f["species"][i]["mass_kg"] for i in order],area,m["window"];
                atom_unit=f["volume_m3"]*Edge.density_unit,explain=true) ||
                throw(ArgumentError("inward spectrum has no finite upstream SOL supply"))
        end
    end
    for j in eachindex(order)
        i=order[j]
        measured=raw_out.rates[:,j].-requested.rates[:,j];measured_gross=raw_out.rates[:,j].+requested.rates[:,j]
        raw_n=sum(measured);raw_q=dot(edges,measured)
        matches(raw_n,f["reference_particle_by_window"][w][i],sum(measured_gross)) &&
            matches(raw_q,f["reference_energy_by_window"][w][i],dot(edges,measured_gross)) ||
            throw(ArgumentError("directional and ordinary flux moments differ"))
        if w==2
            row=f["species"][i]
            rate=out.rates[:,j].-inc.rates[:,j];gross=out.rates[:,j].+inc.rates[:,j]
            N=sum(rate);Q=dot(edges,rate)
            matches(raw_n,row["particle_flux_m2_s"],sum(measured_gross)) &&
                matches(raw_q,row["total_energy_flux_W_m2"],dot(edges,measured_gross)) &&
                matches(area*N,t["particles_s"][j],area*sum(gross)) &&
                matches(area*Q,t["power_W"][j],area*dot(edges,gross)) &&
                matches(area.*rate,t["applied_shell_atoms_s"][j],area.*gross) ||
                throw(ArgumentError("directional moments differ from the applied net burn exchange"))
        end
    end
    effective
end

function spectrum_measurement(m;expected_model="closed_dt_e_energy_bins")
    t=m["radial_boundary_transfer"];f=t["face"];domain=m["spectrum_domain"]
    t["model"]==expected_model && t["species"]==["D","T","electron"] ||
        throw(ArgumentError("burn did not debit measured species spectra"))
    edges=Float64.(f["spectrum_edges_J"])
    nodes=Edge.burn_energy_nodes_keV(m["resolution"]["burn_energy_cells"]).*Edge.keV_J
    edges==nodes || throw(ArgumentError("spectral nodes differ from the prescribed burn grid"))
    length(t["applied_shell_atoms_s"])==3 && all(x->length(x)==length(edges),t["applied_shell_atoms_s"]) ||
        throw(ArgumentError("missing per-species measured shell debit"))
    ids=map(f["species"]) do p
        findfirst(k->p["charge_number"]==Edge.charge_numbers[k] &&
            isapprox(p["mass_kg"],Edge.masses[k];rtol=1e-5),eachindex(Edge.masses))
    end
    length(ids)==3 && Set(ids)==Set((1,2,4)) || throw(ArgumentError("missing physical D/T/e spectrum"))
    order=sortperm(ids)
    horizon=domain["horizon_s"]
    isfinite(horizon) && horizon>0 || throw(ArgumentError("invalid physical clock"))
    settling=get(domain,"settling_duration_s",0.)
    isfinite(settling) && settling>=0 || throw(ArgumentError("invalid settling clock"))
    near(a,b)=isapprox(a,b;rtol=1e-10,atol=0)
    starts,stops,exposure=(f[k] for k in ("starts_s","stops_s","exposure_s"))
    length(starts)==length(stops)==length(exposure)==2 &&
        all(near.(starts,settling .+ [horizon/2,3horizon/4])) && all(near.(stops,settling .+ [3horizon/4,horizon])) &&
        all(near.(exposure,stops.-starts)) && near(f["gk_window_start_s"],last(starts)) &&
        near(f["gk_window_end_s"],last(stops)) || throw(ArgumentError("flux measurements do not cover both declared physical windows"))
    area=f["radial_area_m2"]
    isfinite(area) && area>0 || throw(ArgumentError("invalid radial integration area"))
    slices=map(enumerate(("early","late"))) do (w,prefix)
        counts=hcat(f[prefix*"_particle_flux_by_species"]...);work=hcat(f[prefix*"_energy_flux_by_species"]...)
        size(counts)==size(work)==(length(edges),3) || throw(ArgumentError("incomplete spectral arrays"))
        if haskey(f,"directional_spectrum")
            effective=replay_directional_exchange(m,t,f,edges,area,order,w,prefix,counts,work,expected_model)
            return [begin
                rate=side.rates[:,j];N=sum(rate);Q=dot(edges,rate)
                s=get(f,"surface_quadrature",nothing)
                bulk=s===nothing ? nothing : s["bulk_uncertainty"][direction]
                δn=bulk===nothing ? 0. : bulk["particles"][j]
                δq=bulk===nothing ? 0. : bulk["energy"][j]
                δm=bulk===nothing ? 0. : bulk["second_energy_moment"][j]
                (N>0 || iszero(δn)) && (Q>0 || iszero(δq)) ||
                    throw(ArgumentError("unrepresented bulk flux in an otherwise empty directional spectrum"))
                ambiguity_n=N>0 ? δq+δn*Q/N : 0.
                ambiguity_q=Q>0 ? δm+δq*sum(view(side.m2,:,j))/Q : 0.
                (;edges,N,Q,particle=N>0 ? rate./N : zero(rate),energy=Q>0 ? edges.*rate./Q : zero(rate),
                    number_uncertainty=δn,power_uncertainty=δq,
                    particle_bin_bound_J=N>0 ? (side.particle_bound[j]+ambiguity_n)/N : 0.,
                    energy_bin_bound_J=Q>0 ? (side.energy_bound[j]+ambiguity_q)/Q : 0.)
            end for (side,direction) in zip(effective,("outward","inward")) for j in eachindex(order)]
        end
        rate=closed_bin_node_rates(edges,counts[:,order],work[:,order])
        map(eachindex(order)) do j
            i=order[j];N=sum(rate[:,j]);Q=dot(edges,rate[:,j])
            N>0 && Q>0 && near(N,f["reference_particle_by_window"][w][i]) &&
                near(Q,f["reference_energy_by_window"][w][i]) || throw(ArgumentError("spectral and ordinary flux moments differ"))
            if w==2
                row=f["species"][i]
                near(N,row["particle_flux_m2_s"]) && near(Q,row["total_energy_flux_W_m2"]) &&
                    near(area*N,t["particles_s"][j]) && near(area*Q,t["power_W"][j]) &&
                    all(near.(area.*rate[:,j],t["applied_shell_atoms_s"][j])) ||
                    throw(ArgumentError("late-window spectrum differs from the actual burn shell debits"))
            end
            # Barycentric transfer preserves both moments. With outward mass
            # within a bin, concavity bounds the W1 ambiguity of unresolved
            # positions using only its signed zeroth and first moments.
            ub_n=ub_q=0.
            for b in 1:length(edges)-1
                mass=counts[b,i]
                iszero(mass) && continue
                lo,hi=edges[b],edges[b+1];mean=work[b,i]/mass
                spread=mass*max(0.,(mean-lo)*(hi-mean))/(hi-lo)
                ub_n+=2spread;ub_q+=(lo+hi)*spread
            end
            (;edges,N,Q,particle=rate[:,j]./N,energy=edges.*rate[:,j]./Q,
                particle_bin_bound_J=ub_n/N,energy_bin_bound_J=ub_q/Q)
        end
    end
    (;domain,point=Float64.(f["flux_tube_midpoint_m"]),area,slices)
end

function open_radial_exchange_replayed(window,support,transport;diagnostic=nothing)
    transfer=window.radial_boundary_transfer
    transfer===nothing && return false
    model="open_dt_e_energy_bins_with_passing_loss"
    transfer.model==model && hasproperty(transfer.face,:directional_spectrum) || return false
    try
        elapsed=transport.elapsed_physical_time_s
        horizon=something(get(transport,:fixed_spectrum_horizon_s,nothing),elapsed)
        if diagnostic!==nothing
            diagnostic["elapsed_state_s"]=elapsed
            diagnostic["spectrum_horizon_s"]=horizon
        end
        isfinite(elapsed) && (elapsed>=horizon || isapprox(elapsed,horizon;rtol=1e-10,atol=0)) ||
            throw(ArgumentError("kinetic trajectory ended before the requested flux window"))
        isapprox(transfer.face.volume_m3,support.volume;rtol=1e-12,atol=0) ||
            throw(ArgumentError("radial donor normalized to another burn volume"))
        donor=get(support.radial_moments,:open_donor,nothing)
        law=donor===nothing ? :prescribed_flux : get(donor,:radial_boundary_law,:prescribed_flux)
        get(transfer.face,:radial_boundary_law,"prescribed_flux")==string(law) ||
            throw(ArgumentError("radial return law differs from the requested boundary"))
        data=Receipts.portable_mhd((;radial_boundary_transfer=transfer,
            spectrum_domain=(;horizon_s=horizon),
            resolution=(;burn_energy_cells=length(support.g.energy)),
            window=(;start_s=window.time_start_s,end_s=window.time_end_s,steps=window.steps,step_s=window.integration_step_s)))
        spectrum_measurement(data;expected_model=model)
        if diagnostic!==nothing && hasproperty(transfer.face,:edge_return_supply)
            # Charge one entire smallest normal normalized population per
            # donor bin, well above one subnormal rounding quantum.
            diagnostic["tail_quantization_atoms"]=3length(support.g.energy)*floatmin(Float64)*
                support.volume*Edge.density_unit
        end
        true
    catch err
        err isa Union{ArgumentError,DomainError,DimensionMismatch,KeyError,BoundsError} || rethrow()
        diagnostic===nothing || (diagnostic["reason"]=sprint(showerror,err))
        false
    end
end

# Integrate |CDF1-CDF2| exactly for atoms on the union of the energy nodes.
function spectrum_wasserstein(a,b,field)
    grid=sort!(unique(vcat(a.edges,b.edges)))
    ca=cumsum(a[field]);cb=cumsum(b[field])
    function at(edges,cdf,x)
        i=searchsortedlast(edges,x)
        iszero(i) ? 0. : cdf[i]
    end
    sum((grid[i+1]-grid[i])*abs(at(a.edges,ca,grid[i])-at(b.edges,cb,grid[i])) for i in 1:length(grid)-1)
end

function closed_spectrum_evidence(measurements)
    try
        length(measurements)==3 || throw(ArgumentError("spectral convergence requires three independent grid measurements"))
        first_case=first(measurements)
        all(m->m["geometry_sha256"]==first_case["geometry_sha256"] && m["controls"]==first_case["controls"],measurements) ||
            throw(ArgumentError("geometry or physical controls differ between spectra"))
        spectra=spectrum_measurement.(measurements)
        return (;compare_closed_spectra(spectra)...,geometry_sha256=first_case["geometry_sha256"],controls=first_case["controls"])
    catch err
        err isa Union{KeyError,ArgumentError,DomainError,BoundsError,DimensionMismatch,MethodError} || rethrow()
        return (;numerically_resolved=false,reason=sprint(showerror,err),physical_spectrum_validated=false)
    end
end

function compare_closed_spectra(spectra)
    a,b,c=spectra
    domains=getproperty.(spectra,:domain)
    first_domain=first(domains)
    length(first_domain["anchor_m"])==3 && all(isfinite,first_domain["anchor_m"]) &&
        all(k->isfinite(first_domain[k]) && first_domain[k]>0,("clock_field_T","hybrid_duration_s","perturbation_amplitude")) &&
        !isempty(first_domain["winding_identity"]) && first_domain["perturbation_seed"] isa Integer ||
        throw(ArgumentError("invalid declared section anchor or reference field"))
    first_domain["face"] in ("terminal_magnetic_axis_phi_zero","terminal_plasma_emitting_surface") &&
        all(d->d["face"]==first_domain["face"] && d["anchor_m"]==first_domain["anchor_m"] &&
        all(k->d[k]==first_domain[k],("winding_identity","hybrid_duration_s","perturbation_seed","perturbation_amplitude")) &&
        d["trace_turns"]==first_domain["trace_turns"] && d["trace_turns"]>0 &&
        get(d,"settling_duration_s",0.)==get(first_domain,"settling_duration_s",0.) &&
        isapprox(d["clock_field_T"],first_domain["clock_field_T"];rtol=1e-12) &&
        isapprox(d["horizon_s"],first_domain["horizon_s"];rtol=1e-12),domains) ||
        throw(ArgumentError("three grids do not share a physical section, clock and trace turn count"))
    all(s->isapprox(s.area,a.area;rtol=1e-12) && length(s.point)==3 && all(isfinite,s.point) &&
        s.point[1]>0 && abs(s.point[2])<=64eps(max(norm(s.point),1.)),spectra) ||
        throw(ArgumentError("inconsistent radial face geometry"))
    h=[d["hybrid_cell_diagonal_m"] for d in domains]
    axis_error=[d["axis_quadrature_error_m"] for d in domains]
    gaps=[norm(a.point-b.point),norm(b.point-c.point)]
    tol=64eps(Float64)*max(norm(c.point),1.)
    0<h[3]<h[2]<h[1] && all(isfinite,h) && all(0 .<= axis_error .<= CLOSED_BURN_GRID_RTOL.*h) &&
        all(gaps.<=CLOSED_BURN_GRID_RTOL.*h[2:3].+tol) && gaps[2]<=gaps[1]+tol ||
        throw(ArgumentError("axis-section displacement exceeds the observed refinement or localization budget"))
    spacing=[closed_burn_grid(l).relative_spacing for l in 0:2]
    stream_count=length(first(a.slices))
    stream_count in (3,6) && all(s->all(v->length(v)==stream_count,s.slices),spectra) ||
        throw(ArgumentError("grid measurements use different radial spectrum models"))
    comparisons=map(1:stream_count) do j
        early=[s.slices[1][j] for s in spectra];late=[s.slices[2][j] for s in spectra]
        maxN=maximum(s.N for s in (early...,late...));maxQ=maximum(s.Q for s in (early...,late...))
        scale=last(late).Q>0 ? last(late).Q/last(late).N : maxQ>0 ? maxQ/maxN : last(c.slices[2][j].edges)
        totals=map((:N,:Q)) do field
            y=[s[field] for s in late];windows=abs.([s[field] for s in early].-y)
            e=refinement_evidence(y,spacing;window_errors=windows)
            roundoff=maximum(y)-minimum(y)<=64eps(Float64)*maximum(y)
            uncertainty=field==:N ? :number_uncertainty : :power_uncertainty
            omitted=maximum(get(s,uncertainty,0.) for s in (early...,late...))
            relative_omission=omitted/max(maximum(abs,y),floatmin(Float64))
            ok=e.relative_empirical_band+relative_omission<=CLOSED_BURN_GRID_RTOL &&
                (roundoff || e.status in ("equal_at_recorded_precision","positive_observed_order"))
            (;qualified=ok,within_roundoff=roundoff,relative_bulk_uncertainty=relative_omission,e...)
        end
        shapes=map((:particle,:energy),(:particle_bin_bound_J,:energy_bin_bound_J)) do field,bound
            distance(x,y)=spectrum_wasserstein(x,y,field)/scale
            band(x,y)=distance(x,y)+(x[bound]+y[bound])/scale
            adjacent=[distance(late[1],late[2]),distance(late[2],late[3])]
            refinement=maximum(band(s,last(late)) for s in late)
            temporal=maximum(band(x,y) for (x,y) in zip(early,late))
            (;adjacent_relative_W1=adjacent,refinement_band=refinement,window_band=temporal,
                qualified=adjacent[2]<=adjacent[1]+64eps(Float64) &&
                    max(refinement,temporal)<=CLOSED_BURN_GRID_RTOL)
        end
        (;species=("D","T","electron")[mod1(j,3)],direction=j<=3 ? "outward" : "inward",number_flux=totals[1],energy_flux=totals[2],
            number_shape=shapes[1],energy_shape=shapes[2],fine_mean_energy_J=scale,
            qualified=all(x->x.qualified,totals) && all(x->x.qualified,shapes))
    end
    (;numerically_resolved=all(x->x.qualified,comparisons),comparisons,localization_gap_m=gaps,
        axis_quadrature_error_m=axis_error,source_section=first_domain,physical_spectrum_validated=false,
        scope=first_domain["face"]=="terminal_plasma_emitting_surface" ?
            "area-integrated local perpendicular and parallel D/T/e flux on the emitting surface; frozen Hybrid state, finite windows, bounded bulk transport, bin and tail errors" :
            stream_count==6 ? "separate inward and outward D/T/e energy measures on the sampled axis section and finite windows, with finite-bin and tail uncertainty" :
            "outward-only D/T/e bin moments on the sampled axis section and finite windows; unresolved sub-bin counterflow",
        tolerance=CLOSED_BURN_GRID_RTOL)
end
