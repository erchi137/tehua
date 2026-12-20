function l5_bundle_task_matches(bundle,task_sha)
    key=get(bundle,"task",nothing)
    key===nothing && return task_sha===nothing
    key isa AbstractVector && FusionConceptStage01.concept_task_digest(key)==task_sha
end

function l5_review_task_matches(comparison,config,task_key,observed;screening)
    F=FusionConceptStage01
    task_key isa AbstractVector && F.card_number(observed) && observed>0 || return false
    mission=try
        F.concept_task_from_key(task_key,config)
    catch err
        err isa Union{ArgumentError,InexactError,OverflowError} || rethrow()
        return false
    end
    mission===nothing && return false
    mission.duration_s==get(get(config,"run",Dict()),"duration_s",nothing) &&
        isfinite(mission.step_s) && mission.step_s>0 || return false
    expected=screening ? F.concept_review_task(mission,observed) : mission
    differences=get(comparison,"window_differences",Dict())
    get(differences,"mainline_task_sha256",nothing)==F.concept_task_digest(expected,config)
end

function l5_short_window_eligible(row,config,fingerprint,task_key=nothing;historical=false)
    get(row,"envelope_provenance","")=="explicit_l5_verification" &&
        get(row,"assessment_mode","")=="mainline_finite_window_review" &&
        get(row,"declared_window_matches_review",nothing)===false &&
        isempty(get(row,"reference_wall_warnings",[])) || return false
    hardware=get(config,"l5_verification",Dict())
    windows=get(hardware,"burn_windows",Dict())
    observed=get(row,"reviewed_window_duration_s",nothing)
    screen=get(windows,"screening_duration_s",nothing)
    requested=get(windows,"qualification_duration_s",nothing)
    task=get(get(config,"run",Dict()),"duration_s",nothing)
    all(FusionConceptStage01.card_number,(observed,screen,requested,task)) && 0<screen<requested &&
        isapprox(observed,screen;rtol=1e-12,atol=0) && isapprox(task,requested;rtol=1e-12,atol=0) || return false
    l5_review_task_matches(get(row,"coupled_burn_source_comparison",Dict()),config,task_key,observed;screening=true) &&
        l5_nomination_source_matches(row,config,fingerprint,observed;historical)
end

function l5_breeding_trace(comparison,operation,rates)
    F=FusionConceptStage01
    data=get(comparison,"tritium_origins",nothing)
    if data===nothing
        any(k->haskey(comparison,k),("tritium_origins_sha256","transport_mesh_sha256")) && return false
        operation!==nothing && any(k->haskey(operation,k),("tritium_origins","tritium_partition")) && return false
        return nothing
    end
    trace=try
        F.neutron_origin_columns(data,get(comparison,"transport_mesh_sha256",nothing),length(rates))
    catch e
        e isa ArgumentError || rethrow()
        return false
    end
    get(comparison,"tritium_origins_sha256",nothing)==F.neutron_origin_digest(data) &&
        all(isapprox(c.rate,rates[i];rtol=1e-12,atol=0) for (i,c) in pairs(trace.columns)) || return false
    if operation!==nothing
        get(operation,"tritium_origins",nothing)==data || return false
        part=get(operation,"tritium_partition",nothing)
        part isa AbstractDict || return false
        all(k->F.card_number(get(part,k,nothing)),("nuclear_TBR","blanket_lithium_TBR")) || return false
        for (k,v) in (("uncredited_atoms_s",(part["nuclear_TBR"]-part["blanket_lithium_TBR"])*sum(rates)),
                      ("nuclear_TBR",sum(c.total*c.rate for c in trace.columns)/sum(rates)),
                      ("blanket_lithium_TBR",sum(c.fuel*c.rate for c in trace.columns)/sum(rates)),
                      ("unresolved_events_s",sum(c.unresolved*c.rate for c in trace.columns)))
            F.card_number(get(part,k,nothing)) && isapprox(part[k],v;rtol=1e-12,atol=0) || return false
        end
    end
    trace
end

function l5_timed_columns_match(bins,columns,rates,observed,operation,trace=nothing)
    number=FusionConceptStage01.card_number
    same(x,y)=number(x) && number(y) && isapprox(x,y;rtol=1e-12,atol=0)
    # A reused MC history is one random variable. Group its weights
    # before squaring, including across time and in saved nominations.
    origins=Dict{Int,Any}()
    active=trace!==nothing
    fuel="blanket_lithium_per_birth"
    se="blanket_sampling_error"
    declared(d)=haskey(d,fuel)==haskey(d,se)==active
    for g in bins
        g isa AbstractDict || return false
        basis=get(g,"basis",nothing)
        basis isa AbstractVector && !isempty(basis) || return false
        for b in basis
            b isa AbstractDict && get(b,"seed",nothing) isa Integer &&
                get(b,"histories",0) isa Integer && b["histories"]>=2 &&
                all(k->number(get(b,k,nothing)),("weight","energy_eV","tritons_per_birth","sampling_error",
                    "heat_eV","nuclear_Q_eV","escape_eV","heat_variance_eV2")) &&
                0<b["weight"]<=1 && b["sampling_error"]>=0 && b["heat_variance_eV2"]>=0 || return false
            declared(b) || return false
            if active
                q=get(trace.ids,b["seed"],nothing)
                q!==nothing && q["source_shell"]==get(g,"shell",0) && q["source_group"]==get(g,"group",0) &&
                    q["histories"]==b["histories"] && same(q["source_energy_eV"],b["energy_eV"]) &&
                    same(q["lithium"]+q["other"],b["tritons_per_birth"]) &&
                    same(q["blanket_lithium"],b[fuel]) && same(q["blanket_standard_error"],b[se]) || return false
            end
            origin=(get(g,"shell",0),get(g,"group",0),filter(p->first(p)!="weight",b))
            get!(origins,b["seed"],origin)==origin || return false
        end
        declared(g) || return false
        if active
            same(g[fuel],sum(b["weight"]*b[fuel] for b in basis)) &&
                same(g[se],sqrt(sum((b["weight"]*b[se])^2 for b in basis))) || return false
        end
        allunique(b["seed"] for b in basis) && same(sum(b["weight"] for b in basis),1.) &&
            get(g,"histories",0)==sum(b["histories"] for b in basis) || return false
        for k in ("tritons_per_birth","energy_eV","heat_eV","nuclear_Q_eV","escape_eV")
            same(get(g,k=="energy_eV" ? "source_energy_eV" : k,nothing),sum(b["weight"]*b[k] for b in basis)) || return false
        end
        same(get(g,"sampling_error",nothing),sqrt(sum((b["weight"]*b["sampling_error"])^2 for b in basis))) &&
            same(get(g,"heat_variance_eV2",nothing),sum(b["weight"]^2*b["heat_variance_eV2"] for b in basis)) || return false
    end
    active && keys(trace.ids)!=keys(origins) && return false
    # Saved nominations have the measured comparison only. Rebuild
    # all columns from the timed responses on both paths.
    if operation!==nothing
        operation isa AbstractDict && bins==get(operation,"neutron_time_strata",nothing) &&
            columns==get(operation,"neutron_columns",nothing) || return false
        if active && haskey(operation,"direct_inventory")
            steps=get(operation["direct_inventory"],"rates",nothing)
            steps isa AbstractVector && !isempty(steps) &&
                all(g->get(g,"step",0) in eachindex(steps),bins) || return false
            for (i,z) in pairs(steps)
                z isa AbstractDict && same(get(z,"dt_s",nothing),observed/length(steps)) || return false
                births=sum((g["neutron_count"]*g[fuel] for g in bins if g["step"]==i);init=0.)
                same(get(z,"bred_s",nothing),births/z["dt_s"]) || return false
            end
        end
    end
    length(columns)==length(rates) || return false
    all(g->g isa AbstractDict && get(g,"shell",0) isa Integer && 1<=g["shell"]<=length(rates) &&
        all(k->number(get(g,k,nothing)),("neutron_count","source_energy_eV",
        "heat_eV","nuclear_Q_eV","escape_eV","tritons_per_birth","sampling_error")),bins) || return false
    for (i,column) in enumerate(columns)
        column isa AbstractDict && get(column,"shell",0)==i &&
            same(get(column,"rate_s",nothing),rates[i]) || return false
        group=[bin for bin in bins if bin["shell"]==i]
        count=sum((g["neutron_count"] for g in group);init=0.)
        count>0 && same(column["rate_s"]*observed,count) || return false
        for key in ("source_energy_eV","heat_eV","nuclear_Q_eV","escape_eV","tritons_per_birth")
            target=key=="source_energy_eV" ? "energy_eV" : key
            same(get(column,target,nothing),sum(g["neutron_count"]*g[key] for g in group)/count) || return false
        end
        coefficients=Dict{Int,Float64}()
        for g in group, b in g["basis"]
            seed=b["seed"]
            coefficients[seed]=get(coefficients,seed,0.)+g["neutron_count"]*b["weight"]/count
        end
        declared(column) || return false
        if active
            c=trace.columns[i]
            same(column[fuel],c.fuel) && same(column[se],c.error) &&
                all(same(trace.ids[k]["source_rate_s"],w*rates[i]) for (k,w) in coefficients) &&
                same(column[fuel],sum(g["neutron_count"]*g[fuel] for g in group)/count) &&
                same(column[se],sqrt(sum((w*last(origins[k])[se])^2 for (k,w) in coefficients))) || return false
        end
        same(get(column,"sampling_error",nothing),
            sqrt(sum((w*last(origins[k])["sampling_error"])^2 for (k,w) in coefficients))) &&
            same(get(column,"heat_variance_eV2",nothing),
                sum(w^2*last(origins[k])["heat_variance_eV2"] for (k,w) in coefficients)) &&
            get(column,"histories",0)==sum(last(origins[k])["histories"] for k in keys(coefficients)) || return false
    end
    true
end

# The zero-start shell feed uses piecewise linear valve and beam ramps.
# Clip to the actual observation interval, including partial ramps.
function l5_drive_exposure(drive,a,b)
    valid=FusionConceptStage01.card_number
    knots=[a,b]
    for (key,sign) in (("startup",1),("shutdown",-1))
        haskey(drive,key*"_s")==haskey(drive,key*"_ramp_s") || return NaN
        haskey(drive,key*"_s") || continue
        endpoint=drive[key*"_s"]
        width=drive[key*"_ramp_s"]
        valid(endpoint) && valid(width) && width>0 || return NaN
        for t in (endpoint,endpoint+sign*width)
            a<t<b && push!(knots,t)
        end
    end
    sort!(knots)
    ramp(t,key,sign)=haskey(drive,key*"_s") ?
        clamp(sign*(t-drive[key*"_s"])/drive[key*"_ramp_s"],0.,1.) : 1.
    level(t)=ramp(t,"startup",1)*ramp(t,"shutdown",-1)
    sum((y-x)*(level(x)+level(y))/2 for (x,y) in zip(knots,Iterators.drop(knots,1)))
end

l5_drive_value(x)=FusionConceptStage01.card_number(x) && x>=0
l5_meter_same(x,y)=FusionConceptStage01.card_number(x) && FusionConceptStage01.card_number(y) &&
    isapprox(x,y;rtol=1e-10,atol=0)
l5_drive_same(x,y)=l5_meter_same(x,y) && x>=0 && y>=0
l5_drive_vector(v,n)=v isa AbstractVector && length(v)==n && all(l5_drive_value,v)
l5_drive_schedule(x)=Dict(k=>x[k] for k in ("startup_s","startup_ramp_s","shutdown_s","shutdown_ramp_s") if haskey(x,k))

function l5_isotope_exhaust_matches(steps,differences)
    main=get(get(differences,"neutral_inventory",Dict()),"mainline",Dict())
    if !haskey(main,"steps") && !any(s->haskey(s,"sol_cx_target_atoms") || haskey(s,"sol_cx_other_atoms"),steps)
        return true # Earlier integral-only records have no directional measurement.
    end
    recycling=first(steps)["sol_recycling"]
    l5_drive_value(recycling) && recycling<1 || return false
    for s in steps
        target,other=s["sol_cx_target_atoms"],s["sol_cx_other_atoms"]
        incident,returned=s["sol_incident_atoms"],s["sol_return_atoms"]
        pumped,escape=s["sol_pumped_atoms"],s["sol_escape_atoms"]
        all(v->l5_drive_vector(v,2),(target,other,incident,returned,pumped,escape)) || return false
        captured=get(s,"sol_captured_atoms",nothing)
        if captured!==nothing
            l5_drive_vector(captured,2) && all(captured .<= pumped) &&
                all(l5_drive_same.(captured.+escape,s["sol_uncollected_inlet_atoms"])) || return false
        end
        p=s["particle_ports"]
        l5_drive_same(s["sol_recycling"],recycling) &&
            l5_drive_same(sum(incident),s["target_incident_atoms"]) &&
            l5_drive_same(sum(returned),s["recycled_atoms"]) &&
            l5_drive_same(sum(pumped),s["pumped_atoms"]) && l5_drive_same(pumped[2],s["pumped_tritium_atoms"]) &&
            l5_drive_same(sum(escape),s["cold_escape_atoms"]) && l5_drive_same(escape[2],s["escaped_tritium_atoms"]) ||
            return false
        for i in 1:2
            l5_drive_same(returned[i],recycling*incident[i]) &&
                l5_drive_same(incident[i]+(captured===nothing ? 0. : captured[i]),returned[i]+pumped[i]) &&
                l5_meter_same(-target[i]-other[i],p["cx_neutrals"][i]) &&
                l5_meter_same(-pumped[i]-escape[i],p["neutral_pump"][i]) || return false
        end
    end
    true
end

# A complete common interval can hide a displaced internal boundary even
# when the valve is shut. Bind each sink and both stores to the same
# endpoint quadrature. Integral-only historical data are handled upstream.
function l5_neutral_substeps_match(main,source,projection,dynamic)
    series=main["steps"]
    c=source["contract"]
    seed=last(projection["initial_shell_sources"])
    N=seed["particles"][4]
    ne=N/seed["volume_m3"]
    T=2seed["thermal_J"][4]/(3N*FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C)
    u=13.6/T
    frequency=ne*2.91e-14*u^0.39*exp(-u)/(.232+u)
    if dynamic
        start=first(series)["initial_electrons"]
        l5_drive_same(ne,start["ne_m3"]) && l5_drive_same(T,start["Te_eV"]) || return false
    end
    for label in ("D","T")
        iszero(main[label]["initial_atoms"]) || return false
        m=w=0.
        for step in series
            mode=dynamic ? step["step_method"] : "implicit_trapezoid"
            mode in ("implicit_trapezoid","backward_euler") || return false
            dt=step["end_s"]-step["start_s"]
            a=mode=="implicit_trapezoid" ? dt/2 : 0.
            x=step[label]
            n,b=x["mobile_atoms"],x["wall_atoms"]
            mobile=a*m+(dt-a)*n
            wall=a*w+(dt-a)*b
            l5_drive_same(x["pump"],mobile*c["pump_s_inv"]) &&
                l5_drive_same(x["escape"],mobile*c["escape_s_inv"]) || return false
            # Frozen-rate sources must actually follow the initial
            # Maxwellian, regardless of their self-described scope.
            dynamic || l5_drive_same(x["ionized"],mobile*frequency) || return false
            incoming=mobile*c["wall_s_inv"]
            returned=wall*c["return_s_inv"]
            l5_drive_same(w+incoming,b+returned) || return false
            m,w=n,b
        end
    end
    true
end

# Round-to-nearest, at most n-1 nontrivial additions. A physics
# tolerance alone can hide whole pairs when replaying the same counter.
function l5_pair_sum_matches(recorded,parts)
    all(l5_drive_value,parts) || return false
    T=Rational{BigInt}
    admitted=sum(T,parts)
    l5_drive_same(recorded,Float64(admitted)) || return false
    n=max(count(>(0),parts)-1,0)
    u=n*T(eps(Float64))/2
    u<1 && abs(T(recorded)-admitted)*(1-u)<=u*admitted
end

function l5_neutral_intervals_match(n,steps,history,source,peak)
    main=n["mainline"]
    series=get(main,"steps",nothing)
    windows=get(n,"common_intervals_mainline_minus_l5_atoms",nothing)
    # Original bundles carry only integrals. Never promote a partial
    # resolved trajectory to one of those historical measurements.
    resolved=any(s->haskey(s,"sol_cx_target_atoms") || haskey(s,"sol_cx_other_atoms"),steps)
    series===nothing && windows===nothing && return !resolved
    series isa AbstractVector && windows isa AbstractVector && !isempty(windows) || return false
    i=j=1
    labels=("D","T")
    sinks=("ionized","pump","escape")
    same=l5_drive_same
    t=first(steps)["time_start_s"]
    for segment in windows
        a=segment["mainline_steps"];b=segment["l5_steps"]
        resolved && !(b==1 && same(segment["mainline_admitted_pairs"],segment["l5_admitted_pairs"])) && return false
        all(x->x isa Integer && !(x isa Bool) && x>0,(a,b)) &&
            a<=length(series)-i+1 && b<=length(steps)-j+1 && same(t,segment["start_s"]) || return false
        for k in i:i+a-1
            v=series[k]
            same(t,v["start_s"]) && l5_drive_value(v["end_s"]) && v["end_s"]>t &&
                same(v["admitted_pairs"],peak/2*l5_drive_exposure(source,t,v["end_s"])) || return false
            t=v["end_s"]
            for label in labels
                h=v[label]
                all(key->l5_drive_value(h[key]),(sinks...,"mobile_atoms","wall_atoms")) || return false
                before=k==1 ? main[label]["initial_atoms"] :
                    series[k-1][label]["mobile_atoms"]+series[k-1][label]["wall_atoms"]
                available=before+v["admitted_pairs"]-get(h,"cx_net_ions",0.)
                abs(available-h["mobile_atoms"]-h["wall_atoms"]-sum(h[key] for key in sinks))<=
                    1e-6*max(available,floatmin(Float64)) || return false
            end
        end
        s=view(series,i:i+a-1);z=view(history,j:j+b-1)
        same(t,segment["end_s"]) && same(t,steps[j+b-1]["time_end_s"]) &&
            l5_pair_sum_matches(segment["mainline_admitted_pairs"],[v["admitted_pairs"] for v in s]) &&
            l5_pair_sum_matches(segment["l5_admitted_pairs"],[v[1]["admitted"] for v in z]) || return false
        for (k,label) in enumerate(labels)
            delta=segment[label]
            stock=last(z)[k]["after"]
            if haskey(first(z)[k],"cx_gain")
                swap=sum(v[label]["cx_net_ions"] for v in s)+sum(v[k]["cx_donor"]-v[k]["cx_gain"] for v in z)
                l5_meter_same(delta["cx_net_ions"],swap) &&
                    l5_meter_same(delta["effective_ions"],delta["ionized"]+swap) || return false
            end
            all(key->l5_meter_same(delta[key],sum(v[label][key] for v in s)-sum(v[k][key] for v in z)),sinks) &&
                l5_meter_same(delta["mobile_atoms"],last(s)[label]["mobile_atoms"]-sum(stock[1:2])) &&
                l5_meter_same(delta["wall_atoms"],last(s)[label]["wall_atoms"]-stock[3]) || return false
        end
        i+=a;j+=b
    end
    i==length(series)+1 && j==length(steps)+1 &&
        same(sum(v["admitted_pairs"] for v in series),main["admitted_pairs"]) || return false
    for label in labels
        all(key->same(main[label][key*"_atoms"],sum(r[label][key] for r in series)),sinks) &&
            all(key->same(main[label]["final_"*key],last(series)[label][key]),("mobile_atoms","wall_atoms")) || return false
    end
    true
end

# Read back the two electron-transfer directions, including the cold atom
# promoted to an ion and the fast neutral formed from the donor.
function l5_shell_exchange_matches(main,source,h)
    F=FusionConceptStage01
    same=l5_drive_same
    c=source["contract"]
    previous=nothing
    worst=0.
    for step in main["steps"]
        dt=step["end_s"]-step["start_s"]
        a=step["step_method"]=="implicit_trapezoid" ? dt/2 : 0.
        b=dt-a
        initial(label,k)=previous===nothing ? 0. : previous[label][k]
        energy=step["fast_energy_J"]
        left=previous===nothing ? 0. : previous["fast_energy_J"]["after"]
        same(energy["before"],left) || return false
        work=0.
        for (label,other,mass) in (("D","T",2.014),("T","D",3.016))
            v=step[label]
            all(k->l5_drive_value(v[k]),("cold_atoms","fast_atoms","cx_self","cx_gain","cx_donor")) &&
                same(v["cold_atoms"]+v["fast_atoms"],v["mobile_atoms"]) &&
                same(v["cx_gain"],step[other]["cx_donor"]) &&
                l5_meter_same(v["cx_net_ions"],v["cx_gain"]-v["cx_donor"]) || return false
            p=v["donor_before"];q=v["donor_after"]
            previous===nothing || previous[label]["donor_after"]==p || return false
            self=donor=0.
            for (r,weight,prior) in ((p,a,true),(q,b,false))
                rate=F.Physics.shell_neutral_cx_frequency([r["temperature_K"]],[r["density_m3"]],mass)
                same(rate,r["cx_s_inv"]) || return false
                x=weight*rate*(prior ? initial(label,"cold_atoms") : v["cold_atoms"])
                y=weight*rate*(prior ? initial(other,"cold_atoms") : step[other]["cold_atoms"])
                self+=x;donor+=y
                work+=(x+y)*(1.5F.Types.SI_BOLTZMANN_J_K*r["temperature_K"]-h)
            end
            same(v["cx_self"],self) && same(v["cx_donor"],donor) || return false
            loss(u)=step[u]["ion_s_inv"]+c["pump_s_inv"]+c["escape_s_inv"]+c["wall_s_inv"]
            start=initial(label,"fast_atoms")
            created=start+self+donor
            final=v["fast_atoms"]*(1+b*loss("final_electrons"))+a*start*loss("initial_electrons")
            abs(created-final)<=1e-6*max(created,final,floatmin(Float64)) || return false
        end
        right=energy["after"]
        same(work,energy["from_ions"]) && same(energy["ionization"],
            a*left*step["initial_electrons"]["ion_s_inv"]+b*right*step["final_electrons"]["ion_s_inv"]) &&
            all(k->same(energy[k],(a*left+b*right)*c[k*"_s_inv"]),("pump","escape","wall")) || return false
        spent=sum(energy[k] for k in ("ionization","pump","escape","wall"))
        worst=max(worst,abs(left+work-right-spent)/max(left+work,right+spent,floatmin(Float64)))
        previous=step
    end
    previous!==nothing && worst<1e-6 && 0<=main["maximum_energy_defect"]<1e-6
end

function l5_exchange_step_matches(step,states,drive,h,backend)
    same=l5_drive_same
    cx=[r["cx_s_inv"] for r in states]
    energies=[r["donor_keV"] for r in states]
    ion=states[1]["ion_s_inv"]
    for (i,r) in enumerate(states)
        mass=(2.014,3.016)[i]
        sigma=FusionConceptStage01.hydrogen_resonant_cx_cross_section_m2(energies[i]/mass)
        same(r["cold_keV"],h) && same(r["ion_s_inv"],ion) &&
            same(cx[i],r["donor_m3"]*sigma*sqrt(2energies[i]*backend.Edge.keV_J/(mass*1.66053906660e-27))) &&
            same(r["cx_donor"],states[3-i]["cx_gain"]) || return false
    end
    f=drive["schedule"]
    q(t)=drive["peak_pairs_s"]*prod(haskey(f,k*"_s") ?
        clamp(s*(t-f[k*"_s"])/f[k*"_ramp_s"],0.,1.) : 1. for (k,s) in (("startup",1),("shutdown",-1)))
    a,b=step["time_start_s"],step["time_end_s"]
    knots=[a,b]
    for (k,s) in (("startup",1),("shutdown",-1))
        haskey(f,k*"_s") || continue
        t=f[k*"_s"]
        append!(knots,clamp.([t,t+s*f[k*"_ramp_s"]],a,b))
    end
    sort!(unique!(knots))
    stock=[r["before"] for r in states]
    reference=NamedTuple[]
    pieces=map(2:length(knots)) do j
        l,r=knots[j-1],knots[j]
        z=Base.invokelatest(backend.neutral_isotope_interval,stock,q(l),q(r),r-l,ion,cx,h,energies,drive["contract"];reference)
        stock=getproperty.(z,:state)
        z
    end
    for (i,r) in enumerate(states)
        # Padé roundoff depends on the BLAS implementation. Enforce both
        # contracts independently. Without an internal valve knot the
        # published endpoint also bounds the original Taylor discrepancy.
        all(same.(stock[i],r["after"])) && l5_drive_value(r["err"]) &&
            l5_drive_value(r["defect"]) && r["defect"]<1e-10 &&
            Base.invokelatest(backend.drive_bound,drive["contract"],r["err"]) &&
            all(Base.invokelatest(backend.drive_bound,drive["contract"],p[i].err) for p in pieces) || return false
        if length(pieces)==1
            ref=reference[i]
            visible=maximum(abs(r["after"][j]-ref.state[j])/(j==4 ? ref.escale : ref.scale) for j=1:4)
            visible<=r["err"] || same(r["err"],visible) || return false
        end
        for k in (:ionized,:cx,:cx_self,:cx_gain,:cx_donor,:pump,:escape,:wall_J,:pump_J,:escape_J,:ion_J,:cx_J)
            same(r[string(k)],sum(getproperty(p[i],k) for p in pieces)) || return false
        end
    end
    delta=states[1]["cx_gain"]-states[1]["cx_donor"]
    port=step["particle_ports"]["neutral_cx_transfer"]
    length(port)==6 && all(l5_meter_same.(port,[delta,-delta,0.,0.,-delta,0.]))
end

# The kinetic solve uses frozen rates on each common step. The AST
# trajectory supplies additional rate support, but its discrete stores
# are checked separately using its own integration rule.
function l5_kinetic_support_matches(backend,m,windows,history,drive)
    box=Base.invokelatest(backend.neutral_effective_enclosure,m,windows,history,drive)
    totals=zeros(14)
    inside(x,l,h)=(l<=x || l5_drive_same(x,l)) && (x<=h || l5_drive_same(x,h))
    for (step,obs) in zip(box.steps,history)
        for i in 1:2
            totals[i:2:6].=obs[i]["after"][1:3]
            for (j,key) in enumerate(("ionized","pump","escape","cx_gain"))
                totals[i+4+2j]+=obs[i][key]
            end
        end
        all(inside.(totals,step.lo,step.hi)) || return false
        for i in 1:2
            value=totals[6+i]+totals[12+i]-totals[15-i]
            lo,hi=step.effective[i]
            (lo<=value || l5_meter_same(lo,value)) && (value<=hi || l5_meter_same(hi,value)) || return false
        end
    end
    true
end

function l5_neutral_ledger_matches(row,dt,source,fuel,steps,differences,observed,historical)
    same=l5_drive_same
    gas=fuel["atomic_gas"]
    n=differences["neutral_inventory"]
    m=n["mainline"]
    kinetic=n["l5"]
    species=["D","T"]
    order=gas["isotope_order"]
    history=gas["trajectory"]
    # This contract supplies a D and a T atom per pair. The fourth state
    # component is energy, never an additional particle store.
    peak=dt["external_SOL_neutral_particles_s"]
    drive=fuel["drives"]["atomic_gas"]
    same(peak,fuel["drives"]["declared_external_SOL_neutral_particles_s"]) &&
        same(drive["peak_pairs_s"],peak/2) && same(drive["initial_pairs"],source["initial_pairs"]) &&
        drive["schedule"]==l5_drive_schedule(source) && drive["contract"]==source["contract"] &&
        drive["model"]==gas["model"]==source["model"] &&
        n["passed"]===true && n["same_admission"]===true &&
        kinetic["species"]==order==species && gas["state_units"]==["atoms","atoms","atoms","particle keV"] &&
        length(history)==length(steps) && same(gas["initial_pairs"],source["initial_pairs"]) &&
        all(k->l5_drive_vector(kinetic[k],length(species)),("ionized","pumped","escaped")) &&
        l5_drive_vector(gas["ionized_atoms"],length(species)) || return false
    if haskey(row,"reactor_operation_evidence")
        get(row["reactor_operation_evidence"],"neutral_inventory",nothing)==kinetic || return false
    end
    stock=kinetic["initial"]
    length(stock)==length(species) && all(v->l5_drive_vector(v,4) && all(iszero,v),stock) || return false
    joint=haskey(gas,"cx_net_ions")
    joint==haskey(kinetic,"cx_net_ions")==haskey(n,"mainline_minus_l5_effective_ions") || return false
    joint==haskey(m,"maximum_energy_defect") || return false
    joint && !l5_shell_exchange_matches(m,source,fuel["ion_enthalpy_J_per_pair"]/2) && return false
    swaps=zeros(2)
    fields=("ionized","pump","escape")
    totals=zeros(length(fields),length(species))
    admitted=0.
    enthalpy=cx=wall=0.
    ionization=fuel["electron_ionization_J_per_pair"]
    l5_drive_value(ionization) && ionization>0 || return false
    for (step,states) in zip(steps,history)
        pairs=peak/2*l5_drive_exposure(source,step["time_start_s"],step["time_end_s"])
        ports=step["particle_ports"]["edge_neutral_gas"]
        length(states)==length(species) && states==last(step["shell_observations"])["neutral"] &&
            l5_drive_vector(ports,6) && iszero(ports[3]) && iszero(ports[4]) && iszero(ports[6]) &&
            same(ports[5],2ports[1]+3ports[2]) || return false
        if joint
            module_l5=Base.require(@__MODULE__,:L5Full)
            l5_exchange_step_matches(step,states,drive,fuel["ion_enthalpy_J_per_pair"]/(2module_l5.Edge.keV_J),module_l5) || return false
        elseif any(r->haskey(r,"cx_gain") || haskey(r,"cx_donor"),states) ||
                !all(iszero,step["particle_ports"]["neutral_cx_transfer"])
            return false
        end
        for (i,h) in enumerate(states)
            old=h["before"]
            swap=joint ? h["cx_gain"]-h["cx_donor"] : 0.
            swaps[i]+=swap
            new=h["after"]
            stock[i]==old && l5_drive_vector(old,4) && l5_drive_vector(new,4) &&
                same(h["admitted"],pairs) && same(h["ionized"],ports[i]) &&
                all(k->l5_drive_value(h[k]),fields) &&
                same(sum(old[1:3])+pairs,sum(new[1:3])+sum(h[k] for k in fields)+swap) || return false
            for (j,k) in enumerate(fields)
                totals[j,i]+=h[k]
            end
        end
        # The port book is integrated over the step. Only the window totals
        # are rates. Keep CX signed, and count ionization per atom.
        all(h->all(k->FusionConceptStage01.card_number(h[k]),("ion_J","cx_J","wall_J")),states) || return false
        heat=sum(h["ion_J"] for h in states)
        exchange=sum(h["cx_J"] for h in states)
        boundary=step["boundary_J"]
        ionport=step["particle_ports"]["external_SOL_ionization"]
        l5_drive_vector(ionport,6) && all(iszero,ionport) &&
            same(boundary["edge_neutral_gas"],heat) &&
            l5_meter_same(boundary["neutral_cx_transfer"],-exchange) &&
            l5_meter_same(boundary["external_SOL_ionization"],-(ports[1]+ports[2])*ionization/2) || return false
        enthalpy+=heat
        cx+=exchange
        wall+=sum(h["wall_J"] for h in states)
        stock=[h["after"] for h in states]
        admitted+=pairs
    end
    initial=gas["initial_pairs"]
    remaining=gas["remaining_pairs"]
    # Remainder is a subtraction of two declared quantities. Testing it
    # relative to the full tank can change zero to a positive stock.
    exact=peak/2*l5_drive_exposure(source,0.,observed)
    initial==source["initial_pairs"]==drive["initial_pairs"] && drive["peak_pairs_s"]==peak/2 &&
        gas["admitted_pairs"]==exact || return false
    backend=Base.require(@__MODULE__,:L5Full)
    remaining==Base.invokelatest(backend.valve_remaining_pairs,drive["schedule"],peak/2,initial,0.,observed) ||
        return false
    if joint
        err=maximum(s["err"] for states in history for s in states)
        defect=maximum(s["defect"] for states in history for s in states)
        for i=1:2
            state(k)=sum(obs[i][k] for obs in history)
            moved=sum(obs[i]["cx_gain"]-obs[i]["cx_donor"] for obs in history)
            total=sum(first(history)[i]["before"][1:3])+exact
            left=sum(last(history)[i]["after"][1:3])
            defect=max(defect,abs(total-left-state("ionized")-moved-state("pump")-state("escape"))/
                max(total,floatmin(Float64)))
        end
        same(gas["independent_error"],err) && same(gas["maximum_defect"],defect) &&
            gas["model_contract_numerical_verified"]===true && gas["experimental_calibration_status"]=="unverified" &&
            defect<1e-10 && Base.invokelatest(backend.drive_bound,drive["contract"],err) || return false
    end
    atoms=sum(totals[1,:])
    same(fuel["edge_neutral_gas_particles_s"],atoms/observed) &&
        same(gas["inlet_enthalpy_W"],enthalpy/observed) &&
        l5_meter_same(gas["cx_W"],cx/observed) && same(gas["wall_W"],wall/observed) &&
        l5_meter_same(gas["electron_ionization_W"],-atoms*ionization/(2observed)) || return false
    stock==kinetic["final"] && l5_drive_value(remaining) && admitted<=initial &&
        same(initial,remaining+admitted) && same(initial-remaining,admitted) &&
        same(kinetic["admitted"],admitted) &&
        same(m["admitted_pairs"],admitted) && same(gas["admitted_pairs"],admitted) &&
        gas["admitted_pairs"]<=source["initial_pairs"] && same(m["admitted_pairs"],gas["admitted_pairs"]) || return false
    for (i,label) in enumerate(species)
        all(same(kinetic[k][i],totals[j,i]) for (j,k) in enumerate(("ionized","pumped","escaped"))) &&
            same(gas["ionized_atoms"][i],totals[1,i]) &&
            same(admitted,sum(stock[i][1:3])+sum(totals[:,i])+swaps[i]) || return false
        if joint
            all(l5_meter_same(view["cx_net_ions"][i],swaps[i]) &&
                l5_meter_same(view["effective_ions"][i],totals[1,i]+swaps[i]) for view in (gas,kinetic)) &&
                l5_meter_same(m[label]["cx_net_ions"],sum(v[label]["cx_net_ions"] for v in m["steps"])) &&
                l5_meter_same(m[label]["effective_ions"],m[label]["ionized_atoms"]+m[label]["cx_net_ions"]) &&
                l5_meter_same(n["mainline_minus_l5_effective_ions"][i],m[label]["effective_ions"]-kinetic["effective_ions"][i]) || return false
        end
        # Close the two inventories independently because their ionization rates differ.
        main=m[label]
        sinks=("ionized_atoms","pump_atoms","escape_atoms","final_wall_atoms","final_mobile_atoms")
        all(k->l5_drive_value(main[k]),sinks) && l5_drive_value(main["initial_atoms"]) || return false
        available=main["initial_atoms"]+admitted-get(main,"cx_net_ions",0.)
        abs(available-sum(main[k] for k in sinks))/max(available,floatmin(Float64))<1e-6 || return false
    end
    l5_neutral_intervals_match(n,steps,history,source,peak) || return false
    if joint
        max(m["admitted_pairs"],kinetic["admitted"])<=initial &&
            l5_pair_sum_matches(m["admitted_pairs"],[s["admitted_pairs"] for s in m["steps"]]) &&
            l5_pair_sum_matches(kinetic["admitted"],[s[1]["admitted"] for s in history]) || return false
    end
    required=haskey(fuel,"inlet_D_fraction")
    dynamic=any(s->any(k->haskey(s,k),("initial_electrons","final_electrons","step_method")),get(m,"steps",[]))
    if haskey(m,"steps") || required || haskey(n,"exposure_difference_atoms")
        projection=row["coupled_burn_source_comparison"]["forward_initial_state_projection"]
        l5_neutral_substeps_match(m,source,projection,dynamic) || return false
        dynamic || return !required && !haskey(n,"exposure_difference_atoms")
        backend=Base.require(@__MODULE__,:L5Full)
        windows=n["common_intervals_mainline_minus_l5_atoms"]
        joint && !l5_kinetic_support_matches(backend,m,windows,history,drive) && return false
        if !historical || haskey(n,"transfer_support")
            bounds=Base.invokelatest(backend.neutral_support_audit,m,windows,history,drive,projection)
            bounds.within_support && Base.invokelatest(backend.Receipts.portable_mhd,bounds)==n["transfer_support"] ||
                return false
        end
        check=Base.invokelatest(backend.neutral_exposure_terms,m,windows,history,projection)
        required || haskey(n,"exposure_difference_atoms") || return dynamic
        n["exposure_difference_atoms"]==check || return false
    end
    true
end

function l5_beam_ports_match(step,count,flight,ionization)
    ports=step["particle_ports"]["beam_particles_in"]
    boundary=step["boundary_J"]
    l5_drive_vector(ports,6) && all(l5_drive_same.(ports,[count,0.,0.,0.,2count,0.])) &&
        l5_meter_same(boundary["beam_ionization"],-count*ionization/2) &&
        l5_meter_same(boundary["beam_shine_through"],-flight.transmitted) &&
        l5_meter_same(boundary["beam_flight_storage"],flight.initial-flight.final)
end

# Verify the prescribed spatial deposition before applying the time envelope.
function l5_rf_meter_matches(config,fuel,steps,edges,backend)
    F=FusionConceptStage01
    same=l5_drive_same
    g=config["geometry"]
    geometry=F.benchmark_shell_geometry(g,edges)
    core=geometry.centers/get(g,"closed_radius_m",last(edges)) .< 1
    declared=fuel["drives"]["rf_ports"]
    names=filter(k->haskey(config,k),["rf","end_rf"])
    length(declared)==length(names) || return false
    ports=map(names,declared) do key,p
        rf=config[key]
        mask=key=="end_rf" ? .!core : haskey(config,"end_rf") ? core : trues(length(core))
        power=F.shell_rf_power_density(geometry,rf,mask,g).*geometry.volumes_m3
        schedule=if haskey(rf,"cycle_duty")
            Dict("cycle_edges_s"=>F.shell_fixed_cycle(config)["phase_edges_s"])
        elseif haskey(rf,"sin2_period_s")
            Dict("sin2_period_s"=>rf["sin2_period_s"])
        else
            l5_drive_schedule(rf)
        end
        p["key"]==key && p["schedule"]==schedule &&
            same(p["bypass"],get(rf,"outside_core_fraction",0.)) &&
            same(p["ion_fraction"],get(rf,"ion_power_fraction",0.)) &&
            l5_drive_vector(p["incident_shell_W"],length(core)) && all(same.(p["incident_shell_W"],power)) ||
            throw(ArgumentError("RF drive declaration differs"))
        (;key,incident_shell_W=power,schedule,bypass=p["bypass"],ion_fraction=p["ion_fraction"])
    end
    drives=fuel["drives"]
    inputs=String["cold_fuel_in","beam_particles_in","neutral_beam"]
    haskey(config["dt_fuel"],"external_SOL_neutral_particles_s") && push!(inputs,"external_SOL_neutral_in")
    append!(inputs,names.*"_heating")
    drives["plasma_input_ports"]==sort!(inputs) &&
        drives["current_drive_declared"]===haskey(config,"current_drive") &&
        same(drives["task_duration_s"],config["run"]["duration_s"]) || return false
    peak(p)=sum(p.incident_shell_W)*(1-p.bypass)
    same(drives["ion_W"],sum(peak(p)*p.ion_fraction for p in ports;init=0.)) &&
        same(drives["electron_W"],sum(peak(p)*(1-p.ion_fraction) for p in ports;init=0.)) || return false
    duration=last(steps)["time_end_s"]-first(steps)["time_start_s"]
    totals=zeros(4)
    for step in steps
        a,b=step["time_start_s"],step["time_end_s"]
        expected=backend.rf_step((;rf_ports=ports),a,b)
        rows=get(step,"rf_inputs",[])
        length(rows)==length(ports) || return false
        for (r,p) in zip(rows,expected.ports)
            r["key"]==p.key && all(same(r[String(k)],getproperty(p,k)) for k in
                (:incident_J,:bypass_J,:ion_J,:electron_J)) || return false
        end
        totals[1]+=expected.ion
        totals[2]+=expected.electron
        totals[3]+=sum(p.incident_J for p in expected.ports;init=0.)
        totals[4]+=sum(p.bypass_J for p in expected.ports;init=0.)
        heat=step["heat"]
        same(heat["ion_J"],expected.ion) && same(heat["electron_J"],expected.electron) || return false
        for (i,x) in enumerate(step["shell_observations"])
            energy=sum(p.incident_shell_W[i]*(1-p.bypass)*backend.rf_exposure(p.schedule,a,b)
                for p in ports;init=0.)
            same(x["rf_J"],energy) || return false
        end
    end
    keys_W=("measured_auxiliary_ion_W","measured_auxiliary_electron_W","RF_incident_W","RF_bypass_W")
    all(same(fuel[k]*duration,v) for (k,v) in zip(keys_W,totals) if !isempty(ports) || haskey(fuel,k))
end

function l5_return_meter_matches(config,fuel,steps,observed,backend,historical)
    mode=get(get(config,"target",Dict()),"parallel_circuit","resistive_return")
    ledger=fuel["atomic_beam"]
    has_meter=haskey(ledger,"resistive_meter")
    has_steps=any(haskey(x,"resistive_return") for s in steps for x in s["shell_observations"])
    mode=="open_circuit" && return !has_steps && !has_meter
    mode=="resistive_return" || return false
    historical && !has_steps && !has_meter && return true
    has_steps && has_meter && fuel["drives"]["parallel_circuit"]==mode || return false
    rows=map(steps) do s
        shells=map(s["shell_observations"]) do x
            q=x["resistive_return"]
            (;shell=x["shell"],volume_m3=x["volume_m3"],resistive_return=(;
                dt_s=q["dt_s"],electron_density_m3=q["electron_density_m3"],electron_eV=q["electron_eV"],
                ion_eV=q["ion_eV"],current_density_A_m2=q["current_density_A_m2"],work_J=q["work_J"]))
        end
        (;time_start_s=s["time_start_s"],time_end_s=s["time_end_s"],shell_observations=shells,
            heat=(;return_J=s["heat"]["return_J"]))
    end
    work=fuel["L5_return_current_work_W"]*observed
    # This burn window has a single transport object. Do not equate the
    # signed current between the screening and qualification solutions.
    current=first(first(rows).shell_observations).resistive_return.current_density_A_m2
    all(x.resistive_return.current_density_A_m2==current for r in rows for x in r.shell_observations) ||
        return false
    rounded=sum(eps(sum(1.5x.resistive_return.electron_density_m3*x.resistive_return.electron_eV*
        FusionConceptStage01.BENCHMARK_EV*x.volume_m3 for x in r.shell_observations))/2 for r in rows)
    l5_drive_same(fuel["return_work_resolution_W"]*observed,rounded) &&
        fuel["return_work_status"]==backend.return_work_status(work,rounded,haskey(config,"current_drive")) ||
        return false
    expected=backend.ray_resistive_meter(rows,work)
    q=ledger["resistive_meter"]
    q["shell_steps"]===expected["shell_steps"] && q["scope"]==expected["scope"] &&
        l5_drive_same(q["resistive_work_J"],expected["resistive_work_J"]) || return false
    z="Z1_variable_log_work_J"
    expected[z]=="outside_domain" ? q[z]==expected[z] : l5_drive_same(q[z],expected[z])
end

# The installed static refrigerator is a reference, not the variable
# temperature work spent by the dynamic service history.
function l5_cold_boundary_matches(config,service)
    F=FusionConceptStage01
    g=config["geometry"]
    m=get(g,"magnet_engineering",nothing)
    if m===nothing || !haskey(m,"superconducting_fraction")
        return !haskey(service,"cold_boundary")
    end
    c=service["cold_boundary"]
    fixed=config["l5_verification"]["power_services"]
    same=l5_drive_same
    coils=F.shell_winding_pack_coils(g,F.shell_curve_coils(g))
    paths=get(m,"series_winding_circuits",[[i] for i in eachindex(coils)])
    sort(reduce(vcat,paths))==collect(eachindex(coils)) || return false
    currents=[abs(x.current_A)/m["turns_per_winding"] for x in coils]
    all(all(same(currents[i],currents[first(p)]) for i in p) for p in paths) || return false
    T=m["operating_temperature_K"]
    sink=m["heat_sink_temperature_K"]
    lead=2sum(currents[first(p)] for p in paths)*sqrt(2.44e-8*(sink^2-T^2))
    area=sum(coils) do coil
        v=coil.vertices_m
        2π*coil.radius_m*sum(sqrt.(vec(sum(abs2,v[:,[2:size(v,2);1]]-v;dims=1))))
    end
    static=m["static_leak_W_m2"]*area
    ratio=(sink/T-1)/m["refrigerator_fraction_of_carnot"]
    all(same(c[k],service[k]) && (!haskey(fixed,k) || same(service[k],fixed[k])) for k in
        ("cold_temperature_K","ambient_temperature_K","cryogenic_second_law_efficiency","cold_static_heat_W")) ||
        return false
    plant=(c["ambient_temperature_K"]/c["cold_temperature_K"]-1)/c["cryogenic_second_law_efficiency"]
    same(c["lead_W"],lead) && same(c["lead_electric_W"],lead) && same(service["lead_electric_W"],lead) &&
        same(T,service["lead_cold_K"]) && same(sink,service["lead_warm_K"]) &&
        same(c["static_W"],static) && same(c["cold_static_W"],lead+static) &&
        same(c["refrigeration_ratio"],ratio) && same(c["mainline_refrigeration_W"],(lead+static)*ratio) &&
        same(c["plant_refrigeration_W"],c["cold_static_heat_W"]*plant) &&
        l5_meter_same(c["cold_difference_W"],c["cold_static_heat_W"]-c["cold_static_W"])
end

function l5_burn_meter_matches(energy,steps,route)
    book=energy["signed_contributions_J"]
    observed=last(steps)["time_end_s"]-first(steps)["time_start_s"]
    observed>0 || return false
    raw=Set{String}(k for s in steps for k in keys(s["boundary_J"]))
    internal=Set(["escaping_neutrons","auxiliary_heating","nuclear_release_and_transmutation"])
    recovered=route["thermal_transfers_W"]
    transfers=("quasineutral_fuel","edge_neutral_gas")
    if any(s->any(k->!iszero(get(s["boundary_J"],k,0.)),transfers),steps)
        union!(internal,transfers)
    end
    for (name,watts) in recovered
        name in raw && !(name in internal) && l5_drive_value(watts) &&
            l5_meter_same(-watts*observed,sum(s["boundary_J"][name] for s in steps)) || return false
        push!(internal,name)
    end
    dec=route["alpha_direct_input_W"]
    if dec>0
        !haskey(recovered,"fast_alpha_wall") &&
            l5_drive_same(dec*observed,-sum(s["boundary_J"]["fast_alpha_wall"] for s in steps)) || return false
        push!(internal,"fast_alpha_wall")
    end
    actual=Set(k[6:end] for k in keys(book) if startswith(k,"burn/"))
    actual==setdiff(raw,internal) && !any(k->haskey(book,"plant/"*k),raw) || return false
    for (key,value) in book
        startswith(key,"burn/") || continue
        name=key[6:end]
        vals=[s["boundary_J"][name] for s in steps]
        # The kinetic ledger accumulates powers before converting to J.
        # A returned packet can have zero net change after two large terms.
        all(FusionConceptStage01.card_number,vals) && FusionConceptStage01.card_number(value) || return false
        scale=sum(abs,vals)
        residual=abs(value-sum(vals))
        isfinite(scale) && residual<=(length(vals)+4)*eps(Float64)*scale || return false
    end
    true
end

function l5_ray_service_matches(op,fuel,steps,observed,config,backend,historical,energy)
    service=op["plant_services"]
    eta=config["l5_verification"]["power_services"]["wall_plug_efficiency"]
    same=l5_drive_same
    same(service["wall_plug_efficiency"],eta) && service["atomic_beam"]==fuel["atomic_beam"] || return false
    book=haskey(op,"thermal_cycle") ? op["thermal_cycle"] : op["thermal_window"]
    phases=book["phases"]
    historical && all(!haskey(r,"service_steps") for r in phases) && return true
    inventory=op["electric_inventory"]
    backend.check_phase_inventory(phases,inventory,0.,observed)
    same(service["start_s"],0.) && same(service["end_s"],observed) || return false
    data=config["l5_verification"]
    fixed=data["power_services"]
    required=Dict("current_leads"=>get(service,"lead_electric_W",0.),
        "winding_ohmic"=>get(fixed,"winding_ohmic_W",0.))
    if haskey(fixed,"fixed_services_W")
        required["fixed_services"]=fixed["fixed_services_W"]
    else
        for (k,f) in (("plant_utilities","utilities_W"),("vacuum","vacuum_W"),
                ("tritium_processing","tritium_processing_W"))
            required[k]=fixed[f]
        end
    end
    pump=service["pump"]
    same(pump["pump_efficiency"],fixed["pump_efficiency"]) &&
        same(pump["measured_electric_W"]*observed,inventory["loads_J"]["coolant_pumping"]) || return false
    for k in ("grid_import_J","grid_export_J")
        same(sum(p[k] for p in phases),inventory[k]) || return false
    end
    changes=inventory["store_changes_J"]
    magnetic=get(op,"magnetic",Dict())
    first_J=energy["initial_stored_energy_J"]
    last_J=energy["final_stored_energy_J"]
    same(backend.reactor_kinetic_storage(last(steps)["inventory"]),last_J) || return false
    physical=Dict("plasma"=>last_J-first_J)
    if get(magnetic,"covers_window",false)===true
        field=magnetic["stored_J"]
        same(magnetic["end_s"],observed) || return false
        physical["field"]=last(field)-first(field)
    end
    stationary=op["stationary_electric_diagnostic"]["store_changes_J"]
    keys(physical)==keys(stationary) && all(l5_meter_same(stationary[k],v) for (k,v) in physical) ||
        return false
    physical["warm_plant"]=book["storage_change_J"]
    services=backend.service_interval_changes(phases).changes
    keys(services)==keys(book["service_changes_J"]) && isempty(intersect(keys(physical),keys(services))) ||
        return false
    merge!(physical,services)
    keys(changes)==keys(physical) && all(l5_meter_same(changes[k],v) for (k,v) in physical) || return false
    all(FusionConceptStage01.card_number,values(changes)) || return false
    deficit=sum(v->max(0.,-v),values(changes))
    same(inventory["minimum_recharge_J"],deficit) && l5_meter_same(inventory["ideal_restored_net_J"],
        inventory["finite_net_J"]-deficit) || return false
    clocks=backend.reactor_cycle_requests(config)
    cut=get(get(data,"steady_overlap",Dict()),"preheat_end_s",nothing)
    if haskey(op,"thermal_cycle")
        !isempty(clocks) && all(==(first(clocks)),clocks) && cut===nothing || return false
        grid=FusionConceptStage01.Accounting.cycle_sample_grid(first(clocks),[0.;[p["end_s"] for p in phases]])
        length(phases)==4grid.count && all(p["phase"]==grid.names[mod1(i,4)] && p["cycle"]===cld(i,4)
            for (i,p) in enumerate(phases)) || return false
    else
        names=cut===nothing ? ["window"] : ["preheat","observation"]
        [p["phase"] for p in phases]==names && all(p["cycle"]===1 for p in phases) &&
            (cut===nothing || same(first(phases)["end_s"],cut)) || return false
    end
    expected=backend.beam_power_allowance((;fuel_input=fuel);unrestricted_absorption=true)
    if expected!==nothing
        op["beam_power_allowance_W"]==backend.Receipts.portable_mhd(expected) || return false
        adverse=inventory["finite_net_J"]/observed-expected.electric_W-expected.capture_W
        l5_meter_same(service["beam_only_adverse_net_W"],adverse) || return false
    end
    ambient=fixed["ambient_temperature_K"]
    efficiency=fixed["cryogenic_second_law_efficiency"]
    same(ambient,service["ambient_temperature_K"]) && same(efficiency,service["cryogenic_second_law_efficiency"]) ||
        return false
    same(pump["internal_work_W"]+pump["external_work_W"],pump["measured_electric_W"]*pump["pump_efficiency"]) ||
        return false
    required["coolant_pumping"]=pump["measured_electric_W"]
    all(l5_meter_same(v,changes[k]) for (k,v) in book["service_changes_J"]) &&
        l5_meter_same(book["storage_change_J"],changes["warm_plant"]) || return false
    cursor=0
    prior=nothing
    for phase in phases
        backend.check_service_meters(phase,prior)
        prior=phase["services"]
        data=phase["service_steps"]
        !isempty(data) && same(first(data)["start_s"],phase["start_s"]) &&
            same(last(data)["end_s"],phase["end_s"]) || return false
        gross=draw=buys=sales=0.
        for row in data
            cursor+=1
            s=steps[cursor]
            a,b=s["time_start_s"],s["time_end_s"]
            row["phase"]==phase["phase"] && row["cycle"]===phase["cycle"] &&
                same(row["start_s"],a) && same(row["end_s"],b) && same(row["dt_s"],b-a) || return false
            loads=row["loads_J"]
            keys(loads)==keys(phase["loads_J"]) && all(l5_drive_value,values(loads)) &&
                l5_drive_value(row["gross_J"]) || return false
            all(same(get(loads,k,0.),v*row["dt_s"]) for (k,v) in required) &&
                same(loads["cryogenic_refrigeration"],row["services"]["refrigeration_electric_J"]) || return false
            state=row["services"]
            initial=state["initial_state"]["cold"]
            same(state["ambient_K"],ambient) || return false
            mean_K=backend.Plant.cold_enthalpy_step(initial,state["inputs_J"]["cold"]-state["outputs_J"]["cold"],
                state["heat_capacity_J_K_or_inertia_kg_m2"]["cold"],get(state,"cold_slope_J_K2",0.),
                get(state,"cold_reference_K",initial),ambient).mean_K
            same(state["outputs_J"]["cold"]*(ambient/mean_K-1)/efficiency,
                loads["cryogenic_refrigeration"]) || return false
            heat=s["boundary_J"]
            same(heat["auxiliary_heating"],eta*loads["auxiliary_wall_plug"]) &&
                same(heat["quasineutral_fuel"]+heat["edge_neutral_gas"],
                    service["fuel_feed_heater_efficiency"]*get(loads,"fuel_feed_heating",0.)) || return false
            net=row["gross_J"]-sum(values(loads))
            buys+=max(0,-net)
            sales+=max(0,net)
            gross+=row["gross_J"]
            draw+=sum(values(loads))
        end
        l5_meter_same(phase["net_J"],gross-draw) &&
            same(gross,phase["gross_J"]) && same(draw,sum(values(phase["loads_J"]))) &&
            same(buys,phase["grid_import_J"]) && same(sales,phase["grid_export_J"]) &&
            all(same(sum(r["loads_J"][k] for r in data),v) for (k,v) in phase["loads_J"]) || return false
    end
    cursor==length(steps)
end

function l5_ray_ledger_matches(config,fuel,steps,observed,backend,historical)
    same=l5_drive_same
    beam,g,run=config["beam"],config["geometry"],config["run"]
    radius,n=g["radius_m"],run["shells"]
    edges=Float64.(get(run,"shell_edges_m",range(0.,radius;length=n+1)))
    length(edges)==n+1 && first(edges)==0 && last(edges)==radius && all(>(0),diff(edges)) || return false
    compiled=FusionConceptStage01.compile_beam_rays(beam,edges,g["length_m"])
    power=beam["injected_power_W"]
    efficiency=config["l5_verification"]["power_services"]["wall_plug_efficiency"]
    ionization=fuel["electron_ionization_J_per_pair"]
    l5_drive_value(power) && l5_drive_value(efficiency) && 0<efficiency<=1 &&
        l5_drive_value(ionization) && ionization>0 || return false
    # Reuse the production flight integrator with the declared geometry and
    # pulse. The three saved views can agree even after a spatial transfer.
    declared=fuel["drives"]["atomic_beam"]
    profile=declared["incident_shell_W"]
    declared["rays"]==backend.Receipts.portable_mhd(compiled.rays) &&
        declared["footprint"]==backend.Receipts.portable_mhd(compiled.footprint) &&
        l5_return_meter_matches(config,fuel,steps,observed,backend,historical) || return false
    schedule=l5_drive_schedule(beam)
    declared["contract"]==compiled.contract && declared["schedule"]==schedule &&
        same(declared["wall_plug_efficiency"],efficiency) &&
        same(declared["bypass"],beam["shine_through"]) &&
        same(declared["energy_J"],beam["energy_eV"]*FusionConceptStage01.BENCHMARK_EV) &&
        l5_drive_vector(profile,n) && same(sum(profile),power) &&
        all(same.(profile,power.*compiled.footprint./sum(compiled.footprint))) || return false
    l5_rf_meter_matches(config,fuel,steps,edges,backend) || return false
    drive=merge(compiled,(;incident_shell_W=profile,schedule,wall_plug_efficiency=efficiency))
    ledger=fuel["atomic_beam"]
    joint=ledger["joint_chord_capture"]
    matrix=joint["step_shell_capture_J"]
    clock=joint["time_windows_s"]
    contract=beam["ray_contract"]
    carried=ledger["initial_inflight_J"]
    length(matrix)==length(clock)==length(steps) && !isempty(compiled.rays) &&
        same(beam["deuterium_particle_fraction"],1.) && same(carried,contract["initial_inflight_J"]) &&
        iszero(carried) || return false
    incident=absorbed=transmitted=particles=0.
    flights=NamedTuple[]
    windows=NamedTuple[]
    for (step,cap,window) in zip(steps,matrix,clock)
        shells=step["shell_observations"]
        all(!haskey(x,"flight") for x in shells[1:end-1]) &&
            all(!haskey(x,"beam_incident_J") && !haskey(x,"beam_escape_J") for x in shells) || return false
        transfer=last(shells)["flight"]
        segments=transfer["captures"]
        a,b=step["time_start_s"],step["time_end_s"]
        length(window)==2 && same(window[1],a) && same(window[2],b) &&
            length(shells)==length(cap)==length(segments)==n && same(transfer["initial"],carried) || return false
        flight=backend.ray_step(drive,a,b)
        push!(flights,flight)
        push!(windows,(;time_start_s=a,time_end_s=b))
        injected=flight.incident
        rf=sum(r["incident_J"] for r in step["rf_inputs"];init=0.)
        same(step["boundary_J"]["auxiliary_heating"],rf+injected+step["heat"]["return_J"]) || return false
        all(k->same(transfer[String(k)],getproperty(flight,k)),(:initial,:final,:incident,:transmitted,:total)) || return false
        step_count=0.
        for (shell,captured,paths,expected) in zip(shells,cap,segments,flight.captures)
            energy_J=count=0.
            paths isa AbstractVector && length(paths)==length(expected) && shell["packets"]==paths || return false
            for (ray,q) in zip(paths,expected)
                e=ray["energy_J"]
                val=ray["captured_J"]
                same(val,q.captured_J) && same(e,q.energy_J) && same(ray["nearest_s"],q.nearest_s) &&
                    same(ray["arrival_s"],q.arrival_s) && FusionConceptStage01.card_number(ray["pitch"]) &&
                    ray["pitch"]==q.pitch || return false
                energy_J+=val
                count+=val/e
            end
            same(captured,energy_J) && same(shell["beam_D"],count) || return false
            step_count+=count
        end
        # Subtract the metered endpoints after checking both against the
        # replay. A nearly stationary inventory can lose significant digits.
        metered=(;initial=transfer["initial"],final=transfer["final"],transmitted=transfer["transmitted"])
        l5_beam_ports_match(step,step_count,metered,ionization) || return false
        particles+=step_count
        loss=transfer["transmitted"]
        left=transfer["final"]
        total=sum(cap)
        l5_drive_value(loss) && l5_drive_value(left) && same(total,transfer["total"]) &&
            same(carried+injected,total+loss+left) || return false
        incident+=injected
        absorbed+=total
        transmitted+=loss
        carried=left
    end
    # Verify the signed time and radial projections as well as the total.
    work=fuel["L5_return_current_work_W"]*observed
    abs(work)<=contract["return_work_bound_J"] && ledger["return_work_bounded"]===true || return false
    envelope=backend.ray_supply_envelope(drive,flights,first(windows).time_start_s,
        last(windows).time_end_s,observed,work)
    function matches(x,y)
        y isa AbstractDict && return x isa AbstractDict && keys(x)==keys(y) && all(matches(x[k],v) for (k,v) in y)
        y isa AbstractString && return x==y
        same(x,y)
    end
    matches(ledger["power_envelope"],envelope) &&
        ledger["experimental_calibration_status"]==fuel["experimental_calibration_status"]=="unverified" &&
        ledger["model_contract_numerical_verified"]===true || return false
    recorded=[last(s["shell_observations"])["flight"] for s in steps]
    all(same(q["err"],p.err) && same(q["defect"],p.defect) for (q,p) in zip(recorded,flights)) &&
        same(ledger["maximum_defect"],maximum(p.defect for p in flights)) &&
        same(ledger["independent_error"],maximum(p.err for p in flights)) &&
        backend.drive_bound(contract,ledger["independent_error"]) || return false
    expected_joint=backend.ray_joint_evidence(drive,windows,flights)
    joint["status"]==expected_joint["status"] &&
        joint["shared_opacity_source"]==expected_joint["shared_opacity_source"] &&
        same(joint["relative_chord_depth_error"],expected_joint["relative_chord_depth_error"]) || return false
    for key in ("whole_window","early_minus_late","inner_minus_outer")
        haskey(joint,key)==haskey(expected_joint,key) || return false
        haskey(expected_joint,key) || continue
        actual,ref=joint[key],expected_joint[key]
        actual["weights"]==ref["weights"] && actual["within_interval"]===ref["within_interval"] &&
            all(k->l5_meter_same(actual[k],ref[k]),("lower_J","upper_J","numerical_allowance_J","observed_J")) || return false
    end
    same(carried,ledger["final_inflight_J"]) && same(incident+ledger["initial_inflight_J"],absorbed+transmitted+carried) &&
        l5_meter_same(ledger["electron_ionization_W"],-particles*ionization/(2observed)) &&
        same(ledger["wall_plug_W"],incident/observed/efficiency) &&
        all(l5_drive_value(ledger[k]) && same(ledger[k]*observed,v) for (k,v) in
            (("incident_W",incident),("captured_kinetic_W",absorbed),("shine_through_W",transmitted),("captured_D_s",particles)))
end

# A closed external inlet does not close the recycling or charge-exchange
# channels. Inspect just its compiled boundary and the associated step books.
# Reconstruct the physical inlet from the declared shell geometry, including
# independent open/closed partitions and the displaced impurity charge.
function l5_cold_source_matches(config,fuel,steps,projection)
    F=FusionConceptStage01
    same=l5_drive_same
    dt=config["dt_fuel"]
    g=config["geometry"]
    run=config["run"]
    radius=g["radius_m"]
    n=run["shells"]
    edges=Float64.(get(run,"shell_edges_m",range(0.,radius;length=n+1)))
    geometry=F.benchmark_shell_geometry(g,edges)
    volumes=geometry.volumes_m3
    # The kinetic geometry is separately projected. It need not have the
    # same volume as the declared AST cells that distribute the cold feed.
    actual=projection["actual_shell_volumes_m3"]
    length(volumes)==length(actual)==n && all(>(0),actual) || return false
    for (cols,total,expected) in (("initial_shell_sources","shell_volume_m3",volumes),
            ("mapped_shell_sources","burn_volume_m3",actual))
        length(projection[cols])==n && same(sum(expected),projection[total]) &&
            all(same(x["volume_m3"],v) for (x,v) in zip(projection[cols],expected)) || return false
    end
    x=geometry.centers/get(g,"closed_radius_m",radius)
    rate=fill(dt["particles_per_species_s"]/sum(volumes),n)
    if haskey(config,"plant")
        bulk=config["transport"]["bulk"]
        opened=bulk=="gas_dynamic" ? trues(n) : bulk=="open_shell_gas_dynamic" ? x.>=1 : falses(n)
        if any(opened)
            rate[opened].=dt["open_particles_per_species_s"]/sum(volumes[opened])
        end
        closed=.!opened
        if any(closed)
            a=get(dt,"annular_closed_fueling",nothing)
            shape=a===nothing ? ones(n) : 1 .+ a["relative_peak"].*
                exp.(-((x.-a["center_fraction"])./a["width_fraction"]).^2)
            rate[closed].=dt["particles_per_species_s"].*shape[closed]./sum(volumes[closed].*shape[closed])
        end
    end
    sol=get(config,"sol_two_zone",Dict())
    trace=get(config,"impurity_lines",Dict())
    fraction=get(sol,"impurity_fraction",0.)
    shift=get(sol,"mean_charge",0.)*fraction*get(sol,"core_penetration",0.)+
        get(trace,"mean_charge",0.)*get(trace,"electron_fraction",0.)
    same(shift,fuel["prescribed_impurity_charge_fraction"]) &&
        same(fraction,fuel["drives"]["sol_impurity_fraction"]) &&
        same(5*F.BENCHMARK_KB*dt["inlet_temperature_K"],fuel["ion_enthalpy_J_per_pair"]) &&
        same(2*13.5984*F.BENCHMARK_EV,fuel["electron_ionization_J_per_pair"]) &&
        length(fuel["shell_pair_rates_s"])==n &&
        all(same.(fuel["shell_pair_rates_s"],volumes.*rate.*(1-shift))) &&
        all(length(s["shell_observations"])==n && all(h["shell"]==i && same(h["volume_m3"],actual[i])
            for (i,h) in enumerate(s["shell_observations"])) for s in steps)
end

function l5_inlet_matches(dt,fuel,steps,differences)
    if haskey(dt,"cold_inlet_deuterium_fraction") || haskey(fuel,"inlet_D_fraction") ||
            any(s->any(h->haskey(h,"cold_D_atoms") || haskey(h,"cold_T_atoms"),get(s,"shell_observations",[])),steps)
        x=get(dt,"cold_inlet_deuterium_fraction",0.5)
        l5_drive_same(x,fuel["inlet_D_fraction"]) && x<=1 || return false
        r=fuel["pairs_s"]
        enthalpy=r*fuel["ion_enthalpy_J_per_pair"]
        ionization=-r*fuel["electron_ionization_J_per_pair"]
        l5_meter_same(fuel["measured_electron_ionization_W"],ionization) &&
            l5_drive_same(fuel["measured_inlet_enthalpy_W"],enthalpy) || return false
        rates=fuel["shell_pair_rates_s"]
        l5_drive_same(sum(rates),r) && l5_drive_same(fuel["measured_D_s"],2x*r) &&
            l5_drive_same(fuel["measured_T_s"],2(1-x)*r) || return false
        for s in steps
            shells=s["shell_observations"]
            interval=s["time_end_s"]-s["time_start_s"]
            length(shells)==length(rates) && interval>0 || return false
            for (a,q) in zip(shells,rates)
                l5_drive_same(a["cold_pairs"],q*interval) && l5_drive_same(a["cold_D_atoms"],2x*q*interval) &&
                    l5_drive_same(a["cold_T_atoms"],2(1-x)*q*interval) || return false
            end
            ion=s["particle_ports"]["cold_fuel_ionization"]
            l5_drive_vector(ion,6) && all(iszero,ion) &&
                l5_meter_same(s["boundary_J"]["cold_fuel_ionization"],ionization*interval) &&
                l5_drive_same(s["boundary_J"]["quasineutral_fuel"],enthalpy*interval) || return false
            port=s["particle_ports"]["quasineutral_fuel"]
            d,t=sum(h["cold_D_atoms"] for h in shells),sum(h["cold_T_atoms"] for h in shells)
            l5_drive_vector(port,6) && all(l5_drive_same.(port,[d,t,0.,0.,2d+3t,0.])) || return false
        end
    end
    drives=get(fuel,"drives",Dict())
    if !haskey(dt,"external_SOL_neutral_source")
        any(x->haskey(x,"atomic_gas"),(fuel,drives)) && return false
        haskey(differences,"neutral_inventory") && return false
    end
    if !haskey(dt,"external_SOL_neutral_particles_s")
        return !haskey(dt,"external_SOL_neutral_source") && !haskey(drives,"closed_valve") &&
            !haskey(drives,"declared_external_SOL_neutral_particles_s") &&
            !haskey(fuel,"edge_neutral_gas_particles_s") &&
            !any(s->any(k->haskey(get(s,k,Dict()),"edge_neutral_gas"),("particle_ports","boundary_J")),steps)
    end
    peak=dt["external_SOL_neutral_particles_s"]
    l5_drive_value(peak) && drives["closed_valve"]===iszero(peak) &&
        l5_drive_same(drives["declared_external_SOL_neutral_particles_s"],peak) &&
        drives["plasma_input_ports"] isa AbstractVector &&
        "external_SOL_neutral_in" in drives["plasma_input_ports"] || return false
    # The other conversion models have no independent ionization budget.
    iszero(peak) || return get(dt["external_SOL_neutral_source"],"model","")=="finite_neutral_inventory"
    l5_drive_same(fuel["edge_neutral_gas_particles_s"],0.) && !isempty(steps) || return false
    for s in steps
        p=s["particle_ports"]["edge_neutral_gas"]
        l5_drive_vector(p,6) && all(iszero,p) && l5_drive_same(s["boundary_J"]["edge_neutral_gas"],0.) ||
            return false
    end
    true
end

function l5_observation_index(op,config,steps)
    overlap=get(get(config,"l5_verification",Dict()),"steady_overlap",nothing)
    backend=Base.require(@__MODULE__,:L5Full)
    clocks=Base.invokelatest(backend.reactor_cycle_requests,config)
    start=first(steps)["time_start_s"]
    warm=overlap===nothing ? (isempty(clocks) ? nothing :
        Base.invokelatest(backend.preheat_boundary,first(clocks))) : get(overlap,"preheat_end_s",nothing)
    cut=warm===nothing ? start : warm
    l5_drive_same(op["observation_start_s"],cut) && l5_drive_same(op["start_s"],start) &&
        l5_drive_same(op["end_s"],last(steps)["time_end_s"]) || return nothing
    findfirst(s->l5_drive_same(s["time_start_s"],cut),steps)
end

function l5_drives_match(row,config,fuel,steps,differences,observed;historical=false,saved=false)
    dt=get(config,"dt_fuel",Dict())
    source=get(dt,"external_SOL_neutral_source",Dict())
    beam=get(config,"beam",Dict())
    # A malformed external record must fail all three nomination readers.
    try
        l5_inlet_matches(dt,fuel,steps,differences) || return false
        if haskey(fuel,"inlet_D_fraction")
            l5_cold_source_matches(config,fuel,steps,row["coupled_burn_source_comparison"]["forward_initial_state_projection"]) ||
                return false
            if !saved && (!historical || haskey(row,"reactor_energy_ledger"))
                l5_burn_meter_matches(row["reactor_energy_ledger"],steps,row["loss_routing"]) || return false
                services=row["reactor_operation_evidence"]["plant_services"]
                l5_cold_boundary_matches(config,services) || return false
            end
        end
        l5_isotope_exhaust_matches(steps,differences) || return false
        if get(source,"model","")=="finite_neutral_inventory"
            for s in steps
                shells=s["shell_observations"]
                all(x->!haskey(x,"neutral") && l5_drive_same(x["atomic_pairs"],0.),shells[1:end-1]) &&
                    haskey(last(shells),"neutral") && !haskey(last(shells),"atomic_pairs") || return false
            end
            l5_neutral_ledger_matches(row,dt,source,fuel,steps,differences,observed,historical) || return false
            op=get(row,"reactor_operation_evidence",nothing)
            if op!==nothing
                data=get(config,"l5_verification",Dict())
                inventory=get(data,"fuel_cycle",Dict())
                if haskey(fuel["atomic_gas"],"cx_net_ions") || haskey(op,"observation_valve_withdrawal_pairs")
                    i=l5_observation_index(op,config,steps)
                    i===nothing && return false
                    first_state=last(steps[i]["shell_observations"])["neutral"]
                    drift=maximum(abs(x-y)/max(abs(x),abs(y),floatmin(Float64)) for s in view(steps,i:length(steps))
                        for j in 1:2 for (x,y) in zip(first_state[j]["before"],last(s["shell_observations"])["neutral"][j]["after"]))
                    l5_drive_same(op["neutral_relative_drift"],drift) || return false
                    parts=[last(s["shell_observations"])["neutral"][2]["admitted"] for s in view(steps,i:length(steps))]
                    l5_pair_sum_matches(op["observation_valve_withdrawal_pairs"],parts) || return false
                end
                if haskey(op,"valve_supply")
                    haskey(inventory,"valve_manifold") && !haskey(op,"isolated_valve") || return false
                elseif haskey(op,"isolated_valve") || haskey(row["coupled_burn_source_comparison"],"tritium_origins")
                    backend=Base.require(@__MODULE__,:L5Full)
                    expected=Base.invokelatest(backend.isolated_valve_requirement,fuel["drives"]["atomic_gas"],
                        0.,observed,source["initial_pairs"])
                    op["isolated_valve"]==Base.invokelatest(backend.Receipts.portable_mhd,expected) || return false
                end
            end
        elseif get(get(fuel,"atomic_gas",Dict()),"model","")=="finite_neutral_inventory"
            return false
        elseif !haskey(dt,"external_SOL_neutral_source")
            op=get(row,"reactor_operation_evidence",Dict())
            if !saved && (!historical || haskey(op,"observation_start_s"))
                l5_observation_index(op,config,steps)===nothing && return false
            end
            any(k->haskey(op,k),("neutral_inventory","valve_supply","isolated_valve","observation_valve_withdrawal_pairs","neutral_relative_drift")) && return false
            for step in steps
                any(x->haskey(x,"neutral") || haskey(x,"atomic_pairs"),step["shell_observations"]) && return false
                any(k->any(x->haskey(step[k],x),("neutral_cx_transfer","external_SOL_ionization")),
                    ("particle_ports","boundary_J")) && return false
            end
        end
        if get(beam,"kinetic_capture","")=="ray_attenuated_beam"
            backend=Base.require(@__MODULE__,:L5Full)
            Base.invokelatest(l5_ray_ledger_matches,config,fuel,steps,observed,backend,historical) || return false
            saved || Base.invokelatest(l5_ray_service_matches,row["reactor_operation_evidence"],
                fuel,steps,observed,config,backend,historical,row["reactor_energy_ledger"]) || return false
        elseif haskey(get(fuel,"atomic_beam",Dict()),"joint_chord_capture")
            return false
        end
    catch e
        e isa Union{KeyError,BoundsError,MethodError,TypeError,DimensionMismatch,ArgumentError,DomainError} || rethrow()
        return false
    end
    true
end

function l5_nomination_source_matches(row,config,fingerprint,observed;require_shells=false,historical=false,saved=false)
    comparison=get(row,"coupled_burn_source_comparison",Dict())
    projection=get(comparison,"forward_initial_state_projection",Dict())
    fuel=get(comparison,"original_shell_fuel_input",Dict())
    get(comparison,"status","")=="computed" && get(comparison,"passed",false)===true &&
        get(comparison,"source_rate_comparison_passed",false)===true &&
        get(projection,"status","")=="computed" && get(projection,"method","")=="shell_initial_differential_moments_v1" &&
        get(projection,"concept_fingerprint",nothing)==fingerprint &&
        get(fuel,"status","")=="computed" && get(fuel,"source","")=="compiled_shell_cold_fuel_v1" &&
        get(fuel,"subject",nothing)==fingerprint && get(fuel,"same_task_inputs_verified",false)===true &&
        haskey(fuel,"unmatched_drives") && isempty(fuel["unmatched_drives"]) || return false
    tolerance=get(comparison,"rtol",nothing)
    errors=(get(comparison,"relative_fusion_power_difference",nothing),get(comparison,"relative_neutron_rate_difference",nothing))
    number=FusionConceptStage01.card_number
    number(tolerance) && 0<tolerance<=.1 &&
        tolerance==get(get(config,"dt_fuel",Dict()),"l5_comparison_rtol",.1) &&
        all(x->number(x) && 0<=x<=tolerance,errors) || return false
    differences=get(comparison,"window_differences",Dict())
    steps=get(fuel,"step_observations",[])
    if require_shells || haskey(config,"dt_fuel") || haskey(differences,"reaction_profile") || haskey(projection,"actual_shell_volumes_m3") || any(r->haskey(r,"shell_observations"),steps)
        # Legacy replay is opt-in and cannot consume a partial modern record.
        legacy=historical && !haskey(fuel,"shell_energy_contract")
        mode=get(get(config,"l5_verification",Dict()),"alpha_electron_drag","stix_low_speed_v1")
        mode in ("stix_low_speed_v1","maxwellian_speed_v1") || return false
        expected=legacy ? nothing : mode
        get(fuel,"alpha_electron_drag",nothing)==expected || return false
        if legacy
            mode=="stix_low_speed_v1" || return false
            any(r->haskey(r,"sol_incident_atoms"),steps) && return false
        else
            get(fuel,"shell_energy_contract",nothing)=="dt_reactants_ash_alpha_work_v1" || return false
        end
        p=get(differences,"reaction_profile",Dict())
        volumes=get(projection,"actual_shell_volumes_m3",[])
        a=get(p,"mainline",[]); b=get(p,"l5",[])
        get(get(config,"run",Dict()),"shells",nothing)!=length(volumes) && return false
        get(p,"status","")=="computed" && !isempty(steps) &&
            length(a)==length(b)==length(volumes)>0 && volumes==get(p,"l5_volumes_m3",nothing) &&
            all(x->number(x) && x>0,volumes) && all(x->number(x) && x>=0,[a;b]) || return false
        F=FusionConceptStage01
        same(x,y)=number(x) && number(y) && isapprox(x,y;rtol=1e-12,atol=0)
        clock=get(differences,"l5_window",Dict())
        same(get(comparison,"window_duration_s",nothing),observed) &&
            same(get(clock,"start_s",nothing),0.) && same(get(clock,"end_s",nothing),observed) &&
            get(clock,"steps",nothing)==length(steps) || return false
        dt=observed/length(steps)
        data=get(config,"l5_verification",Dict())
        timed=get(data,"neutron_time_strata",get(data,"periodic_initialization",false))
        breaks=get(data,"neutron_breaks_eV",Float64[])
        timed isa Bool && breaks isa AbstractVector && all(v->number(v) && v>0,breaks) &&
            all(>(0),diff(breaks)) && (timed || isempty(breaks)) &&
            (!get(data,"periodic_initialization",false) || (timed && !isempty(breaks))) || return false
        bins=get(comparison,"timed_neutron_response",[])
        bins isa AbstractVector && timed==!isempty(bins) || return false
        columns=get(comparison,"timed_neutron_columns",[])
        columns isa AbstractVector && timed==!isempty(columns) || return false
        operation=get(row,"reactor_operation_evidence",nothing)
        (operation===nothing || operation isa AbstractDict) || return false
        # Only the stored nomination omits the operation record. A short
        # screening window cannot supply a longer declared overlap.
        overlap=get(data,"steady_overlap",nothing)
        if !saved && !historical && haskey(data,"fuel_cycle") && overlap!==nothing
            operation isa AbstractDict && overlap isa AbstractDict || return false
            span=get(overlap,"duration_s",nothing)
            number(span) && span>0 || return false
            if same(span,observed)
                get(operation,"direct_inventory",nothing) isa AbstractDict || return false
            elseif haskey(operation,"direct_inventory")
                return false
            end
        end
        trace=l5_breeding_trace(comparison,operation,b)
        trace===false && return false
        # A current timed fuel calculation must retain the regional
        # source. Deleting every derived column cannot make it legacy.
        !historical && timed && haskey(data,"fuel_cycle") && any(>(0),b) && trace===nothing && return false
        if timed
            l5_timed_columns_match(bins,columns,b,observed,operation,trace) || return false
            if trace!==nothing && operation!==nothing && haskey(operation,"direct_inventory")
                try
                    backend=Base.require(@__MODULE__,:L5Full)
                    Base.invokelatest(backend.replay_direct_inventory,data,operation,fuel,bins,observed) || return false
                catch err
                    err isa Union{ArgumentError,DomainError,KeyError,BoundsError,TypeError,MethodError,DimensionMismatch} || rethrow()
                    return false
                end
            end
        end
        cursor=0
        counts=zeros(length(b))
        fast=zeros(length(b)) # The zero-start shell solver initializes an empty fast spectrum.
        channels=("birth"=>"alpha_energy_J","electron"=>"alpha_electron_J",
                  "ion"=>"alpha_ion_J","escape"=>"alpha_escape_J")
        energies=Dict(tag=>zeros(length(b)) for (tag,_) in channels)
        for (k,step) in enumerate(steps)
            get(step,"alpha_electron_drag",nothing)==expected || return false
            same(get(step,"time_start_s",nothing),(k-1)*dt) &&
                same(get(step,"time_end_s",nothing),k*dt) || return false
            rows=get(step,"shell_observations",[])
            length(rows)==length(b) || return false
            for (i,z) in enumerate(rows)
                get(z,"alpha_electron_drag",nothing)==expected || return false
                haskey(z,"alpha_energy_rate")==(mode=="maxwellian_speed_v1") || return false
                n=get(z,"neutron_count",nothing)
                number(n) && n>=0 && get(z,"shell",0)==i && get(z,"volume_m3",nothing)==volumes[i] &&
                    same(get(z,"alpha_count",nothing),n) &&
                    number(get(z,"neutron_energy_J",nothing)) || return false
                # The neutron and alpha share the incident kinetic energy.
                # Only the nuclear Q port is fixed per reaction.
                en=z["neutron_energy_J"]
                if timed
                    groups=isempty(breaks) ? (iszero(n) ? [] : [z]) : get(z,"neutron_spectrum",nothing)
                    groups isa AbstractVector || return false
                    last_group=0
                    emitted=energy=0.
                    for g in groups
                        g isa AbstractDict || return false
                        group=isempty(breaks) ? 1 : get(g,"group",0)
                        group isa Integer && last_group<group<=length(breaks)+1 || return false
                        last_group=group
                        ng=get(g,"neutron_count",nothing)
                        eg=get(g,"neutron_energy_J",nothing)
                        number(ng) && ng>0 && number(eg) && eg>0 || return false
                        E=eg/(ng*F.Types.SI_ELEMENTARY_CHARGE_C)
                        (group==1 || E>=breaks[group-1]) && (group>length(breaks) || E<=breaks[group]) || return false
                        emitted+=ng
                        energy+=eg
                        cursor+=1
                        cursor<=length(bins) || return false
                        bin=bins[cursor]
                        bin isa AbstractDict && get(bin,"group",0)==group && get(bin,"step",0)==k && get(bin,"shell",0)==i &&
                            same(get(bin,"time_start_s",nothing),step["time_start_s"]) &&
                            same(get(bin,"time_end_s",nothing),step["time_end_s"]) &&
                            same(get(bin,"neutron_count",nothing),ng) && same(get(bin,"neutron_energy_J",nothing),eg) &&
                            same(get(bin,"source_rate_s",nothing),ng/dt) &&
                            same(get(bin,"source_energy_eV",nothing),E) &&
                            all(key->number(get(bin,key,nothing)) && bin[key]>=0,
                                ("tritons_per_birth","sampling_error","heat_eV","escape_eV")) &&
                            number(get(bin,"nuclear_Q_eV",nothing)) && get(bin,"histories",0) isa Integer && bin["histories"]>0 &&
                            same(bin["source_energy_eV"]+bin["nuclear_Q_eV"],bin["heat_eV"]+bin["escape_eV"]) || return false
                    end
                    same(emitted,n) && same(energy,en) || return false
                end
                ea=get(z,"alpha_energy_J",nothing)
                number(ea) && (iszero(n) ? iszero(ea) && iszero(en) :
                    en>0 && ea>0 && ea+en>=n*(F.DT_ALPHA_ENERGY_J+F.DT_NEUTRON_ENERGY_J)*(1-1e-12)) || return false
                if mode=="maxwellian_speed_v1"
                    diag=z["alpha_energy_rate"]
                    diag isa AbstractDict && get(diag,"log_Lambda",nothing)==16. &&
                        all(key->number(get(diag,key,nothing)) && diag[key]>0,("ne_m3","Te_K","Ti_K")) || return false
                    birth=get(diag,"birth",nothing)
                    birth isa AbstractDict && number(get(birth,"energy_J",nothing)) &&
                        same(birth["energy_J"]*n,ea) || return false
                    for key in ("birth","grid_floor","lowest_occupied_midpoint")
                        key=="lowest_occupied_midpoint" && !haskey(diag,key) && continue
                        rate=get(diag,key,nothing)
                        rate isa AbstractDict && number(get(rate,"energy_J",nothing)) && rate["energy_J"]>=0 || return false
                        for species in ("electron","ion")
                            friction=get(rate,species*"_drag_W",nothing)
                            correction=get(rate,species*"_delta_W",nothing)
                            number(friction) && friction>=0 && number(correction) && correction<=0 &&
                                same(get(rate,species*"_mean_loss_W",nothing),friction+correction) || return false
                        end
                    end
                end
                # Fast particles have no inter-shell flux. Older histories
                # can close this identity only if no ash energy is missing.
                ash=get(z,"alpha_ash_J",0.)
                if legacy
                    any(k->haskey(z,k),("reactant_energy_J","alpha_ash_J","alpha_work_e_J","alpha_work_i_J")) && return false
                else
                    same(get(z,"alpha_work_e_J",nothing),get(z,"alpha_electron_J",nothing)) &&
                        same(get(z,"alpha_work_i_J",nothing),get(z,"alpha_ion_J",nothing)) || return false
                    kinetic=get(z,"reactant_energy_J",nothing)
                    haskey(z,"alpha_ash_J") && number(kinetic) && kinetic>=0 &&
                        same(ea+en,kinetic+n*(F.DT_ALPHA_ENERGY_J+F.DT_NEUTRON_ENERGY_J)) || return false
                end
                counts[i]+=n
                for (tag,key) in channels
                    x=get(z,key,nothing)
                    number(x) && x>=0 || return false
                    energies[tag][i]+=x
                end
                inv=get(z,"inventory",Dict())
                density=get(inv,"fast_alpha_energy_J_m3",nothing)
                number(density) && density>=0 && get(inv,"volume_m3",nothing)==volumes[i] &&
                    number(ash) && ash>=0 || return false
                stored=density*volumes[i]
                same(fast[i]+ea,stored+ash+z["alpha_electron_J"]+z["alpha_ion_J"]+z["alpha_escape_J"]) ||
                    return false
                fast[i]=stored
            end
            ports=get(step,"boundary_J",Dict())
            events=sum(z["neutron_count"] for z in rows)
            same(get(ports,"escaping_neutrons",nothing),-sum(z["neutron_energy_J"] for z in rows)) &&
                same(get(ports,"nuclear_release_and_transmutation",nothing),
                     events*(F.DT_NEUTRON_ENERGY_J+F.DT_ALPHA_ENERGY_J)) || return false
            for (tag,key) in channels
                tag=="birth" && continue
                same(get(step,key,nothing),sum(z[key] for z in rows)) || return false
            end
        end
        cursor==length(bins) || return false
        profile=get(differences,"alpha_profile",Dict())
        get(profile,"status","")=="computed" || return false
        for (tag,values) in energies
            measured=get(get(profile,"l5",Dict()),tag,[])
            length(measured)==length(values) && all(same.(measured,values)) || return false
        end
        all(isapprox.(counts,b.*observed;rtol=1e-12,atol=0)) &&
            all(i->iszero(b[i]) ? iszero(a[i]) : abs(a[i]/b[i]-1)<=tolerance,eachindex(b)) || return false
        for (rates,key) in ((a,"mainline_neutron_source_rate_s"),(b,"l5_neutron_source_rate_s"))
            total=get(comparison,key,nothing)
            number(total) && isapprox(sum(rates),total;rtol=1e-12,atol=0) || return false
        end
    end
    l5_drives_match(row,config,fuel,steps,differences,observed;historical,saved)
end

function l5_roundtrip_source_matches(row,config,fingerprint,task_sha;historical=false,saved=false)
    comparison=get(row,"coupled_burn_source_comparison",Dict())
    haskey(config,"dt_fuel") || haskey(comparison,"original_shell_fuel_input") ||
        haskey(comparison,"forward_initial_state_projection") || return true
    duration=get(get(config,"run",Dict()),"duration_s",nothing)
    observed=get(row,"reviewed_window_duration_s",nothing)
    measured=get(comparison,"window_duration_s",nothing)
    all(FusionConceptStage01.card_number,(duration,observed,measured)) && duration>0 &&
        isapprox(duration,observed;rtol=1e-12,atol=0) &&
        isapprox(measured,observed;rtol=1e-12,atol=0) || return false
    differences=get(comparison,"window_differences",Dict())
    task_sha!==nothing && get(differences,"mainline_task_sha256",nothing)==task_sha || return false
    clock=get(differences,"l5_window",Dict())
    start,stop=get(clock,"start_s",nothing),get(clock,"end_s",nothing)
    all(FusionConceptStage01.card_number,(start,stop)) && iszero(start) &&
        isapprox(stop,duration;rtol=1e-12,atol=0) || return false
    l5_nomination_source_matches(row,config,fingerprint,observed;require_shells=true,historical,saved)
end


function l5_saved_source_matches(nom,bundle)
    l5_bundle_task_matches(bundle,get(nom,"mainline_task_sha256",nothing)) || return false
    config=bundle["candidate_configuration"]
    key=get(bundle,"task",nothing)
    c=get(nom,"burn_source_comparison",Dict())
    haskey(config,"dt_fuel") || haskey(c,"original_shell_fuel_input") ||
        haskey(c,"forward_initial_state_projection") || return true
    fp=nom["fingerprint"]
    fp==get(bundle,"concept_fingerprint",nothing) || return false
    observed=get(nom,"reviewed_window_duration_s",get(c,"window_duration_s",nothing))
    row=Dict("coupled_burn_source_comparison"=>c,"reviewed_window_duration_s"=>observed)
    if get(nom,"nomination_basis","")=="short_window_pending_full_review"
        w=get(get(config,"l5_verification",Dict()),"burn_windows",Dict())
        screen=get(w,"screening_duration_s",nothing)
        requested=get(w,"qualification_duration_s",nothing)
        return all(FusionConceptStage01.card_number,(observed,screen,requested)) &&
            0<screen<requested && isapprox(screen,observed;rtol=1e-12) &&
            requested==get(config["run"],"duration_s",nothing)==get(nom,"requested_window_duration_s",nothing) &&
            l5_review_task_matches(c,config,key,observed;screening=true) &&
            l5_nomination_source_matches(row,config,fp,observed;require_shells=true,saved=true)
    end
    l5_review_task_matches(c,config,key,observed;screening=false) &&
        l5_roundtrip_source_matches(row,config,fp,get(nom,"mainline_task_sha256",nothing);saved=true)
end
