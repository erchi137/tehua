# The measurement view is a partition of one complete trajectory.
# Qualification and the engineering bound still charge the full prefix.
function check_preheat_grid(row,dt)
    # A legacy single-step phase already is an interval meter. Aggregates
    # cannot identify the two signs of power for a multi-step phase.
    same(a,b)=FusionConceptStage01.card_number(a) && FusionConceptStage01.card_number(b) &&
        isapprox(a,b;rtol=1e-12,atol=0)
    steps=get(row,"grid_steps",nothing)
    if steps===nothing
        same(row["end_s"]-row["start_s"],dt) || throw(ArgumentError("missing grid step history"))
        steps=[Dict("start_s"=>row["start_s"],"end_s"=>row["end_s"],
            "gross_J"=>row["gross_J"],"draw_J"=>sum(values(row["loads_J"])))]
    end
    start=row["start_s"]
    gross=draw=imports=exports=0.
    for step in steps
        g,d=step["gross_J"],step["draw_J"]
        same(step["start_s"],start) && same(step["end_s"],start+dt) &&
            all(x->FusionConceptStage01.card_number(x) && x>=0,(g,d)) ||
            throw(ArgumentError("invalid electric step"))
        start=step["end_s"]
        gross+=g
        draw+=d
        imports+=max(d-g,0.)
        exports+=max(g-d,0.)
    end
    scale=max(gross,draw)
    same(start,row["end_s"]) && same(gross,row["gross_J"]) && same(draw,sum(values(row["loads_J"]))) &&
        abs(imports-row["grid_import_J"])<=1e-12scale && abs(exports-row["grid_export_J"])<=1e-12scale ||
        throw(ArgumentError("grid exchange differs from signed step power"))
    nothing
end

function preheat_meter_equal(a,b)
    if a isa AbstractDict
        return b isa AbstractDict && keys(a)==keys(b) && all(k->preheat_meter_equal(a[k],b[k]),keys(a))
    elseif a isa AbstractVector
        return b isa AbstractVector && length(a)==length(b) && all(preheat_meter_equal(x,y) for (x,y) in zip(a,b))
    elseif FusionConceptStage01.card_number(a)
        return FusionConceptStage01.card_number(b) && isapprox(a,b;rtol=1e-12,atol=0)
    end
    isequal(a,b)
end

# Reintegrate the recorded forcing, never a phase average over multiple steps.
function replay_preheat_fuel(e,inputs,dt;periodic_task=nothing,observation_task=periodic_task)
    fuel=e["tritium_cycle"]
    rows=fuel["phases"]
    ports=((:feed_s,"feed_atoms"),(:pumped_s,"pumped_atoms"),(:escape_s,"lost_atoms"),
        (:burn_s,"burned_atoms"),(:bred_s,"bred_atoms"))
    steps=NamedTuple[]
    stops=Int[]
    for (i,row) in enumerate(rows)
        a=e["kinetic_cycle"]["phases"][i]
        gas=a["neutral_atoms"]
        exhaust=a["isotope_exhaust"]
        pump=exhaust["sol_pumped_atoms"][2]+(isempty(gas) ? 0. : gas["pump"][2])
        lost=exhaust["cold_escape_atoms"][2]+exhaust["cx_atoms"][2]+(isempty(gas) ? 0. : gas["escape"][2])
        preheat_meter_equal(row["pumped_atoms"],pump) && preheat_meter_equal(row["lost_atoms"],lost) ||
            throw(ArgumentError("preheat exhaust routes differ"))
        count=round(Int,(row["end_s"]-row["start_s"])/dt)
        count>0 && preheat_meter_equal(count*dt,row["end_s"]-row["start_s"]) ||
            throw(ArgumentError("fuel phase cadence differs"))
        start=length(steps)+1
        if haskey(fuel,"rates")
            length(fuel["rates"])>=length(steps)+count || throw(ArgumentError("short fuel history"))
            for j=start:start+count-1
                r=fuel["rates"][j]
                r["dt_s"]==dt && haskey(r,"neutral_storage_s")==!isempty(gas) ||
                    throw(ArgumentError("fuel forcing differs"))
                push!(steps,(; (Symbol(k)=>v for (k,v) in r)...))
            end
        else
            count==1 && isempty(gas) || throw(ArgumentError("missing stepwise fuel forcing"))
            push!(steps,(;dt_s=dt,(k=>row[tag]/dt for (k,tag) in ports)...))
        end
        for (k,tag) in ports
            preheat_meter_equal(row[tag],sum(getproperty(steps[j],k)*dt for j=start:length(steps))) ||
                throw(ArgumentError("preheat fuel $tag differs"))
        end
        push!(stops,length(steps))
    end
    haskey(fuel,"rates") && length(fuel["rates"])!=length(steps) && throw(ArgumentError("extra fuel steps"))
    # Directed ports replace the stationary operator's source columns.
    # Recover its nominal parameters from the same measured rates.
    burn=sum(r.burn_s for r in steps)
    core=sum(get(r,:core_feed_s,r.feed_s) for r in steps)
    t=get(inputs,"half_life_s",12.32Plant.FUEL_YEAR_S)
    k=get(inputs,"permeation_s_inv",zeros(5))
    residence=inputs["residence_s"]
    parameters=(;residence_s=residence,permeation_s_inv=k,half_life_s=t,reserve_floor_kg=get(inputs,"reserve_floor_kg",0.))
    fraction=burn*(1+(log(2)/t+first(k))*first(residence))/core
    warm=preheat_boundary(observation_task)
    model=if warm!==nothing && (periodic_task!==nothing || !(0<fraction<=1))
        start=preheat_integer_steps(warm,dt)+1
        all(s->hasproperty(s,:core_feed_s) &&
            (!hasproperty(s,:neutral_storage_s) || hasproperty(s,:neutral_bypass_s)),steps) ||
            throw(ArgumentError("missing measured post-preheat injection partition"))
        reactor_duty_model(parameters,view(steps,start:length(steps)))
    else
        Plant.TritiumFuelCycle(;burn_atoms_s=burn/length(steps),TBR=sum(r.bred_s for r in steps)/burn,
            burn_fraction=fraction,parameters...)
    end
    if periodic_task===nothing
        initial_kg=inputs["initial_inventory_kg"]
        initial_pumped_kg=inputs["initial_pumped_kg"]
    else
        grid=FusionConceptStage01.Accounting.cycle_sample_grid(periodic_task,collect(0:length(steps)).*dt)
        seed=Plant.tritium_periodic_start(model,steps,grid.indexes;
            initial_kg=inputs["initial_inventory_kg"],initial_pumped_kg=inputs["initial_pumped_kg"],
            preheat_cycles=periodic_task["preheat_cycles"],rtol=get(periodic_task,"reset_tolerance",1e-3))
        initial_kg=seed.initial_kg
        initial_pumped_kg=seed.initial_pumped_kg
    end
    initial_kg==fuel["initial_kg"] && initial_pumped_kg==fuel["initial_pumped_kg"] ||
        throw(ArgumentError("preheat installed fuel differs"))
    tr=Plant.tritium_driven_trajectory(model,steps;initial_kg,initial_pumped_kg)
    start=1
    for (row,stop) in zip(rows,stops)
        state=tr.states[stop]
        preheat_meter_equal(row["pools_kg"],state.inventory_kg) &&
            preheat_meter_equal(row["pumped_in_exhaust_kg"],state.pumped_kg) ||
            throw(ArgumentError("preheat fuel inventory differs"))
        for k in (:reserve_change_kg,:processing_to_reserve_kg,:exhaust_to_processing_kg)
            preheat_meter_equal(row[string(k)],sum(getproperty(tr.states[j],k) for j=start:stop)) ||
                throw(ArgumentError("preheat fuel $k differs"))
        end
        start=stop+1
    end
end

# An offline replay needs the two digests pinned together by the caller
# outside the directory being checked. Never deserialize a submitted JLS.
function preheat_verified_toml(path,digest)
    digest isa AbstractString && occursin(r"^[0-9a-f]{64}$",digest) && isfile(path) ||
        throw(ArgumentError("missing pinned preheat input"))
    bytes=read(path)
    bytes2hex(sha256(bytes))==digest || throw(ArgumentError("changed pinned preheat input"))
    TOML.parse(String(bytes))
end

function preheat_replay_source(anchor,dir)
    anchor isa AbstractDict && dir!==nothing || throw(ArgumentError("missing external preheat anchor"))
    card=preheat_verified_toml(joinpath(dirname(abspath(dir)),"registered.toml"),anchor["registered_sha256"])
    results=preheat_verified_toml(anchor["results_path"],anchor["results_sha256"])
    id=anchor["candidate_id"]
    results["schema"]=="fusionconcept_l5_verification_results_v1" && card["case"]["id"]==id ||
        throw(ArgumentError("different preheat subject"))
    rows=filter(x->x["id"]==id,results["records"])
    length(rows)==1 && only(rows)["status"]=="computed" || throw(ArgumentError("missing unique preheat result"))
    row=only(rows)
    source=row["reactor_operation_evidence"]
    originals=source["preheat_account"]["checkpoints"]
    steps=row["coupled_burn_source_comparison"]["original_shell_fuel_input"]["step_observations"]
    n=length(steps)
    nh=length(source["magnetic"]["stored_J"])-1
    stop=source["end_s"]
    dt=originals["kinetic"]["step_s"]
    iszero(source["start_s"]) && source["magnetic"]["covers_window"]===true &&
        all(x->preheat_meter_equal(stop,x),(source["magnetic"]["end_s"],row["reviewed_window_duration_s"],
            card["run"]["duration_s"])) &&
        n==source["kinetic_spectra"]["observed_steps"]==preheat_integer_steps(stop,dt) &&
        nh==preheat_integer_steps(stop,originals["hybrid"]["step_s"]) &&
        all(i->preheat_meter_equal(steps[i]["time_start_s"],(i-1)*dt) &&
            preheat_meter_equal(steps[i]["time_end_s"],i*dt),eachindex(steps)) ||
        throw(ArgumentError("inconsistent pinned preheat histories"))
    (;card,row,source,originals,n,nh)
end

function live_preheat_scope()
    scope=get(task_local_storage(),:reactor_preheat_originals,nothing)
    scope!==nothing && scope.owner===current_task() ? scope : nothing
end

function checked_preheat_originals(checkpoints,boundary,checkpoint_dir,originals)
    names=("kinetic","hybrid","thermal_service","fuel")
    Set(keys(originals))==Set(keys(checkpoints))==Set(names) ||
        throw(ArgumentError("missing trusted preheat originals"))
    records=Dict{String,Any}()
    for name in names
        q=checkpoints[name]
        q isa AbstractDict && isequal(q,originals[name]) &&
            all(k->typeof(q[k])===typeof(originals[name][k]),keys(q)) ||
            throw(ArgumentError("changed $name continuation"))
        q["component"]==name && isapprox(q["time_s"],boundary;rtol=1e-12) &&
            q["step_s"]>0 && q["overlap_end_s"]==q["time_s"]+q["step_s"] &&
            iszero(q["overlap_max_absolute_difference"]) && q["bytes"]>0 &&
            q["persisted"]===(checkpoint_dir!==nothing) &&
            occursin(r"^[0-9a-f]{64}$",q["sha256"]) || throw(ArgumentError("invalid $name continuation"))
        if checkpoint_dir!==nothing
            path=joinpath(checkpoint_dir,name*"-"*q["sha256"]*".jls")
            isfile(path) && filesize(path)==q["bytes"] && bytes2hex(open(sha256,path))==q["sha256"] ||
                throw(ArgumentError("missing or changed $name checkpoint"))
        end
        records[name]=copy(q)
    end
    records
end

function preheat_replay_identity(e,pinned)
    # Check the actual scope and series as well as their endpoint clocks.
    keys(e)==keys(pinned.source) || throw(ArgumentError("preheat evidence channels differ"))
    for k in keys(pinned.source)
        haskey(e,k) && isequal(e[k],pinned.source[k]) || throw(ArgumentError("preheat $k differs from pinned observation"))
    end
end

function reactor_preheat_account(e,task;services=nothing,anchor=nothing,checkpoint_dir=get(task_local_storage(),:reactor_checkpoint_directory,nothing))
    boundary=preheat_boundary(task)
    n=4task["preheat_cycles"]
    scope=live_preheat_scope()
    replay=anchor!==nothing || services===nothing || haskey(e,"plant_services") || scope===nothing
    if replay
        pinned=preheat_replay_source(anchor,checkpoint_dir)
        preheat_replay_identity(e,pinned)
        card=pinned.card
        originals=pinned.originals
        nh=pinned.nh
        count=pinned.n
        requests=reactor_cycle_requests(card)
        !isempty(requests) && all(t->isequal(t,task),requests) || throw(ArgumentError("preheat task differs"))
        inputs=card["l5_verification"]["power_services"]
        saved=e["plant_services"]
        wall=saved["wall_plug_efficiency"]
        heater=saved["fuel_feed_heater_efficiency"]
        0<wall<=1 && 0<heater<=1 && wall==inputs["wall_plug_efficiency"] &&
            heater==get(inputs,"fuel_feed_heater_efficiency",wall) &&
            preheat_meter_equal(saved["start_s"],e["start_s"]) && preheat_meter_equal(saved["end_s"],e["end_s"]) ||
            throw(ArgumentError("preheat service contract differs"))
        services=(;wall_plug_efficiency=wall,fuel_feed_heater_efficiency=heater)
    else
        !isempty(scope.cycles) && all(t->isequal(t,task),scope.cycles) || throw(ArgumentError("live preheat task differs"))
        originals=scope.originals
        nh=length(e["magnetic"]["stored_J"])-1
        count=e["kinetic_spectra"]["observed_steps"]
    end
    meters=reactor_phase_meters(e,services)
    preheat_meter_equal(meters,e["phase_meters"]) || throw(ArgumentError("preheat source meters differ"))
    a=meters["phases"]
    b=e["thermal_cycle"]["phases"]
    c=e["tritium_cycle"]["phases"]
    length(a)==length(b)==length(c)==4task["cycles"] && iszero(first(a)["start_s"]) &&
        isapprox(a[n]["end_s"],boundary;rtol=1e-12) && a[n]["end_s"]==a[n+1]["start_s"] ||
        throw(ArgumentError("discontinuous absolute preheat interval"))
    edges=task["phase_edges_s"]
    names=task["phase_names"]
    length(edges)==5 && length(names)==4 && all(diff(edges).>0) ||
        throw(ArgumentError("invalid preheat phase schedule"))
    same(a,b)=FusionConceptStage01.card_number(a) && FusionConceptStage01.card_number(b) &&
        isapprox(a,b;rtol=1e-12,atol=0)
    for rows in (a,b,c,e["kinetic_cycle"]["phases"],e["hybrid_cycle"]["phases"])
        length(rows)==length(a) || throw(ArgumentError("incomplete preheat coverage"))
        for (i,row) in enumerate(rows)
            cycle,j=divrem(i-1,4)
            row["cycle"]==cycle+1 && row["phase"]==names[j+1] &&
                same(row["start_s"],cycle*last(edges)+edges[j+1]) &&
                same(row["end_s"],cycle*last(edges)+edges[j+2]) ||
                throw(ArgumentError("preheat phase clock mismatch"))
        end
    end
    records=checked_preheat_originals(Dict("kinetic"=>e["kinetic_spectra"]["preheat"],
        "hybrid"=>e["hybrid_cycle"]["preheat"],"thermal_service"=>e["thermal_cycle"]["preheat"],
        "fuel"=>e["tritium_cycle"]["preheat"]),boundary,checkpoint_dir,originals)
    dt=records["thermal_service"]["step_s"]
    same(dt,records["kinetic"]["step_s"]) && same(dt,records["fuel"]["step_s"]) &&
        same(dt*e["kinetic_spectra"]["observed_steps"],last(a)["end_s"]) &&
        count==e["kinetic_spectra"]["observed_steps"] &&
        e["magnetic"]["covers_window"]===true && same(e["magnetic"]["end_s"],last(a)["end_s"]) &&
        nh==length(e["magnetic"]["stored_J"])-1==preheat_integer_steps(last(a)["end_s"],records["hybrid"]["step_s"]) &&
        same(records["hybrid"]["step_s"],e["hybrid_cycle"]["step_s"]) &&
        all(step->0<preheat_integer_steps(boundary,step)<preheat_integer_steps(last(a)["end_s"],step),
            (dt,records["hybrid"]["step_s"])) ||
        throw(ArgumentError("preheat component cadence differs"))
    if haskey(e,"electric_inventory")
        inv=e["electric_inventory"]
        for k in ("grid_import_J","grid_export_J")
            same(sum(row[k] for row in b),inv[k]) || throw(ArgumentError("preheat $k differs"))
        end
        stores=inv["store_changes_J"]
        service=e["thermal_cycle"]["service_changes_J"]
        keys(stores)==union(keys(service),["field","warm_plant","plasma"]) ||
            throw(ArgumentError("preheat store channels differ"))
        for k in keys(stores)
            x=haskey(service,k) ? service[k] : sum(row[k*"_J"] for row in a)
            # The independent moment sum may round differently before
            # subtracting two large plasma energies. For older records
            # recover the energy scale from the measured turnover ratios.
            atol=0.
            if k=="plasma"
                q=e["kinetic_cycle"]
                if haskey(q,"initial_stored_energy_J") || haskey(q,"final_stored_energy_J")
                    left=q["initial_stored_energy_J"];right=q["final_stored_energy_J"]
                    same(right-left,stores[k]) || throw(ArgumentError("plasma endpoints differ"))
                    atol=1e-12*(abs(left)+abs(right))
                elseif !iszero(x)
                    m=e["kinetics"]
                    scale=abs(x)/(2m["energy_turnovers"]*m["relative_storage_drift"])
                    isfinite(scale) && scale>0 || throw(ArgumentError("missing plasma energy scale"))
                    atol=4eps(scale)
                end
            end
            isapprox(x,stores[k];rtol=1e-12,atol) ||
                throw(ArgumentError("preheat $k inventory differs"))
        end
        debit=sum(x->max(0.,-x),values(stores))
        same(inv["minimum_recharge_J"],debit) && same(inv["ideal_restored_net_J"],inv["finite_net_J"]-debit) ||
            throw(ArgumentError("preheat inventory debit differs"))
    end
    first(c)["initial_pools_kg"]==e["tritium_cycle"]["initial_kg"] &&
        first(c)["initial_pumped_in_exhaust_kg"]==e["tritium_cycle"]["initial_pumped_kg"] ||
        throw(ArgumentError("fuel initial inventory differs"))
    for i=2:length(c)
        c[i]["initial_pools_kg"]==c[i-1]["pools_kg"] &&
        c[i]["initial_pumped_in_exhaust_kg"]==c[i-1]["pumped_in_exhaust_kg"] ||
            throw(ArgumentError("fuel state restarted"))
    end
    replay && replay_preheat_fuel(e,card["l5_verification"]["fuel_cycle"],dt;
        periodic_task=reactor_periodic_mode(card) ? task : nothing,observation_task=task)
    function account(indices)
        for i in indices
            check_grid_exchange(b[i])
            check_preheat_grid(b[i],dt)
            all(a[i][k]==b[i][k] for k in ("gross_J","loads_J","net_J")) ||
                throw(ArgumentError("preheat phase meters differ"))
        end
        total(rows,k)=sum(rows[i][k] for i in indices)
        imported=total(b,"grid_import_J")
        exported=total(b,"grid_export_J")
        net=total(a,"net_J")
        isapprox(exported-imported,net;atol=1e-12*(exported+imported),rtol=1e-12) ||
            throw(ArgumentError("grid purchase and net differ"))
        stores=Dict(k=>total(a,k) for k in ("plasma_J","warm_plant_J","field_J"))
        merge!(stores,service_interval_changes(view(b,indices)).changes)
        replacement=sum(x->max(0.,-x),values(stores))
        Dict("start_s"=>a[first(indices)]["start_s"],"end_s"=>a[last(indices)]["end_s"],
            "grid_import_J"=>imported,"grid_export_J"=>exported,"net_J"=>net,
            "store_changes_J"=>stores,"minimum_recharge_J"=>replacement,
            "ideal_restored_net_J"=>net-replacement,"feed_atoms"=>total(c,"feed_atoms"),
            "reserve_change_kg"=>total(c,"reserve_change_kg"),
            "processing_to_reserve_kg"=>total(c,"processing_to_reserve_kg"),
            "exhaust_to_processing_kg"=>total(c,"exhaust_to_processing_kg"))
    end
    startup=account(1:n)
    measured=account(n+1:length(a))
    Dict("checkpoints"=>records,"startup"=>startup,"observation"=>measured,
        "observation_cycles"=>task["cycles"]-task["preheat_cycles"],
        "whole_window_net_J"=>startup["net_J"]+measured["net_J"],
        "scope"=>"continuous prefix included in all qualification meters, ideal recharge excludes unmeasured losses")
end

function preheat_integer_steps(t,dt)
    all(FusionConceptStage01.card_number,(t,dt)) && t>=0 && dt>0 &&
        isfinite(t/dt) && t/dt<typemax(Int) || throw(ArgumentError("invalid preheat step"))
    n=round(Int,t/dt)
    isapprox(t,n*dt;rtol=1e-12,atol=0) || throw(ArgumentError("preheat boundary is between steps"))
    n
end

function steady_preheat_account(e,w,h,warm;fuel,services,anchor=nothing,
        checkpoint_dir=get(task_local_storage(),:reactor_checkpoint_directory,nothing))
    thermal=e["thermal_window"]
    direct=e["direct_inventory"]
    scope=live_preheat_scope()
    if scope===nothing || anchor!==nothing || haskey(e,"plant_services")
        pinned=preheat_replay_source(anchor,checkpoint_dir)
        preheat_replay_identity(e,pinned)
        inputs=pinned.card["l5_verification"]["power_services"]
        wall=inputs["wall_plug_efficiency"]
        services.wall_plug_efficiency==wall &&
            services.fuel_feed_heater_efficiency==get(inputs,"fuel_feed_heater_efficiency",wall) &&
            pinned.card["l5_verification"]["steady_overlap"]["preheat_end_s"]==warm &&
            isempty(reactor_cycle_requests(pinned.card)) && h.magnetic_J==pinned.source["magnetic"]["stored_J"] &&
            isequal(thermal,pinned.source["thermal_window"]) && isequal(direct,pinned.source["direct_inventory"]) ||
            throw(ArgumentError("steady preheat history differs"))
        originals=pinned.originals
    else
        scope.warm==warm && isempty(scope.cycles) || throw(ArgumentError("live steady preheat task differs"))
        originals=scope.originals
    end
    checkpoints=checked_preheat_originals(Dict("kinetic"=>e["kinetic_spectra"]["preheat"],"hybrid"=>h.preheat,
        "thermal_service"=>thermal["preheat"],"fuel"=>direct["preheat"]),warm,checkpoint_dir,originals)
    same=preheat_meter_equal
    dt=w.integration_step_s
    rows=thermal["phases"]
    n=preheat_integer_steps(w.time_end_s,dt)
    split=preheat_integer_steps(warm,dt)
    nh=preheat_integer_steps(w.time_end_s,h.step_s)
    cut=preheat_integer_steps(warm,h.step_s)
    0<split<n && 0<cut<nh && length(h.magnetic_J)==nh+1 &&
        iszero(w.time_start_s) && same(w.duration_s,w.time_end_s) &&
        all(k->same(checkpoints[k]["step_s"],dt),("kinetic","thermal_service","fuel")) &&
        same(checkpoints["hybrid"]["step_s"],h.step_s) &&
        length(w.step_observations)==e["kinetic_spectra"]["observed_steps"]==n &&
        length(direct["times_s"])==n+1 && thermal["all_electric_steps"]===true &&
        length(rows)==2 && iszero(rows[1]["start_s"]) && rows[1]["end_s"]==rows[2]["start_s"] &&
        same(rows[1]["end_s"],warm) && same(rows[2]["end_s"],w.time_end_s) ||
        throw(ArgumentError("incomplete steady prehistory"))
    length(fuel.rates)==length(fuel.states)==n && same(direct["rates"],Receipts.portable_mhd(fuel.rates)) &&
        same(direct["steps"],Receipts.portable_mhd(fuel.states)) ||
        throw(ArgumentError("steady inventory differs from the driven solution"))
    for (i,r) in enumerate(w.step_observations)
        same(r.time_start_s,(i-1)*dt) && same(r.time_end_s,i*dt) &&
            same(r.time_start_s,direct["times_s"][i]) && same(r.time_end_s,direct["times_s"][i+1]) &&
            same(fuel.rates[i].dt_s,dt) || throw(ArgumentError("steady fuel or kinetic clock differs"))
    end
    function segment(j,idx,left,right)
        row=rows[j]
        row["cycle"]==1 && row["phase"]==("preheat","observation")[j] &&
            row["services"]["samples"]==length(idx) || throw(ArgumentError("steady phase coverage differs"))
        check_grid_exchange(row)
        check_preheat_grid(row,dt)
        basis=check_service_meters(row,j==1 ? nothing : first(rows)["services"])
        loads=row["loads_J"]
        steps=row["grid_steps"]
        length(steps)==length(idx) && keys(loads)==keys(first(rows)["loads_J"]) &&
            same(row["net_J"],row["gross_J"]-sum(values(loads))) ||
            throw(ArgumentError("steady electric phase differs"))
        for (i,step) in zip(idx,steps)
            channels=step["loads_J"]
            heat=w.step_observations[i].boundary_J
            keys(channels)==keys(loads) && all(v->isfinite(v) && v>=0,values(channels)) &&
                same(sum(values(channels)),step["draw_J"]) &&
                same(heat["auxiliary_heating"],channels["auxiliary_wall_plug"]*services.wall_plug_efficiency) &&
                same(heat["quasineutral_fuel"]+heat["edge_neutral_gas"],
                    get(channels,"fuel_feed_heating",0.)*services.fuel_feed_heater_efficiency) ||
                throw(ArgumentError("steady step electric channels differ"))
        end
        all(k->same(sum(step["loads_J"][k] for step in steps),loads[k]),keys(loads)) ||
            throw(ArgumentError("steady electric channel totals differ"))
        initial=first(idx)==1 ? w.initial_stored_energy_J : reactor_kinetic_storage(w.step_observations[first(idx)-1].inventory)
        final=reactor_kinetic_storage(w.step_observations[last(idx)].inventory)
        changes=merge(Dict("plasma"=>final-initial,"field"=>h.magnetic_J[right+1]-h.magnetic_J[left+1],
            "warm_plant"=>row["storage_change_J"]),basis)
        debit=sum(x->max(0.,-x),values(changes))
        Dict("start_s"=>row["start_s"],"end_s"=>row["end_s"],"net_J"=>row["net_J"],
            "gross_J"=>row["gross_J"],"loads_J"=>loads,"grid_import_J"=>row["grid_import_J"],
            "grid_export_J"=>row["grid_export_J"],"store_changes_J"=>changes,
            "feed_atoms"=>sum(fuel.rates[i].feed_s*fuel.rates[i].dt_s for i in idx),
            "reserve_change_kg"=>sum(fuel.states[i].reserve_change_kg for i in idx),
            "minimum_recharge_J"=>debit,"ideal_restored_net_J"=>row["net_J"]-debit)
    end
    same(reactor_kinetic_storage(w.terminal_inventory_moments),w.final_stored_energy_J) &&
        same(reactor_kinetic_storage(last(w.step_observations).inventory),w.final_stored_energy_J) &&
        same(sum(row["storage_change_J"] for row in rows),thermal["storage_change_J"]) ||
        throw(ArgumentError("steady inventory endpoints disagree"))
    for row in rows
        keys(row["services"]["recharge_basis_J"])==keys(thermal["service_changes_J"]) ||
            throw(ArgumentError("steady service port set differs"))
    end
    integrated=service_interval_changes(rows).changes
    for (k,v) in thermal["service_changes_J"]
        same(integrated[k],v) ||
            throw(ArgumentError("steady service inventory differs"))
    end
    Dict("startup"=>segment(1,1:split,0,cut),"observation"=>segment(2,split+1:n,cut,nh),
        "checkpoints"=>checkpoints,"whole_window_net_J"=>sum(r["net_J"] for r in rows))
end

