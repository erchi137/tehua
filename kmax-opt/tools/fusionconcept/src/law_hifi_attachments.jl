const HIFI_ATTACHMENT_SCHEMA = "fusionconcept_hifi_attachment_v1"
const HIFI_ENGINEERING_UNITS=Dict("magnet_support_von_mises_Pa"=>"Pa",
    "magnet_winding_elastic_strain"=>"1","l5_divertor_peak_heat_flux"=>"W/m^2",
    "l5_first_wall_von_mises_Pa"=>"Pa","l5_first_wall_peak_temperature_K"=>"K")
const HIFI_REFERENCE_WALL_BOUNDS=("l5_first_wall_von_mises_Pa","l5_first_wall_peak_temperature_K")

"""Remove pool labels, never numerical or structural inputs, from a solve key."""
function hifi_physical_config(config)
    input=copy(config)
    delete!(input,"hifi_observations")
    if haskey(input,"case")
        input["case"]=filter(p->first(p)!="id",input["case"])
    end
    if haskey(input,"l5_verification") && haskey(input["l5_verification"],"design_basis")
        data=copy(input["l5_verification"])
        data["design_basis"]=filter(p->first(p)!="parent_fingerprint",data["design_basis"])
        input["l5_verification"]=data
    end
    input
end

hifi_physical_digest(config)=discovery_contract_digest(hifi_physical_config(config))

function original_hifi_subject(config,label)
    label===nothing && return config
    haskey(config,"case") && haskey(config["case"],"id") || return config
    original=copy(config)
    original["case"]=merge(config["case"],Dict("id"=>label))
    original
end

function hifi_attachment_applies(raw,config,task_sha;fingerprint=discovery_contract_digest(config))
    task_sha===nothing || get(raw,"mainline_task_sha256",nothing)==task_sha || return false
    if raw["concept_fingerprint"]!=fingerprint
        haskey(raw,"input_case_label") || return false
        discovery_contract_digest(original_hifi_subject(config,raw["input_case_label"]))==raw["concept_fingerprint"] ||
            return false
    end
    for (path,(lo,hi)) in get(raw,"domain_box",Dict())
        value=foldl((row,key)->row isa AbstractDict ? get(row,key,nothing) : nothing,split(path,'.');init=config)
        card_number(value) && lo<=value<=hi || return false
    end
    true
end

hifi_nomination_key(fingerprint,task_sha)=isnothing(task_sha) ? fingerprint :
    discovery_contract_digest(Dict("input_concept"=>fingerprint,"task"=>task_sha))

function review_subject_fingerprint(config)
    subject=copy(config)
    delete!(subject,"hifi_observations")
    if haskey(subject,"dt_fuel")
        fuel=copy(subject["dt_fuel"])
        for key in ("l5_measured_DT_fusion_power_W","l5_measured_neutron_source_rate_s","l5_window_duration_s")
            delete!(fuel,key)
        end
        subject["dt_fuel"]=fuel
    end
    discovery_contract_digest(subject)
end

function hifi_alpha_orbit_constraints(orbit,error,attachment)
    # Older receipts are still valid observations and carry no ensemble decision.
    haskey(orbit,"particles_launched") || return Dict{String,Any}()
    n=orbit["particles_launched"]
    coarse,fine=orbit["coarse_lost_count"],orbit["fine_lost_count"]
    disagreement=orbit["loss_count_disagreement"]
    threshold,value,lo,hi=[orbit[key] for key in
        ("prompt_loss_limit","prompt_loss_fraction","prompt_loss_lower","prompt_loss_upper")]
    resolved=orbit["resolved"]
    drift=orbit["maximum_energy_drift"]
    n isa Integer && n>=16 && coarse isa Integer && fine isa Integer &&
        0<=coarse<=n && 0<=fine<=n && disagreement==abs(coarse-fine) &&
        all(card_number,(threshold,value,lo,hi,drift)) && 0<threshold<1 &&
        0<=lo<=value<=hi<=1 && value==fine/n && resolved isa Bool &&
        0<=drift && (!resolved || (drift<1e-10 && disagreement<=1)) ||
        card_fail("hifi_evidence","invalid paired alpha-orbit ensemble")
    z=1.959963984540054
    function wilson(k,sign)
        p=k/n
        clamp((p+z*z/(2n)+sign*z*sqrt(p*(1-p)/n+z*z/(4n*n)))/(1+z*z/n),0,1)
    end
    lo<=wilson(min(coarse,fine),-1)+eps() && hi>=wilson(max(coarse,fine),1)-eps() ||
        card_fail("hifi_uncertainty","alpha-orbit interval does not enclose paired Wilson bounds")
    paired=get(orbit,"paired_disagreements",nothing)
    unresolved=get(orbit,"unresolved_pairs",nothing)
    gyro=get(orbit,"maximum_gyro_step",nothing)
    duration=get(orbit,"duration_s",nothing)
    measured=all(x->x!==nothing,(paired,unresolved,gyro,duration))
    if measured
        paired isa Integer && !(paired isa Bool) && disagreement<=paired<=min(coarse+fine,2n-coarse-fine) &&
            iseven(paired-disagreement) && unresolved isa Integer && !(unresolved isa Bool) &&
            0<=unresolved<=n && card_number(gyro) && gyro>=0 && card_number(duration) && duration>0 &&
            (!resolved || (paired<=1 && unresolved==0 && gyro<=0.08)) ||
            card_fail("hifi_evidence","inconsistent paired orbit resolution or clock")
        if haskey(orbit,"paired_loss_flags")
            flags=orbit["paired_loss_flags"]
            flags isa AbstractVector && length(flags)==n &&
                all(q->q isa AbstractVector && length(q)==3 && all(x->x isa Bool,q),flags) &&
                count(first,flags)==coarse && count(q->q[2],flags)==fine &&
                count(last,flags)==unresolved && count(q->q[1]!=q[2],flags)==paired ||
                card_fail("hifi_evidence","paired launch outcomes differ from the loss counts")
        end
    end
    veto=resolved && measured && lo>threshold
    reason=veto ? "Resolved prompt loss exceeds the limit even at the paired Wilson lower bound" :
        "Finite-window vacuum orbit screening excludes finite beta and collisional slowing down"
    Dict("l5_prompt_alpha_loss_fraction"=>Dict("unit"=>"1","comparison"=>"<=",
        "threshold"=>threshold,"worst_value"=>value,"margin"=>threshold-value,
        "status"=>veto ? "not_met" : "unknown","margin_lower"=>"unknown",
        "support_margin_span"=>[threshold-hi,threshold-lo],"reason"=>reason,
        "threshold_basis"=>error["basis"],"model"=>"l5_alpha_orbits","hifi_attachment"=>attachment))
end

# Only an independently reviewed envelope pinned to the actual implementation
# may close a constraint. Free text and convergence deltas are diagnostics.
function registered_engineering_reference(ref,implementation)
    ref isa AbstractDict || return false
    id="l5_plant_3d_fea_bop"
    oracle=TOML.parsefile(joinpath(ORACLE_ORIGINALS_ROOT,"registry.toml"))[id]
    oracle["code_sha256"]==implementation &&
        count(==(ref),get(oracle,"independent_reference_intervals",Any[]))==1 &&
        independent_originals_match(ORACLE_ORIGINALS_ROOT,id,oracle,ref,"independent_reference_interval")
end

function engineering_validation_index()
    registry=TOML.parsefile(joinpath(@__DIR__,"..","models","oracles","registry.toml"))
    oracle=registry["l5_plant_3d_fea_bop"]
    approved=Set(get(oracle,"independent_enclosure_sha256",String[]))
    isempty(approved) || registered_oracle_record("l5_plant_3d_fea_bop")
    approved,oracle["code_sha256"]
end

# A reference interval is an independently reviewed measurement of this
# quantity on this subject. A two-grid delta has no model-form enclosure.
# The registry pins the entire resulting proof, not a filename or a label.
function engineering_enclosure(bound,reference,implementation)
    name=reference["measurement"]
    independent=get(reference,"independent_implementation_sha256","")
    receipt=get(reference,"independent_receipt_sha256","")
    value,uncertainty=reference["value"],reference["absolute_error"]
    get(reference,"covers_model_form",false)===true &&
        get(reference,"kind","")=="independent_reference_interval" &&
        card_text(get(reference,"source",nothing)) && card_text(get(reference,"uncertainty_basis",nothing)) &&
        all(x->x isa String && occursin(r"^[0-9a-f]{64}$",x),(independent,receipt,implementation,
            reference["concept_fingerprint"],reference["mainline_task_sha256"])) &&
        allunique((implementation,independent,receipt)) &&
        all(x->card_number(x) && x>=0,(value,uncertainty,bound["worst_value"])) &&
        reference["unit"]==bound["unit"]==HIFI_ENGINEERING_UNITS[name] &&
        reference["observed_sha256"]==discovery_contract_digest(bound) &&
        get(reference,"time_start_s",nothing)==bound["time_start_s"] &&
        get(reference,"time_end_s",nothing)==bound["time_end_s"] &&
        !haskey(bound,"upper_bound") && !haskey(bound,"envelope_provenance") &&
        !get(bound,"reference_envelope",false) ||
        card_fail("hifi_uncertainty","independent reference does not cover the measured engineering quantity")
    # Triangle inequality from an independent two-sided absolute error.
    upper=bound["worst_value"]+abs(value-bound["worst_value"])+uncertainty
    isfinite(upper) || card_fail("hifi_uncertainty","nonfinite independent engineering interval")
    enclosed=merge(bound,Dict("upper_bound"=>upper))
    proof=Dict{String,Any}("measurement"=>name,"kind"=>"independent_model_enclosure",
        "implementation_sha256"=>implementation,"reference_sha256"=>discovery_contract_digest(reference),
        "observation_sha256"=>discovery_contract_digest(enclosed),"source"=>reference["source"],
        "mainline_task_sha256"=>reference["mainline_task_sha256"],
        "concept_fingerprint"=>reference["concept_fingerprint"],"independent_reference"=>reference)
    (;enclosed,proof)
end

function bind_engineering_enclosures(bounds,error,subject,task;
        references=nothing,validation_index=nothing)
    if references===nothing
        oracle=TOML.parsefile(joinpath(@__DIR__,"..","models","oracles","registry.toml"))["l5_plant_3d_fea_bop"]
        references=get(oracle,"independent_reference_intervals",Any[])
    end
    isempty(references) && return bounds,error
    index=isnothing(validation_index) ? engineering_validation_index() : validation_index
    approved,implementation=index
    validations=Dict{String,Any}()
    enriched=copy(bounds)
    for ref in references
        get(ref,"kind",nothing)=="independent_reference_interval" || continue
        ref["concept_fingerprint"]==subject && ref["mainline_task_sha256"]==task || continue
        name=ref["measurement"]
        haskey(bounds,name) && ref["observed_sha256"]==discovery_contract_digest(bounds[name]) || continue
        isnothing(validation_index) && !registered_engineering_reference(ref,implementation) && continue
        (;enclosed,proof)=engineering_enclosure(bounds[name],ref,implementation)
        discovery_contract_digest(proof) in approved ||
            card_fail("hifi_uncertainty","independent enclosure is not pinned for this implementation")
        !haskey(validations,name) || validations[name]==proof ||
            card_fail("hifi_scope","conflicting independent references for $name")
        validations[name]=proof
        enriched[name]=enclosed
    end
    isempty(validations) && return bounds,error
    combined=Dict{String,Any}("concept_fingerprint"=>subject,"mainline_task_sha256"=>task,
        "status"=>"bounded","partial"=>length(validations)<length(bounds),"validations"=>validations,
        "basis"=>"Independent reference intervals only for the individually bound measurements",
        "remaining_measurements"=>error)
    enriched,combined
end

function validated_engineering_upper(name,bound,error;validation_index=nothing)
    proof=get(get(error,"validations",Dict()),name,nothing)
    proof isa AbstractDict || return false
    approved,implementation=isnothing(validation_index) ? engineering_validation_index() : validation_index
    discovery_contract_digest(proof) in approved || return false
    if isnothing(validation_index)
        ref=get(proof,"independent_reference",nothing)
        registered_engineering_reference(ref,implementation) || return false
        measured=filter(p->first(p)!="upper_bound",bound)
        audit=engineering_enclosure(measured,ref,implementation)
        audit.proof==proof && audit.enclosed==bound || return false
    end
    get(proof,"kind","")=="independent_model_enclosure" &&
        get(proof,"implementation_sha256","")==implementation &&
        get(proof,"measurement","")==name &&
        get(proof,"observation_sha256","")==discovery_contract_digest(bound) &&
        all(k->get(proof,k,nothing) isa String && occursin(r"^[0-9a-f]{64}$",proof[k]),
            ("reference_sha256","mainline_task_sha256","concept_fingerprint")) &&
        proof["reference_sha256"]!=implementation && card_text(get(proof,"source",nothing)) &&
        haskey(bound,"time_start_s") && haskey(bound,"time_end_s") &&
        get(error,"mainline_task_sha256",nothing)==proof["mainline_task_sha256"] &&
        get(error,"concept_fingerprint",nothing)==proof["concept_fingerprint"]
end

function hifi_engineering_constraints(bounds,error,attachment;allow_reference=true,validation_index=nothing)
    rows=Dict{String,Any}()
    if attachment isa AbstractDict
        for (name,bound) in bounds
            source=attachment[name]
            row=hifi_engineering_constraints(Dict(name=>bound),source["model_error"],
                source["id"];allow_reference,validation_index)[name]
            row["selection"]=source
            rows[name]=row
        end
        return rows
    end
    for (name,bound) in bounds
        unit=get(HIFI_ENGINEERING_UNITS,name,nothing)
        unit!==nothing && bound isa AbstractDict && get(bound,"unit",nothing)==unit ||
            card_fail("hifi_engineering","unknown engineering measurement or unit: $name")
        value,limit=get(bound,"worst_value",nothing),get(bound,"threshold",nothing)
        if haskey(bound,"time_start_s") || haskey(bound,"time_end_s")
            t0,t1=get(bound,"time_start_s",nothing),get(bound,"time_end_s",nothing)
            card_number(t0) && card_number(t1) && 0<=t0<t1 ||
                card_fail("hifi_scope","invalid engineering observation window")
        end
        card_number(value) && value>=0 && card_number(limit) && limit>0 ||
            card_fail("hifi_engineering","invalid engineering observation or limit: $name")
        marked=get(bound,"reference_envelope",false)
        marked isa Bool && (!marked || name in HIFI_REFERENCE_WALL_BOUNDS) ||
            card_fail("hifi_engineering","reference envelope applies only to first-wall measurements")
        template=haskey(bound,"envelope_provenance")
        if template || haskey(bound,"envelope_sha256")
            card_text(get(bound,"envelope_provenance",nothing)) &&
                occursin(r"^[0-9a-f]{64}$",get(bound,"envelope_sha256","")) &&
                (marked || name in ("magnet_support_von_mises_Pa","magnet_winding_elastic_strain")) ||
                card_fail("hifi_scope","incomplete or unrelated reference installation")
        end
        reference=marked || template
        reference && !allow_reference && card_fail("hifi_scope","template evidence on explicit hardware")
        upper=get(bound,"upper_bound",nothing)
        claimed=error["status"]=="bounded" && (upper!==nothing || !get(error,"partial",false))
        !claimed || (card_number(upper) && upper>=value) ||
            card_fail("hifi_engineering","missing or invalid upper enclosure: $name")
        bounded=claimed && validated_engineering_upper(name,bound,error;validation_index)
        margin=limit-value
        lower=bounded ? limit-upper : "unknown"
        decision,reason=if reference
            ("unknown","Reference installation measurement only; explicit hardware evidence required")
        elseif margin<0
            ("not_met","the measured finite-window value exceeds its engineering limit")
        elseif !bounded
            ("unknown","the engineering observation has unquantified model error")
        elseif lower<0
            ("unknown","the engineering enclosure crosses its physical limit")
        else
            ("met","the declared engineering enclosure meets its limit")
        end
        rows[name]=Dict("unit"=>unit,"comparison"=>"<=","threshold"=>limit,"worst_value"=>value,
            "margin"=>margin,"margin_lower"=>(reference ? "unknown" : lower),"status"=>decision,"reason"=>reason,
            "support_margin_span"=>(bounded ? [lower,margin] : [margin,margin]),"threshold_basis"=>error["basis"],
            "model"=>"l5_plant_3d_fea_bop","hifi_attachment"=>attachment)
        if bounded
            rows[name]["independent_measurement"]=Dict("bound"=>bound,"model_error"=>error)
        end
        reference && (rows[name]["reference_envelope"]=true)
        if template
            rows[name]["envelope_provenance"]=bound["envelope_provenance"]
            rows[name]["envelope_sha256"]=bound["envelope_sha256"]
            rows[name]["installation_status"]=margin<0 ? "not_met" : "unknown"
        end
    end
    rows
end

function prepare_hifi_attachment(raw,digest;published_attachment=false)
    id=String(raw["id"])
    valid_card_id(id) && raw["schema"]==HIFI_ATTACHMENT_SCHEMA ||
        card_fail("hifi_schema","invalid high-fidelity attachment identity")
    validate_oracle_provenance(raw;published_attachment)
    target=String(raw["category"])
    fingerprint=get(raw,"concept_fingerprint",nothing)
    fingerprint isa AbstractString && occursin(r"^[0-9a-f]{64}$",fingerprint) ||
        card_fail("hifi_scope","attachment requires the evaluated concept fingerprint")
    evidence=raw["evidence"]
    evidence isa AbstractDict && !isempty(evidence) || card_fail("hifi_evidence","empty physical evidence")
    discovery_contract_digest(evidence)==raw["evidence_sha256"] || card_fail("hifi_evidence","physical evidence digest differs")
    error=raw["model_error"]
    error isa AbstractDict && get(error,"status","") in ("bounded","unknown") && card_text(get(error,"basis",nothing)) ||
        card_fail("hifi_uncertainty","attachment requires explicit model uncertainty")
    if haskey(raw,"mainline_task_sha256")
        key=raw["mainline_task_sha256"]
        key isa String && occursin(r"^[0-9a-f]{64}$",key) || card_fail("hifi_scope","invalid task digest")
    end
    domain=get(raw,"domain_box",Dict())
    domain isa AbstractDict && all(v->v isa AbstractVector && length(v)==2 && all(card_number,v) && v[1]<=v[2],values(domain)) ||
        card_fail("hifi_scope","invalid attachment domain box")
    allowed=target=="neutron_transport" ? ("neutron_transport",) :
        target=="toroidal_equilibrium" ? ("toroidal_equilibrium","vacuum_open_connection") :
        target=="plant_engineering" ? ("engineering_bounds",) :
        target=="alpha_orbit_confinement" ? ("alpha_orbit_confinement",) : ("hybrid_alpha_heat",)
    issubset(keys(evidence),allowed) || card_fail("hifi_scope","evidence uses an unrelated physics slot")
    all(v->v isa AbstractDict && !isempty(v),values(evidence)) ||
        card_fail("hifi_evidence","physical attachments must be nonempty tables")
    target=="plant_engineering" && hifi_engineering_constraints(evidence["engineering_bounds"],error,id)
    target=="alpha_orbit_confinement" && hifi_alpha_orbit_constraints(evidence[target],error,id)
    require_portable_card(raw)
    (;id,digest,kind="hifi_attachment_record",target,tier="independent_reference",
        form_status=String(error["status"]),evidence=copy(evidence),raw)
end

function hifi_attachment_index(directory)
    path=joinpath(directory,"library.toml")
    isfile(path) || return Dict{String,String}()
    Dict{String,String}(get(TOML.parsefile(path),"attachments",Dict()))
end

const HIFI_REVIEW_SCHEMA = "fusionconcept_hifi_review_v1"
const HIFI_REVIEW_SLOT = "hifi_review_bundle"
const HIFI_REVIEW_MANIFEST = joinpath(@__DIR__,"..","models","oracles","l5_full","l5_full_oracle_manifest.toml")

# Component entries are squared norms, not energy credited to the reactor.
function check_hybrid_components(row,clock,t,mode,near,fail)
    q=get(row,"component_support",nothing)
    initial=get(row,"initial_norm_sqrt_J",nothing)
    growth=get(row,"growth_rate_support_s",nothing)
    seed=get(row,"relative_seed",nothing)
    all(v->v isa AbstractVector && length(v)==3,(q,initial,growth)) &&
        card_number(seed) && 0<seed<1 && clock isa AbstractVector || fail()
    names=("coarse_amplification","half_seed_amplification","refined_amplification")
    for i in 1:3
        p=q[i]
        a=get(row,names[i],nothing)
        amp=i==1 ? seed : seed/2
        steps=(length(clock)-1)*(i==3 ? 2 : 1)
        p isa AbstractDict && get(p,"mode",nothing)===mode && get(p,"steps",nothing)===steps &&
            get(p,"relative_seed_pair",nothing)==[amp,-amp] &&
            get(p,"start_offset_s",nothing)===0.0 &&
            all(k->card_number(get(p,k,nothing)),("end_offset_s","step_s")) &&
            near(p["end_offset_s"],t) && near(p["step_s"]*steps,t) &&
            a isa AbstractVector && length(a)==length(clock) && all(x->card_number(x) && x>0,a) &&
            first(a)==1 && card_number(initial[i]) && initial[i]>0 && card_number(growth[i]) &&
            isapprox(log(last(a)),growth[i]*t;rtol=1e-10,atol=64eps()) || fail()
        discovery_contract_digest(filter(kv->first(kv)!="component_sha256",p))==get(p,"component_sha256",nothing) || fail()
        for (key,gain) in (("initial",1.),("final",last(a)))
            parts=get(p,key,nothing)
            parts isa AbstractDict && length(parts)==3 &&
                all(k->card_number(get(parts,k,nothing)) && parts[k]>=0,("kinetic_J","magnetic_J","compressive_J")) &&
                near(sqrt(sum(values(parts))),initial[i]*gain) || fail()
            key=="initial" && (!iszero(parts["magnetic_J"]) || parts["kinetic_J"]<=0) && fail()
        end
    end
    near(initial[1],2initial[2]) && near(initial[2],initial[3]) || fail()
    for (k,i) in (("amplitude_difference",1),("time_step_difference",2))
        card_number(get(row,k,nothing)) && near(row[k],maximum(abs.(row[names[i]].-row[names[i+1]]))) || fail()
    end
end

# Validate the observation itself before reducing an authenticated review.
# Never interpret finite axial seeds as the full DAE singular-vector response.
function hybrid_window_summary(evidence)
    h=get(evidence,"hybrid_perturbation_window",nothing)
    h===nothing && return nothing
    fail()=card_fail("hifi_evidence","inconsistent Hybrid perturbation observations")
    h isa AbstractDict || fail()
    t=get(h,"observed_duration_s",nothing)
    requested=get(h,"requested_duration_s",nothing)
    all(card_number,(t,requested)) && min(t,requested)>0 || fail()
    near(x,y)=isapprox(x,y;rtol=1e-12,atol=0)
    get(h,"covers_window",nothing)===near(t,requested) && get(h,"decision",nothing)=="unknown" || fail()
    rows=get(h,"modes",nothing)
    rows isa AbstractVector || fail()
    components=haskey(h,"direction_comparison") || any(r->r isa AbstractDict && haskey(r,"component_support"),rows)
    components && get(h,"direction_comparison",nothing)!="unmapped" && fail()
    modes=Int[]
    rates=Float64[]
    for row in rows
        row isa AbstractDict || fail()
        mode=get(row,"mode",nothing)
        mode isa Integer && !(mode isa Bool) && mode>0 && mode ∉ modes || fail()
        push!(modes,mode)
        dt=get(row,"refined_step_s",nothing)
        growth=get(row,"window_growth_rate_s",nothing)
        a=get(row,"refined_amplification",nothing)
        a isa AbstractVector && length(a)>1 && first(a)==1 &&
            all(x->card_number(x) && x>0,a) && card_number(dt) && card_number(growth) &&
            near(2dt*(length(a)-1),t) && isapprox(log(last(a)),growth*t;rtol=1e-10,atol=64eps()) || fail()
        if haskey(h,"sample_offsets_s")
            clock=h["sample_offsets_s"]
            clock isa AbstractVector && length(clock)==length(a) &&
                all(i->card_number(clock[i]) && near(clock[i],2dt*(i-1)),eachindex(a)) || fail()
        end
        components && check_hybrid_components(row,get(h,"sample_offsets_s",nothing),t,mode,near,fail)
        push!(rates,log(last(a))/t)
    end
    if haskey(h,"requested_modes") && get(h,"status",nothing)=="computed"
        h["requested_modes"]==modes || fail()
    end
    if !isempty(rates)
        peak=get(h,"maximum_sampled_growth_rate_s",nothing)
        card_number(peak) && near(peak,maximum(rates)) || fail()
    end
    (;observed_duration_s=Float64(t),requested_duration_s=Float64(requested),
        sampled_modes=Tuple(modes),growth_rate_s=Tuple(rates),component_support_checked=components && !isempty(rows))
end

function check_neutral_observation(obs,config,duration)
    fail()=card_fail("hifi_evidence","inconsistent neutral valve, isotope inventory or review clock")
    same(x,y)=card_number(x) && card_number(y) && isapprox(x,y;rtol=1e-10,atol=0.)
    fuel=get(config,"dt_fuel",Dict())
    peak=get(fuel,"external_SOL_neutral_particles_s",nothing)
    card_number(peak) && peak>=0 && obs["peak_atoms_s"]==peak &&
        obs["closed_valve"]===iszero(peak) && card_number(obs["start_s"]) && iszero(obs["start_s"]) &&
        card_number(obs["end_s"]) && isapprox(obs["end_s"],duration;rtol=1e-12,atol=0.) && duration>0 &&
        all(k->card_number(obs[k]) && obs[k]>=0,("edge_neutral_gas_particles_s","edge_neutral_gas_J")) || fail()
    ions=zeros(2); swaps=zeros(2); heat=cursor=0.
    pair(v)=v isa AbstractVector && length(v)==2 && all(card_number,v)
    for s in obs["meter_steps"]
        a,b=s["start_s"],s["end_s"]
        card_number(a) && card_number(b) && a==cursor && b>a &&
            pair(s["ionized_atoms"]) && all(>=(0),s["ionized_atoms"]) &&
            card_number(s["enthalpy_J"]) && s["enthalpy_J"]>=0 || fail()
        ions .+= s["ionized_atoms"]
        heat+=s["enthalpy_J"]; cursor=b
        if !iszero(peak)
            pair(s["cx_net_ions"]) && pair(s["ion_J"]) && all(>=(0),s["ion_J"]) &&
                same(sum(s["ion_J"]),s["enthalpy_J"]) || fail()
            swaps .+= s["cx_net_ions"]
        else
            !haskey(s,"cx_net_ions") && !haskey(s,"ion_J") || fail()
        end
    end
    cursor==obs["end_s"] && same(heat,obs["edge_neutral_gas_J"]) &&
        same(sum(ions),obs["edge_neutral_gas_particles_s"]*duration) || fail()
    if iszero(peak)
        iszero(obs["edge_neutral_gas_particles_s"]) && iszero(obs["edge_neutral_gas_J"]) &&
            !any(k->haskey(obs,k),("initial_pairs","remaining_pairs","admitted_pairs","mainline_admitted_pairs","D","T","intervals")) || fail()
        return
    end
    valve=fuel["external_SOL_neutral_source"]
    valve["model"]=="finite_neutral_inventory" && valve["initial_pairs"]==obs["initial_pairs"] || fail()
    start=get(valve,"startup_s",0.); stop=get(valve,"shutdown_s",Inf)
    rise=get(valve,"startup_ramp_s",0.); fall=get(valve,"shutdown_ramp_s",0.)
    start+rise<=stop-fall || fail()
    # Integrate each affine segment separately, including windows crossing a ramp knot.
    function dose(a,b)
        u=clamp(start,a,b); v=clamp(start+rise,a,b)
        x=clamp(stop-fall,a,b); y=clamp(stop,a,b)
        up=v>u ? (v-u)*((v-start)+(u-start))/(2rise) : 0.
        down=y>x ? (y-x)*((stop-y)+(stop-x))/(2fall) : 0.
        (peak/2)*(up+(x-v)+down)
    end
    cursor=0.; total=0.
    length(obs["intervals"])==length(obs["meter_steps"]) || fail()
    for (row,meter) in zip(obs["intervals"],obs["meter_steps"])
        a,b=row["start_s"],row["end_s"]
        card_number(a) && card_number(b) && a==cursor && b>a &&
            isapprox(a,meter["start_s"];rtol=1e-12,atol=0.) && isapprox(b,meter["end_s"];rtol=1e-12,atol=0.) || fail()
        for (src,port) in (("shell_ionized_atoms","ionized_atoms"),("shell_cx_net_ions","cx_net_ions"))
            pair(get(row,src,nothing)) && all(i->isapprox(row[src][i],meter[port][i];rtol=8eps(Float64),atol=0.),1:2) || fail()
        end
        n=dose(a,b)
        same(row["mainline_admitted_pairs"],n) && same(row["l5_admitted_pairs"],n) || fail()
        total+=n; cursor=b
    end
    cursor==obs["end_s"] && same(total,obs["admitted_pairs"]) && same(total,obs["mainline_admitted_pairs"]) &&
        card_number(obs["remaining_pairs"]) && obs["remaining_pairs"]>=0 &&
        obs["remaining_pairs"]==valve_remaining_pairs(valve,peak/2,obs["initial_pairs"],0.,cursor) &&
        same(total+obs["remaining_pairs"],obs["initial_pairs"]) || fail()
    for (i,k) in enumerate(("D","T"))
        r=obs[k]["l5"]
        # These are two representations of the same nonnegative count, not two independent solves.
        same(ions[i],r["ionized"]) && isapprox(ions[i],r["ionized"];rtol=8eps(Float64),atol=0.) &&
            same(swaps[i],r["cx"]) || fail()
    end
    for solver in ("mainline","l5")
        side=[obs[k][solver] for k in ("D","T")]
        for r in side
            all(k->card_number(r[k]) && r[k]>=0,("initial","mobile","wall","ionized","pump","escape")) &&
                same(r["effective"],r["ionized"]+r["cx"]) &&
                same(r["initial"]+total,r["mobile"]+r["wall"]+r["effective"]+r["pump"]+r["escape"]) || fail()
        end
        same(side[1]["cx"],-side[2]["cx"]) || fail()
    end
    same(obs["edge_neutral_gas_particles_s"]*duration,sum(obs[k]["l5"]["ionized"] for k in ("D","T"))) || fail()
    nothing
end

"""A review read from the published attachment index and bound to the L5 manifest.

The independent publisher supplies the attachment file digest in library.toml.
Review records use a separate kind from model-card drafts and are never admitted
by the draft publisher. Only immutable evidence is retained after verification.
"""
struct AuthenticatedHiFiReview
    id::String
    digest::String
    fingerprint::String
    manifest_sha256::String
    task_sha256::Union{Nothing,String}
    assessment_mode::String
    roundtrip_passed::Bool
    pillars_closed::Bool
    l5_gain_lower::Union{Nothing,Float64}
    l5_operating_regime::String
    input_case_label::Union{Nothing,String}
    period_limits::Dict{String,Float64}
    hybrid_summary::Union{Nothing,NamedTuple}
    neutral_observation_toml::Union{Nothing,String}

    function AuthenticatedHiFiReview(bytes::Vector{UInt8},digest::AbstractString,manifest_path::AbstractString)
        card_content_digest(bytes)==digest || card_fail("hifi_evidence","published review file digest differs")
        raw=TOML.parse(String(copy(bytes)))
        id=get(raw,"id","")
        valid_card_id(id) && get(raw,"kind","")=="hifi_review_record" &&
            get(raw,"schema","")==HIFI_REVIEW_SCHEMA && get(raw,"category","")==HIFI_REVIEW_SLOT ||
            card_fail("hifi_schema","invalid high-fidelity review identity")
        fingerprint=get(raw,"concept_fingerprint","")
        fingerprint isa AbstractString && occursin(r"^[0-9a-f]{64}$",fingerprint) ||
            card_fail("hifi_scope","review requires the evaluated concept fingerprint")
        evidence=get(raw,"evidence",nothing)
        evidence isa AbstractDict && discovery_contract_digest(evidence)==get(raw,"evidence_sha256",nothing) ||
            card_fail("hifi_evidence","review evidence digest differs")
        get(evidence,"concept_fingerprint",nothing)==fingerprint ||
            card_fail("hifi_scope","review scope differs from the signed evidence")

        manifest_bytes=read(manifest_path)
        manifest_digest=card_sha(manifest_bytes)
        get(evidence,"l5_full_oracle_manifest_sha256",nothing)==manifest_digest ||
            card_fail("hifi_evidence","review L5 manifest digest differs")
        envelope=TOML.parse(String(manifest_bytes))
        payload=get(envelope,"payload",nothing)
        payload isa AbstractDict && get(payload,"schema","")=="l5_full_portable_oracles_v1" &&
            discovery_contract_digest(payload)==get(envelope,"sha256",nothing) ||
            card_fail("hifi_evidence","review L5 manifest has invalid provenance")

        mode=get(evidence,"assessment_mode",nothing)
        roundtrip=get(evidence,"mainline_l5_roundtrip_passed",nothing)
        closed=get(evidence,"l5_full_all_physics_pillars_closed",nothing)
        mode isa AbstractString && roundtrip isa Bool && closed isa Bool &&
            (!closed || get(payload,"l5_full_all_physics_pillars_closed",false)===true) ||
            card_fail("hifi_evidence","invalid review decision or unsupported L5 closure")
        gain=get(evidence,"l5_Q_eng_lower","unknown")
        gain=="unknown" || card_number(gain) || card_fail("hifi_evidence","invalid L5 engineering gain")
        regime=get(evidence,"l5_operating_regime","unverified")
        regime isa AbstractString || card_fail("hifi_evidence","invalid L5 operating regime")
        task_sha=get(evidence,"mainline_task_sha256",nothing)
        task_sha===nothing || (task_sha isa String && occursin(r"^[0-9a-f]{64}$",task_sha)) ||
            card_fail("hifi_scope","invalid mainline comparison task digest")
        # Historical evidence remains readable. A positive same-task decision
        # needs the task that owned its duration, support and plant boundary.
        limits=get(evidence,"periodic_necessary_conditions",Dict())
        limits isa AbstractDict && all(k in ("shaft_shortfall_J","tritium_shortfall_atoms",
            "feed_atoms","pumped_atoms","lost_atoms","burned_atoms","bred_atoms") &&
            card_number(v) for (k,v) in limits) || card_fail("hifi_evidence","invalid periodic port diagnostics")
        isempty(limits) || (task_sha!==nothing && get(evidence,"declared_window_matches_review",false)===true &&
            get(evidence,"declared_task_matches_review",false)===true) ||
            card_fail("hifi_scope","period diagnostics require matching task and duration")
        matched=roundtrip && task_sha!==nothing &&
            get(evidence,"requested_mainline_task_sha256",nothing)==task_sha &&
            get(evidence,"declared_window_matches_review",false)===true &&
            get(evidence,"declared_task_matches_review",false)===true
        qualified=matched && mode=="mainline_live_solve" && closed && regime in ("steady","closed_cycle")
        neutral=get(evidence,"neutral_inventory",nothing)
        neutral===nothing || (matched && neutral isa AbstractDict) ||
            card_fail("hifi_scope","neutral observations require the original task and window")
        new(id,digest,fingerprint,manifest_digest,task_sha,mode,matched,
            qualified,qualified && gain!="unknown" ? Float64(gain) : nothing,regime,
            get(evidence,"input_case_label",nothing),Dict{String,Float64}(limits),hybrid_window_summary(evidence),
            neutral===nothing ? nothing : sprint(io->TOML.print(io,neutral)))
    end
end

function authenticate_hifi_review(config,review::AuthenticatedHiFiReview;task=nothing)
    review.fingerprint==review_subject_fingerprint(original_hifi_subject(config,review.input_case_label)) ||
        card_fail("hifi_scope","review fingerprint differs from the evaluated concept")
    task===nothing || review.task_sha256===nothing || review.task_sha256==concept_task_digest(task,config) ||
        card_fail("hifi_scope","review belongs to a different mainline comparison task")
    source=get(get(config,"dt_fuel",Dict()),"external_SOL_neutral_source",Dict())
    if review.neutral_observation_toml!==nothing
        duration=task===nothing ? config["run"]["duration_s"] : task.duration_s
        check_neutral_observation(TOML.parse(review.neutral_observation_toml),config,duration)
    elseif review.roundtrip_passed && get(source,"model",nothing)=="finite_neutral_inventory"
        card_fail("hifi_evidence","missing finite neutral inventory in matched review")
    end
    review
end

authenticated_hifi_evidence(::Nothing)=nothing
function authenticated_hifi_evidence(review::AuthenticatedHiFiReview)
    evidence=Dict{String,Any}(
    "id"=>review.id,"attachment_sha256"=>review.digest,"concept_fingerprint"=>review.fingerprint,
    "l5_full_oracle_manifest_sha256"=>review.manifest_sha256,"assessment_mode"=>review.assessment_mode,
    "l5_Q_eng_lower"=>something(review.l5_gain_lower,"unknown"),"l5_operating_regime"=>review.l5_operating_regime,
    "mainline_l5_roundtrip_passed"=>review.roundtrip_passed,"l5_full_all_physics_pillars_closed"=>review.pillars_closed,
    "mainline_task_sha256"=>something(review.task_sha256,"unbound"))
    if review.neutral_observation_toml!==nothing
        evidence["neutral_inventory"]=TOML.parse(review.neutral_observation_toml)
    end
    h=review.hybrid_summary
    if h!==nothing
        evidence["hybrid_observation"]=Dict{String,Any}(
            "observed_duration_s"=>h.observed_duration_s,"requested_duration_s"=>h.requested_duration_s,
            "window_ratio"=>h.observed_duration_s/h.requested_duration_s,
            "component_support_checked"=>h.component_support_checked,"direction_comparison"=>"unmapped",
            "sampled_modes"=>collect(h.sampled_modes),"growth_rate_s"=>collect(h.growth_rate_s),
            "scope"=>"paired axial velocity seeds only, not a matched DAE mode or global certificate")
    end
    evidence
end

"""Verify a standalone review and publish its file before exposing its library index entry."""
function publish_hifi_review_to_library!(directory,review_path;manifest_path=HIFI_REVIEW_MANIFEST,
        attachments=Dict{String,Vector{UInt8}}())
    bytes=read(review_path)
    review=AuthenticatedHiFiReview(bytes,card_content_digest(bytes),manifest_path)
    folder=mkpath(joinpath(directory,"attachments"))
    index_path=joinpath(directory,"library.toml")
    additions=Dict(review.id=>(review.digest,bytes))
    for (id,content) in attachments
        digest=card_content_digest(content)
        record=prepare_hifi_attachment(TOML.parse(String(copy(content))),digest)
        record.id==id && !haskey(additions,id) || card_fail("hifi_schema","duplicate or renamed attachment")
        additions[id]=(digest,content)
    end
    function replace_file(write_file,target)
        temp,io=mktemp(dirname(target))
        try
            write_file(io)
            close(io)
            Base.Filesystem.rename(temp,target)
        finally
            isopen(io) && close(io)
            isfile(temp) && rm(temp)
        end
    end
    lock(current_registry_context().lock) do
        metadata=isfile(index_path) ? TOML.parsefile(index_path) :
            Dict{String,Any}("schema"=>1,"cards"=>Dict{String,String}())
        index=get!(metadata,"attachments",Dict{String,String}())
        # Files are immutable. Expose the review and all its dependencies
        # together by replacing the index once, even after a partial write.
        for (id,(digest,_)) in additions
            get(index,id,digest)==digest || card_fail("duplicate_id",id)
            path=joinpath(folder,id*".toml")
            !islink(path) || card_fail("hifi_evidence","attachment path must be a regular file")
            !isfile(path) || card_content_digest(read(path))==digest || card_fail("unindexed_card_conflict",id)
        end
        changed=false
        for (id,(digest,content)) in additions
            path=joinpath(folder,id*".toml")
            isfile(path) || replace_file(io->write(io,content),path)
            changed |= !haskey(index,id)
            index[id]=digest
        end
        changed && replace_file(io->TOML.print(io,metadata;sorted=true),index_path)
    end
    review
end

function load_hifi_attachments(directory;manifest_path=HIFI_REVIEW_MANIFEST)
    index=hifi_attachment_index(directory)
    map(sort!(collect(keys(index)))) do id
        valid_card_id(id) || card_fail("hifi_schema","invalid library attachment ID")
        path=joinpath(directory,"attachments",id*".toml")
        isfile(path) && !islink(path) || card_fail("hifi_evidence","missing attachment file")
        bytes=read(path)
        card_content_digest(bytes)==index[id] || card_fail("hifi_evidence","library attachment digest differs")
        raw=TOML.parse(String(copy(bytes)))
        record=get(raw,"kind","")=="hifi_review_record" ? AuthenticatedHiFiReview(bytes,index[id],manifest_path) :
            prepare_hifi_attachment(raw,index[id];published_attachment=true)
        record.id==id || card_fail("hifi_schema","attachment index ID differs")
        record
    end
end

function select_hifi_measurement!(choices,key,level,value,record,status;error=record.raw["model_error"])
    entries=get!(choices,key,Dict{Int,Any}())
    item=(;value,error,id=record.id,status,input_case_label=get(record.raw,"input_case_label",nothing))
    if haskey(entries,level)
        prior=entries[level]
        prior.value==value && prior.error==item.error ||
            card_fail("hifi_scope","conflicting evidence for $key at fidelity $level")
        prior.id<=item.id && return
    end
    for (prior_level,prior) in entries
        for field in ("threshold","prompt_loss_limit","material","envelope_provenance","envelope_sha256",
                      "reference_envelope","duration_s","time_start_s","time_end_s")
            if field=="time_end_s" && level!=prior_level && key in keys(HIFI_ENGINEERING_UNITS)
                short,long=level>prior_level ? (prior.value,value) : (value,prior.value)
                # A full qualification can extend the same screening prefix.
                # The earlier measurement remains in the veto history.
                if get(short,"time_start_s",nothing)==get(long,"time_start_s",nothing)==0 &&
                        haskey(short,field) && haskey(long,field) && 0<short[field]<=long[field]
                    continue
                end
            end
            get(prior.value,field,nothing)==get(value,field,nothing) ||
                card_fail("hifi_scope","different measurement boundaries for $key")
        end
    end
    entries[level]=item
end

function engineering_veto_corrected(name,latest,prior,level;validation_index=nothing)
    latest.status=="met" && prior.status=="not_met" && name in keys(HIFI_ENGINEERING_UNITS) || return false
    validated_engineering_upper(name,latest.value,latest.error;validation_index) || return false
    proof=latest.error["validations"][name]
    ref=get(proof,"independent_reference",nothing)
    ref isa AbstractDict || return false
    # Only an independently pinned correction to this exact measurement
    # may resolve a contradiction. The veto remains in the history.
    corrections=get(ref,"invalidated_measurements",nothing)
    corrections isa AbstractDict || return false
    previous=get(corrections,prior.id,nothing)
    previous isa AbstractDict && get(previous,"fidelity",nothing)==level &&
        get(previous,"observation_sha256",nothing)==discovery_contract_digest(prior.value) &&
        card_text(get(previous,"reason",nothing)) || return false
    observed=copy(latest.value)
    delete!(observed,"upper_bound")
    audit=engineering_enclosure(observed,ref,proof["implementation_sha256"])
    audit.proof==proof && audit.enclosed==latest.value
end

function selected_hifi_measurement(entries;name="",validation_index=nothing)
    levels=sort!(collect(keys(entries));rev=true)
    newest=first(levels)
    corrected=Set(i for i in levels if i<newest && engineering_veto_corrected(
        name,entries[newest],entries[i],i;validation_index))
    veto=findfirst(i->entries[i].status=="not_met" && i ∉ corrected,levels)
    level=isnothing(veto) ? newest : levels[veto]
    chosen=entries[level]
    reason=!isnothing(veto) ? "observed violation has no independent invalidation" :
        isempty(corrected) ? "highest applicable fidelity" : "independently reviewed correction of the earlier measurement"
    source=Dict{String,Any}("id"=>chosen.id,"model_error"=>chosen.error,"l5_fidelity"=>level,"reason"=>reason,
        "history"=>[Dict("id"=>entries[i].id,"status"=>entries[i].status,"l5_fidelity"=>i) for i in levels])
    if get(chosen,:input_case_label,nothing)!==nothing && haskey(chosen.error,"validations")
        source["input_case_label"]=chosen.input_case_label
    end
    if !isempty(corrected)
        source["corrected_measurements"]=[entries[i].id for i in levels if i in corrected]
        source["correction_proof_sha256"]=discovery_contract_digest(entries[newest].error["validations"][name])
    end
    chosen.value,source
end

function apply_hifi_attachments(config,records;task=nothing,validation_index=nothing)
    fingerprint=discovery_contract_digest(config)
    applied=String[]
    candidate=deepcopy(config)
    changes=Dict{String,Any}()
    levels=Dict{String,Int}()
    choices=Dict{String,Dict{Int,Any}}()
    requested=task===nothing ? nothing : concept_task_digest(task,config)
    matched_tasks=Set{Union{Nothing,String}}()
    seen=Dict{Tuple{String,Int},Any}()
    for record in records
        record isa AuthenticatedHiFiReview && continue
        raw=record.raw
        hifi_attachment_applies(raw,config,requested;fingerprint) || continue
        bound_task=get(raw,"mainline_task_sha256",nothing)
        push!(matched_tasks,bound_task)
        length(matched_tasks)==1 || card_fail("hifi_scope","ambiguous tasks for unscoped attachment load")
        level=get(raw,"l5_fidelity",0)
        level isa Int && 0<=level<=3 || card_fail("hifi_evidence","invalid L5 attachment fidelity")
        for (slot,value) in record.evidence
            if slot=="engineering_bounds"
                model_error=raw["model_error"]
                if haskey(model_error,"validations") && isnothing(bound_task)
                    model_error=Dict("status"=>"unknown","basis"=>"observation has no comparison task",
                        "reported_model_error"=>model_error)
                elseif haskey(model_error,"validations")
                    get(model_error,"concept_fingerprint",nothing)==raw["concept_fingerprint"] &&
                        get(model_error,"mainline_task_sha256",nothing)==bound_task ||
                        card_fail("hifi_scope","independent model enclosure belongs to another subject or task")
                end
                rows=hifi_engineering_constraints(value,model_error,record.id;
                    allow_reference=!haskey(config,"l5_verification"),validation_index)
                for (name,row) in rows
                    bound=value[name]
                    error=model_error
                    if task!==nothing && error["status"]=="bounded" &&
                       !(get(bound,"time_start_s",nothing)==0 && get(bound,"time_end_s",nothing)==task.duration_s)
                        error=Dict("status"=>"unknown","basis"=>"model enclosure does not cover the requested time window",
                            "reported_model_error"=>error)
                        row=hifi_engineering_constraints(Dict(name=>bound),error,record.id)[name]
                    end
                    select_hifi_measurement!(choices,name,level,bound,record,get(row,"installation_status",row["status"]);error)
                end
                continue
            elseif slot=="alpha_orbit_confinement"
                rows=hifi_alpha_orbit_constraints(value,raw["model_error"],record.id)
                if !isempty(rows) && haskey(value,"duration_s")
                    g=config["geometry"]
                    speed=sqrt(2*3.5e6*Types.SI_ELEMENTARY_CHARGE_C/6.6446573357e-27)
                    metric=get(g,"metric",nothing)
                    domain=metric=="toroidal" ? "circular_torus" : "cylinder"
                    metric in ("cylindrical","toroidal") && get(value,"orbit_domain",domain)==domain &&
                        value["prompt_loss_limit"]==get(g,"prompt_loss_limit",.5) &&
                        card_number(value["duration_s"]) &&
                        isapprox(value["duration_s"],3g["radius_m"]/speed;rtol=1e-12,atol=0) ||
                        card_fail("hifi_scope","alpha screen clock, domain or limit differs from this geometry")
                end
                status=isempty(rows) ? "unknown" : only(values(rows))["status"]
                select_hifi_measurement!(choices,slot,level,value,record,status)
                continue
            end
            get!(seen,(slot,level),(value,raw["model_error"]))==(value,raw["model_error"]) ||
                card_fail("hifi_scope","conflicting evidence for $slot")
            prior_level=get(levels,slot,-1)
            prior_level>level && continue
            changes[slot]=deepcopy(value)
            levels[slot]=level
        end
        push!(applied,record.id)
    end
    bounds=Dict{String,Any}()
    sources=Dict{String,Any}()
    for (name,entries) in choices
        value,source=selected_hifi_measurement(entries;name,validation_index)
        source["mainline_task_sha256"]=something(only(matched_tasks),"unbound")
        if name=="alpha_orbit_confinement"
            changes[name]=deepcopy(value)
            changes["alpha_orbit_provenance"]=deepcopy(merge(source,Dict("attachment"=>source["id"])))
        else
            bounds[name]=value
            sources[name]=source
        end
    end
    if !isempty(bounds)
        changes["engineering_bounds"]=deepcopy(Dict("bounds"=>bounds,"attachment"=>sources,
            "model_error"=>Dict("status"=>"unknown","basis"=>"see individual measurement sources")))
    end
    for (slot,value) in changes
        if slot in ("neutron_transport","toroidal_equilibrium")
            candidate["geometry"][slot]=value
        elseif slot=="vacuum_open_connection"
            haskey(candidate,"sol_two_zone") || card_fail("hifi_scope","open connection requires a declared SOL")
            candidate["sol_two_zone"][slot]=value
        else
            get!(candidate,"hifi_observations",Dict{String,Any}())[slot]=value
        end
    end
    review=nothing
    candidate_fingerprint=review_subject_fingerprint(candidate)
    task_sha=task===nothing ? nothing : concept_task_digest(task,candidate)
    for record in records
        record isa AuthenticatedHiFiReview || continue
        (record.fingerprint==candidate_fingerprint ||
            (record.input_case_label!==nothing && record.fingerprint==review_subject_fingerprint(
                original_hifi_subject(candidate,record.input_case_label)))) || continue
        task_sha===nothing || record.task_sha256===nothing || record.task_sha256==task_sha || continue
        if review!==nothing && task_sha!==nothing && (record.task_sha256===nothing)!=(review.task_sha256===nothing)
            record.task_sha256===nothing && continue
            filter!(!=(review.id),applied)
            review=nothing
        end
        review===nothing || card_fail("hifi_scope","multiple published reviews match this concept")
        review=record
        push!(applied,record.id)
    end
    (;config=candidate,applied,authenticated_hifi_review=review)
end
