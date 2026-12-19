const HIFI_ATTACHMENT_SCHEMA = "fusionconcept_hifi_attachment_v1"
const HIFI_ENGINEERING_UNITS=Dict("magnet_support_von_mises_Pa"=>"Pa",
    "magnet_winding_elastic_strain"=>"1","l5_divertor_peak_heat_flux"=>"W/m^2",
    "l5_first_wall_von_mises_Pa"=>"Pa","l5_first_wall_peak_temperature_K"=>"K")
const HIFI_REFERENCE_WALL_BOUNDS=("l5_first_wall_von_mises_Pa","l5_first_wall_peak_temperature_K")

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
    veto=resolved && lo>threshold
    reason=veto ? "Resolved prompt loss exceeds the limit even at the paired Wilson lower bound" :
        "Finite-window vacuum orbit screening excludes finite beta and collisional slowing down"
    Dict("l5_prompt_alpha_loss_fraction"=>Dict("unit"=>"1","comparison"=>"<=",
        "threshold"=>threshold,"worst_value"=>value,"margin"=>threshold-value,
        "status"=>veto ? "not_met" : "unknown","margin_lower"=>"unknown",
        "support_margin_span"=>[threshold-hi,threshold-lo],"reason"=>reason,
        "threshold_basis"=>error["basis"],"model"=>"l5_alpha_orbits","hifi_attachment"=>attachment))
end

function hifi_engineering_constraints(bounds,error,attachment;allow_reference=true)
    rows=Dict{String,Any}()
    for (name,bound) in bounds
        unit=get(HIFI_ENGINEERING_UNITS,name,nothing)
        unit!==nothing && bound isa AbstractDict && get(bound,"unit",nothing)==unit ||
            card_fail("hifi_engineering","unknown engineering measurement or unit: $name")
        value,limit=get(bound,"worst_value",nothing),get(bound,"threshold",nothing)
        card_number(value) && value>=0 && card_number(limit) && limit>0 ||
            card_fail("hifi_engineering","invalid engineering observation or limit: $name")
        marked=get(bound,"reference_envelope",false)
        marked isa Bool && (!marked || name in HIFI_REFERENCE_WALL_BOUNDS) ||
            card_fail("hifi_engineering","reference envelope applies only to first-wall measurements")
        reference=allow_reference && marked
        upper=get(bound,"upper_bound",nothing)
        bounded=error["status"]=="bounded" && (upper!==nothing || !get(error,"partial",false))
        !bounded || (card_number(upper) && upper>=value) ||
            card_fail("hifi_engineering","missing or invalid upper enclosure: $name")
        margin=limit-value
        lower=bounded ? limit-upper : "unknown"
        decision,reason=if reference
            ("unknown","Measured on a parametric reference first wall; an explicit candidate wall design is required for an engineering decision")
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
        reference && (rows[name]["reference_envelope"]=true)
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
    assessment_mode::String
    roundtrip_passed::Bool
    pillars_closed::Bool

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
        new(id,digest,fingerprint,manifest_digest,mode,roundtrip,closed)
    end
end

function authenticate_hifi_review(config,review::AuthenticatedHiFiReview)
    review.fingerprint==review_subject_fingerprint(config) ||
        card_fail("hifi_scope","review fingerprint differs from the evaluated concept")
    review
end

authenticated_hifi_evidence(::Nothing)=nothing
authenticated_hifi_evidence(review::AuthenticatedHiFiReview)=Dict{String,Any}(
    "id"=>review.id,"attachment_sha256"=>review.digest,"concept_fingerprint"=>review.fingerprint,
    "l5_full_oracle_manifest_sha256"=>review.manifest_sha256,"assessment_mode"=>review.assessment_mode,
    "mainline_l5_roundtrip_passed"=>review.roundtrip_passed,"l5_full_all_physics_pillars_closed"=>review.pillars_closed)

"""Verify a standalone review and publish its file before exposing its library index entry."""
function publish_hifi_review_to_library!(directory,review_path;manifest_path=HIFI_REVIEW_MANIFEST)
    bytes=read(review_path)
    review=AuthenticatedHiFiReview(bytes,card_content_digest(bytes),manifest_path)
    folder=mkpath(joinpath(directory,"attachments"))
    index_path=joinpath(directory,"library.toml")
    path=joinpath(folder,review.id*".toml")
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
        held=get(index,review.id,nothing)
        held===nothing || held==review.digest || card_fail("duplicate_id",review.id)
        !islink(path) || card_fail("hifi_evidence","review path must be a regular file")
        if isfile(path)
            card_content_digest(read(path))==review.digest || card_fail("unindexed_card_conflict",review.id)
        else
            replace_file(io->write(io,bytes),path)
        end
        if held===nothing
            index[review.id]=review.digest
            replace_file(io->TOML.print(io,metadata;sorted=true),index_path)
        end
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

function apply_hifi_attachments(config,records)
    fingerprint=discovery_contract_digest(config)
    applied=String[]
    candidate=deepcopy(config)
    changes=Dict{String,Any}()
    levels=Dict{String,Int}()
    for record in records
        record isa AuthenticatedHiFiReview && continue
        raw=record.raw
        raw["concept_fingerprint"]==fingerprint || continue
        matches=true
        for (path,(lo,hi)) in get(raw,"domain_box",Dict())
            value=foldl((row,key)->row isa AbstractDict ? get(row,key,nothing) : nothing,split(path,'.');init=config)
            matches &= card_number(value) && lo<=value<=hi
        end
        matches || continue
        level=get(raw,"l5_fidelity",0)
        level isa Int && 0<=level<=3 || card_fail("hifi_evidence","invalid L5 attachment fidelity")
        for (slot,value) in record.evidence
            if slot=="engineering_bounds" && haskey(config,"l5_verification") &&
                    any(b->get(b,"reference_envelope",false),values(value))
                card_fail("hifi_scope","reference wall evidence cannot replace an explicit candidate hardware measurement")
            end
            prior_level=get(levels,slot,-1)
            prior_level>level && continue
            observation=slot=="engineering_bounds" ?
                Dict("bounds"=>value,"model_error"=>raw["model_error"],"attachment"=>record.id) : value
            prior_level==level && changes[slot]!=observation && card_fail("hifi_scope","conflicting evidence for $slot")
            changes[slot]=deepcopy(observation)
            levels[slot]=level
            if slot=="alpha_orbit_confinement"
                changes["alpha_orbit_provenance"]=Dict("model_error"=>deepcopy(raw["model_error"]),"attachment"=>record.id)
            end
        end
        push!(applied,record.id)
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
    for record in records
        record isa AuthenticatedHiFiReview && record.fingerprint==candidate_fingerprint || continue
        review===nothing || card_fail("hifi_scope","multiple published reviews match this concept")
        review=record
        push!(applied,record.id)
    end
    (;config=candidate,applied,authenticated_hifi_review=review)
end
