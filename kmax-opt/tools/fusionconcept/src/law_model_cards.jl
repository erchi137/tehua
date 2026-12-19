using TOML

function IR._sem_context_is_limit(name,source,task)
    observations=get(task,"physical_observations",Dict())
    # A physical observation may appear on either side of a comparison
    # (for example the actual plasma elongation). Only ratings are inputs
    # the prediction must not read.
    forbidden(k)=Accounting.constraint_limit_port(k)
    forbidden(name) || forbidden(last(split(source,':'))) ||
        any(k->forbidden(k) && get(observations[k],"source",nothing)==source,keys(observations))
end

const MODEL_CARD_OPERATORS=Set((:constant,:add,:subtract,:multiply,:divide,:scale,:negate,
    :absolute,:minimum,:maximum,:power,:dimensionless_power,:exp,:log,:cell_integral,:pwlinear_1d,:boundary_cell))

# Round the exact affine endpoint outward; interior extrema are tabulated knots.
function IR._pwlinear_value(table,x::ModelInterval)
    xs,ys=table.xs,table.ys
    i,j=IR._pwlinear_segment(xs,x.lo),IR._pwlinear_segment(xs,x.hi)
    function endpoint(i,v)
        a,b,c,d=Rational{BigInt}.((xs[i],xs[i+1],ys[i],ys[i+1]))
        y=c+(Rational{BigInt}(v)-a)*(d-c)/(b-a)
        r=Float64(y)
        f=IR._pwlinear_value(table,v)
        (min(f,r>y ? prevfloat(r) : r),max(f,r<y ? nextfloat(r) : r))
    end
    a,b=endpoint(i,x.lo),endpoint(j,x.hi)
    lo,hi=min(a[1],b[1]),max(a[2],b[2])
    for k in i+1:j
        lo,hi=min(lo,ys[k]),max(hi,ys[k])
    end
    ModelInterval(lo,hi)
end

Types._positive_cell_measure(x::ModelInterval)=x.lo>0
Types._bounded_exp(x::ModelInterval)=ModelInterval(
    prevfloat(Types._bounded_exp(x.lo)),nextfloat(Types._bounded_exp(x.hi)))
Types._positive_log(x::ModelInterval)=ModelInterval(
    prevfloat(Types._positive_log(x.lo)),nextfloat(Types._positive_log(x.hi)))

card_fail(code,reason)=throw(ArgumentError("$code: $reason"))
card_number(v)=v isa Real && !(v isa Bool) && isfinite(v)
card_elements(x)=x isa AbstractArray ? x : (x,)
card_number_tree(v)=v isa AbstractArray ? all(card_number_tree,v) : card_number(v)
card_text(v)=v isa AbstractString && !isempty(strip(v))
function card_source(v)
    card_text(v) || return false
    url=match(r"^https://([a-z0-9]+(?:[.-][a-z0-9]+)*\.[a-z]{2,})/([^\s?#]+)(?:[?#][^\s]+)?$"i,v)
    url===nothing && return false
    host=lowercase(url[1])
    host in ("example.com","example.net","example.org","localhost") && return false
    host in ("doi.org","dx.doi.org") && return occursin(r"^10\.\d{4,9}/\S+$",url[2])
    true
end

valid_card_id(id)=occursin(r"^[a-z][a-z0-9_]*$",id)
card_sha(bytes)=bytes2hex(sha256(bytes))
card_content_digest(bytes)=card_sha(replace(String(copy(bytes)),"\r\n"=>"\n"))

function require_portable_card(value)
    if value isa AbstractString
        occursin(r"(?i)(?:(?:^|\s)[a-z]:[\\/]|\\\\|(?:^|\s)/[^\s]+|(?:^|[\s/])runs[\\/])",value) &&
            card_fail("local_path","model cards cannot refer to local paths or run artifacts")
    elseif value isa AbstractDict
        foreach(require_portable_card,values(value))
    elseif value isa AbstractVector
        foreach(require_portable_card,value)
    end
end

function card_type(raw; pointwise=false)
    unit,shape=String(raw["unit"]),Symbol(raw["shape"])
    type=TypeSpec(unit,shape;space=get(raw,"space",""),location=get(raw,"location",nothing),
        spatial_extents=get(raw,"spatial_extents",Int[]),component_extents=get(raw,"component_extents",Int[]))
    get(raw,"location",string(type.physical.shape.location))==string(type.physical.shape.location) ||
        card_fail("field_location","declared location disagrees with the port shape")
    type.physical.unit.scale==1 || card_fail("non_si_scale","use coherent SI units for $unit")
    type.physical.shape.location==:global || !isempty(type.physical.shape.spatial_extents) ||
        (pointwise && shape==:cells && haskey(raw,"spatial_extents")) ||
        card_fail("missing_field_extent","card ports must declare non-global extents")
    type
end

function card_port(type)
    shape=type.physical.shape
    Dict("unit"=>type.unit,"shape"=>string(type.shape),"space"=>shape.space,
        "location"=>string(shape.location),"spatial_extents"=>collect(Int,shape.spatial_extents),
        "component_extents"=>collect(Int,shape.component_extents),
        "si_exponents"=>string.(collect(type.physical.unit.dimension.exponents)))
end

card_signature(types)=Dict(k=>card_port(t) for (k,t) in types)
card_compatible(a,b)=a.physical.shape==b.physical.shape && a.physical.unit==b.physical.unit

const POINTWISE_CARD_OPS=(:constant,:add,:subtract,:multiply,:divide,:scale,:negate,:absolute,
    :minimum,:maximum,:power,:dimensionless_power,:exp,:log,:pwlinear_1d)
const PointwiseCardInstruction=NamedTuple{(:op,:left,:right,:arg_scale,:factor,:out_scale,:table),
    Tuple{Symbol,Int,Int,Float64,Float64,Float64,Any}}

function compile_pointwise_card(inputs,inferred,nodes,order,root,output)
    output.physical.shape.location===:cells || return nothing
    simple(t)=isempty(t.physical.shape.component_extents) && t.physical.shape.location in (:global,:cells)
    all(simple,values(inputs)) && all(simple,values(inferred)) || return nothing
    all(id->nodes[id].op in POINTWISE_CARD_OPS,order) || return nothing
    names=sort!(collect(keys(inputs)))
    fields=[inputs[name].physical.shape for name in names]
    slot=Dict("\$"*name=>i for (i,name) in enumerate(names))
    instructions=PointwiseCardInstruction[]
    for id in order
        node=nodes[id]
        op=node.op
        indices=[slot[ref] for ref in node.args]
        types=[(startswith(ref,'\$') ? inputs[ref[2:end]] : inferred[ref]).physical for ref in node.args]
        arg_scale=if op in (:add,:subtract,:minimum,:maximum)
            IR.unit_conversion_factor(types[2].unit,types[1].unit)
        elseif op===:dimensionless_power
            IR.unit_conversion_factor(types[1].unit,Types.SI_UNITY)
        else
            1.0
        end
        factor=op===:power ? Float64(Types._si_exponent(node.exponent)) : node.factor
        out_scale=if op in (:constant,:pwlinear_1d)
            1.0
        else
            natural=IR.infer_primitive_type(op,types;factor=node.factor,exponent=node.exponent)
            IR.unit_conversion_factor(natural.unit,inferred[id].physical.unit)
        end
        push!(instructions,(;op,left=get(indices,1,0),right=get(indices,2,0),arg_scale,
            factor=Float64(factor),out_scale,table=node.data))
        slot[id]=length(names)+length(instructions)
    end
    root_slot=slot[root]
    x->evaluate_pointwise_card(x,names,fields,instructions,root_slot)
end

function evaluate_pointwise_card(x,names,fields,instructions,root_slot)
    values=[x[name] for name in names]
    cells=0
    for (shape,value) in zip(fields,values)
        if shape.location===:cells
            value isa Vector{Float64} && !isempty(value) && all(isfinite,value) || return nothing
            cells==0 && (cells=length(value))
            length(value)==cells || return nothing
            isempty(shape.spatial_extents) || shape.spatial_extents==(cells,) || return nothing
        else
            value isa Float64 && isfinite(value) || return nothing
        end
    end
    cells>0 || return nothing
    result=Vector{Float64}(undef,cells)
    slots=Vector{Float64}(undef,length(names)+length(instructions))
    for cell in eachindex(result)
        for (i,value) in enumerate(values)
            slots[i]=value isa Float64 ? value : value[cell]
        end
        for (i,n) in enumerate(instructions)
            op=n.op
            a=n.left==0 ? 0.0 : slots[n.left]
            b=n.right==0 ? 0.0 : slots[n.right]*n.arg_scale
            y=if op===:constant
                n.factor
            elseif op===:add
                a+b
            elseif op===:subtract
                a-b
            elseif op===:multiply
                (a*b)*n.factor
            elseif op===:divide
                (a/b)*n.factor
            elseif op===:scale
                a*n.factor
            elseif op===:negate
                -a
            elseif op===:absolute
                abs(a)
            elseif op===:minimum
                min(a,b)
            elseif op===:maximum
                max(a,b)
            elseif op===:power
                a^n.factor
            elseif op===:dimensionless_power
                (a*n.arg_scale)^n.factor
            elseif op===:exp
                Types._bounded_exp(a)
            elseif op===:log
                Types._positive_log(a)
            else
                IR._pwlinear_value(n.table,a)
            end
            isfinite(y) || return nothing
            slots[length(names)+i]=y*n.out_scale
            isfinite(slots[length(names)+i]) || return nothing
        end
        result[cell]=slots[root_slot]
    end
    result
end

function compile_card_expression(id,raw,inputs,output;predictor=false,domain=Dict())
    nodes,root=IR._sem_process_expression(id,raw)
    if root=="out" && !haskey(nodes,"root")
        nodes["root"]=pop!(nodes,"out")
        root="root"
    end
    root=="root" || card_fail("invalid_root","model card output expression must use root")
    all(n->n.op in MODEL_CARD_OPERATORS && isfinite(n.factor),values(nodes)) ||
        card_fail("unsupported_expression","only approved pure typed operators are allowed")
    probe=HyperOperator(id,"G1",:ast,inputs,Dict("value"=>PortSpec(output,nothing)),nodes,root)
    inferred=Dict{String,TypeSpec}()
    result=IR._infer_ast_type(probe,root,Set{String}(),inferred)
    length(nodes)==length(inferred) || card_fail("unused_expression","all nodes must contribute to the output")
    if predictor
        function varies(ref)
            if startswith(ref,"\$")
                lo,hi=domain[ref[2:end]]
                return lo<hi
            end
            node=nodes[ref]
            node.op in (:scale,:dimensionless_power) && iszero(node.factor) && return false
            any(varies,node.args)
        end
        any(n->n.op in (:minimum,:maximum) && !all(varies,n.args),values(nodes)) &&
            card_fail("constant_clipping","a physical predictor cannot clip its result to a fixed constant")
    end
    card_compatible(result,output) || card_fail("output_type_mismatch","AST output differs from declared signature")
    plan=(;inferred,nodes=first(IR._ast_plan_signature(probe,root)))
    evaluate_ast(x)=IR._value_ast(probe,root,Dict{String,Any}(k=>x[k] for k in keys(inputs));compiled_plan=plan)
    pointwise=compile_pointwise_card(inputs,inferred,nodes,plan.nodes,root,output)
    function evaluate(x)
        pointwise===nothing && return evaluate_ast(x)
        value=pointwise(x)
        value===nothing ? evaluate_ast(x) : value
    end
    (;evaluate,evaluate_ast,identity=IR._card_expression_identity(nodes,root))
end

function card_domain(raw,inputs)
    Set(keys(raw))==Set(keys(inputs)) || card_fail("missing_domain","provide finite lower and upper SI bounds on every input")
    bounds=Dict{String,Tuple{Float64,Float64}}()
    conditions=Dict{String,Any}[]
    for name in sort!(collect(keys(inputs)))
        lo,hi=raw[name]
        all(card_number,(lo,hi)) && lo<=hi || card_fail("invalid_domain","invalid bounds on $name")
        bounds[name]=(lo,hi)
        for (comparison,value) in ((">=",lo),("<=",hi))
            push!(conditions,Dict("input"=>name,"comparison"=>comparison,"value"=>value,"unit"=>inputs[name].unit))
        end
    end
    (;bounds,conditions)
end

function card_error(raw,conditions,id)
    lo,hi=get(raw,"lower",nothing),get(raw,"upper",nothing)
    all(card_number,(lo,hi)) && -0.6<=lo<=0<=hi<=0.6 && lo<hi ||
        card_fail("invalid_uncertainty","declare nonzero relative output deviations within ±0.6")
    all(card_text,(get(raw,"basis",nothing),get(raw,"unquantified",nothing))) ||
        card_fail("invalid_uncertainty","uncertainty basis and unquantified effects are required")
    error=Dict{String,Any}("status"=>"bounded","effect"=>"relative_output","unit"=>"1",
        "shape"=>"same_as_output","input_dependence"=>"constant","factor"=>id,
        "basis"=>raw["basis"],"unquantified"=>raw["unquantified"],"lower"=>lo,"upper"=>hi,"domain"=>conditions)
    (;error,factor=ModelInterval(1+lo,1+hi))
end

function card_payload(raw,type)
    card_number_tree(raw) || card_fail("reference_input","reference value requires finite numbers")
    if type.shape==:cells && isempty(type.physical.shape.spatial_extents)
        raw isa AbstractVector && !isempty(raw) && all(card_number,raw) ||
            card_fail("reference_input","pointwise cell references require a nonempty vector")
        raw=Float64.(raw)
        type=TypeSpec(type.unit,type.shape,IR._runtime_physical_type(type,raw))
    end
    value=IR.normalize_port_value(raw,type)
    TypedPhysicalValue(value,type.physical)
    value
end

function card_point(raw,inputs,domain;fixed=Dict())
    Set(keys(raw))==Set(keys(inputs)) || card_fail("reference_ports","reference point must bind every declared input")
    point=Dict{String,Any}()
    for (k,type) in inputs
        value=card_payload(raw[k],type)
        lo,hi=domain[k]
        all(v->lo<=v<=hi,card_elements(value)) ||
            card_fail("reference_domain","reference point outside $k domain")
        haskey(fixed,k) && value!=fixed[k] &&
            card_fail("reference_domain","reference point uses a different fixed component table for $k")
        point[k]=value
    end
    point
end

card_toml_value(v)=v isa AbstractArray ? IR._toml_array(v) : v
card_point_digest(x)=card_sha(sprint(io->TOML.print(io,Dict(k=>card_toml_value(Float64.(v)) for (k,v) in x);sorted=true)))
card_source_key(v)=replace(rstrip(lowercase(first(split(v,r"[?#]";limit=2))),'/'),
    r"^https://dx\.doi\.org/"=>"https://doi.org/")

function registered_oracle_record(id::AbstractString)
    root=normpath(joinpath(@__DIR__,".."))
    registry=TOML.parsefile(joinpath(root,"models","oracles","registry.toml"))
    reference=get(registry,id,nothing)
    reference===nothing && card_fail("oracle_provenance","unknown oracle $id")
    if haskey(reference,"code_path")
        path=joinpath(root,reference["code_path"])
        dependencies=get(reference,"code_dependencies",String[])
        actual=if isempty(dependencies)
            card_content_digest(read(path))
        else
            files=sort([reference["code_path"];dependencies])
            allunique(files) || card_fail("oracle_provenance","duplicate implementation file for $id")
            card_sha(join((p*"="*card_content_digest(read(joinpath(root,p))) for p in files),"\n"))
        end
        actual==reference["code_sha256"] || card_fail("oracle_provenance","L5 implementation digest differs for $id")
    end
    keys=("version","code_sha256","physics_basis","benchmark_sources","benchmark_summary")
    Dict{String,Any}("id"=>id,(k=>reference[k] for k in keys)...)
end

# The registry pins a full reference (or engineering proof). Its external
# receipt repeats the reference except for the receipt's own byte digest.
const ORACLE_ORIGINALS_ROOT=normpath(joinpath(@__DIR__,"..","models","oracles"))

function independent_file(root,path)
    path isa String && !isempty(path) && !isabspath(path) || return nothing
    parts=split(path,'/';keepempty=true)
    file=realpath(root)
    for part in parts
        occursin(r"^[A-Za-z0-9_][A-Za-z0-9_.-]*$",part) && !endswith(part,".") || return nothing
        file=joinpath(file,part)
        ispath(file) && !islink(file) && realpath(file)==file || return nothing
    end
    isfile(file) || return nothing
    bytes=read(file)
    isempty(bytes) ? nothing : bytes
end

# A published dimensionless comparison is useful even when it does
# not license a dimensional closure. Match every actual cell, never
# use an average aspect ratio, safety factor or temperature gradient.
function transport_reference_scope(points,domain)
    isempty(points) && return false
    required=("safety_factor","inverse_aspect_ratio","magnetic_shear","R_over_LT","R_over_Ln","shear")
    all(k->haskey(domain,k),required) || return false
    all(points) do inputs
        all(domain) do (k,range)
            haskey(inputs,k) && length(range)==2 && all(card_number,range) &&
                !isempty(card_elements(inputs[k])) &&
                all(v->card_number(v) && first(range)<=v<=last(range),card_elements(inputs[k]))
        end
    end
end

function independent_originals_match(root,id,oracle,ref,kind)
    get(ref,"kind",nothing)==kind || return false
    try
        if kind=="shear_transport_interval" && haskey(ref,"external_benchmarks")
            seen=Set{String}()
            # Compiler records the oracle bibliography as calibration
            # sources. Never recycle that source as independent evidence.
            sources=Set(card_source_key.(get(oracle,"benchmark_sources",String[])))
            for b in ref["external_benchmarks"]
                file=independent_file(root,b["path"])
                file!==nothing && card_sha(file)==b["sha256"] && card_source(b["source"]) &&
                    card_text(b["license"]) && card_text(b["version"]) && b["split"]=="validation" ||
                    return false
                key=card_source_key(b["source"])
                (b["sha256"] in seen || key in sources) && return false
                push!(seen,b["sha256"])
                push!(sources,key)
            end
            length(seen)>=2 || return false
        end
        code=independent_file(root,get(ref,"independent_implementation_path",nothing))
        receipt=independent_file(root,get(ref,"independent_receipt_path",nothing))
        (code===nothing || receipt===nothing) && return false
        code_sha=card_sha(code)
        code_sha==get(ref,"independent_implementation_sha256",nothing) &&
            card_sha(receipt)==get(ref,"independent_receipt_sha256",nothing) || return false
        primary=oracle["code_sha256"]
        allunique((primary,code_sha,card_sha(receipt))) || return false
        # Reject copies of individual primary files, including LF/CRLF
        # variants, even when their joint implementation digest differs.
        normalized=card_content_digest(code)
        normalized==primary && return false
        for file in [oracle["code_path"];get(oracle,"code_dependencies",String[])]
            card_content_digest(read(joinpath(root,"..","..",file)))==normalized && return false
        end
        expected=Dict("oracle_id"=>id,"implementation_sha256"=>primary,
            "reference"=>filter(p->first(p)!="independent_receipt_sha256",ref))
        discovery_contract_digest(TOML.parse(String(receipt)))==discovery_contract_digest(expected)
    catch err
        err isa Union{Base.IOError,SystemError,TOML.ParserError,ArgumentError,KeyError} || rethrow()
        false
    end
end

function validate_oracle_provenance(raw;published_attachment=false,published_process=false)
    oracle=get(raw,"oracle",nothing)
    required=Set(["id","version","code_sha256","physics_basis","benchmark_sources","benchmark_summary"])
    oracle isa AbstractDict && Set(keys(oracle))==required ||
        card_fail("oracle_provenance","an oracle record must declare all portable provenance fields")
    all(k->card_text(oracle[k]),setdiff(required,["benchmark_sources"])) &&
        valid_card_id(oracle["id"]) && occursin(r"^[0-9a-f]{64}$",oracle["code_sha256"]) ||
        card_fail("oracle_provenance","invalid oracle identity or provenance")
    sources=oracle["benchmark_sources"]
    sources isa AbstractVector && !isempty(sources) && all(card_source,sources) ||
        card_fail("oracle_provenance","a public literature benchmark is required")
    registry_path=joinpath(@__DIR__,"..","models","oracles","registry.toml")
    registry=isfile(registry_path) ? TOML.parsefile(registry_path) : Dict()
    reference=get(registry,oracle["id"],nothing)
    kind=raw["kind"]=="hifi_attachment_record" ? "attachment_envelope" : raw["kind"]
    verified=reference===nothing ? nothing : registered_oracle_record(oracle["id"])
    compatible=published_attachment && kind=="attachment_envelope" && verified!==nothing &&
        oracle["code_sha256"] in get(reference,"compatible_attachment_code_sha256",String[]) &&
        merge(oracle,Dict("code_sha256"=>verified["code_sha256"]))==verified
    # A mounted library reuses its fitted expression and holdouts. Keep the
    # identity of the implementation that produced them. Fresh fits must
    # still match the active implementation exactly.
    historical=published_process && kind=="process_closure" && verified!==nothing &&
        get(get(reference,"published_process_versions",Dict()),oracle["version"],nothing)==oracle["code_sha256"] &&
        merge(verified,Dict("version"=>oracle["version"],"code_sha256"=>oracle["code_sha256"]))==oracle
    reference!==nothing && (verified==oracle || compatible || historical) &&
        reference["kind"]==kind &&
        reference["target"]==get(raw,"replaces_constraint_id",raw["category"]) ||
        card_fail("oracle_provenance","unknown oracle, unverified implementation, or out-of-contract target")
    nothing
end

function validate_card_evidence(raw,inputs,output,evaluate,domain,factor;fixed=Dict())
    rows=get(raw,"holdout",[])
    family=get(raw,"calibration",[])
    tier=raw["verification_tier"]
    oracle=tier=="oracle_calibrated"
    length(rows)>=(oracle ? 3 : 2) ||
        card_fail("missing_holdout",oracle ? "at least three independent numerical holdouts are required" :
                  "at least two reference points are required")
    oracle && isempty(family) && card_fail("missing_calibration","declare the oracle calibration input points")
    point(x)=card_point(x,inputs,domain;fixed)
    gk=oracle && raw["oracle"]["id"]=="l5_gyrokinetic_transport"
    # The gyro-Bohm scale is a fit feature, not a GK input. A different
    # scale cannot turn a calibration profile into a held-out solve.
    key_for(x)=card_point_digest(gk ? filter(p->first(p)!="gb",x) : x)
    calibration=point.(family)
    fingerprints=Set(key_for(x) for x in calibration)
    if gk
        length(fingerprints)==length(calibration) ||
            card_fail("self_validation","duplicate physical calibration profiles")
        for name in keys(inputs)
            extrema(v for x in calibration for v in card_elements(x[name]))==domain[name] ||
                card_fail("reference_domain","GK domain exceeds the calibration range for $name")
        end
    end
    calibration_sources=String.(get(raw,"calibration_sources",String[]))
    all(card_source,calibration_sources) || card_fail("missing_source","calibration requires resolvable reference URLs")
    sources=Set(card_source_key.([raw["source"];calibration_sources]))
    points=Dict{String,Any}[]
    evidence=Dict{String,Any}[]
    for row in rows
        source=get(row,"source",nothing)
        locator=get(row,"locator",nothing)
        basis=get(row,"basis","")
        independent=oracle ? basis=="independent_numerical_solution" &&
            card_source_key(source isa AbstractString ? source : "") in card_source_key.(raw["oracle"]["benchmark_sources"]) :
            card_source(source) && card_source_key(source) ∉ sources
        independent && card_text(locator) &&
            length(strip(locator))>=12 && lowercase(strip(locator)) ∉ ("not applicable","independent reference","not available") &&
            basis in ("published_observation","independent_analytic_solution","independent_numerical_solution") ||
            card_fail("self_validation","holdouts need independently sourced values and a reproducible locator")
        x=point(row["inputs"])
        key=key_for(x)
        key ∉ fingerprints || card_fail("self_validation","replicated or calibration input in the holdout")
        push!(fingerprints,key)
        reference=card_payload(row["expected"],output)
        y=evaluate(x)
        card_number_tree(y) && size(y)==size(reference) ||
            card_fail("reference_output","reference and computed output must have matching finite values")
        for (v,ref) in zip(card_elements(y),card_elements(reference))
            enclosure=tier=="analytic_identity" ? ModelInterval(v-32eps(abs(v)),v+32eps(abs(v))) : ModelInterval(v)*factor
            enclosure.lo<=ref<=enclosure.hi || card_fail("holdout_miss","reference $ref outside model enclosure $enclosure")
        end
        push!(points,x)
        push!(evidence,Dict("source"=>source,"locator"=>row["locator"],
            "actual"=>card_toml_value(y),"expected"=>card_toml_value(reference)))
    end
    identical(e)=oracle ? all(isapprox(v,r;rtol=1e-12,atol=0)
        for (v,r) in zip(card_elements(e["actual"]),card_elements(e["expected"]))) :
        isapprox(e["actual"],e["expected"];rtol=1e-12,atol=0)
    tier!="analytic_identity" && all(identical,evidence) &&
        card_fail("self_validation","identity holdouts do not calibrate a model-form error enclosure")
    checks=get(raw,"checks",[])
    kinds=Set(get(r,"kind","") for r in checks)
    !isempty(intersect(kinds,Set(["limit","zero_drive"]))) && "monotone" in kinds ||
        card_fail("missing_checks","supply a limit and a monotonicity check")
    oracle && "limit" ∉ kinds && card_fail("missing_checks","oracle cards require a separate boundary limit check")
    passive_flux=false
    for row in checks
        x=point(row["inputs"])
        driver=row["input"]
        haskey(inputs,driver) || card_fail("invalid_check","check driver must be a declared input")
        lo,hi=domain[driver]
        y=evaluate(x)
        if row["kind"] in ("limit","zero_drive")
            all(v->v in (lo,hi),card_elements(x[driver])) ||
                card_fail("invalid_check","limit must reach the declared domain boundary")
            expected=card_payload(row["expected"],output)
            if row["kind"]=="zero_drive"
                all(iszero,card_elements(x[driver])) && all(iszero,card_elements(expected)) ||
                    card_fail("unphysical_open_reservoir","zero driving input must have zero output")
                all(iszero,card_elements(y)) && all(points) do p
                    zero_driver=zero.(p[driver])
                    all(iszero,card_elements(evaluate(merge(p,Dict(driver=>zero_driver)))))
                end || card_fail("zero_drive","zero driver produces nonzero output")
            end
            tolerance=get(row,"absolute_tolerance",0.0)
            card_number(tolerance) && tolerance>=0 || card_fail("invalid_check","invalid tolerance")
            row["kind"]=="zero_drive" && !iszero(tolerance) &&
                card_fail("unphysical_open_reservoir","zero driving input must produce exactly zero")
            all(abs(v-r)<=tolerance for (v,r) in zip(card_elements(y),card_elements(expected))) ||
                card_fail("boundary_limit","output disagrees with the declared limit")
        elseif row["kind"]=="zero_gradient_flux"
            # Only a typed, passive shell heat diffusivity is a coefficient
            # of an existing conservative transfer. A power, rate or source
            # still has to demonstrate its own zero-driver limit.
            oracle && raw["kind"]=="process_closure" && raw["category"]=="shell_shear_suppressed_diffusivity" &&
                output.unit=="m^2/s" && driver=="gb" && inputs[driver].unit=="m^2/s" && lo>0 &&
                all(k->haskey(inputs,k) && inputs[k].unit=="K",("te","ti")) ||
                card_fail("unphysical_open_reservoir","zero gradient is only defined for passive thermal transport")
            for state in [points;[x]]
                coefficient=collect(card_elements(evaluate(state)))
                all(v->card_number(v) && v>0,coefficient) ||
                    card_fail("zero_drive","nonpositive or nonfinite thermal diffusivity")
                # The same conservative face law used by the shell host.
                # Normalize capacity and geometry to one in coherent SI.
                for D in coefficient
                    g=fill(D,3)
                    uniform=shell_conductive_flux([1.,1.],g,1.,1.)
                    gradient=shell_conductive_flux([2.,1.],g,2.,1.)
                    all(iszero,uniform) && gradient[2]>0 && sum(diff(gradient))==0 ||
                        card_fail("zero_drive","passive coefficient fails zero-gradient or energy conservation test")
                end
            end
            passive_flux=true
        elseif row["kind"]=="monotone"
            high=point(merge(x,Dict(driver=>row["higher"])))
            all(a<=b for (a,b) in zip(card_elements(x[driver]),card_elements(high[driver]))) && x[driver]!=high[driver] ||
                card_fail("invalid_check","monotonicity requires increasing the declared driver")
            sign=get(row,"direction","")=="increasing" ? 1 : get(row,"direction","")=="decreasing" ? -1 : 0
            dz=[sign*(b-a) for (a,b) in zip(card_elements(y),card_elements(evaluate(high)))]
            all(>=(0),dz) && any(>(0),dz) || card_fail("monotonicity","model does not move in the expected direction")
        else
            card_fail("invalid_check","unknown check kind")
        end
    end
    # Evaluate closed domain endpoints independently of the submitted checks.
    for (k,(lo,hi)) in domain, endpoint in (lo,hi)
        haskey(fixed,k) && continue
        at_boundary=map(_->endpoint,card_elements(first(points)[k]))
        x=merge(first(points),Dict(k=>first(points)[k] isa Real ? only(at_boundary) : at_boundary))
        card_number_tree(evaluate(x)) || card_fail("nonfinite_domain","nonfinite output at $k domain endpoint")
    end
    if raw["kind"]=="process_closure"
        ("zero_drive" in kinds || passive_flux) || card_fail("unphysical_open_reservoir","closure needs a verified zero-drive limit")
    end
    (;points,evidence)
end

function prepare_model_card(raw,digest;request=nothing,published_process=false)
    require_portable_card(raw)
    id,kind=String(raw["id"]),String(raw["kind"])
    valid_card_id(id) || card_fail("invalid_id","card ID must be a portable lowercase identifier")
    kind=="hifi_attachment_record" && return prepare_hifi_attachment(raw,digest)
    kind=="mechanism_module" && return Base.invokelatest(prepare_mechanism_module,raw,digest;request)
    kind in ("process_closure","physical_constraint") || card_fail("invalid_kind","unknown card kind")
    tier=get(raw,"verification_tier","")
    common=["id","kind","priority","fidelity","source","assumptions","inputs","outputs","expression",
        "domain","uncertainty","holdout","checks","calibration","calibration_sources","verification_tier"]
    tier=="oracle_calibrated" && push!(common,"oracle")
    kind=="process_closure" && push!(common,"fixed_components")
    scope=kind=="physical_constraint" ? ["category","replaces_constraint_id","activation","comparison","threshold"] : ["category"]
    isempty(setdiff(keys(raw),[common;scope])) ||
        card_fail("unphysical_open_reservoir","cards may supply an expression and cannot declare states, sources or ledger wiring")
    card_source(get(raw,"source",nothing)) && card_text(get(raw,"fidelity",nothing)) ||
        card_fail("missing_source","a literature URL and fidelity statement are required")
    assumptions=String.(raw["assumptions"])
    !isempty(assumptions) && all(card_text,assumptions) || card_fail("missing_assumptions","physical assumptions are required")
    priority=raw["priority"]
    priority isa Integer && !(priority isa Bool) && priority>0 || card_fail("invalid_priority","positive integer priority required")
    tier in ("analytic_identity","independent_reference","oracle_calibrated") &&
        (kind=="process_closure" || tier!="analytic_identity") ||
        card_fail("verification_tier","declare analytic identity, independent reference or calibrated oracle evidence")
    tier=="oracle_calibrated" && validate_oracle_provenance(raw;published_process)
    inputs=Dict{String,TypeSpec}(k=>card_type(v;pointwise=kind=="process_closure") for (k,v) in raw["inputs"])
    isempty(inputs) && card_fail("unphysical_open_reservoir","an isolated source has no typed driver")
    kind=="physical_constraint" && any(Accounting.constraint_limit_port,keys(inputs)) &&
        card_fail("constraint_limit_input","prediction inputs cannot bind engineering limits or ratings")
    keys(raw["outputs"])==Set(["value"]) || card_fail("output_contract","one typed value output is required")
    output=card_type(raw["outputs"]["value"];pointwise=kind=="process_closure")
    ports=[collect(values(inputs));output]
    if any(t->t.shape==:cells && isempty(t.physical.shape.spatial_extents),ports)
        grids=Set(t.physical.shape.space for t in ports if t.shape==:cells)
        length(grids)==1 && all(t->t.physical.shape.location==:global ||
            (t.shape==:cells && isempty(t.physical.shape.spatial_extents)),ports) ||
            card_fail("pointwise_shape","all spatial fields must share a grid-independent cell space")
        all(n->n["op"]!="cell_integral",values(raw["expression"]["nodes"])) ||
            card_fail("pointwise_expression","grid-independent cards cannot integrate across cells")
    end
    category=String(raw["category"])
    target=kind=="physical_constraint" ? String(raw["replaces_constraint_id"]) : category
    card_text(target) || card_fail("missing_target","a target contract is required")
    haskey(current_registry_context().mechanisms,id) && card_fail("duplicate_id",id)
    haskey(IR.semantic_model_registry(),id) && card_fail("duplicate_id",id)
    haskey(IR.physical_constraint_registry(),id) && card_fail("duplicate_id",id)
    domain=card_domain(raw["domain"],inputs)
    fixed=Dict{String,Any}()
    components=get(raw,"fixed_components",Dict())
    components isa AbstractDict || card_fail("invalid_domain","fixed components must be a table of input vectors")
    for (name,table) in components
        t=get(inputs,name,nothing)
        t!==nothing && t.shape==:vector && t.physical.shape.location==:global ||
            card_fail("invalid_domain","fixed components require a declared global vector input")
        payload=card_payload(table,t)
        domain.bounds[name]==extrema(payload) ||
            card_fail("invalid_domain","input bounds must enclose exactly the fixed component range for $name")
        fixed[name]=payload
    end
    formula=compile_card_expression(id,raw["expression"],inputs,output;
        predictor=kind=="physical_constraint",domain=domain.bounds)
    uncertainty=card_error(get(raw,"uncertainty",Dict()),domain.conditions,id)
    form_status=tier=="analytic_identity" ? "sensitivity_band_only" :
        tier=="oracle_calibrated" ? "oracle_calibrated_reference" : "independent_reference_checked"
    merge!(uncertainty.error,Dict("verification_tier"=>tier,"model_form_status"=>form_status))
    if tier=="oracle_calibrated" && category=="shell_shear_suppressed_diffusivity"
        uncertainty.error["oracle_id"]=raw["oracle"]["id"]
        uncertainty.error["oracle_sha256"]=raw["oracle"]["code_sha256"]
    end
    reuses_band=get(raw["uncertainty"],"reuses_host_observation_band",false)
    reuses_band isa Bool && (!reuses_band || (tier=="analytic_identity" && kind=="process_closure")) ||
        card_fail("invalid_uncertainty","only analytic process cards can share the host observation band")
    reuses_band && (uncertainty.error["reuses_host_observation_band"]=true)
    box=Dict(k=>begin
        interval=ModelInterval(domain.bounds[k]...)
        shape=IR.shape_data_extents(t.physical.shape)
        if haskey(fixed,k)
            ModelInterval.(fixed[k])
        else
            t.physical.shape.location==:global && isempty(shape) ? interval : fill(interval,isempty(shape) ? (1,) : shape)
        end
    end for (k,t) in inputs)
    try
        all(isfinite,card_elements(formula.evaluate(box))) || card_fail("unsafe_domain","nonfinite interval output")
    catch err
        err isa Union{DomainError,ArgumentError,OverflowError} || rethrow()
        card_fail("unsafe_domain",sprint(showerror,err))
    end
    contract=if kind=="physical_constraint"
        original=get(IR.physical_constraint_registry(),target,nothing)
        original===nothing && card_fail("unknown_constraint",target)
        haskey(inputs,original.threshold) && card_fail("constraint_limit_input","prediction inputs cannot bind their own comparison limit")
        all(t->t.shape==:scalar,[collect(values(inputs));output]) ||
            card_fail("constraint_shape","constraint observation ports must be scalar")
        required=Accounting.physical_prediction_ports(original)
        all(k->haskey(inputs,k) && card_compatible(inputs[k],TypeSpec(required[k],:scalar)),keys(required)) ||
            card_fail("input_signature","replacement must preserve original prediction ports")
        all(k->original.domain[k][1]<=domain.bounds[k][1]<=domain.bounds[k][2]<=original.domain[k][2],
            intersect(keys(original.domain),keys(required))) ||
            card_fail("changed_applicability","replacement broadens the incumbent's physical domain")
        model=PhysicalConstraintModel(;id,category,activation=String.(raw["activation"]),
            inputs=Dict(k=>v.unit for (k,v) in inputs),domain=domain.bounds,unit=output.unit,
            comparison=raw["comparison"],threshold=raw["threshold"],threshold_is_rating=original.threshold_is_rating,
            source=raw["source"],fidelity=raw["fidelity"],
            validation="Checked independent holdouts and typed domain limits",
            output_factor=uncertainty.factor,evaluate=formula.evaluate,replaces_constraint_id=target,
            priority,card_digest=digest,card_expression=formula.identity,
            unquantified=uncertainty.error["unquantified"],verification_tier=tier)
        Accounting._constraint_replacement_compatible(original,model) ||
            card_fail("changed_physical_limit","replacement changes activation, category, unit, comparison or threshold")
        model
    else
        isempty(category) && card_fail("missing_target","closure category required")
        haskey(inputs,"temperature_from") && inputs["temperature_from"].shape!=:scalar &&
            card_fail("input_signature","legacy temperature_from port must be scalar")
        lo,hi=get(domain.bounds,"temperature_from",(NaN,NaN))
        c=ClosureContract(id,category,id,inputs,sort!(collect(keys(inputs))),Dict{String,Float64}(),output,
            NaN,lo,hi,true,priority,raw["fidelity"],uncertainty.error["basis"],raw["source"],assumptions,
            domain.conditions,uncertainty.error)
        IR._sem_process_model_error(id,inputs,c.model_error)
        c
    end
    evidence=validate_card_evidence(raw,inputs,output,formula.evaluate,domain.bounds,uncertainty.factor;fixed)
    if kind=="physical_constraint"
        original=IR.physical_constraint_registry()[target]
        any(x->!isapprox(formula.evaluate(x),original.evaluate(x);rtol=1e-12,atol=0),evidence.points) ||
            card_fail("unchanged_model","replacement agrees with the incumbent at every independent holdout")
    else
        for entry in values(IR.semantic_model_registry())
            c=entry.contract
            grid_compatible(a,b)=a.physical.unit==b.physical.unit && IR._compatible(a,b)
            c.category==category && keys(c.input_types)==keys(inputs) &&
                all(k->grid_compatible(c.input_types[k],inputs[k]),keys(inputs)) || continue
            grid_compatible(c.output_type,output) || card_fail("output_signature","incompatible registered closure output")
            priority>c.priority || card_fail("priority_conflict","closure must outrank its compatible incumbent")
            entry.card_expression==formula.identity && card_fail("unchanged_model","duplicate executable closure expression")
            has_overlap=false
            changed=false
            for x in evidence.points
                bound=Dict(k=>TypedPhysicalValue(v,IR._runtime_physical_type(inputs[k],v)) for (k,v) in x)
                all(k->bound[k].type==IR._runtime_physical_type(c.input_types[k],x[k]),keys(x)) || continue
                IR.registered_model_applicable(c,bound) || continue
                has_overlap=true
                y,_=IR.evaluate_registered_model(c,bound)
                if !isapprox(formula.evaluate(x),y.value;rtol=1e-12,atol=0)
                    changed=true
                    break
                end
            end
            has_overlap && !changed &&
                card_fail("unchanged_model","replacement agrees with the incumbent at every comparable holdout")
        end
    end
    request===nothing || validate_request_signature(request,kind,target,inputs,output,formula,evidence.points)
    card=(;id,kind,target,digest,contract,formula,tier,form_status,fixed,evidence=evidence.evidence,identity=formula.identity)
    publish_model_card!(card;validate_only=true)
    card
end

function publish_model_card!(card;validate_only=false)
    if card.kind=="mechanism_module"
        validate_only || (current_registry_context().mechanisms[card.id]=card)
    elseif card.kind=="physical_constraint"
        register_physical_constraint!(card.contract;validate_only)
    else
        c=card.contract
        fixed=card.fixed
        predicate=isempty(fixed) ? nothing : x->all(kv->x[first(kv)]==last(kv),fixed)
        description=isempty(fixed) ? nothing : "Exact tabulated values for "*join(sort!(collect(keys(fixed))),", ")
        register_semantic_model!(c,v->(card.formula.evaluate(Dict(zip(c.input_order,v))),Dict{String,Any}());
            applicability_check=predicate,applicability_description=description,
            card_digest=card.digest,card_expression=card.formula.identity,validate_only)
    end
end

"""Validate an untrusted TOML card without changing either registry."""
function validate_model_card(path::AbstractString;request=nothing)
    try
        bytes=read(path)
        card=prepare_model_card(TOML.parse(String(copy(bytes))),card_content_digest(bytes);request)
        Dict{String,Any}("id"=>card.id,"status"=>"validated","kind"=>card.kind,"target"=>card.target,
            "sha256"=>card.digest,"holdouts"=>card.evidence,"verification_tier"=>card.tier,
            "model_form_status"=>card.form_status,
            (card.kind=="mechanism_module" ? ("isolated_host"=>card.audit,) : ())...)
    catch err
        err isa Union{ArgumentError,KeyError,DimensionMismatch,DomainError,TypeError,MethodError,TOML.ParserError} || rethrow()
        card_rejection(err)
    end
end

function card_rejection(err)
    code=err isa ArgumentError ? match(r"^([a-z_]+): ",err.msg) : nothing
    Dict("status"=>"rejected","reason"=>sprint(showerror,err),
        "reason_code"=>code===nothing ? "invalid_card" : only(code.captures))
end

function library_index(directory)
    path=joinpath(directory,"library.toml")
    isfile(path) || card_fail("unpublished_library","missing library.toml index")
    raw=TOML.parsefile(path)
    raw["schema"]==1 || card_fail("library_schema","unsupported model library schema")
    Dict{String,String}(raw["cards"])
end

function library_bytes(directory,index)
    Dict(map(sort!(collect(keys(index)))) do id
        valid_card_id(id) || card_fail("invalid_id",id)
        path=joinpath(directory,id*".toml")
        isfile(path) && !islink(path) || card_fail("missing_card",id)
        bytes=read(path)
        card_content_digest(bytes)==index[id] || card_fail("card_digest_mismatch",id)
        raw=TOML.parse(String(copy(bytes)))
        raw["id"]==id || card_fail("card_id_mismatch",id)
        id=>raw
    end)
end

function loaded_model_cards(context::RegistryContext=current_registry_context())
    merge(Dict(k=>v.card_digest for (k,v) in context.semantic if !isempty(v.card_digest)),
        Dict(k=>v.card_digest for (k,v) in context.constraints if !isempty(v.card_digest)),
        Dict(k=>v.digest for (k,v) in context.mechanisms))
end

model_library_fingerprint(index=loaded_model_cards()) =
    card_sha(join([id*"="*index[id] for id in sort!(collect(keys(index)))],"\n"))

function model_card_conflicts(cards)
    seen=Set{Tuple{String,String,Int}}()
    expressions=Dict{Tuple{String,String},Vector{Any}}()
    for card in cards
        key=(card.kind,card.target,card.contract.priority)
        key ∉ seen || card_fail("priority_conflict","ambiguous cards for $(card.target)")
        push!(seen,key)
        previous=get!(expressions,(card.kind,card.target),Any[])
        any(==(card.identity),previous) && card_fail("unchanged_model","identical expressions for $(card.target)")
        push!(previous,card.identity)
    end
end

function loaded_card_priorities()
    [(kind="process_closure",target=e.contract.category,contract=e.contract,identity=e.card_expression)
        for e in values(IR.semantic_model_registry()) if !isempty(e.card_digest)] ∪
    [(kind="physical_constraint",target=c.replaces_constraint_id,contract=c,identity=c.card_expression)
        for c in values(IR.physical_constraint_registry()) if !isempty(c.card_digest)] ∪
    [(kind=c.kind,target=c.target,contract=c.contract,identity=c.identity)
        for c in values(current_registry_context().mechanisms)]
end

"""Mount the verified index. The entire batch is checked before any registration."""
load_model_library!(context::RegistryContext,directory::AbstractString) =
    with_registry_context(()->load_model_library!(directory),context)

function load_model_library!(directory::AbstractString)
    lock(current_registry_context().lock) do
        index=library_index(directory)
        raw=library_bytes(directory,index)
        loaded=loaded_model_cards()
        all(get(index,k,nothing)==v for (k,v) in loaded) ||
            card_fail("library_already_mounted","use a fresh RegistryContext for a different or older model library")
        cards=NamedTuple[]
        for id in sort!(collect(keys(index)))
            haskey(loaded,id) && continue
            # Each kind compiles a different graph. Keep batch and registry
            # operations outside inference of the independent card solvers.
            push!(cards,Base.invokelatest(prepare_model_card,raw[id],index[id];published_process=true))
        end
        model_card_conflicts([loaded_card_priorities();cards])
        foreach(publish_model_card!,cards)
        (;fingerprint=model_library_fingerprint(index),cards=index)
    end
end

"""Load one card explicitly listed in a published portable library."""
load_model_card!(context::RegistryContext,path::AbstractString) =
    with_registry_context(()->load_model_card!(path),context)

function load_model_card!(path::AbstractString)
    lock(current_registry_context().lock) do
        directory=dirname(path)
        id=splitext(basename(path))[1]
        index=library_index(directory)
        haskey(index,id) || card_fail("unpublished_card",id)
        get(loaded_model_cards(),id,nothing)==index[id] && card_fail("duplicate_id",id)
        raw=library_bytes(directory,Dict(id=>index[id]))[id]
        card=prepare_model_card(raw,index[id];published_process=true)
        model_card_conflicts([loaded_card_priorities();card])
        publish_model_card!(card)
    end
end
