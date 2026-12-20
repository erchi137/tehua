using FusionConceptStage01
import FusionConceptStage01 as FC
using TOML
using LinearAlgebra: I, pinv

include("oracles/sample_oracle.jl")
include("oracles/l5_scalar_fit.jl")
isdefined(@__MODULE__,:stage7_comparison) || include("run_stage7_model_library.jl")

stage10_request(raw)=ModelContractRequest(raw["kind"],raw["target"],String.(raw["affected_candidates"]),raw)
stage10_elements(v)=v isa AbstractArray ? v : (v,)
stage10_ports(sig)=merge(sig["inputs"],get(sig,"available_context_ports",Dict()))
function oracle_signature(request,rows)
    all_ports=keys(first(rows)["inputs"])
    matches=filter(request["signatures"]) do sig
        core,available=sig["inputs"],stage10_ports(sig)
        issubset(keys(core),all_ports) && issubset(all_ports,keys(available)) || return false
        all(k->begin
            p=available[k]
            v=first(rows)["inputs"][k]
            if p["shape"]=="scalar"
                v isa Real
            elseif p["shape"]=="cells"
                v isa AbstractVector
            else
                length(v)==only(p["component_extents"])
            end
        end,all_ports)
    end
    isempty(matches) && throw(ArgumentError("sample inputs do not match a typed request signature"))
    first(matches)
end

function portable_oracle_port(raw)
    p=Dict{String,Any}(raw)
    p["shape"]=="cells" && (p["spatial_extents"]=Int[])
    p
end

function shear_card_expression(inputs,domain,kernel)
    m=ShearTransportOracle
    ast=Dict{String,Any}()
    ref(k)="\$"*k
    shape_of(ref)=startswith(ref,"\$") ? inputs[ref[2:end]]["shape"] : ast[ref]["shape"]
    function node(id,op,unit,args...;factor=1.0,exponent=1,data=Dict())
        shape=any(r->shape_of(r)=="cells",args) ? "cells" : "scalar"
        ast[id]=merge(Dict("op"=>op,"unit"=>unit,"shape"=>shape,"args"=>collect(args),"factor"=>factor,
            "exponent"=>exponent),data)
        id
    end
    one=node("one","constant","1";factor=1.0)
    kb=node("kb","constant","J/K";factor=m.KB)
    e=node("charge","constant","C";factor=m.E)
    tsum=node("tt","add","K",ref("te"),ref("ti"))
    cap=node("sound_energy","multiply","J",kb,tsum)
    speed2=node("sound_squared","divide","m^2/s^2",cap,ref("mi"))
    # sqrt of a dimensional quantity is represented as a normalized power.
    scale=node("speed_unit","constant","m^2/s^2";factor=1.0)
    normalized=node("speed_normalized","divide","1",speed2,scale)
    sound=node("sound","dimensionless_power","1",normalized;factor=0.5)
    meter_second=node("speed_si","constant","m/s";factor=1.0)
    v_sound=node("sound_speed","multiply","m/s",sound,meter_second)
    gamma=node("growth_rate","multiply","1/s",v_sound,ref("rate"))
    magnetic_shear=haskey(inputs,"magnetic_shear") ? ref("magnetic_shear") :
        node("cylindrical_magnetic_shear","constant","1";factor=0.0)
    abs_s=node("magnetic_shear_magnitude","absolute","1",magnetic_shear)
    s2=node("magnetic_shear_squared","power","1",abs_s;exponent=2)
    sq4=node("shear_geometry_term","scale","1",s2;factor=0.25)
    g=node("geometry","add","1",one,sq4)
    damping=node("collisional_damping","multiply","1",g,ref("collisionality"))
    magnitude=node("shear_magnitude","absolute","1/s",ref("shear"))
    scaled=node("relative_shear","divide","1",magnitude,gamma)
    halved=node("kinetic_electron_shear","scale","1",scaled;factor=0.5)
    added=node("shear_damping","multiply","1",g,halved)
    drive=node("total_damping","add","1",damping,added)
    maxabs(k)=maximum(abs,domain[k])
    maxg=1+(haskey(domain,"magnetic_shear") ? maxabs("magnetic_shear")^2/4 : 0.0)
    min_gamma=first(domain["rate"])*sqrt(m.KB*(first(domain["te"])+first(domain["ti"]))/last(domain["mi"]))
    maxdamp=maxg*last(domain["collisionality"])
    maxdamp<0.9 || throw(DomainError(maxdamp,"unsheared spectral support is not positive across the request box"))
    upper=max(2.0,1.01maxg*(last(domain["collisionality"])+maxabs("shear")/(2min_gamma)))
    xs,ys=Float64.(kernel["x"]),Float64.(kernel["y"])
    first(xs)==0 && last(xs)==1 && last(ys)==0 ||
        throw(ArgumentError("quadrature calibration must resolve the zero and quench limits"))
    tab=Dict("xs"=>[xs;upper],"ys"=>[ys;0.0],"x_unit"=>"1","y_unit"=>"1")
    numerator=node("active_band","pwlinear_1d","1",drive;data=tab)
    denominator=node("unsheared_band","pwlinear_1d","1",damping;data=tab)
    factor=node("active_fraction","divide","1",numerator,denominator)
    nu=node("ion_collision_frequency","multiply","1/s",gamma,ref("collisionality"))
    charge=node("ion_charge","multiply","C",ref("zi"),e)
    gyro0=node("cyclotron_momentum","multiply","kg/s",charge,ref("B"))
    gyro=node("ion_cyclotron_frequency","divide","1/s",gyro0,ref("mi"))
    nu2=node("collision_squared","power","1/s^2",nu;exponent=2)
    gyro2=node("cyclotron_squared","power","1/s^2",gyro;exponent=2)
    freq2=node("collision_cyclotron_sum","add","1/s^2",nu2,gyro2)
    ti=node("ion_energy","multiply","J",kb,ref("ti"))
    thermal=node("ion_speed_squared","divide","m^2/s^2",ti,ref("mi"))
    mobility=node("cross_field_scattering","divide","s",nu,freq2)
    cl=node("classical_diffusivity","multiply","m^2/s",thermal,mobility)
    collisional=cl
    if all(k->haskey(inputs,k),m.TOROIDAL_CONTEXT)
        neo=chang_hinton_nodes(node,ref,one,thermal,scale,meter_second,nu,gyro2,.59)
        collisional=node("classical_and_neoclassical_diffusivity","add","m^2/s",cl,neo)
    end
    floor=node("floor","minimum","m^2/s",collisional,ref("gb"))
    excess=node("turbulent_baseline","subtract","m^2/s",ref("gb"),floor)
    reduced=node("turbulent_remaining","multiply","m^2/s",excess,factor)
    node("root","add","m^2/s",floor,reduced)
    Dict("root"=>"root","nodes"=>ast)
end

function sol_card_expression(inputs,calibration)
    # Express saturation in terms of a fitted effective emissivity per
    # unit column inventory. Only the calibration powers define knots.
    responses=Dict(0.0=>Float64[0.0])
    for row in calibration
        x=row["inputs"]
        f=row["expected"]
        0<=f<1 || throw(DomainError(f,"SOL radiated fraction is outside [0,1)"))
        iszero(x["power"]) && continue
        n=x["ne"] isa Real ? x["ne"] : last(x["ne"])
        column=x["fz"]*n^2*x["parallel_area"]*x["length"]
        column>0 || throw(DomainError(column,"positive SOL calibration needs a nonzero impurity column"))
        push!(get!(responses,x["power"],Float64[]),-log1p(-f)/column)
    end
    xs=sort!(collect(keys(responses)))
    length(xs)>=3 || throw(ArgumentError("SOL response needs at least two positive calibration powers"))
    ys=[sum(responses[x])/length(responses[x]) for x in xs]
    ast=Dict{String,Any}()
    function node(id,op,unit,args...;data=Dict())
        ast[id]=merge(Dict("op"=>op,"unit"=>unit,"shape"=>"scalar","args"=>collect(args)),data)
        id
    end
    n=inputs["ne"]["shape"]=="cells" ?
        node("upstream_density","boundary_cell","1/m^3","\$ne";data=Dict("edge"=>"outer")) : "\$ne"
    density=node("density_squared","power","1/m^6",n;data=Dict("exponent"=>2))
    volume=node("flux_tube_volume","multiply","m^3","\$parallel_area","\$length")
    inventory=node("density_volume","multiply","1/m^3",density,volume)
    column=node("impurity_column","multiply","1/m^3",inventory,"\$fz")
    effective=node("response","pwlinear_1d","m^3","\$power";
        data=Dict("xs"=>xs,"ys"=>ys,"x_unit"=>"W","y_unit"=>"m^3"))
    depth=node("radiation_depth","multiply","1",effective,column)
    negative=node("negative_depth","negate","1",depth)
    transmitted=node("transmitted_fraction","exp","1",negative)
    one=node("one","constant","1";data=Dict("factor"=>1.0))
    node("root","subtract","1",one,transmitted)
    (;expression=Dict("root"=>"root","nodes"=>ast),maximum_power=last(xs))
end

function sol_dynamic_expression(inputs,calibration)
    # Fit only positive-power calibration states. Heating per upstream
    # particle, density and impurity column describe the warm branch.
    samples=[r for r in calibration if r["inputs"]["power"]>0]
    length(samples)>=9 || throw(ArgumentError("dynamic SOL calibration needs at least nine positive-power samples"))
    mean_of(x)=sum(x)/length(x)
    power=[r["inputs"]["power"] for r in samples]
    density=[x["ne"] isa Real ? x["ne"] : last(x["ne"]) for x in getindex.(samples,"inputs")]
    area=[r["inputs"]["parallel_area"] for r in samples]
    floor=minimum(power)/16
    scales=map(x->exp(mean_of(log.(x))),(power .+ floor,density,area))
    heat=(power .+ floor)./scales[1]./(density./scales[2])./(area./scales[3])
    coordinates=(log.(heat),log.(density./scales[2]))
    centers=map(mean_of,coordinates)
    widths=map((x,c)->max(0.15,sqrt(mean_of((x.-c).^2))),coordinates,centers)
    u,v=map((x,c,s)->(x.-c)./s,coordinates,centers,widths)
    column=[r["inputs"]["fz"]*density[i]^2*area[i]*r["inputs"]["length"] for (i,r) in enumerate(samples)]
    all(>(0),column) || throw(DomainError(minimum(column),"dynamic SOL calibration needs positive impurity columns"))
    column_scale=exp(mean_of(log.(column)))
    w=log.(column./column_scale)
    heat_min,heat_max=extrema(u)
    heat_width=max(heat_max-heat_min,0.15)
    blend=clamp.((u.-heat_min)./heat_width,0,1)
    terms=[(i,j) for j in 0:1 for i in 0:4-j]
    design=hcat([u.^i .* v.^j for (i,j) in terms]...,w.*(1 .- blend),w.*blend)
    values=map(eachindex(samples)) do i
        row=samples[i]
        f=row["expected"]
        0<f<1 || throw(DomainError(f,"positive-power dynamic SOL radiation must be in (0,1)"))
        activation=power[i]/(power[i]+floor)
        log(f/(1-f)/column[i]/activation)
    end
    nominal=mean_of(values)
    gram=transpose(design)*design+0.1I
    rhs=transpose(design)*(values.-nominal)
    # The log-depth slope at either end of the heat interval must exceed -1:
    # the explicit column factor then keeps radiation increasing with seeding.
    # Solve the small ridge problem on each face of these two linear bounds.
    basis_count=size(design,2)
    coefficients=zeros(basis_count)
    best=Inf
    for fixed in (Int[],[basis_count-1],[basis_count],[basis_count-1,basis_count])
        free=setdiff(1:basis_count,fixed)
        trial=zeros(basis_count)
        trial[fixed].=-0.99
        trial[free]=gram[free,free]\(rhs[free]-gram[free,fixed]*trial[fixed])
        min(trial[end-1],trial[end])>=-0.99 || continue
        loss=sum(abs2,design*trial-(values.-nominal))+0.1sum(abs2,trial)
        if loss<best
            coefficients,best=trial,loss
        end
    end
    lower,upper=extrema(values.-nominal)
    ast=Dict{String,Any}()
    function node(id,op,unit,args...;data=Dict())
        ast[id]=merge(Dict("op"=>op,"unit"=>unit,"shape"=>"scalar","args"=>collect(args)),data)
        id
    end
    c(id,unit,value)=node(id,"constant",unit;data=Dict("factor"=>value))
    pmax=maximum(power)
    p=node("bounded_power","pwlinear_1d","W","\$power";data=Dict(
        "xs"=>[0.0,pmax],"ys"=>[0.0,pmax],"x_unit"=>"W","y_unit"=>"W"))
    n=inputs["ne"]["shape"]=="cells" ?
        node("edge_density","boundary_cell","1/m^3","\$ne";data=Dict("edge"=>"outer")) : "\$ne"
    positive=node("regularized_power","add","W",p,c("power_floor","W",floor))
    pnorm=node("normalized_power","divide","1",positive,c("power_scale","W",scales[1]))
    nnorm=node("normalized_density","divide","1",n,c("density_scale","1/m^3",scales[2]))
    anorm=node("normalized_area","divide","1","\$parallel_area",c("area_scale","m^2",scales[3]))
    flux=node("particle_flux_scale","multiply","1",nnorm,anorm)
    heat_input=node("particle_heating","divide","1",pnorm,flux)
    function coordinate(id,source,index)
        log_input=node(id*"_log","log","1",source)
        centered=node(id*"_centered","subtract","1",log_input,c(id*"_offset","1",centers[index]))
        node(id,"scale","1",centered;data=Dict("factor"=>inv(widths[index])))
    end
    uref,vref=coordinate("heat",heat_input,1),coordinate("density",nnorm,2)
    u_powers=[c("one","1",1.0),uref]
    for i in 2:4
        push!(u_powers,node("heat_power_$i","multiply","1",last(u_powers),uref))
    end
    coeffs=String[]
    for (k,(i,j)) in enumerate(terms)
        basis=j==0 ? u_powers[i+1] : node("modulated_$k","multiply","1",u_powers[i+1],vref)
        push!(coeffs,node("term_$k","scale","1",basis;data=Dict("factor"=>coefficients[k])))
    end
    density_squared=node("density_squared","power","1/m^6",n;data=Dict("exponent"=>2))
    tube=node("flux_tube_volume","multiply","m^3","\$parallel_area","\$length")
    volume=node("density_volume","multiply","1/m^3",density_squared,tube)
    impurity=node("impurity_column","multiply","1/m^3",volume,"\$fz")
    normalized=node("normalized_column","divide","1",impurity,c("column_scale","1/m^3",column_scale))
    positive_column=node("positive_column","maximum","1",normalized,c("column_floor","1",minimum(column)/column_scale/16))
    wref=node("log_column","log","1",positive_column)
    bounded_heat=node("bounded_heat_low","maximum","1",uref,c("heat_minimum","1",heat_min))
    mix=node("heat_blend","pwlinear_1d","1",node("bounded_heat_high","minimum","1",bounded_heat,
        c("heat_maximum","1",heat_min+heat_width));data=Dict("xs"=>[heat_min,heat_min+heat_width],
        "ys"=>[0.0,1.0],"x_unit"=>"1","y_unit"=>"1"))
    slope_delta=node("column_slope_delta","scale","1",mix;data=Dict("factor"=>coefficients[end]-coefficients[end-1]))
    slope=node("column_slope","add","1",c("column_slope_low","1",coefficients[end-1]),slope_delta)
    push!(coeffs,node("column_response","multiply","1",slope,wref))
    fit=foldl(enumerate(coeffs[2:end]);init=first(coeffs)) do prev,(i,next)
        node("sum_$i","add","1",prev,next)
    end
    # Limit the response to the measured calibration extrema. Independent
    # BVP holdouts must still support the error bound across the whole box.
    low=node("response_lower","maximum","1",fit,c("log_min","1",lower))
    high=node("response_upper","minimum","1",low,c("log_max","1",upper))
    ratio=node("emissivity_ratio","exp","1",high)
    eff=node("emissivity","multiply","m^3",ratio,c("emissivity_scale","m^3",exp(nominal)))
    activation=node("drive_activation","divide","1",p,positive)
    raw=node("radiation_scale","multiply","1",eff,impurity)
    depth=node("radiation_depth","multiply","1",activation,raw)
    total=node("saturation","add","1",first(u_powers),depth)
    node("root","divide","1",depth,total)
    (;expression=Dict("root"=>"root","nodes"=>ast),maximum_power=pmax)
end

function oracle_split(data,inputs,output,domain;fixed=Dict())
    rows=[data["calibration"];data["holdout"]]
    length(data["holdout"])>=3 && length(data["calibration"])>=2 ||
        throw(ArgumentError("need separate calibration and at least three holdouts"))
    points=Set{String}()
    for row in rows
        x=FC.card_point(row["inputs"],inputs,domain;fixed)
        key=FC.card_point_digest(x)
        key in points && throw(ArgumentError("duplicate calibration or holdout inputs"))
        push!(points,key)
        r=get(row,"solver_residual",Inf)
        FC.card_number(r) && 0<=r<ORACLE_RESIDUAL_LIMIT ||
            throw(ArgumentError("dataset contains an unconverged sample"))
        y=FC.card_payload(row["expected"],output)
        all(>=(0),stage10_elements(y)) || throw(ArgumentError("negative reference output"))
    end
end

function shear_oracle_fit(inputs,domain,data)
    kernel=data["kernel_calibration"]
    length(kernel["x"])==length(kernel["y"]) &&
        all(ShearTransportOracle.growth_weight(x,8192)==y for (x,y) in zip(kernel["x"],kernel["y"])) ||
        throw(ArgumentError("serialized spectrum does not reproduce under the registered oracle"))
    for k in ("te","ti","ne","ni","gb")
        if haskey(domain,k)
            domain[k]=[first(domain[k])/4,4last(domain[k])]
        end
    end
    domain["gb"][1]=0
    domain["collisionality"][1]=0
    domain["collisionality"][2]*=4
    if haskey(domain,"magnetic_shear")
        domain["magnetic_shear"]=[min(first(domain["magnetic_shear"]),-0.1),max(last(domain["magnetic_shear"]),0.1)]
    end
    domain["shear"]=[min(0,first(domain["shear"])),max(0,last(domain["shear"]))]
    prototype=first(data["holdout"])["inputs"]
    larger_shear=map(_->last(domain["shear"]),stage10_elements(prototype["shear"]))
    higher=prototype["shear"] isa Real ? only(larger_shear) : collect(larger_shear)
    limit_inputs=merge(prototype,Dict("shear"=>zero.(prototype["shear"])))
    zeros_gb=zero.(prototype["gb"])
    checks=[Dict("kind"=>"zero_drive","input"=>"gb","inputs"=>merge(prototype,Dict("gb"=>zeros_gb)),"expected"=>zeros_gb),
        Dict("kind"=>"limit","input"=>"shear","inputs"=>limit_inputs,"expected"=>prototype["gb"],
            "absolute_tolerance"=>16eps(maximum(prototype["gb"]))),
        Dict("kind"=>"monotone","input"=>"shear","direction"=>"decreasing","inputs"=>limit_inputs,"higher"=>higher)]
    (;id="oracle_radial_shear_quench",expression=shear_card_expression(inputs,domain,kernel),checks,
        fixed=Dict(),fidelity="Offline broadband ion-scale transport surrogate",
        assumptions=["Local electrostatic growth band with no destabilizing parallel velocity shear",
            "The unsheared diffusivity bounds the collisional floor",
            "Toroidal context selects the circular, single-ion Chang–Hinton floor using the local safety factor and transit length"])
end

function sol_oracle_fit(inputs,domain,data)
    calibration=data["calibration"]
    sample=first(calibration)["inputs"]
    fixed=Dict(k=>sample[k] for k in ("T","L"))
    all(row->all(kv->row["inputs"][first(kv)]==last(kv),fixed),[calibration;data["holdout"]]) ||
        throw(ArgumentError("a SOL card requires one fixed impurity spectrum"))
    dynamic=get(data,"sampling_profile","")=="sol_dynamic_v2"
    fit=dynamic ? sol_dynamic_expression(inputs,calibration) : sol_card_expression(inputs,calibration)
    domain["power"]=[0.0,fit.maximum_power]
    domain["fz"][1]=0.0
    if dynamic
        holdout=data["holdout"]
        powers=extrema(r["inputs"]["power"] for r in holdout)
        powers==Tuple(domain["power"]) ||
            throw(ArgumentError("dynamic SOL holdouts must reach both power-domain limits"))
        edge(r)=r["inputs"]["ne"] isa Real ? r["inputs"]["ne"] : last(r["inputs"]["ne"])
        lo,hi=extrema(edge(r) for r in holdout)
        all(r->lo<=edge(r)<=hi,calibration) ||
            throw(ArgumentError("dynamic SOL edge density calibration extends beyond independent holdouts"))
        density_range=extrema(v for r in holdout for v in stage10_elements(r["inputs"]["ne"]))
        density_range==Tuple(domain["ne"]) ||
            throw(ArgumentError("dynamic SOL holdouts must reach both limits of the declared density field"))
    end
    prototype=first(r["inputs"] for r in data["holdout"] if r["inputs"]["power"]>0)
    zero_power=merge(prototype,Dict("power"=>0.0))
    zero_impurity=merge(prototype,Dict("fz"=>0.0))
    checks=[Dict("kind"=>"zero_drive","input"=>"power","inputs"=>zero_power,"expected"=>0.0),
        Dict("kind"=>"limit","input"=>"fz","inputs"=>zero_impurity,"expected"=>0.0),
        Dict("kind"=>"monotone","input"=>"fz","direction"=>"increasing","inputs"=>zero_impurity,"higher"=>last(domain["fz"]))]
    (;id="oracle_sol_impurity_radiation",expression=fit.expression,checks,fixed,
        fidelity="Offline field-aligned impurity radiation surrogate",
        assumptions=[dynamic ? "Frozen ion cooling spectrum and independently held-out power-per-particle and density response" :
                "Frozen ion cooling spectrum and local radiative response over the supported power range",
            "Positive-power samples are on the one-dimensional sonic branch with target temperature at or above 1 eV",
            "The scalar output describes impurity radiation separately from other power channels"])
end

function oracle_card_id(base_id,incumbents,identity)
    any(c->c["id"]==base_id,incumbents) || return base_id
    digest=FC.discovery_contract_digest(identity)
    base_id*"_"*first(digest,8)
end

function oracle_admission_bounds(lower,upper)
    -0.6<=lower<=upper<=0.6 || throw(DomainError((lower,upper),"measured surrogate envelope exceeds the admission cap"))
    lower,upper
end

function oracle_relative_errors(rows,predict)
    errors=Float64[]
    for row in rows
        expected=stage10_elements(row["expected"])
        predicted=stage10_elements(predict(row))
        length(expected)==length(predicted) ||
            throw(DimensionMismatch("oracle and surrogate have different support counts"))
        for (ref,calc) in zip(expected,predicted)
            isfinite(ref) && isfinite(calc) || throw(DomainError((ref,calc),"nonfinite oracle comparison"))
            if iszero(calc)
                iszero(ref) || throw(DomainError(ref,"nonzero reference at a zero surrogate output"))
            else
                push!(errors,ref/calc-1)
            end
        end
    end
    errors
end

function oracle_error_envelope(heldout,calibration,margin)
    isempty(heldout) && throw(ArgumentError("no nonzero comparison supports"))
    # The fitted expression is already frozen. Neither split replaces the other.
    lo,hi=extrema(heldout)
    if !isempty(calibration)
        train_lo,train_hi=extrema(calibration)
        lo,hi=min(lo,train_lo),max(hi,train_hi)
    end
    oracle_admission_bounds(min(0,lo)-margin,max(0,hi)+margin)
end

function gk_calibration_domain(data,types,outtype)
    rows=[data["calibration"];data["holdout"]]
    ids=[get(row,"physical_input_sha256","") for row in rows]
    all(id->id isa String && occursin(r"^[0-9a-f]{64}$",id),ids) && allunique(ids) ||
        throw(ArgumentError("missing or repeated physical GK input across splits"))
    domain=Dict(k=>collect(extrema(Float64(v) for r in data["calibration"]
        for v in stage10_elements(r["inputs"][k]))) for k in keys(types))
    # Freeze the calibration box before the independent comparison.
    oracle_split(data,types,outtype,FC.card_domain(domain,types).bounds)
    domain
end

function compile_oracle_draft(request,data,base_library)
    started=time_ns()
    get(data,"schema","")=="fusionconcept_oracle_truth_v1" && get(data,"status","")=="computed" &&
        get(data["benchmark"],"status","")=="passed" && data["target"]==request["target"] ||
        throw(ArgumentError("request has no successful oracle truth dataset"))
    oracle_id=data["oracle_id"]
    get(request,"oracle_id",get(DEFAULT_STAGE10_ORACLE,request["target"],oracle_id))==oracle_id &&
        haskey(REGISTERED_ORACLES,oracle_id) || throw(ArgumentError("no admitted compiler profile for this oracle"))
    m=REGISTERED_ORACLES[oracle_id]
    external=m===nothing
    oracle=external ? FC.registered_oracle_record(oracle_id) : oracle_record(m)
    if external
        certificate=data["certificate"]
        certificate["solver"]==oracle_id && certificate["oracle_code_sha256"]==oracle["code_sha256"] &&
            certificate["request_sha256"]==FC.discovery_contract_digest(request) && certificate["rows_sha256"]==
                FC.discovery_contract_digest(Dict(k=>data[k] for k in ("calibration","holdout"))) ||
            throw(ArgumentError("L5 Oracle sample certificate differs"))
    else
        data["benchmark"]==m.self_benchmark() || throw(ArgumentError("serialized benchmark does not reproduce"))
    end
    data["oracle"]==oracle || throw(ArgumentError("oracle code digest or benchmark metadata mismatch"))
    get(data,"sampling_profile","")==get(request,"sampling_profile","") ||
        throw(ArgumentError("oracle dataset sampling profile differs from frozen request"))
    length(data["calibration"])>=2 && length(data["holdout"])>=3 ||
        throw(ArgumentError("need separate calibration and at least three holdouts"))
    rows=[data["calibration"];data["holdout"]]
    for (split,holdout) in (("calibration",false),("holdout",true)), row in data[split]
        external && continue
        oracle_sample(m,row["inputs"];steps=oracle_steps(m,holdout))==row ||
            throw(ArgumentError("serialized sample does not reproduce under the registered oracle"))
    end
    sig=oracle_signature(request,rows)
    inputs=Dict(k=>portable_oracle_port(stage10_ports(sig)[k]) for k in keys(first(rows)["inputs"]))
    output=portable_oracle_port(sig["output"])
    types=Dict(k=>FC.card_type(v;pointwise=true) for (k,v) in inputs)
    outtype=FC.card_type(output;pointwise=true)
    domain=oracle_id=="l5_gyrokinetic_transport" ? gk_calibration_domain(data,types,outtype) :
        Dict(k=>collect(extrema(Float64(v) for r in (external ? data["calibration"] : rows)
            for v in stage10_elements(r["inputs"][k]))) for k in keys(types))
    fit=oracle_id=="l5_gyrokinetic_transport" ? l5_transport_oracle_fit(inputs,output,domain,data) :
        external ? l5_scalar_oracle_fit(inputs,output,domain,data) : m===ShearTransportOracle ?
        shear_oracle_fit(inputs,domain,data) : sol_oracle_fit(inputs,domain,data)
    bounds=FC.card_domain(domain,types).bounds
    oracle_split(data,types,outtype,bounds;fixed=fit.fixed)
    expression=fit.expression
    formula=FC.compile_card_expression(fit.id,expression,types,outtype)
    predict(row)=formula.evaluate(FC.card_point(row["inputs"],types,bounds;fixed=fit.fixed))
    residuals=oracle_relative_errors(data["holdout"],predict)
    calibration_errors=external ? oracle_relative_errors(data["calibration"],predict) : Float64[]
    holdout=map(enumerate(data["holdout"])) do (i,row)
        merge(row,Dict("basis"=>"independent_numerical_solution","source"=>first(oracle["benchmark_sources"]),
            "locator"=>"$oracle_id numerical holdout $i at the serialized SI inputs"))
    end
    margin=max(0.01,4maximum(r["solver_residual"] for r in rows))
    lower,upper=oracle_error_envelope(residuals,calibration_errors,margin)
    lo,hi=extrema(residuals)
    incumbents=ispath(base_library) ? FC.model_library_delta(base_library,Dict()) : []
    priority=1+maximum((c["priority"] for c in incumbents if c["category"]==request["target"]);init=0)
    id=oracle_card_id(fit.id,incumbents,Dict("oracle"=>oracle,"inputs"=>inputs,
        "domain"=>domain,"expression"=>expression,"calibration"=>data["calibration"],"holdout"=>holdout))
    card=Dict("id"=>id,"kind"=>request["kind"],"category"=>request["target"],"priority"=>priority,
        "fidelity"=>fit.fidelity,"source"=>first(oracle["benchmark_sources"]),"assumptions"=>fit.assumptions,
        "verification_tier"=>"oracle_calibrated","oracle"=>oracle,"inputs"=>inputs,
        "outputs"=>Dict("value"=>output),"expression"=>expression,"domain"=>domain,
        "calibration"=>[r["inputs"] for r in data["calibration"]],"calibration_sources"=>oracle["benchmark_sources"],
        "holdout"=>holdout,"checks"=>fit.checks,"uncertainty"=>Dict("lower"=>lower,"upper"=>upper,
            "basis"=>(external ? "Signed calibration and independent holdout envelope plus a numerical and interpolation allowance" :
                "True held-out signed relative extrema plus a numerical and interpolation allowance"),
            "unquantified"=>(external ? "Model form outside the signed L5 sampling box" : m.LIMITS)))
    isempty(fit.fixed) || (card["fixed_components"]=fit.fixed)
    report=Dict("target"=>request["target"],"card_id"=>id,"node_count"=>length(expression["nodes"]),
        "calibration_count"=>length(data["calibration"]),"holdout_count"=>length(holdout),
        "heldout_min_relative_error"=>lo,"heldout_max_relative_error"=>hi,"relative_lower"=>lower,"relative_upper"=>upper,
        "oracle_seconds"=>data["seconds"],"compile_seconds"=>(time_ns()-started)/1e9)
    if external
        report["calibration_relative_supports"]=length(calibration_errors)
        report["heldout_relative_supports"]=length(residuals)
        report["relative_margin"]=margin
        if !isempty(calibration_errors)
            report["calibration_min_relative_error"],report["calibration_max_relative_error"]=extrema(calibration_errors)
        end
    end
    card,report
end

function oracle_run_stage5(library,output;reuse=nothing,threads=min(4,Sys.CPU_THREADS))
    script=joinpath(@__DIR__,"validate_stage5.jl")
    project=dirname(@__DIR__)
    reuse_args=reuse===nothing ? String[] : ["--reuse",reuse]
    run(ignorestatus(`$(Base.julia_cmd()) -O1 --threads=$threads --project=$project --startup-file=no $script $output --model-library $library $reuse_args`))
end

function oracle_stage5_receipt(process_passed,summary)
    isfile(summary) || return Dict("status"=>"missing_benchmark_report")
    result=TOML.parsefile(summary)
    rows=[row for case in result["cases"] for row in [case["nominal"];case["variants"]]]
    metrics=("relative_energy_residual","maximum_step_relative_energy_residual","maximum_inventory_relative_defect")
    defects=[get(get(row,"metrics",Dict()),key,nothing) for row in rows for key in metrics]
    measured=!isempty(defects) && all(x->x isa Real && isfinite(x) && x>=0,defects)
    readiness=result["framework_stage6_readiness"]
    passed=process_passed && readiness && length(rows)==15 && measured && maximum(defects)<1e-6
    Dict("status"=>passed ? "passed" : "failed","trajectory_count"=>length(rows),
        "framework_stage6_readiness"=>readiness,
        "max_relative_conservation_defect"=>measured ? maximum(defects) : "unavailable")
end

function oracle_preview(request,base,library,checkpoint,card_id)
    previous=stage7_checkpoint(checkpoint)
    previous.models==FC.library_index(base) ||
        throw(ArgumentError("checkpoint does not carry the supplied active library"))
    task=discovery_concept_task(previous.mission)
    ids=unique([s["candidate"] for s in request["sampling_cases"]])
    isempty(ids) && throw(ArgumentError("prospective re-evaluation needs source candidates"))
    rows=with_registry_context(RegistryContext()) do
        load_model_library!(library)
        with_shell_geometry_cache() do
            map(ids) do id
                before=previous.records[findfirst(==(id),previous.ids)]
                proposal=TOML.parsefile(discovery_checkpoint_file(checkpoint,id,"proposal.toml"))
                calculation=stage65_calculation(proposal["concept"],task;time_limit_s=300)
                stage7_comparison(before,merge(calculation.row,Dict("id"=>id)),[card_id])
            end
        end
    end
    verdict=stage7_publication_summary(rows)
    merge(verdict,Dict("candidates"=>rows,
        "sampled_new_card"=>any(r->card_id in r["active_cards"] && r["computed_support_count"]>0,rows),
        "frontier_new_hard_rejects"=>count(r->r["bucket_before"] in ("A","B") && r["bucket_after"]=="hard_reject",rows)))
end

function compile_oracle_main(args)
    length(args) in (4,5) || error("usage: compile_oracle_card.jl request_target.toml truth_dataset.toml active_library NEW_OUTPUT [CHECKPOINT]")
    paths=abspath.(args)
    request,data=TOML.parsefile.(paths[1:2])
    base,output=paths[3:4]
    mkdir(output)
    receipt=joinpath(output,"compile_report.toml")
    started=time_ns()
    report=Dict{String,Any}()
    try
        req=stage10_request(request)
        if get(data,"status","")!="computed"
            report["sampling_status"]=get(data,"status","unavailable")
            report["sampling_failures"]=get(data,"sampling_failures",[])
        end
        card,report=compile_oracle_draft(request,data,base)
        mktempdir() do sandbox
            inbox=mkdir(joinpath(sandbox,"inbox"))
            draft=oracle_write(joinpath(inbox,card["id"]*".toml"),card)
            validation=with_registry_context(RegistryContext()) do
                load_model_library!(base)
                validate_model_card(draft;request=req)
            end
            report["validation"]=validation
            validation["status"]=="validated" || throw(ArgumentError(validation["reason"]))
            library=joinpath(sandbox,"library")
            cp(base,library)
            admission=replenish_model_library!([req],inbox,library)
            admission["accepted_count"]==1 || throw(ArgumentError("isolated admission rejected compiled draft"))
            stage5=joinpath(sandbox,"stage5")
            process=oracle_run_stage5(library,stage5)
            report["stage5"]=oracle_stage5_receipt(success(process),joinpath(stage5,"summary.toml"))
            report["stage5"]["status"]=="passed" ||
                throw(ArgumentError("isolated Stage 5.5 regression rejected compiled draft"))
            if length(paths)==5
                preview=oracle_preview(request,base,library,paths[5],card["id"])
                report["prospective_reevaluation"]=preview
                preview["publication_accepted"] && preview["sampled_new_card"] &&
                    iszero(preview["frontier_new_hard_rejects"]) ||
                    throw(ArgumentError("compiled card did not pass prospective re-evaluation"))
            end
            oracle_write(joinpath(output,card["id"]*".toml"),card)
            report["status"]="validated"
        end
        report["total_seconds"]=(time_ns()-started)/1e9
        oracle_write(receipt,report)
        0
    catch err
        err isa Union{ArgumentError,DomainError,DimensionMismatch,KeyError} || rethrow()
        if err isa DomainError && err.msg=="measured surrogate envelope exceeds the admission cap"
            report["failure_stage"]="surrogate_envelope"
            report["measured_envelope"]=collect(err.val)
        end
        oracle_write(receipt,merge(report,Dict("status"=>"rejected","target"=>request["target"],
            "reason"=>sprint(showerror,err),"total_seconds"=>(time_ns()-started)/1e9)))
        1
    end
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && exit(compile_oracle_main(ARGS))
