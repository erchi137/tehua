function l5_scalar_oracle_fit(inputs,output,domain,data)
    if all(k->haskey(inputs,k),("ne","fz","parallel_area","T","L"))
        return l5_sol_multivariate_fit(inputs,output,domain,data)
    end
    all(p->p["shape"]=="scalar",values(inputs)) && output["shape"]=="scalar" ||
        throw(ArgumentError("the generic L5 fitter requires scalar typed ports"))
    calibration=data["calibration"]
    names=sort!(filter(k->!all(row->row["inputs"][k]==first(calibration)["inputs"][k],calibration),collect(keys(inputs))))
    isempty(names) && throw(ArgumentError("L5 calibration needs a varying physical input"))
    haskey(inputs,"power") && inputs["power"]["unit"]=="W" ||
        throw(ArgumentError("a calibrated L5 process closure needs a typed power driver"))
    drive_reference=last(domain["power"])
    drive_reference>0 && all(row->row["inputs"]["power"]>0,[calibration;data["holdout"]]) ||
        throw(ArgumentError("L5 calibration and held-out cases need positive drive"))
    domain["power"][1]=0.0
    center=Dict(k=>sum(domain[k])/2 for k in names)
    width=Dict(k=>max(last(domain[k])-first(domain[k]),eps(abs(center[k]))) for k in names)
    x=[(row["inputs"][k]-center[k])/width[k] for row in calibration,k in names]
    y=Float64[row["expected"]*drive_reference/row["inputs"]["power"] for row in calibration]
    n,p=size(x)
    affine=hcat(ones(n),x)
    fits=[(;family=:affine,coefficients=pinv(affine)*y)]
    quadratic=hcat(affine,x.^2)
    n>=1+2p && push!(fits,(;family=:quadratic,coefficients=pinv(quadratic)*y))
    if all(>(0),y) && output["unit"]=="1"
        push!(fits,(;family=:exp,coefficients=pinv(affine)*log.(y)))
        if n>=p+2
            c=pinv(hcat(affine,-y.*x[:,1]))*y
            abs(c[end])<1.99 && push!(fits,(;family=:rational,coefficients=c))
        end
    end
    function prediction(model)
        c=model.coefficients
        model.family==:quadratic && return quadratic*c
        model.family==:exp && return exp.(affine*c)
        model.family==:rational && return (affine*c[1:end-1])./(1 .+ c[end].*x[:,1])
        affine*c
    end
    score(model)=sum(abs2,(prediction(model)-y)./max.(abs.(y),eps(Float64)))+eps(Float64)*length(model.coefficients)
    fit=argmin(score,fits)
    ast=Dict{String,Any}()
    function node(name,op,unit,args...;factor=1.0)
        ast[name]=Dict("op"=>op,"unit"=>unit,"shape"=>"scalar","args"=>collect(args),"factor"=>factor,"exponent"=>1)
        name
    end
    unit=output["unit"]
    root=node("offset","constant",unit;factor=fit.coefficients[1])
    for (i,name) in enumerate(names)
        input_unit=inputs[name]["unit"]
        midpoint=node("center_$i","constant",input_unit;factor=center[name])
        span=node("span_$i","constant",input_unit;factor=width[name])
        delta=node("delta_$i","subtract",input_unit,"\$"*name,midpoint)
        z=node("coordinate_$i","divide","1",delta,span)
        c=node("slope_$i","constant",unit;factor=fit.coefficients[i+1])
        term=node("linear_$i","multiply",unit,c,z)
        root=node("sum_$i","add",unit,root,term)
        if fit.family==:quadratic
            c2=node("curvature_$i","constant",unit;factor=fit.coefficients[1+p+i])
            square=node("square_$i","multiply","1",z,z)
            q=node("quadratic_$i","multiply",unit,c2,square)
            root=node("quadratic_sum_$i","add",unit,root,q)
        end
    end
    if fit.family==:exp
        root=node("exponential","exp","1",root)
    elseif fit.family==:rational
        correction=node("rational_adjustment","scale","1","coordinate_1";factor=fit.coefficients[end])
        denominator=node("denominator","add","1",node("one","constant","1"),correction)
        root=node("rational","divide","1",root,denominator)
    end
    scale=node("reference_drive","constant","W";factor=drive_reference)
    drive=node("drive_fraction","divide","1","\$power",scale)
    node("root","multiply",unit,root,drive)
    expression=Dict("root"=>"root","nodes"=>ast)
    driver=names[something(findfirst(!=("power"),names),1)]
    lo,hi=domain[driver]
    lo<hi || throw(ArgumentError("L5 calibration requires a varying driver"))
    boundary=argmin(r->r["inputs"][driver],calibration)
    wrapped=driver=="power" ? merge(boundary["inputs"],Dict("power"=>0.0)) : boundary["inputs"]
    expected=driver=="power" ? 0.0 : boundary["expected"]
    typed=Dict(k=>FC.card_type(v;pointwise=true) for (k,v) in inputs)
    fn=FC.compile_card_expression("l5_calibration",expression,typed,FC.card_type(output;pointwise=true)).evaluate
    at_low=fn(wrapped)
    change=fn(merge(wrapped,Dict(driver=>hi)))-at_low
    isfinite(change) && !iszero(change) || throw(ArgumentError("no resolved L5 response to the declared driver"))
    checks=[Dict("kind"=>"zero_drive","input"=>"power","inputs"=>merge(wrapped,Dict("power"=>0.0)),"expected"=>0.0),
        Dict("kind"=>"limit","input"=>driver,"inputs"=>wrapped,"expected"=>expected,
            "absolute_tolerance"=>abs(at_low-expected)+16eps(abs(at_low))),
        Dict("kind"=>"monotone","input"=>driver,"inputs"=>wrapped,"higher"=>hi,
            "direction"=>change>0 ? "increasing" : "decreasing")]
    (;id=data["oracle_id"],expression,checks,fixed=Dict(),fidelity="L5 solver calibrated scalar closure",
        assumptions=["Fit applies to the declared input box and independently solved L5 cases"])
end

function l5_sol_multivariate_fit(inputs,output,domain,data)
    output["shape"]=="scalar" && output["unit"]=="1" ||
        throw(ArgumentError("L5 SOL radiation must be a scalar fraction"))
    fixed=Dict(k=>first(data["calibration"])["inputs"][k] for k in ("T","L"))
    all(r->all(k->r["inputs"][k]==fixed[k],keys(fixed)),[data["calibration"];data["holdout"]]) ||
        throw(ArgumentError("the L5 SOL cooling spectrum varies within a single card box"))
    fit=sol_dynamic_expression(inputs,data["calibration"])
    maximum(r->r["inputs"]["power"],data["holdout"])<=fit.maximum_power ||
        throw(ArgumentError("SOL holdout power exceeds the measured calibration range"))
    domain["power"]=[0.,fit.maximum_power]
    domain["fz"][1]=0.
    prototype=first(r["inputs"] for r in data["calibration"] if r["inputs"]["power"]>0)
    zero_power=merge(prototype,Dict("power"=>0.))
    zero_impurity=merge(prototype,Dict("fz"=>0.))
    checks=[Dict("kind"=>"zero_drive","input"=>"power","inputs"=>zero_power,"expected"=>0.),
        Dict("kind"=>"limit","input"=>"fz","inputs"=>zero_impurity,"expected"=>0.),
        Dict("kind"=>"monotone","input"=>"fz","inputs"=>zero_impurity,"higher"=>last(domain["fz"]),"direction"=>"increasing")]
    (;id=data["oracle_id"],expression=fit.expression,checks,fixed,
        fidelity="L5 two-stream neutral and trace-impurity SOL calibration",
        assumptions=["Local subsonic inlet closure and frozen coronal cooling spectrum",
            "The physically bounded model applies to the positive-power supports and has a zero-drive limit"])
end

l5_transport_oracle_fit(inputs,output,domain,data)=gk_quench_fit(inputs,output,domain,data,2)

# For a nonnegative turbulent amplitude the signed ratios are decreasing.
# Shared typed Chang-Hinton expression. Use the same collision convention
# as each caller's numerical oracle. eps32*nu_star is nu*q*R/vthermal.
function chang_hinton_nodes(node,ref,one,thermal,scale,meter_second,nu,gyro2,ps_coefficient;scatter_name="magnetized_scattering")
    eps_ref,q=ref("inverse_aspect_ratio"),ref("safety_factor")
    eps_sqrt=node("aspect_sqrt","dimensionless_power","1",eps_ref;factor=0.5)
    eps32=node("aspect_3_over_2","multiply","1",eps_ref,eps_sqrt)
    eps2=node("aspect_squared","power","1",eps_ref;exponent=2)
    thermal_twice=node("ion_thermal_speed_squared","scale","m^2/s^2",thermal;factor=2.0)
    normalized_thermal=node("normalized_thermal_speed_squared","divide","1",thermal_twice,scale)
    thermal_sqrt=node("normalized_thermal_speed","dimensionless_power","1",normalized_thermal;factor=0.5)
    vthermal=node("ion_thermal_speed","multiply","m/s",thermal_sqrt,meter_second)
    length=node("transit_length","multiply","m",q,ref("major_radius"))
    transit_speed=node("collision_transit_numerator","multiply","m/s",nu,length)
    transit=node("transit_collisionality","divide","1",transit_speed,vthermal)
    coupling=node("banana_transition_product","multiply","1",transit,eps32)
    transition=node("banana_transition_sqrt","dimensionless_power","1",coupling;factor=0.5)
    d1=node("banana_transition","scale","1",transition;factor=1.03)
    d2=node("plateau_transition","scale","1",transit;factor=0.31)
    bpden=node("banana_plateau_denominator","add","1",eps32,node("total_transition","add","1",d1,d2))
    c=node("banana_coefficient","constant","1";factor=0.66)
    finite=node("finite_aspect_positive","scale","1",eps_sqrt;factor=1.88)
    correction=node("finite_aspect_negative","scale","1",eps_ref;factor=1.54)
    bpcoeff=node("finite_aspect_coefficient","subtract","1",node("finite_aspect_unadjusted","add","1",c,finite),correction)
    metric= node("toroidal_metric_correction","scale","1",eps2;factor=1.5)
    g1=node("toroidal_metric","add","1",one,metric)
    bp=node("banana_plateau_response","divide","1",node("banana_metric_product","multiply","1",bpcoeff,g1),bpden)
    complement=node("aspect_complement","subtract","1",one,eps2)
    sqrt_complement=node("passing_orbit_metric","dimensionless_power","1",complement;factor=0.5)
    plus=node("metric_denominator","add","1",one,sqrt_complement)
    stable=node("toroidal_metric_difference","add","1",node("toroidal_metric_constant","constant","1";factor=1.5),
        node("inverse_metric_denominator","divide","1",one,plus))
    psnum=node("pfirsch_schluter_numerator","scale","1",transit;factor=ps_coefficient)
    psden=node("pfirsch_schluter_denominator","add","1",one,node("pfirsch_schluter_transition","scale","1",transit;factor=0.74))
    ps=node("pfirsch_schluter_response","divide","1",node("pfirsch_schluter_metric","multiply","1",psnum,stable),psden)
    q2=node("safety_factor_squared","power","1",q;exponent=2)
    geometry=node("neoclassical_response","multiply","1",q2,node("total_orbit_response","add","1",bp,ps))
    scatter=node(scatter_name,"divide","s",nu,gyro2)
    diffusion=node("thermal_scattering_diffusivity","multiply","m^2/s",thermal_twice,scatter)
    neo=node("chang_hinton_diffusivity","multiply","m^2/s",geometry,diffusion)
    neo
end

# Independent SI evaluation for the limit check and to separate the
# calibration's residual 1/nu and anomalous terms from banana conduction.
function gk_circular_floor(port,speed2,nu,omega)
    q=abs(port("safety_factor"))
    eps=port("inverse_aspect_ratio")
    R=port("major_radius")
    0<eps<1 && R>0 && q>0 || throw(ArgumentError("invalid circular transport context"))
    transit=nu*q*R/sqrt(2speed2)
    g=1+1.5eps^2
    bp=(.66+1.88sqrt(eps)-1.54eps)*g/(eps^1.5+1.03sqrt(transit*eps^1.5)+.31transit)
    ps=.58transit*(1.5+inv(1+sqrt(1-eps^2)))/(1+.74transit)
    2speed2*nu*(q/omega)^2*(bp+ps)
end

# Balance the two extreme calibration errors with the collisional
# contribution fixed. This objective never reads a holdout.
function gk_relative_band_amplitude(rows,floor_scale,basis)
    lo=0.
    hi=maximum(s->s.total/basis(s),rows)
    isfinite(hi) && hi>0 || throw(ArgumentError("degenerate GK calibration scale"))
    error_range(a)=extrema(s->s.total/(s.banana+floor_scale*s.classical+a*basis(s))-1,rows)
    # If all trends undercut the measured floor, extra turbulence cannot
    # improve either side. Do not subtract from classical scattering.
    if sum(error_range(0.))<=0
        return 0.
    end
    for _ in 1:64
        mid=(lo+hi)/2
        if sum(error_range(mid))>0
            lo=mid
        else
            hi=mid
        end
    end
    hi
end

function gk_quench_fit(inputs,output,domain,data,exponent;loss=:relative_band)
    loss in (:relative_band,:weighted_squares) || throw(ArgumentError("unsupported GK fit objective"))
    exponent in (2,4) || throw(ArgumentError("unsupported GK shear exponent"))
    for (key,unit) in (("te","K"),("ti","K"),("mi","kg"),("zi","1"),("B","T"),
            ("rate","1/m"),("shear","1/s"),("gb","m^2/s"),("collisionality","1"))
        haskey(inputs,key) && inputs[key]["unit"]==unit || throw(ArgumentError("expected GK $key in $unit"))
    end
    output["unit"]=="m^2/s" && output["shape"] in ("scalar","cells") ||
        throw(ArgumentError("L5 GK diffusivity requires scalar or pointwise SI output"))
    calibration=data["calibration"]
    samples=NamedTuple[]
    circular=all(k->haskey(inputs,k),("major_radius","inverse_aspect_ratio","safety_factor"))
    if circular
        minimum(domain["inverse_aspect_ratio"])>0 && maximum(domain["inverse_aspect_ratio"])<1 &&
            minimum(domain["major_radius"])>0 && minimum(domain["safety_factor"])>0 ||
            throw(ArgumentError("toroidal fit requires positive radii and safety factors"))
    end
    charge=FC.Types.SI_ELEMENTARY_CHARGE_C
    for row in calibration
        x=row["inputs"]
        cell(v,i)=v isa Real ? v : v[i]
        port(k,i)=cell(x[k],i)
        for (i,y) in enumerate(stage10_elements(row["expected"]))
            mi=port("mi",i)
            ion_speed2=ShearTransportOracle.KB*port("ti",i)/mi
            drive=port("rate",i)*sqrt(ShearTransportOracle.KB*(port("te",i)+port("ti",i))/mi)
            mag=haskey(x,"magnetic_shear") ? port("magnetic_shear",i) : 0.
            ν=port("collisionality",i)*drive
            gyro=port("zi",i)*charge*port("B",i)/mi
            classical=ion_speed2*ν/(gyro^2+ν^2)
            gb=port("gb",i)
            neoclassical=cell(row["neoclassical_diffusivity_m2_s"],i)
            gb>0 && drive>0 && classical>0 && neoclassical>0 && y>0 ||
                throw(ArgumentError("positive GK fit scales and observed diffusivity required"))
            neoclassical>=classical*(1-32eps()) ||
                throw(ArgumentError("GK observation undercuts classical scattering"))
            aspect=haskey(x,"inverse_aspect_ratio") ? port("inverse_aspect_ratio",i) : 0.
            push!(samples,(;z=abs(port("shear",i))/drive*(1+mag^2/4),
                classical,neoclassical,gb,turbulent=y-neoclassical,total=y,aspect,
                banana=circular ? gk_circular_floor(k->port(k,i),ion_speed2,ν,gyro) : 0.,
                gradient=haskey(x,"R_over_LT") ? abs(port("R_over_LT",i)) : 0.))
        end
    end
    aspect_nodes=sort!(unique(getproperty.(samples,:aspect)))
    # Learn the enhancement of the collisional floor separately from shear
    # quenching so that a change in temperature retains its cyclotron scaling.
    weighted_mean(rows,weight,output)=sum(s->weight(s)*output(s),rows)/sum(s->abs2(weight(s)),rows)
    at_aspect(k)=[s for s in samples if s.aspect==k]
    # Fit only the non-omnigenous excess over classical + trapped
    # conduction. Subtract before dividing by the small classical term.
    # A physically negative excess beyond roundoff is a model conflict.
    excess(s)=s.neoclassical-(s.classical+s.banana)
    all(s->excess(s)>=-64eps(s.neoclassical),samples) ||
        throw(ArgumentError("GK calibration undercuts the resolved collisional floor"))
    collisional=[1+weighted_mean(at_aspect(k),s->s.classical/s.total,
        s->max(0.,excess(s))/s.total) for k in aspect_nodes]
    positive_shear=filter(>(0),getproperty.(samples,:z))
    isempty(positive_shear) && throw(ArgumentError("GK calibration does not sample finite shear"))
    reference=maximum(positive_shear)
    # Fit an empirical, non-negative dependence on the normalized drive
    # within the calibration interval. Use the linear basis when different
    # gyro-Bohm values at fixed geometry are unavailable.
    gb_ref=maximum(s->s.gb,samples)
    resolved=any(k->length(unique(s.gb for s in at_aspect(k)))>=2,aspect_nodes)
    responses=loss===:relative_band && resolved ? (0.,.5,1.) : (0.,)
    # Flux-to-diffusivity conversion divides by the local temperature
    # gradient. Compare a bounded inverse-gradient basis to the original
    # fit using calibration only. Never divide by a zero gradient.
    haskey(inputs,"R_over_LT") && inputs["R_over_LT"]["unit"]!="1" &&
        throw(ArgumentError("expected dimensionless R_over_LT"))
    minimum_gradient=minimum(s->s.gradient,samples)
    gradients=loss===:relative_band && minimum_gradient>0 ?
        (false,true) : (false,)
    fits=map(Iterators.product(responses,[.03,.1,.3,1.,3.,10.]./reference,gradients)) do (response,scale,inverse)
        basis(s)=s.gb*(s.gb/gb_ref)^response/(1+(scale*s.z)^exponent)/(inverse ? s.gradient : 1.)
        per_node=map(eachindex(aspect_nodes)) do j
            rows=at_aspect(aspect_nodes[j])
            if loss===:weighted_squares
                amplitude=max(0.,weighted_mean(rows,s->basis(s)/s.total,s->s.turbulent/s.total))
                error=sum(s->abs2((basis(s)*amplitude-s.turbulent)/s.total),rows)
            else
                amplitude=gk_relative_band_amplitude(rows,collisional[j],basis)
                error=maximum(s->abs(s.total/(s.banana+collisional[j]*s.classical+amplitude*basis(s))-1),rows)
            end
            (;amplitude,error)
        end
        score=loss===:weighted_squares ? sum(r->r.error,per_node) : maximum(r->r.error,per_node)
        (;scale,response,inverse,score,turbulent=getproperty.(per_node,:amplitude))
    end
    chosen=argmin(f->(f.score,f.inverse,f.response,f.scale),fits)
    best=chosen.scale
    response=chosen.response
    turbulent=chosen.turbulent
    ast=Dict{String,Any}()
    ref(k)="\$"*k
    shape(k)=startswith(k,"\$") ? inputs[k[2:end]]["shape"] : ast[k]["shape"]
    function node(name,op,unit,args...;properties...)
        field=any(k->shape(k)=="cells",args) ? "cells" : "scalar"
        ast[name]=Dict{String,Any}("op"=>op,"unit"=>unit,"shape"=>field,"args"=>collect(args))
        for (key,value) in properties
            ast[name][string(key)]=value
        end
        name
    end
    c(name,unit,value)=node(name,"constant",unit;factor=value)
    one=c("one","1",1.)
    T=node("temperature_sum","add","K",ref("te"),ref("ti"))
    e=node("thermal_energy","multiply","J",T,c("kb","J/K",ShearTransportOracle.KB))
    velocity2=node("sound_speed_squared","divide","m^2/s^2",e,ref("mi"))
    v2=node("normalized_speed_squared","divide","1",velocity2,c("speed_squared_unit","m^2/s^2",1.))
    speed=node("sound_speed","multiply","m/s",node("normalized_speed","dimensionless_power","1",v2;factor=.5),
        c("speed_unit","m/s",1.))
    γ=node("drive_frequency","multiply","1/s",speed,ref("rate"))
    shear=node("relative_shear","divide","1",ref("shear"),γ)
    if haskey(inputs,"magnetic_shear")
        m2=node("magnetic_shear_squared","power","1",ref("magnetic_shear");exponent=2)
        geometry=node("drive_geometry","add","1",one,node("geometry_weight","scale","1",m2;factor=.25))
        shear=node("geometry_shear","multiply","1",shear,geometry)
    end
    scaled=node("scaled_shear","scale","1",shear;factor=best)
    width=node("quench_denominator","add","1",one,node(exponent==2 ? "shear_squared" : "shear_fourth","power","1",scaled;exponent))
    function amplitude(name,values)
        length(aspect_nodes)==1 && return c(name,"1",only(values))
        node(name,"pwlinear_1d","1",ref("inverse_aspect_ratio");xs=aspect_nodes,ys=values,x_unit="1",y_unit="1")
    end
    normalized_field=node("normalized_field","divide","1",ref("B"),c("tesla","T",1.))
    normalized_mass=node("normalized_mass","divide","1",ref("mi"),c("kg","kg",1.))
    qB=node("charge_field","multiply","1",ref("zi"),normalized_field)
    qBm=node("gyro_factor","divide","1",qB,normalized_mass)
    gyro=node("cyclotron_frequency","multiply","1/s",qBm,c("cyclotron_reference","1/s",charge))
    collision=node("collision_frequency","multiply","1/s",ref("collisionality"),γ)
    r=node("collision_to_cyclotron","divide","1",collision,gyro)
    denominator=node("magnetization","add","1",one,node("collision_squared","power","1",r;exponent=2))
    scatter=node("magnetized_scattering","divide","1",r,denominator)
    ion_energy=node("ion_energy","multiply","J",ref("ti"),"kb")
    ion_speed=node("ion_speed_squared","divide","m^2/s^2",ion_energy,ref("mi"))
    gyro_diffusion=node("gyro_diffusivity","divide","m^2/s",ion_speed,gyro)
    classical=node("classical_diffusivity","multiply","m^2/s",gyro_diffusion,scatter)
    floor=node("neo_diffusivity","multiply","m^2/s",classical,amplitude("neo_geometry",collisional))
    if circular
        gyro2=node("cyclotron_squared","power","1/s^2",gyro;exponent=2)
        neo=chang_hinton_nodes(node,ref,one,ion_speed,"speed_squared_unit","speed_unit",collision,gyro2,.58;scatter_name="orbit_scattering")
        floor=node("collisional_transport","add","m^2/s",floor,neo)
    end
    reduced=node("suppressed_transport","divide","1",amplitude("turbulence_geometry",turbulent),width)
    if chosen.inverse
        magnitude=node("gradient_magnitude","absolute","1",ref("R_over_LT"))
        bounded=node("bounded_gradient","maximum","1",magnitude,c("minimum_gradient","1",minimum_gradient))
        reduced=node("gradient_response","divide","1",reduced,bounded)
    end
    driver_scale=ref("gb")
    if response>0
        normalized=node("relative_gb","divide","1",driver_scale,c("gb_reference","m^2/s",gb_ref))
        factor=response==1 ? normalized :
            node("gb_response","dimensionless_power","1",normalized;factor=response)
        driver_scale=node("empirical_drive","multiply","m^2/s",driver_scale,factor)
    end
    anomalous=node("turbulent_diffusivity","multiply","m^2/s",driver_scale,reduced)
    node("root","add","m^2/s",floor,anomalous)
    # gb is the *turbulent* scale. Turning it off does not suppress classical
    # scattering. The driving difference of the conserved heat flux is ΔT.
    # Never extrapolate the trained coefficient to manufacture a zero.
    minimum(domain["gb"])>0 || throw(ArgumentError("positive trained gyro-Bohm scale required"))
    all(>=(1-32eps()),collisional) || throw(ArgumentError("calibration undercuts classical scattering"))
    any(>(0),turbulent) || throw(ArgumentError("no passive turbulent response identified on calibration"))
    prototype=first(calibration)["inputs"]
    lo,hi=domain["gb"]
    lo<hi || throw(ArgumentError("GK turbulence response needs a resolved gb interval"))
    driver=prototype["gb"]
    like(v)=driver isa Real ? v : fill(v,length(driver))
    edge=merge(prototype,Dict("gb"=>like(lo)))
    # Independently evaluate the scalar limiting law at the true lower
    # boundary using the original SI samples, not the generated expression.
    limits=map(eachindex(stage10_elements(first(calibration)["expected"]))) do j
        s=samples[j]
        k=only(findall(==(s.aspect),aspect_nodes))
        s.banana+s.classical*collisional[k]+lo*(lo/gb_ref)^response*turbulent[k]/(1+(best*s.z)^exponent)/(chosen.inverse ? s.gradient : 1.)
    end
    limit=first(calibration)["expected"] isa Real ? only(limits) : limits
    checks=[Dict("kind"=>"zero_gradient_flux","input"=>"gb","inputs"=>edge),
        Dict("kind"=>"limit","input"=>"gb","inputs"=>edge,"expected"=>limit,
            "absolute_tolerance"=>64eps(maximum(limits))),
        Dict("kind"=>"monotone","input"=>"gb","inputs"=>edge,"higher"=>like(hi),"direction"=>"increasing")]
    # Check the quench separately on a single monotone half of the
    # calibrated interval. Do not add an unobserved zero-shear endpoint.
    a,b=domain["shear"]
    if a<b
        negative=abs(a)>abs(b)
        low,high=negative ? (a,min(0.,b)) : (max(0.,a),b)
        shape_shear(t)=prototype["shear"] isa Real ? t : fill(t,length(prototype["shear"]))
        push!(checks,Dict("kind"=>"monotone","input"=>"shear",
            "inputs"=>merge(prototype,Dict("shear"=>shape_shear(low))),"higher"=>shape_shear(high),
            "direction"=>negative ? "increasing" : "decreasing"))
    end
    (;id=data["oracle_id"],expression=Dict("root"=>"root","nodes"=>ast),checks,fixed=Dict(),
        fidelity="L5 local gyrokinetic and neoclassical diffusivity calibration",
        assumptions=["A finite-window local transport response on the frozen sampling box",
            (chosen.inverse ? "Empirical inverse |R/LTi| saturated at $minimum_gradient. No physical validation at flat profiles." :
                "No inverse-gradient factor selected on the calibration profiles."),
            "The passive fit has a collisional floor. Its error uses the signed total, including counter-gradient heat flux.",
            "The signed shear acts through its magnitude relative to the ion-scale drive rate",
            "Empirical turbulent amplitude fitted by $loss on calibration only, normalized gb exponent $(1+response). The collisional term is retained."])
end
