# Conditional, stationary SOL diagnostic. No loading of data over the network.
# CHIANTI is a collaborative project involving George Mason University,
# the University of Michigan, the University of Cambridge (UK) and NASA
# Goddard Space Flight Center. Local files from NASA SolarSoft, 2026-12-14.
module NeonExcitationBound
using TOML, SHA
import FusionConceptStage01 as F
const ORIGIN="https://sohoftp.nascom.nasa.gov/solarsoft/packages/chianti/dbase/ne/"
const SHA256_PINS=Dict(
    "ne_1.elvlc"=>"7e813574e3157b9735a7d89660abcf463019e47f1df228ad41ad8c84b6167788",
    "ne_1.scups"=>"d51fbb34fb71c533a53668e3425a213672ddf66eaf0c7fc51c0b72b6363e4b06",
    "ne_2.elvlc"=>"8e2135e5cff561c216ddf3997ca6a998fc68310ce9cd03a618e960758dbab999",
    "ne_2.scups"=>"e579b2d3a99d5285f34920eb80c2d6ce92c880a215dd0dd5381ab3bcc83014b6",
    "ne_3.elvlc"=>"a74d1249a6a53b62764c250114af4178edfa74e6c0d61952cd02eb5183b0c789",
    "ne_3.scups"=>"adf4e8b2289a04250bb4a95dfbd44c2967b514b2d5d6bb81955812280712fc64",
    "ne_4.elvlc"=>"97fbfca5a02c95d49958dad1b92735eb7028270e3eb0f7d00bf7c4fb9de0853e",
    "ne_4.scups"=>"6ae35a4160b462a236923b618d3b4d5f2fab80e07c39dadabcf0141c3d584fcd",
    "ne_5.elvlc"=>"91a020c35411e0508d82b9e835f5021e02305877bf7b8ab495996aa40668b1db",
    "ne_6.elvlc"=>"cd631e49ab255fd65c549008937c981c42ce15692b66a2e352648f067dfef20f",
    "ne_6.scups"=>"50546e43f7391e4a3739ced6dbd8e3da860df49743b359e744ff8cad6437be08",
    "ne_7.elvlc"=>"08987e61eaf3b343a17a881404d1e9d1d30a2bf8d7dd31e73fc86e74896df451",
    "ne_7.scups"=>"c99d993400ce6f76161a1546bf2aaa9eb7768cd9df306294191217acb61efd82",
    "ne_8.elvlc"=>"f1ebef24e97f55457d130a56f854a739c7f3bef021c1f1801e4289e1e6bef157",
    "ne_8.scups"=>"7a6b3523d4bef3932d4abe946e991a0db7a21a7bf846822abbc09c80db53846b",
    "ne_9.elvlc"=>"9435a05944b0280f20896c702e515679979029420c5ee89a68c0426a45ca42c8",
    "ne_9.scups"=>"78af0a91d75d3779d5f8168283569aacaca01bec6c5e8e70f263fe64603a2f0f",
    "ne_10.elvlc"=>"b3b5412a9a87a234184bd9da62e435d5e8faae97d991096a2f9f587ebcc4abd0",
    "ne_10.scups"=>"26071493910405fef16252885b39e091b5ea1b70ca05f6746b5b8359250297d7",
    "ne_5.scups"=>"387bdb0d55dec9cce35edf07a9d99faa31b3e4814f24495ed5b4398b14415584",
)

require(ok,reason)=ok || throw(ArgumentError(reason))
positive(x)=F.card_number(x) && x>0
same(x,y)=F.card_number(x) && F.card_number(y) && isapprox(x,y;rtol=1e-9,atol=0.)

function checked_bytes(path,digest)
    data=read(path)
    require(bytes2hex(sha256(data))==digest,"SHA-256 mismatch for $path")
    data
end

function ion_cap(root,stage,Tmax)
    name="ne_$stage"
    levels=name*".elvlc"
    collisions=name*".scups"
    source(f)=Dict("url"=>ORIGIN*name*"/"*f,"sha256"=>SHA256_PINS[f])
    stream(f)=IOBuffer(checked_bytes(joinpath(root,f),SHA256_PINS[f]))
    io=stream(levels)
    g=Float64[]
    while true
        require(!eof(io),"missing ELVLC terminator")
        row=readline(io)
        strip(row)=="-1" && break
        index=parse(Int,row[1:7])
        J=parse(Float64,row[53:57])
        require(index==length(g)+1 && J>=0 && isinteger(2J),"invalid level index or angular momentum")
        push!(g,2J+1)
    end
    io=stream(collisions)
    outgoing=zeros(length(g))
    seen=Set{Tuple{Int,Int}}()
    k=F.BENCHMARK_KB
    thermal_Ry=k*Tmax/(13.605693122994*F.BENCHMARK_EV)
    while true
        require(!eof(io),"missing SCUPS terminator")
        line=strip(readline(io))
        line=="-1" && break
        a=split(line)
        require(length(a)==8,"invalid SCUPS header")
        i,j=parse.(Int,a[1:2])
        require(1<=i<=length(g) && 1<=j<=length(g) && i!=j && !((i,j) in seen),"invalid transition")
        push!(seen,(i,j))
        de=parse(Float64,a[3])
        n,kind=parse.(Int,a[6:7])
        C=parse(Float64,a[8])
        require(all(isfinite,parse.(Float64,a[3:5])) && de>0 && kind in 1:4 &&
            positive(C) && (!(kind in (1,4)) || C>1),"unsupported Burgess-Tully scaling")
        x=parse.(Float64,split(readline(io)))
        y=parse.(Float64,split(readline(io)))
        require(length(x)==length(y)==n>=2 && first(x)==0 && last(x)==1 &&
            all(>(0),diff(x)) && all(v->isfinite(v)&&v>=0,y),"invalid scaled collision data")
        # Monotone piecewise Hermite segments stay between adjacent ordinates.
        # Type 3 divides by (1+kT/ΔE) >= 1. Type 2 needs no descaling.
        ups=maximum(y)
        kind==1 && (ups*=log(exp(1.)+thermal_Ry/de))
        kind==4 && (ups*=log(C+thermal_Ry/de))
        # ΔE exp(-ΔE/kT) <= kT/e. Include both possible excitation directions.
        cap=8.63e-12*k*sqrt(Tmax)/exp(1.)*ups
        outgoing[i]+=cap/g[i]
        outgoing[j]+=cap/g[j]
    end
    peak,level=findmax(outgoing)
    require(positive(peak),"empty or nonfinite excitation bound")
    Dict("charge"=>stage-1,"levels"=>length(g),"transitions"=>length(seen),"max_level"=>level,
        "upper_W_m3"=>peak,"levels_source"=>source(levels),"collision_source"=>source(collisions))
end

function domain(config)
    c=config["sol_two_zone"]
    required=split("conductivity_reference_temperature_K core_penetration footprint_relative_error free_streaming_fraction impurity_fraction maximum_detached_temperature_eV mean_charge momentum_cross_section_m2 neutral_density_m3 radiating_length_fraction reference_conductivity_W_m_K sheath_energy_transmission source table_line_coefficients_W_m3 table_temperature_K target_temperature_relative_error")
    require(all(haskey(c,k) for k in required) && all(k->k in required || k=="table_species",keys(c)),
        "requires unmodified 1D cooling and fixed drag without hydrogen, split override or extra closure")
    require(get(c,"table_species","Ne")=="Ne" && !isempty(c["source"]),"conflicting species or missing hot reference")
    require(all(k->positive(c[k]),filter(k->!endswith(k,"error") && !startswith(k,"table_") &&
        !(k in ("source","core_penetration","neutral_density_m3")),required)) &&
        F.card_number(c["neutral_density_m3"]) && c["neutral_density_m3"]>=0 &&
        F.card_number(c["core_penetration"]) && 0<=c["core_penetration"]<=1 &&
        c["impurity_fraction"]<1 && c["mean_charge"]<=10 && c["radiating_length_fraction"]<=1,
        "invalid impurity, drag or thermal inputs")
    knots=c["table_temperature_K"]
    coeff=c["table_line_coefficients_W_m3"]
    require(length(knots)==length(coeff)>=2 && all(positive,knots) && all(positive,coeff) &&
        all(>(0),diff(knots)),"invalid 1D SI hot-reference table")
    for key in ("target_temperature_relative_error","footprint_relative_error")
        r=c[key]
        require(length(r)==2 && all(F.card_number,r) && -1<r[1]<=0<=r[2],"invalid support interval")
    end
    low,high=c["target_temperature_relative_error"]
    threshold=c["maximum_detached_temperature_eV"]*F.BENCHMARK_EV/F.BENCHMARK_KB
    lo=first(knots)/(1+low)
    hi=threshold/(1+high)
    require(0<lo<hi<=last(knots) && isfinite(hi),"no detached temperature interval within hot table")
    lo,hi
end

function installation(config)
    g=config["geometry"];run=config["run"];target=config["target"]
    require(g["metric"]=="cylindrical" && config["transport"]["bulk"]=="gas_dynamic" &&
        config["transport"]["end_loss_closure"]=="gas_dynamic" && !haskey(config,"fuel_mixture") &&
        positive(config["plasma"]["ion_mass_u"]) && positive(run["duration_s"]),"unsupported geometry, fuel or clock")
    theta=target["incidence_angle_rad"];expansion=target["flux_expansion"]
    require(positive(theta) && theta<=π/2 && positive(expansion) && expansion>=1,"invalid target")
    n=run["shells"];radius=g["radius_m"]
    edges=Float64.(get(run,"shell_edges_m",range(0.,radius;length=n+1)))
    require(length(edges)==n+1 && first(edges)==0 && last(edges)==radius && all(>(0),diff(edges)),
        "different shell geometry")
    geom=F.benchmark_shell_geometry(g,edges)
    coil=F.shell_coil_coupling(g,geom,"gas_dynamic")
    outer=get(g,"axial_exhaust_radius_m",radius)
    areas=2π.*diff(edges.^2).*(geom.centers .< outer)
    ratios=coil===nothing ? fill(g["mirror_ratio"],n) : coil.ratios
    A=sum(areas[i]/ratios[i] for i in eachindex(areas) if areas[i]>0)
    L=coil===nothing ? g["length_m"]/2 : sum(areas.*coil.connection_length)/sum(areas)
    require(positive(A) && positive(L),"unresolved collector")
    (;edges,areas,ratios,L,A,parallel=A*expansion,target=A*expansion/sin(theta))
end

function point(config,p,z,geometry,lo,hi,limit)
    require(z["status"]==p["status"]=="computed" && z["operating_regime"]=="steady" &&
        isempty(p["error_sample"]) && positive(p["radial"]) && z["step_count"]>0 &&
        all(v->F.card_number(v)&&v>=0,(z["steady_scaled_residual"],z["relative_conservation_defect"],z["conservation"]["window"])),
        "requires a computed stationary support with no module perturbations")
    c=config["sol_two_zone"];s=z["sol"];eq=z["equilibrium_inputs"]
    require(Set(keys(s))==union(keys(F.Physics._SOL_DIAGNOSTIC_UNITS),["radiated_fraction","exhaust_power_W"]) &&
        all(positive,values(s)) && s["radiated_fraction"]<1,"incomplete or foreign SOL ports")
    (;edges,areas,ratios,L,A,parallel,target)=geometry
    ne=eq["electron_density_m3"]
    require(eq["shell_edges_m"]==edges && length(ne)==length(areas) && all(positive,ne),"unbound upstream density")
    haskey(z["transport"],"mirror_ratios") && require(all(same.(z["transport"]["mirror_ratios"],ratios)),"mirror field differs")
    n=sum(ne.*areas)/sum(areas)
    power=s["exhaust_power_W"]
    sol=F.Physics.two_zone_exhaust(n,power,L,A,target,c["impurity_fraction"],c["neutral_density_m3"],
        c["momentum_cross_section_m2"],c["radiating_length_fraction"],config["plasma"]["ion_mass_u"]*F.BENCHMARK_U,
        c["reference_conductivity_W_m_K"],c["conductivity_reference_temperature_K"],c["free_streaming_fraction"],
        c["sheath_energy_transmission"],c["table_temperature_K"],c["table_line_coefficients_W_m3"],parallel)
    for (key,value) in pairs((;connection_length_m=L,upstream_area_m2=A,parallel_target_area_m2=parallel,
            target_area_m2=target,radiated_fraction=sol.fraction,target_temperature_K=sol.target_temperature,
            upstream_temperature_K=sol.upstream_temperature,peak_heat_flux_W_m2=sol.peak_flux,
            upstream_density_m3=n,upstream_pressure_Pa=sol.upstream_pressure,target_pressure_Pa=sol.target_pressure,
            parallel_heat_flux_W_m2=sol.parallel_heat_flux,target_ion_flux_m2_s=sol.target_ion_flux,
            target_density_m3=sol.target_density,neutral_drag=sol.neutral_drag))
        require(same(s[string(key)],value),"hot SOL replay differs at $key")
    end
    t=s["target_temperature_K"];r=s["radiated_fraction"]
    require(t>hi && same(s["peak_heat_flux_W_m2"]*target/power,1-r),"missing hot solution or power mismatch")
    # At fixed drag U(T) increases. Hence n(T) <= n0*T0/T and the
    # sheath power cannot exceed P0*sqrt(T/T0) for T below T0.
    density=s["target_density_m3"]*(t/lo)
    volume=parallel*L*c["radiating_length_fraction"]
    upper=c["impurity_fraction"]*density^2*volume*limit/power
    need=1-(1-r)*sqrt(hi/t)
    require(positive(upper) && positive(need),"nonfinite or unresolved power bound")
    Dict("radial"=>p["radial"],"hot_solution"=>s,"density_upper_m3"=>density,"radiating_volume_m3"=>volume,
        "required_fraction_min"=>need,"excitation_fraction_max"=>upper,"minimum_shortfall_fraction"=>need-upper)
end

"""Read an externally pinned pair of mainline input and support files. All powers are stationary SI values."""
function diagnose(root,input,input_sha,row,row_sha)
    config=TOML.parse(String(checked_bytes(input,input_sha)))
    record=TOML.parse(String(checked_bytes(row,row_sha)))
    require(isempty(record["process_card_uncertainty"]),"unsupported process perturbation")
    lo,hi=domain(config)
    geometry=installation(config)
    plan=record["support_plan"];support=record["support"]
    require(length(plan)==length(support)>0,"incomplete support list")
    ions=[ion_cap(root,i,hi) for i in 1:10]
    limit=maximum(x->x["upper_W_m3"],ions)
    points=[point(config,p,z,geometry,lo,hi,limit) for (p,z) in zip(plan,support)]
    Dict("scope"=>"conditional steady fixed-load two-zone SOL, Maxwellian Ne excitation only, shape-preserving scaled interpolation",
        "input_sha256"=>input_sha,"row_sha256"=>row_sha,"solver_build"=>record["solver_build"],
        "reference_species"=>get(config["sol_two_zone"],"table_species","unspecified"),
        "temperature_interval_K"=>[lo,hi],"upper_W_m3"=>limit,"ionic_bounds"=>ions,
        "bare_Ne_XI_upper_W_m3"=>0.,"support"=>points,"unchanged_reference"=>config["sol_two_zone"],
        "limitations"=>["No identification of reference species or validation of charge populations, drag or dilution.",
            "No external pumping, imported excitation or release of stored excitation. No transient or changed upstream solution.",
            "Excludes missing lines, recombination, ionization, CX, molecular and non-Maxwellian processes.",
            "No atomic uncertainty, independent calibration or directed floating-point enclosure. A nonpositive gap is inconclusive."])
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==5 || error("usage: law_sol_neon_bound.jl TABLE_DIR INPUT INPUT_SHA256 ROW ROW_SHA256")
    TOML.print(stdout,diagnose(ARGS...);sorted=true)
end
end
