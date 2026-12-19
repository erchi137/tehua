using LinearAlgebra: dot, norm
using .Physics: flute_curvature_integral, hydrogen_resonant_cx_cross_section_m2
include("law_plasma_shell_orbits.jl")
include("law_plasma_shell_flux_surfaces.jl")

const BENCHMARK_EV = SI_ELEMENTARY_CHARGE_C
const BENCHMARK_KB = SI_BOLTZMANN_J_K
const BENCHMARK_MU0 = SI_VACUUM_PERMEABILITY_H_M
const BENCHMARK_U = SI_ATOMIC_MASS_KG

benchmark_node(op,unit,shape,args...;factor=1.0) =
    Dict("op"=>op,"args"=>collect(args),"unit"=>unit,"shape"=>shape,"factor"=>factor)

function benchmark_radial_atomic_neutrals(beam,centers)
    if haskey(beam,"cx_lifetime_reference")
        ref=beam["cx_lifetime_reference"]
        lifetime=ref["lifetime_s"]
        isfinite(lifetime) && lifetime>0 || throw(ArgumentError("CX lifetime must be finite and positive"))
        return fill(inv(lifetime*benchmark_atomic_cx_rate(ref["energy_eV"],beam["mass_u"])),length(centers))
    end
    haskey(beam,"atomic_neutral_profile") || return fill(beam["neutral_density_m3"],length(centers))
    profile=beam["atomic_neutral_profile"]
    benchmark_log_profile(profile["radius_m"],profile["density_m3"],centers)
end

function benchmark_atomic_cx_rate(energy_eV,mass_u)
    speed=sqrt(2*energy_eV*BENCHMARK_EV/(mass_u*BENCHMARK_U))
    hydrogen_resonant_cx_cross_section_m2(energy_eV/(1000mass_u))*speed
end

function benchmark_open_profile(profile,distances,width,decay_factor,edge_density,edge_te,edge_ti)
    wall, floor=profile["reference_wall_density_m3"],profile["temperature_floor_eV"]
    0<wall<edge_density && 0<floor<=min(edge_te,edge_ti) && isfinite(decay_factor) && decay_factor>0 ||
        throw(ArgumentError("open-shell tails need decreasing density and temperature and a positive decay scale"))
    scale=decay_factor*width/log(edge_density/wall)
    envelope=exp.(-distances./scale)
    edge_density.*envelope,floor.+(edge_te-floor).*envelope,floor.+(edge_ti-floor).*envelope
end

function benchmark_log_profile(radii,values,centers)
    length(radii)==length(values)>=2 && all(>(0),diff(radii)) &&
        all(x->isfinite(x) && x>0,values) && all(r->first(radii)<=r<=last(radii),centers) ||
        throw(ArgumentError("profile values must be positive and span the evaluation points"))
    map(centers) do r
        i=min(searchsortedlast(radii,r),length(radii)-1)
        f=(r-radii[i])/(radii[i+1]-radii[i])
        exp((1-f)*log(values[i])+f*log(values[i+1]))
    end
end

function benchmark_beam_spectrum(beam)
    birth=Float64(beam["energy_eV"])
    isfinite(birth) && birth>0 || throw(ArgumentError("beam energy must be finite and positive"))
    haskey(beam,"injection_spectrum") || return [birth],[1.0]
    spectrum=beam["injection_spectrum"]
    energies=Float64.(spectrum["energy_eV"])
    fractions=Float64.(spectrum["particle_fraction"])
    length(energies)==length(fractions)>=2 && first(energies)==birth &&
        all(x->isfinite(x) && x>0,energies) && all(<(0),diff(energies)) &&
        all(x->isfinite(x) && x>=0,fractions) && isapprox(sum(fractions),1.0) ||
        throw(ArgumentError("beam spectrum needs descending positive energies and normalized particle fractions"))
    power=energies.*fractions
    energies,power./sum(power)
end

"""Density at an isothermal sonic throat relative to the upstream tube."""
function benchmark_throat_density_ratio(mirror_ratio)
    isfinite(mirror_ratio) && mirror_ratio>=1 || throw(ArgumentError("mirror ratio must be finite and at least one"))
    # Magnetic flux conservation gives A*/A0=1/R. Continuity gives M0=d/R,
    # and isothermal Bernoulli gives 2 log(d)=M0^2-1. Solve for x=-2 log(d).
    log_area_ratio=-2log(mirror_ratio)
    log_density_drop=bracketed_root(x->x+expm1(log_area_ratio-x),0.0,1.0)
    exp(-0.5log_density_drop)
end

function benchmark_annular_power_density(edges, profile)
    bins, relative=profile["bin_edges_m"],profile["relative_areal_power_density"]
    length(bins)==length(relative)+1 && length(bins)>=2 && all(isfinite,bins) &&
        all(>(0),diff(bins)) && first(edges)<=first(bins)<last(bins)<=last(edges) &&
        all(w->isfinite(w) && w>=0,relative) || throw(ArgumentError("invalid radial power deposition profile"))
    map(zip(edges,edges[2:end])) do (left,right)
        # The source is power per unit midplane area. Intersect its annuli
        # with the energy cells before converting to cell-average density.
        integral=sum(zip(bins,bins[2:end],relative)) do (a,b,weight)
            weight*max(0.0,min(right,b)^2-max(left,a)^2)
        end
        integral/(right^2-left^2)
    end
end

function benchmark_shell_geometry(g,edges)
    if g["metric"]=="toroidal"
        surfaces=toroidal_flux_surfaces(g)
        surfaces===nothing || return flux_shell_geometry(surfaces,edges)
        toroidal_shell_geometry(edges;major_radius_m=g["major_radius_m"],
            elongation=g["elongation"],triangularity=g["triangularity"])
    elseif g["metric"]=="cylindrical"
        cylindrical_shell_geometry(edges;length_m=g["length_m"])
    elseif g["metric"]=="flux_shell"
        ShellGeometry(edges;volume_derivative=g["volume_derivative"],
            area=g["face_area"],diffusion_metric=g["diffusion_metric"])
    else
        error("unrecognized shell metric")
    end
end

function shell_first_wall(g,geometry)
    edge=last(geometry.edges)
    radius=get(g,"first_wall_radius_m",edge)
    radius isa Real && isfinite(radius) && radius>=edge ||
        throw(ArgumentError("first-wall radius must enclose the modeled shells"))
    radius==edge && return (;radius,area=last(geometry.areas_m2))
    g["metric"] in ("toroidal","cylindrical") ||
        throw(ArgumentError("a wall outside a tabulated shell grid needs its own declared metric"))
    (;radius,area=last(benchmark_shell_geometry(g,[0.0,Float64(radius)]).areas_m2))
end

function shell_blanket(config,geometry,coil,core_radius)
    wall_area=shell_first_wall(config["geometry"],geometry).area
    g,bulk=config["geometry"],config["transport"]["bulk"]
    open_faces=bulk=="gas_dynamic" ? trues(length(geometry.centers)) :
        bulk=="open_shell_gas_dynamic" ? ((core_radius .< geometry.centers) .&
            (geometry.centers .< get(g,"axial_exhaust_radius_m",last(geometry.edges)))) : falses(length(geometry.centers))
    axial_aperture=if any(open_faces)
        ratios=coil===nothing ? fill(g["mirror_ratio"],length(open_faces)) : coil.ratios
        2π*sum(diff(geometry.edges.^2)[open_faces]./ratios[open_faces])
    else
        0.0
    end
    blanket=get(config["plant"],"blanket",Dict())
    service=get(blanket,"service_area_fraction",0.08)
    shadow=get(blanket,"coil_shadow_fraction",0.0)
    local_yield=get(blanket,"local_breeding_ratio",1.25)
    all(isfinite,(service,shadow,local_yield)) && service>=0.05 && shadow>=0 && service+shadow<=1 &&
        0<=local_yield<=1.30 || throw(ArgumentError("invalid reduced blanket aperture or breeding yield"))
    (;coverage=(1-service-shadow)*wall_area/(wall_area+axial_aperture),local_yield)
end

struct ShellGeometryCache
    lock::ReentrantLock
    entries::Dict{String,Any}
    inflight::Dict{String,Base.Event}
    order::Vector{String}
    limit::Int
    hits::Threads.Atomic{Int}
    misses::Threads.Atomic{Int}
    function ShellGeometryCache(limit::Int=64)
        1<=limit<=64 || throw(ArgumentError("geometry cache limit must be from 1 to 64"))
        new(ReentrantLock(),Dict{String,Any}(),Dict{String,Base.Event}(),String[],limit,
            Threads.Atomic{Int}(0),Threads.Atomic{Int}(0))
    end
end

const SHELL_GEOMETRY_CACHE_KEY=:fusion_concept_shell_geometry_cache
current_shell_geometry_cache()=get(task_local_storage(),SHELL_GEOMETRY_CACHE_KEY,nothing)
active_shell_geometry_cache()=@something current_shell_geometry_cache() ShellGeometryCache()

function with_shell_geometry_cache(f;cache=active_shell_geometry_cache())
    current_shell_geometry_cache()===cache && return f()
    task_local_storage(f,SHELL_GEOMETRY_CACHE_KEY,cache)
end

# Cached values are immutable by ownership. Copy them after releasing the lock.
function touch_shell_geometry!(cache,key)
    deleteat!(cache.order,findfirst(==(key),cache.order))
    push!(cache.order,key)
    cache.entries[key]
end

function shell_flute_closure(config)
    t=config["transport"]
    haskey(t,"end_barrier_V") || !isempty(get(config,"mechanism_modules",[])) ? "unresolved" :
        get(t,"end_loss_closure","gas_dynamic")
end

function shell_geometry_inputs(config,geometry)
    cache=current_shell_geometry_cache()
    cache===nothing && return compute_shell_geometry_inputs(config,geometry)
    # These are the complete inputs to the deterministic winding and ray
    # calculations. Preserve the distinction between integer and real inputs.
    g=config["geometry"]
    inputs=Dict("geometry"=>g,"edges"=>geometry.edges,"bulk"=>config["transport"]["bulk"],
        "end_closure"=>shell_flute_closure(config),
        "fuel_channels"=>get(get(config,"fuel_mixture",Dict()),"channels",["dt"]))
    target=get(config,"target",Dict())
    haskey(target,"open_field_surface") && (inputs["open_field_surface"]=target["open_field_surface"])
    if haskey(g,"toroidal_equilibrium") && iszero(get(g,"plasma_current_A",0))
        model=get(config,"sol_two_zone",nothing)
        inputs["has_sol"]=model!==nothing
        connection=model===nothing ? nothing : get(model,"vacuum_open_connection",nothing)
        if connection!==nothing
            inputs["collector"]=target
            inputs["vacuum_open_connection"]=connection
        end
    end
    key=sprint(io->TOML.print(io,inputs;sorted=true))
    while true
        ready,event,owner=lock(cache.lock) do
            if haskey(cache.entries,key)
                Threads.atomic_add!(cache.hits,1)
                return touch_shell_geometry!(cache,key),nothing,false
            end
            event=get(cache.inflight,key,nothing)
            if event===nothing
                Threads.atomic_add!(cache.misses,1)
                event=cache.inflight[key]=Base.Event()
                return nothing,event,true
            end
            nothing,event,false
        end
        ready===nothing || return deepcopy(ready)
        if !owner
            wait(event)
            continue
        end
        try
            # Only callers of the same key wait. Other traces run concurrently.
            prepared=compute_shell_geometry_inputs(config,geometry)
            lock(cache.lock) do
                length(cache.entries)==cache.limit && delete!(cache.entries,popfirst!(cache.order))
                cache.entries[key]=prepared
                push!(cache.order,key)
            end
            return deepcopy(prepared)
        finally
            lock(cache.lock) do
                delete!(cache.inflight,key)
                notify(event)
            end
        end
    end
end

function vacuum_first_wall_radius(g)
    a=g["radius_m"]
    build=get(g,"radial_build",Dict())
    declared=get(g,"first_wall_radius_m",Inf)
    haskey(build,"sol_m") && return min(declared,a+build["sol_m"])
    isfinite(declared) ? declared : get(g["toroidal_equilibrium"],"conducting_wall_radius_m",a)
end

function vacuum_wall_clearance(major,k,triangularity,radius)
    isfinite(radius) && 0<radius<major && isfinite(k) && k>0 && abs(triangularity)<1 ||
        throw(DomainError(radius,"invalid physical toroidal wall"))
    δ=asin(triangularity)
    iszero(δ) && return ((R,Z),φ)->min(1,k)*(radius-hypot(R-major,Z/k))
    # At fixed Z the inner and outer branches of the shaped wall have
    # midpoint -Z sin(δZ/(κr))/κ and half-width r cos(δZ/(κr))√(1-(Z/(κr))²).
    # Bound the gradient of the transformed radius over the interior.
    slope=tan(abs(δ))+abs(δ)*(1+tan(abs(δ)))
    lipschitz=hypot(inv(cos(δ)),hypot(1,slope)/k)
    function clearance((R,Z),φ)
        v=Z/k
        s,c=sincos(δ*clamp(v/radius,-1,1))
        (radius-hypot((R-major+v*s)/c,v))/lipschitz
    end
    clearance
end

function vacuum_sol_sections(major,k,triangularity,a,wall_radius,radial_panels,poloidal_panels)
    δ=asin(triangularity)
    dr=(wall_radius-a)/radial_panels
    dθ=2π/poloidal_panels
    [[begin
        r=a+(i-0.5)*dr
        θ=(j-offset)*dθ
        s,c=sincos(θ)
        sq,cq=sincos(θ+δ*s)
        point=(major+r*cq,k*r*s)
        patch_area=k*r*abs(cq*c+sq*s*(1+δ*c))*dr*dθ
        (point,φ,patch_area)
    end for i in 1:radial_panels for j in 1:poloidal_panels]
        for (φ,offset) in ((0.0,0.5),(π*(sqrt(5)-1),0.0))]
end

function neutron_response_matches(declaration,channel,energy)
    declaration isa AbstractDict || return false
    source=get(declaration,"source","")
    declared=get(declaration,"source_neutron_energy_eV",0.0)
    get(declaration,"reaction_channel","")==String(channel) && finite_concept_value(declared) &&
        isapprox(declared,energy;rtol=0.005,atol=0.0) &&
        (String(channel)!="dd_neutron" || get(declaration,"tritons_per_blanket_collision",nothing)==0) &&
        source isa AbstractString && (startswith(source,"https://") || startswith(source,"doi:"))
end

function compute_shell_geometry_inputs(config,geometry)
    g=config["geometry"]
    birth_energy_eV=BENCHMARK_DT_NEUTRON_EV
    declaration=get(g,"neutron_transport",nothing)
    if declaration!==nothing && haskey(config,"fuel_mixture")
        mixture=shell_fuel_mixture(config["fuel_mixture"])
        births=shell_mixture_neutron_births(mixture)
        length(births)==1 || throw(ArgumentError("shell neutron transport needs a uniquely resolved neutron birth channel"))
        channel,energy=only(births)
        neutron_response_matches(declaration,channel,energy) ||
            throw(ArgumentError("neutron response must declare the active reaction, birth energy and source"))
        birth_energy_eV=declaration["source_neutron_energy_eV"]
    elseif declaration!==nothing && haskey(declaration,"reaction_channel")
        throw(ArgumentError("D–T engineering uses the D–T neutron declaration"))
    end
    magnet=shell_magnet_engineering(g,geometry)
    neutron=shell_neutron_transport(g,geometry,magnet;birth_energy_eV)
    coil=shell_coil_coupling(g,geometry,config["transport"]["bulk"];
        flute_closure=shell_flute_closure(config))
    traced=nothing
    if haskey(g,"toroidal_equilibrium") && get(g,"plasma_current_A",0.0)==0
        g["metric"]=="toroidal" && coil!==nothing ||
            throw(ArgumentError("current-free toroidal equilibrium needs a 3D winding field"))
        coils=shell_curve_coils(g)
        length(coils)>=2 || throw(ArgumentError("three-dimensional toroidal tracing needs a winding set"))
        planar=all(coils) do c
            phase=atan.(c.vertices_m[2,:],c.vertices_m[1,:])
            maximum(abs.(sin.(phase.-first(phase))))<1e-10
        end
        planar && throw(DomainError(0.0,"poloidal-plane windings alone provide no vacuum transform"))
        segments=Physics.prepare_coil_point_field(coils)
        a,R,k=g["radius_m"],g["major_radius_m"],g["elongation"]
        steps=max(192,24length(coils))
        surfaces=toroidal_flux_surfaces(g)
        seed=surfaces===nothing ? (R,0.0) : flux_surface_point(surfaces,0.0,0.0,0.0)
        model=get(config,"sol_two_zone",nothing)
        target=get(config,"target",Dict())
        connection=model!==nothing && haskey(model,"vacuum_open_connection") ?
            vacuum_sol_connection(g,target,model) : nothing
        first_wall_radius=vacuum_first_wall_radius(g)
        wall_radius=first_wall_radius
        limiter=get(target,"open_field_surface",nothing)
        if limiter isa AbstractDict && haskey(limiter,"minor_radius_m")
            wall_radius=min(wall_radius,limiter["minor_radius_m"])
        elseif model!==nothing && connection===nothing && limiter!==nothing
            throw(ArgumentError("native vacuum SOL limiter needs a shaped minor_radius_m"))
        end
        clearance=vacuum_wall_clearance(R,k,g["triangularity"],wall_radius)
        h=2π/steps
        axis=Physics.trace_vacuum_toroidal_axis(segments,R,a;steps,
            initial=get(g["toroidal_equilibrium"],"vacuum_axis_seed_RZ_m",seed),search_radius=first_wall_radius)
        all(j->clearance(axis[j],(j-1)*h)>0,eachindex(axis)) ||
            throw(DomainError(wall_radius,"vacuum magnetic axis touches the physical wall"))
        core_clearance=Inf
        for index in (1,1+floor(Int,steps*(sqrt(5)-1)/2)), j in 0:7
            φ=(index-1)*h
            θ=j*π/4
            center=axis[index]
            point=surfaces===nothing ? (center[1]+a*cos(θ+asin(g["triangularity"])*sin(θ)),
                center[2]+k*a*sin(θ)) : flux_surface_point(surfaces,a,θ,φ)
            line=Physics.trace_vacuum_wall_line(segments,clearance,point,φ,h,Inf;closed=true)
            core_clearance=min(core_clearance,line.minimum_clearance)
        end
        launch_angle=get(g["toroidal_equilibrium"],"vacuum_launch_angle_rad",0.0)
        sections=surfaces===nothing ? nothing : flux_surface_sections(surfaces,a,steps)
        lines=map([geometry.centers;0.97a;a*sqrt(0.95)]) do r
            launch=surfaces===nothing ? nothing : flux_surface_point(surfaces,r,launch_angle,0.0)
            Physics.trace_vacuum_toroidal_surface(r,axis,k,a,launch_angle;segments,launch,sections)
        end
        profile=lines[1:end-2]
        all(l->sign(l.q)==sign(last(lines).q),lines) ||
            throw(DomainError(getproperty.(lines,:q),"vacuum transform changes sign across the traced region"))
        if model!==nothing && connection===nothing
            wall_radius>a || throw(DomainError(wall_radius,"vacuum SOL needs a positive physical wall gap"))
            launches=vacuum_sol_sections(R,k,g["triangularity"],a,wall_radius,4,16)
            reference=vacuum_sol_sections(R,k,g["triangularity"],a,wall_radius,2,8)
            result=Physics.trace_vacuum_open_connection(segments,clearance,launches;
                step_rad=h,max_length_m=22π*(R+wall_radius),reference_sections=reference)
            connection=native_vacuum_sol_connection(result)
        end
        traced=(;profile,edge=lines[end-1],q95=last(lines).q,count=length(coils),core_clearance,connection)
    end
    (;magnet,neutron,coil,traced)
end
