"""Sample the terminal Hybrid Maxwellian and its signed radial slopes.

The frozen two-fluid state evolves one ion fluid. The K startup card uses
equal D/T number densities and a shared ion temperature. The returned
three-species Maxwellian preserves the sampled density and temperatures.
"""
function benchmark_k_kinetic_species(run,position)
    F=FusionConceptStage01;SI=F.Types;M=GK.MHD3D.M
    g=run.model.mhd.grid;s=run.state
    r=hypot(position[1],position[2]);z=position[3]
    i=clamp(argmin(abs.(g.r.-r)),2,length(g.r)-1)
    j=argmin(abs.(g.z.-z));k=1+floor(Int,mod2pi(atan(position[2],position[1]))/g.dφ)
    function plasma_cell(i)
        primitive=M.primitive_at(s,g,i,j,k)
        (primitive.ρ/M.m_i,M.k_B*M.temperature(primitive.ρ,primitive.ei),M.k_B*M.temperature(primitive.ρ,primitive.ee))
    end
    local_state=plasma_cell(i)
    left=plasma_cell(i-1);right=plasma_cell(i+1)
    all(x->isfinite(x)&&x>0,(local_state...,left...,right...)) ||
        throw(DomainError(position,"kinetic profile needs positive terminal Hybrid cells"))
    dn,dTi,dTe=(log.(right).-log.(left))./(g.r[i+1]-g.r[i-1])
    density,Ti,Te=local_state
    mD,mT=Edge.masses[1:2];me=SI.SI_ELECTRON_MASS_KG
    ni=density/2
    nuD=F.Physics.thermal_ion_pitch_frequency(Ti/SI.SI_BOLTZMANN_J_K,density,mD,1)
    nuT=F.Physics.thermal_ion_pitch_frequency(Ti/SI.SI_BOLTZMANN_J_K,density,mT,1)
    nue=nuD*sqrt(2mD/me)*(Ti/Te)^1.5
    [GK.NeoclassicalSpecies(mD,1,ni,Ti,dn,dTi,nuD),GK.NeoclassicalSpecies(mT,1,ni,Ti,dn,dTi,nuT),
        GK.NeoclassicalSpecies(me,-1,density,Te,dn,dTe,nue)]
end

function kinetic_trace_seam(tube)
    position_error=maximum(abs,tube.position_m[:,1]-tube.position_m[:,end])
    B_error=abs(tube.strength_T[1]-tube.strength_T[end])/tube.strength_T[1]
    metric_error=norm(tube.contravariant_metric[:,1]-tube.contravariant_metric[:,end])/norm(tube.contravariant_metric[:,1])
    spacing=tube.arc_m[2]-tube.arc_m[1]
    (;position_error_m=position_error,spacing_m=spacing,field_relative_error=B_error,
        metric_relative_error=metric_error,passed=position_error<=spacing && B_error<=.02 && metric_error<=.02)
end

function closed_terminal_axis(design,field)
    F=FusionConceptStage01;g=design.mapping.geometry
    R=g["major_radius_m"];r=g["radius_m"]
    sample=x->shared_magnetic_field(field,x)
    coarse=F.Physics.trace_vacuum_toroidal_axis(sample,R,r;steps=192,initial=Tuple(design.axis_seed_RZ_m))
    fine=F.Physics.trace_vacuum_toroidal_axis(sample,R,r;steps=384,initial=first(coarse))
    h=2π/length(fine)
    length_m=sum(F.Physics.vacuum_toroidal_step(sample,p,(i-1)*h,h).ds for (i,p) in enumerate(fine))
    geometry=design.assembly.geometry;wall=geometry.solids[design.assembly.first_wall_boundary]
    inside=all(point->Neutronics.contains_point(wall,point),
        ((p[1]*cos((i-1)*h),p[1]*sin((i-1)*h),p[2]) for (i,p) in enumerate(fine)))
    inside || throw(ArgumentError("periodic axis leaves the physical wall"))
    (;position=(first(fine)[1],0.,first(fine)[2]),length_m,
        mesh_discrepancy_m=maximum(hypot(x[1]-y[1],x[2]-y[2]) for (x,y) in zip(coarse,fine[1:2:end])))
end

function closed_mesh_wall_envelope(design)
    F=FusionConceptStage01;N=Neutronics
    g=design.mapping.geometry;assembly=design.assembly
    R=g["major_radius_m"];wall_radius=g["first_wall_radius_m"]
    g["metric"]=="toroidal" && g["elongation"]==1 && iszero(g["triangularity"]) && assembly.surfaces===nothing ||
        throw(ArgumentError("the finite-beta core check requires the circular tessellated first wall"))
    mesh=assembly.mesh_resolution
    wall=assembly.geometry.solids[assembly.first_wall_boundary]
    vertex_error=maximum(abs(hypot(hypot(p[1],p[2])-R,p[3])-wall_radius)
        for t in wall.triangles for p in (t.a,N.add3(t.a,t.u),N.add3(t.a,t.v)))
    vertex_error<=64eps(R) || throw(ArgumentError("the measured wall vertices differ from the declared circular tessellation"))
    toroidal_factor=cospi(inv(mesh.ntoroidal))
    # At a fixed toroidal angle the poloidal polygon is radially scaled by
    # the toroidal chord factor. The centre displacement consumes clearance.
    inscribed_wall=toroidal_factor*wall_radius*cospi(inv(mesh.npoloidal))-R*(1-toroidal_factor)-vertex_error
    clearance=F.vacuum_wall_clearance(R,1.,0.,inscribed_wall)
    (;wall_radius,inscribed_wall,vertex_error,clearance)
end

"""Assess nested off-axis contours on the captured finite-beta field.

The same two angular grids, boundary-ray checks and Poincaré acceptance used
by the mainline winding bridge are applied to the reconstructed total field.
The inscribed circular envelope keeps the wall check inside the tessellation.
"""
function closed_finite_beta_core(design,field)
    F=FusionConceptStage01;C=GK.Coils
    g=design.mapping.geometry;assembly=design.assembly
    R=g["major_radius_m"];core=g["radius_m"]
    (;wall_radius,inscribed_wall,vertex_error,clearance)=closed_mesh_wall_envelope(design)
    sample=x->shared_magnetic_field(field,x)
    native_steps=max(192,24length(assembly.mainline_coils))
    coarse=F.Physics.trace_vacuum_toroidal_axis(sample,R,core;steps=native_steps,initial=Tuple(design.axis_seed_RZ_m))
    fine=F.Physics.trace_vacuum_toroidal_axis(sample,R,core;steps=2native_steps,initial=first(coarse))
    axes=(coarse,fine)
    trials=Dict{String,Any}[]
    for fraction in (1.,.75,.5)
        trial=C.bridge_check_core_radius(sample,axes,R,fraction*core,4,clearance,native_steps)
        trial["fraction_of_declared_core"]=fraction
        push!(trials,trial)
        trial["status"]=="met" && break
    end
    kept=last(trials)
    Dict("status"=>kept["status"],"operating_field_scope"=>field.scope,
        "physical_first_wall_radius_m"=>wall_radius,"inscribed_first_wall_radius_m"=>inscribed_wall,
        "first_wall_vertex_radial_difference_m"=>vertex_error,"declared_core_radius_m"=>core,
        "axis_section_RZ_m"=>collect(first(fine)),"toroidal_steps"=>[native_steps,2native_steps],
        "usable_at_declared_core_radius"=>first(trials)["status"]=="met",
        "axis_nodal_wall_clearance_m"=>minimum(clearance(p,0.) for p in fine),"trials"=>trials)
end

"""Measure the one-turn transverse map from neighboring field lines on the same section."""
function closed_kinetic_section_map(field,wall,axis;section_steps,displacement_m)
    F=FusionConceptStage01;N=Neutronics
    R,y,Z=axis.position
    iszero(y) && R>0 && section_steps>=16 && isfinite(displacement_m) && displacement_m>0 ||
        throw(ArgumentError("a section on the positive radial axis and positive integration scales are required"))
    sample=x->shared_magnetic_field(field,x)
    h=2π/section_steps
    origin=[R,Z]
    function section_return(start)
        point=Tuple(start)
        N.contains_point(wall,(point[1],0.,point[2])) || throw(DomainError(point,"section launch outside the physical wall"))
        for k in 1:section_steps
            point=F.Physics.vacuum_toroidal_step(sample,point,(k-1)*h,h).next
            s,c=sincos(k*h)
            N.contains_point(wall,(point[1]*c,point[1]*s,point[2])) ||
                throw(DomainError(point,"neighboring field line left the first wall"))
        end
        collect(point)
    end
    δ=displacement_m
    r_displacement=[δ,0.];z_displacement=[0.,δ]
    endpoint=section_return(origin)
    map=hcat(section_return(origin+r_displacement)-section_return(origin-r_displacement),
        section_return(origin+z_displacement)-section_return(origin-z_displacement))/(2δ)
    launch_B=sample(axis.position)
    end_B=sample((endpoint[1],0.,endpoint[2]))
    determinant=det(map)
    flux_error=abs(determinant*end_B[2]/launch_B[2]-1)
    tangent=collect(launch_B)/norm(launch_B)
    radial=[1.,0.,0.] - tangent[1]*tangent
    normal=radial/norm(radial)
    basis=hcat(normal,cross(tangent,normal))
    # Orthogonal projection of the radial/vertical section into this physical transverse basis.
    section_basis=transpose(basis)*[1. 0.;0. 0.;0. 1.]
    transverse_map=section_basis*map/section_basis
    (;section_steps,displacement_m,axis_return_error_m=norm(endpoint-origin),determinant,
        flux_error,transverse_map,spectral_radius=maximum(abs,eigvals(transverse_map)))
end

function section_metric_predictions(response,maximum_turns)
    step=inv(response.transverse_map)
    frame=Matrix{Float64}(I,2,2)
    map(1:maximum_turns) do _
        frame=step*frame
        norm(frame*transpose(frame)-I)/sqrt(2.)
    end
end

"""Find a measured periodic seam without changing the transported metric."""
function multi_turn_kinetic_trace(field,wall,axis;maximum_turns,half_steps=128)
    N=Neutronics
    maximum_turns>=1 && half_steps>=8 || throw(ArgumentError("invalid periodic return sampling"))
    seed=collect(axis.position);radial=[1.,0.,0.]
    initial=GK.trace_seed(field.native,seed,radial)
    backward=forward=initial
    rate(s)=GK.line_rate(field.native,s)
    h=axis.length_m/(2half_steps)
    attempts=Dict{String,Any}[]
    for turns in 1:maximum_turns
        for _ in 1:half_steps
            backward=GK.arc_step(rate,backward,-h)
            forward=GK.arc_step(rate,forward,h)
            all(s->N.contains_point(wall,s[:,1]),(backward,forward)) ||
                return (;tube=nothing,attempts,reason="multi-turn magnetic trace left the physical wall")
        end
        a=GK.geometry_row(field.native,backward);b=GK.geometry_row(field.native,forward)
        position_error=maximum(abs,backward[:,1]-forward[:,1])
        field_error=abs(a[1]-b[1])/a[1]
        metric_error=norm(a[7:9]-b[7:9])/norm(a[7:9])
        attempt=Dict{String,Any}("turns"=>turns,"position_error_m"=>position_error,"field_relative_error"=>field_error,
            "metric_relative_error"=>metric_error,"spacing_m"=>h)
        push!(attempts,attempt)
        if position_error<=h && field_error<=.02 && metric_error<=.02
            tube=GK.trace_flux_tube(field.native,seed,radial;half_length_m=turns*axis.length_m/2,points=4half_steps*turns+1)
            seam=kinetic_trace_seam(tube)
            attempt["independent_fine_seam"]=Dict(string(k)=>v for (k,v) in pairs(seam))
            inside=all(p->N.contains_point(wall,p),eachcol(tube.position_m))
            attempt["fine_trace_inside_wall"]=inside
            seam.passed && inside && return (;tube,attempts,reason="")
        end
    end
    (;tube=nothing,attempts,reason="no measured return satisfied both coarse and fine position, field and metric seams")
end

function benchmark_k_section_candidate(state,wall,axis,evidence;maximum_turns,half_steps)
    Δ=.01min(state.model.mhd.grid.dr,state.model.mhd.grid.dz)
    probes=((384,Δ),(768,Δ),(1536,Δ),(1536,Δ/2))
    maps=Vector{NamedTuple}(undef,length(probes))
    Threads.@threads for i in eachindex(probes)
        section_steps,displacement_m=probes[i]
        maps[i]=closed_kinetic_section_map(state.field,wall,axis;section_steps,displacement_m)
    end
    evidence["section_maps"]=[Dict("steps"=>m.section_steps,"displacement_m"=>m.displacement_m,
        "axis_return_error_m"=>m.axis_return_error_m,"determinant"=>m.determinant,
        "flux_relative_defect"=>m.flux_error,"spectral_radius"=>m.spectral_radius,
        "transverse_map"=>collect.(eachrow(m.transverse_map))) for m in maps]
    recent=last(maps,2)
    forecast=max.(section_metric_predictions(recent[1],maximum_turns),section_metric_predictions(recent[2],maximum_turns))
    evidence["section_map_best_predicted_turns"]=argmin(forecast)
    evidence["section_map_best_predicted_metric_error"]=minimum(forecast)
    attempts=Dict{String,Any}[]
    proposals=findall(<=(.02),forecast)
    isempty(proposals) && push!(proposals,argmin(forecast))
    for turns in sort!(proposals;by=t->forecast[t])
        trace_points=2half_steps*turns+1
        traces=try
            [GK.trace_flux_tube(state.field.native,axis.position,(1.,0.,0.);
                half_length_m=turns*axis.length_m/2,points) for points in (trace_points,2trace_points-1)]
        catch error
            (error isa ArgumentError || error isa DomainError) || rethrow()
            push!(attempts,Dict("turns"=>turns,"reason"=>sprint(showerror,error)))
            continue
        end
        seams=kinetic_trace_seam.(traces)
        inside=all(t->all(p->Neutronics.contains_point(wall,p),eachcol(t.position_m)),traces)
        push!(attempts,Dict("turns"=>turns,"inside_wall"=>inside,
            "seams"=>[Dict(string(k)=>v for (k,v) in pairs(s)) for s in seams]))
        inside && all(s->s.passed,seams) && return (;tube=last(traces),attempts,reason="")
    end
    (;tube=nothing,attempts,reason="no return proposed by the independent section map passed the original two-grid seam")
end

"""Bind GK inputs to the newly solved terminal Hybrid state of this candidate."""
function benchmark_k_terminal_kinetic_inputs(design,hybrid,field,control;progress=(stage,seconds)->nothing)
    case=design.mapping.geometry
    assembly=design.assembly
    hybrid.geometry_sha256==assembly.geometry_sha256 && hybrid.audit.passed &&
        iszero(hybrid.audit.numerical_floor_injection_J) ||
        throw(ArgumentError("terminal kinetic inputs require the audited Hybrid state of this geometry"))
    radius=case["radius_m"]
    wall=assembly.geometry.solids[assembly.first_wall_boundary]
    radial=(1.,0.,0.)
    evidence=Dict{String,Any}("geometry_sha256"=>assembly.geometry_sha256)
    connection_length_m=nothing
    if case["metric"]=="cylindrical"
        seed=(control.open_seed_fraction*radius,0.,0.)
        connection=only(shared_wall_connections(assembly,[seed];field,arc_limit_m=2case["length_m"],
            maximum_step_m=control.connection_step_m,trace_end_apertures=true))
        branches=(connection.forward,connection.backward)
        all(b->b.status==:end_aperture,branches) ||
            throw(ArgumentError("terminal Hybrid field did not connect to both physical axial apertures"))
        lengths=map(b->b.arc_m,branches)
        connection_length_m=sum(lengths)/2
        evidence["axial_aperture_distances_m"]=collect(lengths)
        tube=GK.trace_flux_tube(field.native,seed,radial;half_length_m=.95minimum(lengths),points=control.open_trace_points)
        parallel_boundary=:open
        reference_radius=radius
    elseif case["metric"]=="toroidal"
        started=time_ns()
        state=merge(hybrid,(;field=conservative_terminal_field(merge(hybrid,(;field)))))
        field=state.field
        axis=closed_terminal_axis(design,field)
        progress("closed_terminal_axis",(time_ns()-started)*1e-9)
        seed=axis.position
        started=time_ns()
        result=benchmark_k_section_candidate(state,wall,axis,evidence;
            maximum_turns=control.closed_maximum_turns,half_steps=control.closed_half_steps)
        progress("closed_periodic_seam_search",(time_ns()-started)*1e-9)
        result.tube===nothing && throw(ArgumentError(result.reason))
        tube=result.tube
        evidence["periodic_trace_attempts"]=result.attempts
        evidence["axis_length_m"]=axis.length_m
        parallel_boundary=:closed
        reference_radius=case["major_radius_m"]
    else
        throw(ArgumentError("unsupported physical topology for the terminal kinetic inputs"))
    end
    all(p->Neutronics.contains_point(wall,p),eachcol(tube.position_m)) ||
        throw(ArgumentError("kinetic trace leaves the physical first wall"))
    species=benchmark_k_kinetic_species(hybrid,seed)
    reference=first(species)
    B=tube.strength_T[(length(tube.arc_m)+1)÷2]
    Ω=FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C*B/reference.mass_kg
    settings=(;seed_position=seed,radial_direction=radial,reference_radius_m=reference_radius,
        physical_species=species,reference_mass_kg=reference.mass_kg,reference_temperature_J=reference.temperature_J,
        reference_density_m3=reference.density_m3,parallel_boundary,half_length_m=last(tube.arc_m),
        trace_points=length(tube.arc_m),measured_tube=tube,duration_s=control.normalized_duration/Ω,
        maximum_step_s=control.normalized_maximum_step/Ω)
    merge!(evidence,Dict("field_scope"=>field.scope,"sample_position_m"=>collect(seed),
        "parallel_boundary"=>string(parallel_boundary),"trace_points"=>settings.trace_points,
        "sample_species_density_m3"=>[p.density_m3 for p in species],
        "sample_species_temperature_J"=>[p.temperature_J for p in species]))
    (;settings,field,connection_length_m,evidence)
end

function benchmark_k_terminal_transport(design,run;extended_window=false,field=shared_reactor_field(design.assembly;hybrid_run=run))
    F=FusionConceptStage01;N=Neutronics;assembly=design.assembly
    g=design.mapping.geometry;cyl=g["metric"]=="cylindrical"
    a=g["radius_m"];R=get(g,"major_radius_m",0.)
    seed=(R+.42a,0.,0.);radial=(1.,0.,0.)
    wall=assembly.geometry.solids[assembly.first_wall_boundary]
    trace_attempts=Dict{String,Any}[]
    transport_rows=Dict{String,Any}[]
    evidence=Dict("field_scope"=>field.scope,"seed_position_m"=>collect(seed),"trace_attempts"=>trace_attempts,
        "transport_rows"=>transport_rows,"status"=>"incomplete_trace")
    if cyl
        connections=only(shared_wall_connections(assembly,[seed];field,arc_limit_m=2g["length_m"],maximum_step_m=.025,
            trace_end_apertures=true))
        evidence["physical_wall_connections"]=[Dict("status"=>string(s.status),"arc_m"=>s.arc_m,
            "position_m"=>s.position_m) for s in (connections.forward,connections.backward)]
        if connections.forward.status!=:end_aperture || connections.backward.status!=:end_aperture
            evidence["reason"]="terminal open field trace did not reach both physical axial apertures"
            return evidence
        end
        lengths=[.95min(connections.forward.arc_m,connections.backward.arc_m)]
    else
        if extended_window
            try
                axis=closed_terminal_axis(design,field)
                seed=axis.position
                lengths=[axis.length_m/2]
                evidence["closed_axis"] = Dict("position_m"=>collect(seed),"periodic_length_m"=>axis.length_m,
                    "position_mesh_discrepancy_m"=>axis.mesh_discrepancy_m)
                evidence["spatial_scope"]="local response on a finite-beta periodic magnetic axis"
                evidence["seed_position_m"]=collect(seed)
            catch err
                (err isa DomainError || err isa ArgumentError) || rethrow()
                evidence["reason"]=sprint(showerror,err)
                return evidence
            end
        else
            lengths=[π*R*turns for turns in (1,2,3)]
        end
    end
    tube=nothing
    for half_length_m in lengths
        points=cyl ? 65 : 257
        row=Dict{String,Any}("half_length_m"=>half_length_m,"trace_points"=>points)
        push!(trace_attempts,row)
        try
            traced=GK.trace_flux_tube(field.native,seed,radial;half_length_m,points)
            inside=all(p->N.contains_point(wall,p),eachcol(traced.position_m))
            seam=kinetic_trace_seam(traced)
            row["inside_physical_wall"]=inside
            row["seam"]=Dict(string(k)=>v for (k,v) in pairs(seam))
            if inside && (cyl || seam.passed)
                tube=traced
                break
            end
        catch err
            (err isa DomainError || err isa ArgumentError) || rethrow()
            row["reason"]=sprint(showerror,err)
        end
    end
    if tube===nothing
        evidence["reason"]=cyl ? "open trace left the physical candidate wall" : "closed trace failed the physical wall or periodic seam checks"
        return evidence
    end
    benchmark_k_transport_rows!(evidence,design,run,field,tube,seed;normalized_duration=extended_window ? 48. : 6.)
end

"""Resolve the measured closed-axis conductive heat into its field and plasma inputs."""
function benchmark_k_closed_profile_audit(design,state,tube,position)
    species=benchmark_k_kinetic_species(state,position)
    F=FusionConceptStage01
    e=F.Types.SI_ELEMENTARY_CHARGE_C
    major_radius_m=design.mapping.geometry["major_radius_m"]
    mean_B=sum(tube.strength_T)/length(tube.strength_T)
    samples=[Dict("charge_number"=>s.charge_number,"density_m3"=>s.density_m3,
        "temperature_keV"=>s.temperature_J/(1e3*e),"density_log_gradient_m_inv"=>s.density_gradient_m_inv,
        "temperature_log_gradient_m_inv"=>s.temperature_gradient_m_inv,
        "thermal_scattering_s_inv"=>s.thermal_scattering_s_inv) for s in species]
    rows=map((16,24)) do pitch_cells
        mono=GK.monoenergetic_transport(tube;pitch_cells,reference_radius_m=major_radius_m)
        transport=GK.ambipolar_transport(species,mono.coefficient)
        heat=[-s.density_m3*s.temperature_J*s.temperature_gradient_m_inv*χ
            for (s,χ) in zip(species,transport.heat_diffusivity_m2_s)]
        Dict("pitch_cells"=>pitch_cells,"bounce_cells"=>mono.closed_cells,
            "effective_ripple_3_2"=>mono.ripple_3_2,"monoenergetic_coefficient"=>mono.coefficient,
            "conductive_heat_W_m2"=>heat,"conductive_diffusivity_m2_s"=>transport.heat_diffusivity_m2_s,
            "ambipolar_residual"=>transport.ambipolar_residual)
    end
    Dict("profile"=>samples,"mean_field_T"=>mean_B,"field_range_T"=>collect(extrema(tube.strength_T)),
        "transported_radial_metric_range"=>collect(extrema(@view tube.contravariant_metric[1,:])),
        "tube_length_m"=>last(tube.arc_m)-first(tube.arc_m),"pitch_levels"=>collect(rows),
        "limitations"=>["axis-local 1/nu response, not a flux-surface average or integrated wall load",
            "terminal Hybrid profiles sampled with the inherited radial derivative",
            "this audit does not rerun or replace gyrokinetic stationarity acceptance"])
end

function benchmark_k_transport_rows!(evidence,design,run,field,tube,seed;normalized_duration,strides=(8,4),
    levels=(1,2),on_result=()->nothing)
    F=FusionConceptStage01;assembly=design.assembly;g=design.mapping.geometry
    cyl=g["metric"]=="cylindrical"
    reference_radius=cyl ? g["radius_m"] : g["major_radius_m"]
    species=benchmark_k_kinetic_species(run,seed);radial=(1.,0.,0.)
    B=tube.strength_T[(length(tube.arc_m)+1)÷2]
    reference=first(species)
    Ω=F.Types.SI_ELEMENTARY_CHARGE_C*B/reference.mass_kg
    evidence["status"]="computed"
    discretizations=((first(strides),6,3,16),(last(strides),8,4,24))
    for level in levels
        stride,parallel_cells,magnetic_moment_cells,pitch_cells=discretizations[level]
        spec=(;half_length_m=last(tube.arc_m),trace_points=length(tube.arc_m),kinetic_stride=stride,
            reference_radius_m=reference_radius,physical_species=species,reference_mass_kg=reference.mass_kg,
            reference_temperature_J=reference.temperature_J,reference_density_m3=reference.density_m3,
            parallel_boundary=cyl ? :open : :closed,parallel_cells,magnetic_moment_cells,pitch_cells,
            bootstrap_pitch_cells=8,bootstrap_energy_cells=8,perpendicular_modes=GK.PerpendicularModes(1,.55,.65),
            duration_s=normalized_duration/Ω,maximum_step_s=.05/Ω,amplitude=1e-6,
            extend_until_stationary=false,measured_tube=tube)
        row=Dict{String,Any}("kinetic_level"=>level,"kinetic_stride"=>stride,"parallel_velocity_cells"=>parallel_cells,
            "magnetic_moment_cells"=>magnetic_moment_cells,"pitch_cells"=>pitch_cells)
        push!(evidence["transport_rows"],row)
        try
            result=shared_kinetic_transport(assembly;field,seed_position=seed,radial_direction=radial,spec...)
            merge!(row,Dict("status"=>"computed","qualified"=>result.qualified,
                "parallel_boundary"=>result.kinetic_parallel_boundary,"loss_cone"=>result.loss_cone,
                "elapsed_physical_time_s"=>result.elapsed_physical_time_s,"independent_balance"=>result.independent_balance,
                "numerical_floor_injection_J"=>result.numerical_floor_injection_J,
                "conductive_heat_W_m2"=>result.total_conductive_heat_W_m2,"particle_flux_m2_s"=>result.total_particle_flux_m2_s,
                "turbulent_heat_W_m2"=>result.turbulent_heat_W_m2,"turbulent_particle_flux_m2_s"=>result.turbulent_particle_flux_m2_s,
                "Er_V_m"=>result.Er_V_m,"bootstrap_A_m2"=>result.Jbs_A_m2,
                "flux_window_change"=>result.evolution.flux_window_change,"energy_window_change"=>result.evolution.energy_window_change))
        catch err
            (err isa DomainError || err isa ArgumentError) || rethrow()
            row["status"]="failed"
            row["reason"]=sprint(showerror,err)
            evidence["status"]="incomplete_transport"
        end
        on_result()
    end
    evidence
end
