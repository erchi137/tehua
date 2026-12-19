"""Partition the actual emitting mesh into angular panels with exact geometric areas."""
function closed_surface_panels(solid,R,np,nt)
    np>=2 && nt>=2 && R>0 || throw(ArgumentError("invalid toroidal area quadrature"))
    N=Neutronics
    faces=map(solid.triangles) do t
        point=N.add3(t.a,N.mul3(N.add3(t.u,t.v),1/3))
        cross_uv=N.cross3(t.u,t.v);area=N.norm3(cross_uv)/2
        (;point,normal=N.mul3(cross_uv,1/(2area)),area)
    end
    groups=[Int[] for _ in 1:np*nt]
    for (id,f) in pairs(faces)
        x,y,z=f.point
        θ=mod2pi(atan(z,hypot(x,y)-R));φ=mod2pi(atan(y,x))
        i=min(np,floor(Int,np*θ/(2π))+1);j=min(nt,floor(Int,nt*φ/(2π))+1)
        push!(groups[i+np*(j-1)],id)
    end
    all(!isempty,groups) || throw(ArgumentError("declared angular resolution exceeds the emitting mesh"))
    panels=map(groups) do ids
        area=sum(faces[i].area for i in ids)
        center=ntuple(k->sum(faces[i].area*faces[i].point[k] for i in ids)/area,3)
        id=ids[argmin([sum(abs2,faces[i].point.-center) for i in ids])]
        (;face_ids=ids,representative_face=id,area_m2=area,position_m=faces[id].point,normal=faces[id].normal)
    end
    isapprox(sum(p.area_m2 for p in panels),solid.area_m2;rtol=1e-12) ||
        throw(ArgumentError("surface quadrature does not cover the emitting area"))
    (;panels,faces)
end

function traced_flux_surface_mesh(field,axis,label,reference_radius,clearance,n;startup_sampling=false)
    F=FusionConceptStage01;C=GK.Coils;N=Neutronics
    sample=x->shared_magnetic_field(field,x)
    steps=4n
    start=(axis.position[1],axis.position[3])
    axis_points=F.Physics.trace_vacuum_toroidal_axis(sample,reference_radius,label;steps,initial=start)
    origins=axis_points[collect(C.bridge_poincare_sections(steps))]
    turns=startup_sampling ? max(C.L5_CONTOUR_TURNS_PER_EPOCH,4n) : C.L5_CONTOUR_TURNS_PER_EPOCH
    # A single field line may under-sample an angle in a short epoch.
    # Extend the observation from the same ray only for missing angular
    # coverage. Every extended trace must pass both original epoch checks.
    angular_gap(points)=begin
        theta=sort!(first.(points))
        maximum(diff([theta;first(theta)+2π]))
    end
    visits=C.bridge_poincare_visits(sample,axis_points,origins,label,clearance;turns_per_epoch=turns)
    for refinement in 1:3
        all(j->angular_gap(visits.visits[1,j])<=C.L5_CONTOUR_MAX_PHASE_GAP,1:2) && break
        turns*=2
        visits=C.bridge_poincare_visits(sample,axis_points,origins,label,clearance;turns_per_epoch=turns)
    end
    first_epoch=C.bridge_poincare_contour(visits.visits[1,1])
    last_epoch=C.bridge_poincare_contour(visits.visits[1,2])
    # Both epochs must describe the same closed curve, with coverage in
    # poloidal angle. Reject islands and stochastic layers that fail this.
    function radius_at(contour,θ)
        (lo,hi)=C.bridge_contour_interval(contour,θ)
        (lo+hi)/2
    end
    angles=collect(range(0.,2π;length=n+1)[1:n])
    checks=sort!(unique(vcat(angles,first_epoch.angles,last_epoch.angles)))
    mismatch=maximum(checks) do θ
        a,b=C.bridge_contour_interval(first_epoch,θ)
        c,d=C.bridge_contour_interval(last_epoch,θ)
        max(b,d)-min(a,c)
    end
    mismatch<=C.L5_CONTOUR_RELATIVE_SPREAD*label ||
        throw(DomainError((;mismatch,label,relative_spread=mismatch/label,turns),
            "successive Poincaré epochs do not bound one magnetic surface"))
    # The cut is transported around the torus by the field-line map. A
    # poloidal relabeling at each cut makes a single-valued periodic mesh.
    reference=C.bridge_poincare_contour(vcat(visits.visits[1,1],visits.visits[1,2]))
    function polar(center,θ,r)
        s,c=sincos(θ)
        (center[1]+r*c,center[2]+r*s)
    end
    # The advected cloud is a quadrature, independent of the returned
    # mesh. Toroidal shear can open gaps between initially uniform rays.
    # Re-advect a nested angular refinement through every intervening cut.
    rings=Matrix{NTuple{3,Float64}}(undef,n,n)
    h=2π/steps
    moved=NTuple{2,Float64}[]
    for refinement in 0:3
        rays=n*(1<<refinement)
        launch=range(0.,2π;length=rays+1)[1:rays]
        moved=[polar(first(axis_points),θ,radius_at(reference,θ)) for θ in launch]
        covered=true
        for j in 1:n
            phase=(j-1)*4h; sφ,cφ=sincos(phase)
            center=axis_points[4(j-1)+1]
            points=map(moved) do p
                u,v=p.-center
                (mod2pi(atan(v,u)),hypot(u,v))
            end
            if angular_gap(points)>C.L5_CONTOUR_MAX_PHASE_GAP && refinement<3
                covered=false
                break
            end
            contour=C.bridge_poincare_contour(points)
            for i in 1:n
                R,Z=polar(center,angles[i],radius_at(contour,angles[i]))
                clearance((R,Z),phase)>0 || throw(DomainError((R,Z),"traced magnetic surface reaches a material wall"))
                rings[i,j]=(R*cφ,R*sφ,Z)
            end
            for k in 0:3
                moved=map(moved) do p
                    next=F.Physics.vacuum_toroidal_step(sample,p,phase+k*h,h).next
                    clearance(next,phase+(k+1)*h)>0 ||
                        throw(DomainError(next,"advected magnetic contour reaches a material wall"))
                    next
                end
            end
        end
        covered && break
    end
    closing=maximum(moved) do p
        u,v=p.-first(axis_points)
        abs(hypot(u,v)-radius_at(reference,mod2pi(atan(v,u))))
    end
    closing<=C.L5_CONTOUR_RELATIVE_SPREAD*label ||
        throw(DomainError(closing,"advected section fails independent toroidal return"))
    index(θ)=mod1(round(Int,θ*n/(2π))+1,n)
    solid=N.toroidal_surface_solid((θ,φ)->rings[index(θ),index(φ)];npoloidal=n,ntoroidal=n)
    angles_cos=map(solid.triangles) do t
        position=N.add3(t.a,N.mul3(N.add3(t.u,t.v),1/3))
        cross_uv=N.cross3(t.u,t.v); B=sample(position)
        abs(dot(cross_uv,B)/(norm(cross_uv)*norm(B)))
    end
    (;solid,rings,centers=axis_points[1:4:end],angles_cos,n,turns,advected_rays=length(moved),relative_return=closing/label,relative_epoch_spread=mismatch/label)
end

function closed_emitting_flux_surface(design,terminal,angular_cells;startup_sampling=false)
    a=design.assembly;original=a.geometry.solids[a.plasma_boundary]
    g=design.mapping.geometry;field=terminal.field;axis=terminal.magnetic_axis
    clearance=magnetic_surface_wall_check(design)
    n=max(12,2maximum(angular_cells))
    label=g["radius_m"]
    for attempt in 1:3
        fine=traced_flux_surface_mesh(field,axis,label,g["major_radius_m"],clearance,2n;startup_sampling)
        volume_error=abs(fine.solid.volume_m3/original.volume_m3-1)
        if volume_error>.01
            label*=sqrt(original.volume_m3/fine.solid.volume_m3)
            continue
        end
        coarse=traced_flux_surface_mesh(field,axis,label,g["major_radius_m"],clearance,n;startup_sampling)
        coarse_rms=norm(coarse.angles_cos)/sqrt(length(coarse.angles_cos))
        fine_rms=norm(fine.angles_cos)/sqrt(length(fine.angles_cos))
        fine_rms<coarse_rms && maximum(fine.angles_cos)<maximum(coarse.angles_cos) ||
            throw(DomainError((;coarse_rms,fine_rms),"geometric magnetic tangency does not converge under mesh refinement"))
        return (;fine.solid,fine.rings,fine.centers,label,volume_error,reference_volume_m3=original.volume_m3,
            launch=(axis.position[1]+label,axis.position[3]),
            meshes=map((coarse,fine)) do level
                (;level.n,level.turns,level.advected_rays,level.angles_cos,level.relative_return,level.relative_epoch_spread)
            end)
    end
    throw(DomainError(label,"no traced magnetic surface matched the declared burn volume within the original geometry tolerance"))
end

function flux_cut(surface,r,φ,z)
    n=size(surface.rings,2)
    azimuth=mod2pi(φ)*n/(2π)
    j=mod1(floor(Int,azimuth)+1,n);next=mod1(j+1,n);w=azimuth-floor(azimuth)
    center=(1-w).*surface.centers[j].+w.*surface.centers[next]
    offset=(r,z).-center
    distance=hypot(offset...)
    θ=mod2pi(atan(offset[2],offset[1]))
    (;center,distance,θ,j,next,w)
end

function flux_cut_chord(surface,cut)
    n=size(surface.rings,1)
    i=min(n,floor(Int,cut.θ*n/(2π))+1)
    function vertex(k)
        left=surface.rings[k,cut.j];right=surface.rings[k,cut.next]
        (1-cut.w).*(hypot(left[1],left[2]),left[3]).+cut.w.*(hypot(right[1],right[2]),right[3]).-cut.center
    end
    a=vertex(i);b=vertex(mod1(i+1,n));tangent=b.-a
    s,c=sincos(cut.θ)
    radius=(a[1]*b[2]-a[2]*b[1])/(c*tangent[2]-s*tangent[1])
    isfinite(radius) && radius>0 || throw(DomainError(radius,"invalid radial intersection on the magnetic cut"))
    (;radius,tangent)
end

# Differentiate the periodic trigonometric interpolant of the star-shaped
# section radius. The even-grid Nyquist mode has only a cosine component.
function flux_section_tangent(surface,cut)
    n=size(surface.rings,1)
    radius=slope=0.
    for i in 1:n
        delta=cut.θ-2π*(i-1)/n
        a=surface.rings[i,cut.j]
        b=surface.rings[i,cut.next]
        point=(1-cut.w).*(hypot(a[1],a[2]),a[3]).+cut.w.*(hypot(b[1],b[2]),b[3])
        value=hypot((point.-cut.center)...)/n
        radius+=value
        for k in 1:n÷2
            sn,cs=sincos(k*delta)
            weight=2k==n ? value : 2value
            radius+=weight*cs
            slope-=weight*k*sn
        end
    end
    radius>0 || throw(DomainError(radius,"nonpositive spectral section radius"))
    sn,cs=sincos(cut.θ)
    (slope*cs-radius*sn,slope*sn+radius*cs)
end

function local_flux_normal(surface,field,position)
    x,y,z=position;φ=atan(y,x)
    cut=flux_cut(surface,hypot(x,y),φ,z)
    u,v=flux_section_tangent(surface,cut)
    sn,cs=sincos(φ)
    B=shared_magnetic_field(field,position)
    normal=Neutronics.cross3((u*cs,u*sn,v),B)
    radial=(cos(cut.θ)*cs,cos(cut.θ)*sn,sin(cut.θ))
    alignment=dot(normal,radial)
    isfinite(alignment) && !iszero(alignment) || throw(DomainError(position,"singular local magnetic normal"))
    Neutronics.mul3(normal,sign(alignment)/norm(normal))
end

function magnetic_surface_wall_check(design)
    g=design.mapping.geometry;a=design.assembly
    if g["elongation"]==1 && iszero(g["triangularity"]) && a.surfaces===nothing
        return closed_mesh_wall_envelope(design).clearance
    end
    wall=a.geometry.solids[a.first_wall_boundary]
    (point,φ)->begin
        s,c=sincos(φ)
        Neutronics.contains_point(wall,(point[1]*c,point[1]*s,point[2])) ? 1. : -1.
    end
end

function closed_flux_surface_panels(surface,field,R,np,nt)
    mesh=closed_surface_panels(surface.solid,R,np,nt)
    n=size(surface.rings,1)
    faces=map(mesh.faces) do f
        merge(f,(;normal=local_flux_normal(surface,field,f.point)))
    end
    # Launch panel tubes on the measured trajectory that generated the cut.
    # A facet centroid can lie off the invariant surface even on a fine mesh.
    C=GK.Coils;F=FusionConceptStage01
    sample=x->shared_magnetic_field(field,x)
    steps=2nt*cld(4n,2nt);h=2π/steps
    middle=steps÷(2nt)
    anchors=[NTuple{3,Float64}[] for _ in mesh.panels]
    position=surface.launch
    for _ in 1:2C.L5_CONTOUR_TURNS_PER_EPOCH, k in 0:steps-1
        φ=k*h
        if k%(2middle)==middle
            θ=mod2pi(atan(position[2],position[1]-R))
            pol=min(np,floor(Int,np*θ/(2π))+1);tor=k÷(2middle)+1
            push!(anchors[pol+np*(tor-1)],(position[1]*cos(φ),position[1]*sin(φ),position[2]))
        end
        position=F.Physics.vacuum_toroidal_step(sample,position,φ,h).next
    end
    all(!isempty,anchors) || throw(ArgumentError("the measured magnetic trajectory does not cover every emitting panel"))
    panels=map(mesh.panels,anchors) do p,points
        position=points[argmin([sum(abs2,x.-p.position_m) for x in points])]
        normal=local_flux_normal(surface,field,position)
        # The one-turn map must transport the poloidal tangent to the
        # tangent of the same single-valued cut at the returned point.
        phase=atan(position[2],position[1])
        base=(hypot(position[1],position[2]),position[3])
        t=flux_section_tangent(surface,flux_cut(surface,base[1],phase,base[2]))
        function image(offset)
            q=base.+offset.*t
            for k in 0:steps-1
                q=F.Physics.vacuum_toroidal_step(sample,q,phase+k*h,h).next
            end
            q
        end
        plus=image(cbrt(eps()));minus=image(-cbrt(eps()))
        mapped=plus.-minus
        midpoint=(plus.+minus)./2
        target=flux_section_tangent(surface,flux_cut(surface,midpoint[1],phase,midpoint[2]))
        mismatch=abs(mapped[1]*target[2]-mapped[2]*target[1])/(norm(mapped)*norm(target))
        isfinite(mismatch) && dot(mapped,target)>0 || throw(DomainError(position,"singular section tangent map"))
        merge(p,(;position_m=position,normal,return_tangent_sine=mismatch))
    end
    (;faces,panels)
end

function closed_contact_reproduced(hit,roots)
    lo,hi=hit.arc_bracket_m
    length(roots)==2 && first(roots).status==last(roots).status && all(roots) do leg
        matches=hit.kind==:limiter ? leg.status in (:limiter_target,:limiter_edge) &&
            get(leg,:target_bay,nothing)==hit.target_bay : hit.kind==leg.status==:material_wall
        matches && lo<=leg.arc_m<=hi
    end
end

function closed_panel_projection(ids,areas,cosines)
    A=sum(i->areas[i],ids)
    average(f)=sum(i->areas[i]*f(cosines[i]),ids)/A
    (;perpendicular=average(c->sqrt(max(0.,1-c^2))),parallel_positive=average(c->max(0.,c)),
        parallel_negative=average(c->min(0.,c)))
end

function paired_panel_parallel_moments(sample,projection)
    paired=min(projection.parallel_positive,-projection.parallel_negative)
    count=paired.*abs.(sample.particle_m2_s)
    (;particles_m2_s=vec(sum(count;dims=1)),energy_W_m2=vec(sum(sample.energy_J.*count;dims=1)),
        second_energy_moment_J2_m2_s=vec(sum(sample.energy_J.^2 .*count;dims=1)))
end

function add_surface_parallel_flux!(outward,inward,edges,sample,normal_cosine;window=nothing)
    size(sample.energy_J)==size(sample.particle_m2_s) || throw(ArgumentError("incomplete local parallel energy spectrum"))
    count=zeros(size(sample.energy_J,2));work=zero(count)
    windows=window===nothing ? axes(outward.particle_m2_s,3) : (window,)
    for p in eachindex(count),k in axes(sample.energy_J,1)
        E=sample.energy_J[k,p];rate=normal_cosine*sample.particle_m2_s[k,p]
        isfinite(E) && E>=0 && isfinite(rate) || throw(DomainError((E,rate),"invalid local parallel flux"))
        side=rate<0 ? inward : outward;bin=searchsortedlast(edges,E)
        for w in windows
            side.particle_m2_s[bin,p,w]+=abs(rate)
            side.energy_W_m2[bin,p,w]+=E*abs(rate)
            side.second_energy_moment_J2_m2_s[bin,p,w]+=E^2*abs(rate)
        end
        count[p]+=rate;work[p]+=E*rate
    end
    (;count,work)
end

function closed_surface_current(flux,charges,area)
    positive=dot(max.(charges,0),flux)
    negative=-dot(min.(charges,0),flux)
    residual=positive-negative
    (;positive_charge_flux_m2_s=positive,electron_charge_flux_m2_s=negative,
        current_A=Edge.e_C*area*residual,relative_residual=abs(residual)/max(abs(positive),abs(negative),floatmin(Float64)),
        qualified=isfinite(positive) && isfinite(negative) && isapprox(positive,negative;rtol=1e-12,atol=0.))
end

function closed_trace_strides(tubes,kinetic,neoclassical)
    compatible=0
    shortest=typemax(Int)
    for tube in tubes
        n=length(tube.arc_m)-1
        n>=4 && iseven(n) || throw(ArgumentError("closed trace requires an odd number of at least five nodes"))
        idx=argmin(abs.(tube.arc_m))
        compatible=gcd(compatible,gcd(n,idx-1))
        shortest=min(shortest,n)
    end
    compatible>0 || throw(ArgumentError("empty closed trace mesh"))
    function refine(requested,minimum_intervals)
        requested isa Integer && requested>=1 || throw(ArgumentError("expected a positive integer stride"))
        limit=min(requested,shortest÷minimum_intervals,compatible)
        first(d for d in limit:-1:1 if compatible%d==0)
    end
    (;kinetic_stride=refine(kinetic,2),neoclassical_stride=refine(neoclassical,4))
end

"""Trace the common physical sections before any kinetic response or current solve."""
function closed_emitting_surface_launches(design,hybrid,terminal,numerical,control,on_rejection)
    F=FusionConceptStage01
    assembly=design.assembly
    wall=assembly.geometry.solids[assembly.first_wall_boundary];field=terminal.field
    np,nt=control.surface_angular_cells
    surface=closed_emitting_flux_surface(design,terminal,(np,nt))
    coordinate=nested_flux_coordinate(design,field,terminal.magnetic_axis,surface,design.mapping.geometry["major_radius_m"])
    surface=merge(surface,(;rho=coordinate.rho))
    solid=surface.solid
    mesh=closed_flux_surface_panels(surface,field,design.mapping.geometry["major_radius_m"],np,nt)
    initialized_core=something(get(hybrid,:startup_core,nothing),assembly.geometry.solids[assembly.plasma_boundary])
    angle=map(mesh.faces) do f
        B=shared_magnetic_field(field,f.point)
        dot(B,f.normal)/norm(B)
    end
    grid=hybrid.model.mhd.grid
    fuel=hybrid.model.mhd.physics.transport.fuel
    function bulk_moments(f)
        x,y,z=f.point;r=hypot(x,y)
        i=argmin(abs.(grid.r.-r));j=argmin(abs.(grid.z.-z));k=mod1(1+floor(Int,mod2pi(atan(y,x))/grid.dφ),grid.cells[3])
        cell=GK.MHD3D.M.primitive_at(hybrid.state,grid,i,j,k)
        vr,vz,vφ=cell.v
        v=((vr*x-vφ*y)/r,(vr*y+vφ*x)/r,vz)
        un=dot(v,f.normal);speed2=sum(abs2,v)
        model=GK.MHD3D.M
        T_i=model.k_B*model.temperature(cell.ρ,cell.ei,fuel)
        T_e=model.k_B*model.temperature(cell.ρ,cell.ee,fuel)
        density=cell.ρ/fuel.effective_mass_kg
        species_n=density.*[fuel.deuterium_fraction,1-fuel.deuterium_fraction,1.]
        energy=[T_i,T_i,T_e]
        drift=.5speed2.*collect(Edge.masses)[[1,2,4]]
        count=species_n.*abs(un)
        # Absolute per-direction current moments for a drifting Maxwellian.
        # Thermal enthalpy, ordered kinetic energy and the energy-squared
        # moment are retained as uncertainties in the cross-field burn ledger.
        work=count.*(2.5.*energy.+drift)
        square=count.*((2.5.*energy.+drift).^2 .+ 2.5.*energy.^2 .+ 2 .*energy.*drift)
        (;normal_m_s=un,count,work,square)
    end
    bulk=bulk_moments.(mesh.faces)
    uncertainty=map((1.,-1.)) do sign
        ids=findall(x->sign*x.normal_m_s>0,bulk)
        integrate(key)=sum((mesh.faces[i].area.*bulk[i][key] for i in ids);init=zeros(3))./solid.area_m2
        (;particles=integrate(:count),energy=integrate(:work),second_energy_moment=integrate(:square))
    end
    areas=getproperty.(mesh.faces,:area)
    startup=hasproperty(hybrid,:startup_flux) && hybrid.startup_flux!==nothing ? (;hybrid.startup_flux) : (;)
    common=(;model="terminal_emitting_surface_normal_spectra_v8",geometry_sha256=assembly.geometry_sha256,startup...,
        traced_magnetic_surface=(;nested=coordinate.evidence,surface.label,surface.meshes,surface.reference_volume_m3,
            fitted_volume_m3=solid.volume_m3,area_m2=solid.area_m2),
        angular_cells=[np,nt],mesh_faces=length(mesh.faces),mesh_triangle_areas_m2=areas,
        mesh_field_normal_fraction=angle,mesh_bulk_flow=bulk,
        bulk_uncertainty=(;outward=uncertainty[1],inward=uncertainty[2]),
        transport_scope="one kinetic response per panel, projected on every triangle with both parallel signs; Hybrid bulk rest-frame and enthalpy transport bounded on each mesh face")
    symmetry=terminal_field_period(field)
    launches=NamedTuple[]
    coulomb_log=hybrid.model.mhd.physics.transport.coulomb_log
    for panel in mesh.panels
        seed=panel.position_m;φ=atan(seed[2],seed[1])
        field_sample=x->shared_magnetic_field(field,x)
        B=field_sample(seed);b=collect(B)/norm(B)
        projection=dot(b,panel.normal)
        transverse=collect(panel.normal).-projection.*b
        transverse_length=norm(transverse)
        function reject(message;details...)
            on_rejection===nothing || on_rejection((;rejection_reason=message,surface_quadrature=common,
                completed_panels=0,failed_panel=panel,
                completed_observations=NamedTuple[],maximum_field_normal_fraction=maximum(abs,angle),
                field_scope=get(field,:scope,"unreported"),launch_field_T=collect(B),launch_transverse=copy(transverse),
                axis_trace_attempts=get(get(terminal,:evidence,Dict()),"periodic_trace_attempts",[]),details...))
            throw(DomainError(panel.representative_face,message))
        end
        transverse_length>sqrt(eps()) || reject("surface field is normal to the emitting face; the perpendicular model has no radial coordinate")
        transverse./=transverse_length
        panel_projection=closed_panel_projection(panel.face_ids,areas,angle)
        factor=panel_projection.perpendicular
        point=(hypot(seed[1],seed[2]),seed[3]);length_m=0.
        nsteps=2control.closed_half_steps;h=2π/nsteps
        for i in 1:nsteps
            step=F.Physics.vacuum_toroidal_step(field_sample,point,φ+(i-1)*h,h)
            point=step.next;length_m+=step.ds
        end
        installed=get(assembly,:closed_target,nothing)
        trace=multi_turn_kinetic_trace(field,wall,(;position=seed,length_m);radial_direction=transverse,symmetry,
            limiter_envelopes=installed===nothing ? () : installed.envelopes,
            maximum_turns=control.closed_maximum_turns,half_steps=control.closed_half_steps)
        if trace.tube===nothing
            hit=trace.material_contact
            reports=if hit===nothing || on_rejection===nothing
                (;)
            else
                # Locate the first physical intersection on independent, finer
                # traces before attributing a failed periodic tube to a limiter.
                span=last(hit.arc_bracket_m)+2hit.maximum_step_m
                roots=map((2,4)) do refinement
                    dx=hit.maximum_step_m/refinement
                    check=only(shared_wall_connections(assembly,[seed];field,arc_limit_m=span,
                        maximum_step_m=dx,trace_closed_targets=true,threaded=false))
                    leg=hit.sense>0 ? check.forward : check.backward
                    (;maximum_step_m=dx,leg...)
                end
                same=closed_contact_reproduced(hit,roots)
                (;material_contact=hit,independent_intersections=collect(roots),material_contact_reproduced=same)
            end
            reject("emitting-surface field-line trace: "*trace.reason;section_returns=trace.attempts,reports...)
        end
        species=benchmark_k_kinetic_species(hybrid,seed;direction=transverse,closed_region=(surface,initialized_core))
        D=first(species);t=trace.tube
        println("closed_surface face=",panel.representative_face," nfp=",symmetry.nfp,
            " section=",last(trace.attempts)["section_index"]," seam=",kinetic_trace_seam(t).metric_relative_error,
            " dn=",D.density_gradient_m_inv," dTi=",D.temperature_gradient_m_inv," dTe=",last(species).temperature_gradient_m_inv)
        flush(stdout)
        local_settings=merge(terminal.settings,(;seed_position=seed,radial_direction=transverse,physical_species=species,
            reference_temperature_J=D.temperature_J,reference_density_m3=D.density_m3,
            measured_tube=t,half_length_m=(last(t.arc_m)-first(t.arc_m))/2,trace_points=length(t.arc_m),section_parallel_spectrum=true,
            surface_normal_closure=true))
        flux_gradient_m_inv=inv(normal_flux_scale(surface,seed,transverse))
        push!(launches,(;flux_gradient_m_inv,panel,seed,projection,panel_projection,factor,t,trace,species,local_settings))
    end
    # Return sections and seam shifts need not divide an open-grid stride.
    # Refine the common stride on the measured tubes, keeping both endpoints
    # and every launch node. The trace and its seam checks are unchanged.
    tubes=Iterators.flatten(((terminal.settings.measured_tube,), (l.t for l in launches)))
    strides=closed_trace_strides(tubes,numerical.kinetic_stride,get(numerical,:neoclassical_stride,1))
    numerical=merge(numerical,strides)
    common=merge(common,(;trace_sampling=strides))
    mean_gradient=sum(l.panel.area_m2*l.flux_gradient_m_inv for l in launches)/solid.area_m2
    (;assembly,field,numerical,solid,common,launches,uncertainty,coulomb_log,mean_gradient,surface)
end

"""Evaluate normal particle and energy transport on the emitting mesh of this frozen Hybrid state."""
function closed_emitting_surface_transport(design,hybrid,terminal,numerical,control,on_rejection)
    (;assembly,field,numerical,solid,common,launches,uncertainty,coulomb_log,mean_gradient)=
        closed_emitting_surface_launches(design,hybrid,terminal,numerical,control,on_rejection)
    records=NamedTuple[]
    sampled_panels=NamedTuple[]
    # Parallelize independent physical tubes, then reduce strictly in mesh order.
    responses=Vector{Any}(undef,length(launches))
    # A slot and its LU factors live only for one tube on this frozen field.
    extensions=get(control,:common_window_doublings,0)
    horizon=terminal.settings.duration_s
    slots=[Ref{Any}(nothing) for _ in 0:length(launches)]
    axial=Ref{Any}(nothing)
    axis_result=nothing
    for level in 0:extensions
        clock=(;duration_s=ldexp(horizon,level),extend_until_stationary=false)
        started=time_ns()
        Threads.@threads :dynamic for i in 0:length(launches)
            settings=i==0 ? terminal.settings : launches[i].local_settings
            opts=merge(numerical,settings,clock)
            if get(opts,:imex,false) && extensions>0
                opts=merge(opts,(;window_state=slots[i+1],rhs_parallel=false))
            end
            response=shared_kinetic_transport(assembly;field,opts...)
            if i==0
                axial[]=response
            else
                responses[i]=response
            end
        end
        axis_result=axial[]
        pool=Any[axis_result;responses]
        println("closed_window level=",level," horizon_ms=",1000clock.duration_s,
            " qualified=",count(r->r.qualified,pool),"/",length(pool),
            " max_dQ=",maximum(r->r.evolution.flux_window_change,pool),
            " max_dW=",maximum(r->r.evolution.energy_window_change,pool),
            " max_df=",maximum(r->r.evolution.entropy_weighted_delta_f,pool),
            " elapsed_s=",(time_ns()-started)*1e-9)
        flush(stdout)
        axis_result.qualified && all(x->x.qualified,responses) && break
        any(x->x.evolution.entropy_weighted_delta_f>get(numerical,:maximum_delta_f,.3),responses) && break
    end
    spec=axis_result.radial_energy_spectrum
    spec===nothing && throw(ArgumentError("emitting-surface transport requires the burn energy grid"))
    dims=size(spec.particle_m2_s)
    out=GK.directional_shell_moments(dims);inc=GK.directional_shell_moments(dims)
    reference_n=zeros(size(spec.reference_particle));reference_q=zero(reference_n)
    conductive=zeros(length(axis_result.physical_species))
    turbulent_heat=zero(reference_n);turbulent_particles=zero(reference_n)
    heat_error=zero(conductive);particle_error=zero(conductive)
    max_enthalpy=zero(conductive)
    for (launch,local_response) in zip(launches,responses)
        (;panel,seed,projection,panel_projection,factor,t,trace,species,local_settings)=launch
        println("closed_surface face=",panel.representative_face," basis=",local_response.qualification_basis,
            " dQ=",local_response.evolution.flux_window_change," dW=",local_response.evolution.energy_window_change)
        flush(stdout)
        local_spec=local_response.radial_energy_spectrum
        all(isapprox.(local_spec.starts_s,spec.starts_s;rtol=1e-10)) &&
            all(isapprox.(local_spec.stops_s,spec.stops_s;rtol=1e-10)) ||
            throw(DomainError(panel.representative_face,"emitting-surface panels do not share the same absolute kinetic windows"))
        settings=merge(numerical,local_settings)
        resolution=Dict("bootstrap_pitch_cells"=>settings.bootstrap_pitch_cells,
            "bootstrap_energy_cells"=>settings.bootstrap_energy_cells)
        trace_grid=GK.sample_tube(t,get(settings,:neoclassical_stride,1))
        # The electrostatic voltage is constant along the reconstructed
        # surface. The unit normal field drives the local transverse DKE.
        potential_basis=zeros(length(trace_grid.arc_m)-1)
        # E_n = -Φ′(ψ)|∇ψ|. Solve for the area mean field in V/m.
        flux_gradient_m_inv=launch.flux_gradient_m_inv
        field_projection=flux_gradient_m_inv/mean_gradient
        species_unit=[GK.NeoclassicalSpecies(p.mass_kg,p.charge_number,p.density_m3,p.temperature_J,
            0.,0.,p.thermal_scattering_s_inv) for p in species]
        parallel_basis=GK.bootstrap_response(trace_grid,species_unit,field_projection;
            pitch_cells=settings.bootstrap_pitch_cells,energy_cells=settings.bootstrap_energy_cells,section_spectrum=true,
            parallel_potential_V=potential_basis)
        push!(sampled_panels,(;panel,seed,projection,panel_projection,field_projection,flux_gradient_m_inv,factor,t,trace,local_response,
            local_spec,species,resolution,parallel_basis))
    end

    # One surface-potential gradient per observation window. The radial
    # mobility and the periodic parallel response enter the same current.
    charges=getproperty.(axis_result.physical_species,:charge_number)
    normal_fields=zeros(2)
    conductance=zeros(2)
    offset=zeros(2)
    starts=(first(spec.starts_s),0.)
    windows=spec.stops_s.-spec.starts_s
    backgrounds=[zeros(length(charges)) for _ in sampled_panels]
    for w in 1:2
        for (i,p) in pairs(sampled_panels)
            (;panel,panel_projection,field_projection,factor,local_response,species,parallel_basis)=p
            weight=panel.area_m2/solid.area_m2
            base=local_response.bootstrap.section_spectrum.particle_m2_s
            unit=parallel_basis.section_spectrum.particle_m2_s
            neo=local_response.neoclassical
            slope=neo.particle_field_response_m2_s_per_V_m
            base_perp=neo.particle_flux_m2_s.-neo.electric_field_V_m.*slope
            normal=panel_projection.parallel_positive+panel_projection.parallel_negative
            evolve(f;kwargs...)=GK.parallel_momentum_evolution(species,f,parallel_basis.quadrature.energy_ratio,
                parallel_basis.quadrature.probability,windows[w],coulomb_log;start_s=starts[w],kwargs...)
            if w==2
                first_window=GK.parallel_momentum_evolution(species,base.+normal_fields[1].*unit,
                    parallel_basis.quadrature.energy_ratio,parallel_basis.quadrature.probability,
                    windows[1],coulomb_log;start_s=starts[1])
                backgrounds[i]=first_window.final_background_m_s
            end
            affine_offset=evolve(base;background_m_s=backgrounds[i]).particle_m2_s
            affine_slope=evolve(unit).particle_m2_s
            offset[w]+=weight*dot(charges,factor.*(base_perp.+local_response.evolution.particle_m2_s[:,w]).+
                normal.*vec(sum(affine_offset;dims=1)))
            conductance[w]+=weight*dot(charges,factor*field_projection.*slope.+normal.*vec(sum(affine_slope;dims=1)))
        end
        isfinite(conductance[w]) && conductance[w]>0 ||
            throw(DomainError(conductance[w],"nonpositive total normal differential conductivity"))
        normal_fields[w]=-offset[w]/conductance[w]
    end

    for p in sampled_panels
        (;panel,seed,projection,panel_projection,field_projection,flux_gradient_m_inv,factor,t,trace,local_response,
            local_spec,species,resolution,parallel_basis)=p
        weight=panel.area_m2/solid.area_m2
        evolution=local_response.evolution
        local_band=local_response.turbulence_bound
        local_band===nothing && throw(DomainError(seed,"missing sampled turbulent transport windows"))
        turbulent_heat .+= weight*factor.*evolution.heat_W_m2
        turbulent_particles .+= weight*factor.*evolution.particle_m2_s
        heat_error .+= weight*factor.*local_band.conductive_W_m2.allowance
        particle_error .+= weight*factor.*local_band.particle_m2_s.allowance
        enthalpy=1.5.*getproperty.(species,:temperature_J)
        max_enthalpy=max.(max_enthalpy,enthalpy)
        outward=GK.directional_shell_moments(dims);inward=GK.directional_shell_moments(dims)
        perp_out=GK.directional_shell_moments(dims);perp_in=GK.directional_shell_moments(dims)
        carry=zeros(length(charges))
        parallel_windows=map(1:2) do w
            Er=field_projection*normal_fields[w]
            mono=local_response.mono
            neo=GK.ambipolar_transport(species,mono.coefficient;electric_field_V_m=Er)
            spectrum=closed_face_spectrum(evolution,species,mono,neo)
            for key in keys(outward)
                perp_out[key][:,:,w].=spectrum.outward[key][:,:,w]
                perp_in[key][:,:,w].=spectrum.inward[key][:,:,w]
                outward[key][:,:,w].=factor.*perp_out[key][:,:,w]
                inward[key][:,:,w].=factor.*perp_in[key][:,:,w]
            end
            response=GK.periodic_electric_response(local_response.bootstrap,parallel_basis,normal_fields[w])
            parallel=response.section_spectrum
            norm(parallel.position_m.-collect(seed))<=64eps(max(norm(seed),1.)) ||
                throw(DomainError(seed,"parallel flux measured on a different physical section"))
            section_data=(;parallel_continuity=parallel.continuity,parallel_energy_J=collect.(eachcol(parallel.energy_J)),
                parallel_particles=collect.(eachcol(parallel.particle_m2_s)))
            parallel_section_replayed(Receipts.portable_mhd(section_data),charges,resolution) ||
                throw(DomainError(seed,"parallel section finite-volume continuity failed"))
            momentum=GK.parallel_momentum_evolution(species,parallel.particle_m2_s,response.quadrature.energy_ratio,
                response.quadrature.probability,windows[w],coulomb_log;start_s=starts[w],background_m_s=carry)
            carry=momentum.final_background_m_s
            evolved=merge(parallel,(;momentum.particle_m2_s))
            # The angular panel uses a single periodic kinetic section for all
            # of its triangles. Equal and opposite projections of that same
            # energy atom are resolved circulation within the panel. Only the
            # unmatched signed moment demands exchange with the SOL reservoir.
            paired=paired_panel_parallel_moments(evolved,panel_projection)
            normal=panel_projection.parallel_positive+panel_projection.parallel_negative
            axial=add_surface_parallel_flux!(outward,inward,spec.edges_J,evolved,normal;window=w)
            count=factor.*spectrum.reference_particle[:,w].+axial.count
            work=factor.*spectrum.reference_energy[:,w].+axial.work
            reference_n[:,w].+=weight.*count
            reference_q[:,w].+=weight.*work
            w==2 && (conductive .+= weight.*(work.-enthalpy.*count))
            momentum_receipt=merge(momentum,(;particle_m2_s=collect.(eachcol(momentum.particle_m2_s))))
            (;section_data...,normal_electric_field_V_m=Er,momentum=momentum_receipt,linear_residual=response.linear_residual,paired_parallel=paired,
                normal_parallel_particles=axial.count,normal_parallel_energy=axial.work,
                normal_particle_m2_s=count,normal_conductive_W_m2=work.-enthalpy.*count)
        end
        joint_shell_directions!(outward,inward,spec.edges_J,species)
        for key in keys(out)
            out[key].+=weight.*outward[key];inc[key].+=weight.*inward[key]
        end
        late=last(parallel_windows)
        total_allowance=max(
            maximum(factor.*local_band.conductive_W_m2.allowance./max.(abs.(late.normal_conductive_W_m2),floatmin(Float64))),
            maximum(factor.*local_band.particle_m2_s.allowance./max.(abs.(late.normal_particle_m2_s),floatmin(Float64))))
        negligible=total_allowance<=1e-6 && local_response.qualification_basis=="two_window_absolute_negligible"
        basis=local_response.qualification_basis
        stationary=basis in ("relative_stationary","damped") || negligible
        streams=closed_spectrum_receipt(merge(local_spec,(;outward,inward))).directional_spectrum
        perpendicular=closed_spectrum_receipt(merge(local_spec,(;outward=perp_out,inward=perp_in))).directional_spectrum
        push!(records,(;panel...,joint_normal_spectrum=true,field_projection,flux_gradient_m_inv,total_allowance,
            local_relative_allowance=local_band.relative_allowance,periodic_seam_passed=true,seam=kinetic_trace_seam(t),section_return=last(trace.attempts),
            transport_qualified=stationary && local_response.qualified &&
                all(w->w.momentum.qualified && w.linear_residual<1e-8,parallel_windows),
            transport_qualification_basis=stationary ? basis : "unqualified",
            local_qualification_basis=basis,gyrokinetic_heat_W_m2=collect.(eachcol(evolution.heat_W_m2)),
            flux_window_change=evolution.flux_window_change,energy_window_change=evolution.energy_window_change,
            independent_balance=local_response.independent_balance,numerical_floor_J=local_response.numerical_floor_injection_J,
            late.parallel_continuity,late.parallel_energy_J,late.parallel_particles,parallel_windows,
            parallel_section_m=collect(seed),normal_field_cosine=projection,panel_projection,
            late.normal_parallel_particles,late.normal_parallel_energy,spectrum=streams,perpendicular_spectrum=perpendicular))
    end
    data=merge(spec,(;outward=out,inward=inc,particle_m2_s=out.particle_m2_s.-inc.particle_m2_s,
        energy_W_m2=out.energy_W_m2.-inc.energy_W_m2,reference_particle=reference_n,reference_energy=reference_q))
    bulk_n=uncertainty[1].particles.+uncertainty[2].particles
    heat_error .+= uncertainty[1].energy.+uncertainty[2].energy.+max_enthalpy.*bulk_n
    particle_error .+= bulk_n
    relative=max(maximum(heat_error./max.(abs.(conductive),floatmin(Float64))),
        maximum(particle_error./max.(abs.(reference_n[:,2]),floatmin(Float64))))
    band=(;conductive_W_m2=(;allowance=heat_error),particle_m2_s=(;allowance=particle_error),relative_allowance=relative,
        scope="area-weighted panel allowances including face-normal bulk transport and enthalpy")
    charges=getproperty.(axis_result.physical_species,:charge_number)
    current=[closed_surface_current(window,charges,solid.area_m2) for window in eachcol(reference_n)]
    # Area mean of the normal component of the local background force
    # density. No depth integral, force credit or feedback is inferred.
    background_normal_N_m3=zeros(length(charges))
    for panel in records
        projection=panel.panel_projection.parallel_positive+panel.panel_projection.parallel_negative
        exchange=panel.parallel_continuity.parallel_momentum.by_species
        background_normal_N_m3 .+= (panel.area_m2/solid.area_m2*projection).*getproperty.(exchange,:background_transfer_N_m3)
    end
    qualified=all(p->p.transport_qualified,records) && axis_result.qualified && all(w->w.qualified,current)
    if !qualified && on_rejection!==nothing
        on_rejection((;rejection_reason="emitting-surface transport failed qualification",normal_fields,current,
            panels=[(;p.position_m,p.transport_qualified,p.flux_window_change,p.energy_window_change,
                p.transport_qualification_basis,p.local_qualification_basis,p.gyrokinetic_heat_W_m2,
                momentum_residuals=[w.momentum.residual for w in p.parallel_windows]) for p in records]))
    end
    merge(axis_result,(;radial_area_m2=solid.area_m2,radial_energy_spectrum=data,surface_quadrature=(;common...,panels=records,current_windows=current,
            mean_flux_gradient_m_inv=mean_gradient,normal_electric_field_V_m=normal_fields,background_normal_N_m3),
        total_particle_flux_m2_s=reference_n[:,2],closed_total_energy_flux_W_m2=reference_q[:,2],
        turbulence_bound=band,turbulent_heat_W_m2=turbulent_heat[:,2],turbulent_particle_flux_m2_s=turbulent_particles[:,2],
        qualification_basis="emitting_surface_panel_measurements",
        total_conductive_heat_W_m2=conductive,qualified,
        independent_balance=max(axis_result.independent_balance,maximum(p.independent_balance for p in records))))
end
