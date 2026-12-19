function normal_flux_scale(surface,position,normal)
    x,y,z=position; r=hypot(x,y); er=(x/r,y/r,0.)
    launch=flux_cut(surface,r,atan(y,x),z)
    radius=flux_cut_chord(surface,launch).radius
    projection=cos(launch.θ)*dot(normal,er)+sin(launch.θ)*normal[3]
    projection>0 || throw(DomainError(projection,"invalid orientation of radial fit"))
    # The last radial interpolation interval is linear in sqrt(ψ).
    h=cbrt(eps(Float64))*radius
    φ0=atan(y,x)
    slope=(surface.rho(r+h*cos(launch.θ),z+h*sin(launch.θ),φ0)-
           surface.rho(r-h*cos(launch.θ),z-h*sin(launch.θ),φ0))/(2h)
    slope>0 || throw(DomainError(slope,"nonmonotone nested flux coordinate"))
    projection/(2slope)
end

"""Sample the terminal Hybrid Maxwellian and its signed radial slopes.

The two-fluid state evolves one ion fluid. Its fuel composition determines
the density and temperature conversion and the split into D and T.
"""
function benchmark_k_kinetic_species(run,position;direction=nothing,closed_region=nothing)
    F=FusionConceptStage01;SI=F.Types;M=GK.MHD3D.M
    model=run.model.mhd;g=model.grid;s=run.state
    fuel=hasproperty(model,:physics) ? model.physics.transport.fuel : model.fuel
    r=hypot(position[1],position[2]);z=position[3]
    i=clamp(argmin(abs.(g.r.-r)),2,length(g.r)-1)
    j=argmin(abs.(g.z.-z));k=mod1(1+floor(Int,mod2pi(atan(position[2],position[1]))/g.dφ),g.cells[3])
    function plasma_cell(radial,axial=j,toroidal=k)
        primitive=M.primitive_at(s,g,radial,axial,toroidal)
        (primitive.ρ/fuel.effective_mass_kg,M.k_B*M.temperature(primitive.ρ,primitive.ei,fuel),
            M.k_B*M.temperature(primitive.ρ,primitive.ee,fuel))
    end
    if closed_region!==nothing
        # The atmospheric collar is a computational boundary condition for
        # Hybrid. It is not a core Maxwellian from which to infer GK drives.
        # Recover one-sided gradients from the evolved interior cell centres.
        x,y,_=position
        er=(x/r,y/r,0.);eφ=(-y/r,x/r,0.)
        normal=direction===nothing ? er : direction
        regions=closed_region isa Tuple ? closed_region : (closed_region,)
        azimuth_offset=mod2pi(atan(y,x))/g.dφ-k+.5
        # Use a straight radial coordinate on each transported cross section.
        # Opposite sides of the axis can be in the same guarded stencil.
        # Cartesian linear regression there cancels the radial derivative.
        surface=hasproperty(first(regions),:rings) ? first(regions) : nothing
        if surface!==nothing
            scale=normal_flux_scale(surface,position,normal)
        end
        rows=NTuple{4,Float64}[]
        values=NTuple{3,Float64}[]
        # Expand only on a deficient local stencil, never into the collar.
        stencils=surface===nothing ? ((2.5,1),(3.5,1),(4.5,2),(4.5,3)) : ((Inf,g.cells[3]÷2),)
        for (reach,span) in stencils
            empty!(rows);empty!(values)
            for di in eachindex(g.r),dj in eachindex(g.z)
                ξ=(g.r[di]-r)/g.dr;η=(g.z[dj]-z)/g.dz
                max(abs(ξ),abs(η))<=reach || continue
                for offset in -span:min(span,g.cells[3]-span-1)
                    kφ=mod1(k+offset,g.cells[3]);φ=(kφ-.5)*g.dφ
                    point=(g.r[di]*cos(φ),g.r[di]*sin(φ),g.z[dj])
                    # Keep the entire one-cell guard stencil on the plasma side.
                    all(regions) do region
                        all(((0,0),(1,0),(-1,0),(0,1),(0,-1))) do (a,b)
                            R=g.r[di]+a*g.dr
                            Z=point[3]+b*g.dz
                            if hasproperty(region,:rings)
                                cut=flux_cut(region,R,φ,Z)
                                cut.distance<flux_cut_chord(region,cut).radius
                            else
                                Neutronics.contains_point(region,(R*cos(φ),R*sin(φ),Z))
                            end
                        end
                    end || continue
                    cell=plasma_cell(di,dj,kφ)
                    all(v->isfinite(v)&&v>0,cell) || throw(DomainError(point,"invalid interior Hybrid Maxwellian"))
                    ζ=offset-azimuth_offset
                    weight=inv(sqrt(1+ξ^2+η^2+ζ^2))
                    if surface===nothing
                        push!(rows,weight.*(1.,ξ,η,ζ))
                    else
                        local_cut=flux_cut(surface,g.r[di],φ,g.z[dj])
                        fraction=surface.rho(g.r[di],g.z[dj],φ)
                        # Estimate the flux-function part from the complete
                        # guarded surface. The regular m=1 pair separates axis
                        # displacement from the common radial pressure slope.
                        sn,cs=sincos(local_cut.θ)
                        weight=sqrt(g.volume[di])
                        push!(rows,weight.*(1.,fraction^2-1,fraction*cs,fraction*sn))
                    end
                    push!(values,weight.*log.(cell))
                end
            end
            length(rows)>=4 && rank(stack(rows;dims=1))==4 && break
        end
        length(rows)>=4 || throw(DomainError(position,"closed kinetic gradient is unresolved on the interior Hybrid grid"))
        basis=stack(rows;dims=1)
        rank(basis)==4 || throw(DomainError(position,"closed kinetic gradient lacks independent interior Hybrid samples"))
        coefficients=basis\stack(values;dims=1)
        local_state=exp.(view(coefficients,1,:))
        dn,dTi,dTe=surface===nothing ?
            transpose(coefficients[2:4,:])*[dot(normal,er)/g.dr,normal[3]/g.dz,dot(normal,eφ)/(r*g.dφ)] :
            coefficients[2,:]./scale
    else
        local_state=plasma_cell(i)
        left=plasma_cell(i-1);right=plasma_cell(i+1)
        all(x->isfinite(x)&&x>0,(local_state...,left...,right...)) ||
            throw(DomainError(position,"kinetic profile needs positive terminal Hybrid cells"))
        dn,dTi,dTe=(log.(right).-log.(left))./(g.r[i+1]-g.r[i-1])
    end
    if direction!==nothing && closed_region===nothing
        1<j<length(g.z) && g.r[i-1]<=r<=g.r[i+1] || throw(DomainError(position,"surface gradients need adjacent physical Hybrid cells"))
        x,y,_=position
        er=(x/r,y/r,0.);eφ=(-y/r,x/r,0.)
        axial=(log.(plasma_cell(i,j+1)).-log.(plasma_cell(i,j-1)))./(g.z[j+1]-g.z[j-1])
        azimuth=(log.(plasma_cell(i,j,mod1(k+1,g.cells[3]))).-log.(plasma_cell(i,j,mod1(k-1,g.cells[3]))))./(2r*g.dφ)
        dn,dTi,dTe=dot(direction,er).*(dn,dTi,dTe).+direction[3].*axial.+dot(direction,eφ).*azimuth
    end
    density,Ti,Te=local_state
    mD,mT=Edge.masses[1:2];me=SI.SI_ELECTRON_MASS_KG
    fD=fuel.deuterium_fraction
    nuD=F.Physics.thermal_ion_pitch_frequency(Ti/SI.SI_BOLTZMANN_J_K,density,mD,1)
    nuT=F.Physics.thermal_ion_pitch_frequency(Ti/SI.SI_BOLTZMANN_J_K,density,mT,1)
    nue=nuD*sqrt(2mD/me)*(Ti/Te)^1.5
    [GK.NeoclassicalSpecies(mD,1,fD*density,Ti,dn,dTi,nuD),GK.NeoclassicalSpecies(mT,1,(1-fD)*density,Ti,dn,dTi,nuT),
        GK.NeoclassicalSpecies(me,-1,density,Te,dn,dTe,nue)]
end

function kinetic_trace_seam(tube)
    rotation=tube.seam_rotation_rad
    position_error=GK.seam_distance(tube.position_m[:,1],tube.position_m[:,end],rotation)
    B_error=abs(tube.strength_T[1]-tube.strength_T[end])/tube.strength_T[1]
    seam=GK.metric_seam(tube.contravariant_metric[:,1],tube.contravariant_metric[:,end])
    spacing=tube.arc_m[2]-tube.arc_m[1]
    (;seam_rotation_rad=rotation,position_error_m=position_error,spacing_m=spacing,field_relative_error=B_error,
        seam...,passed=position_error<=spacing && B_error<=.02 && seam.metric_relative_error<=.02)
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

# Compare full vectors in cylindrical frames, including off-midplane probes.
# Stellarator reflection reverses field-line orientation. Two such reflections
# compose to a rotation. A single reflection cannot wrap a streaming chain.
function terminal_field_period(field)
    field.native isa ConservativeMagneticField || return (;nfp=1,error=0.,reflection_error=Inf)
    g=field.native.grid
    n=g.cells[3]
    function sample(r,z,φ)
        s,c=sincos(φ)
        x,y,b=shared_magnetic_field(field,(r*c,r*s,z))
        [x*c+y*s,y*c-x*s,b]
    end
    rings=[(r,z) for r in g.r[3:max(1,length(g.r)÷5):end-2],
        z in g.z[3:max(1,length(g.z)÷5):end-2]]
    values=[sample(r,z,2π*(j+.25)/n) for (r,z) in vec(rings),j in 0:n-1]
    relative(a,b)=norm(a-b)/norm(a)
    reflection=maximum(CartesianIndices(values)) do I
        i,j=Tuple(I);r,z=rings[i]
        b=sample(r,-z,-2π*(j-.75)/n)
        relative(values[I],[-b[1],b[2],b[3]])
    end
    for period in n:-1:1
        n%period==0 || continue
        err=maximum(relative(values[i,j],values[i,mod1(j+n÷period,n)]) for i in axes(values,1),j in 1:n)
        err<=sqrt(eps(Float64)) && return (;nfp=period,error=err,reflection_error=reflection)
    end
    throw(ArgumentError("unresolved terminal field symmetry"))
end

"""Locate both ends on the same toroidal section and test the transported metric on two arc grids."""
function multi_turn_kinetic_trace(field,wall,axis;maximum_turns,half_steps=128,radial_direction=(1.,0.,0.),limiter_envelopes=(),symmetry=terminal_field_period(field))
    N=Neutronics
    maximum_turns>=1 && half_steps>=8 && isfinite(axis.length_m) && axis.length_m>0 || throw(ArgumentError("invalid periodic return sampling"))
    seed=collect(axis.position);radial=collect(radial_direction)
    initial=GK.trace_seed(field.native,seed,radial)
    backward=forward=initial
    rate(s)=GK.line_rate(field.native,s)
    h=axis.length_m/(2half_steps)
    field0=first(GK.field_sample(field.native,seed))
    direction=sign(seed[1]*field0[2]-seed[2]*field0[1])
    attempts=Dict{String,Any}[]
    failed(reason;material_contact=nothing)=(;tube=nothing,attempts,reason,material_contact)
    iszero(direction) && return failed("no toroidal crossing at the launch section")
    angle(a,b)=atan(a[1]*b[2]-a[2]*b[1],a[1]*b[1]+a[2]*b[2])
    function advance(a,b,ds)
        left=GK.arc_step(rate,a,-ds);right=GK.arc_step(rate,b,ds)
        φb=direction*angle(view(left,:,1),view(a,:,1))
        φf=direction*angle(view(b,:,1),view(right,:,1))
        (;left,right,angle=φb+φf,monotone=0<φb<π/2 && 0<φf<π/2)
    end
    function contact(a,b)
        delta=b.-a
        for bay in limiter_envelopes
            N.ray_box(bay,a,delta,1.) && return (;kind=:limiter,target_bay=bay.name,
                reason="field line intersects limiter bay "*bay.name)
        end
        N.contains_point(wall,b) && isempty(N.ray_intersections(wall,a,delta;max_distance=norm(delta))) && return nothing
        (;kind=:material_wall,target_bay=nothing,reason="field line intersects the first wall")
    end
    phase=half_arc=0.
    nfp=symmetry.nfp
    previous_distance=0.
    for section in 1:maximum_turns*nfp
        turns=cld(section,nfp)
        target=2π*section/nfp
        rotation=direction*2π*mod(section,nfp)/nfp
        while phase<target
            half_arc<maximum_turns*axis.length_m || return failed("no section return within the traced arc budget")
            ds=h
            next=advance(backward,forward,ds)
            next.monotone || return failed("the traced field does not cross successive toroidal sections monotonically")
            if phase+next.angle>=target
                lo=0.;hi=h
                for _ in 1:32
                    mid=(lo+hi)/2
                    trial=advance(backward,forward,mid)
                    if phase+trial.angle<target
                        lo=mid
                    else
                        hi=mid;next=trial
                    end
                end
                ds=hi
            end
            for (p,q,sense) in ((backward,next.left,-1),(forward,next.right,1))
                hit=contact(view(p,:,1),view(q,:,1))
                hit===nothing || return failed(hit.reason;material_contact=(;hit.kind,hit.target_bay,sense,
                    arc_bracket_m=(half_arc,half_arc+ds),maximum_step_m=h,segment_m=(copy(p[:,1]),copy(q[:,1]))))
            end
            backward,forward=next.left,next.right
            phase+=next.angle;half_arc+=ds
        end
        a=GK.geometry_row(field.native,backward);b=GK.geometry_row(field.native,forward)
        position_error=GK.seam_distance(backward[:,1],forward[:,1],rotation)
        field_error=abs(a[1]-b[1])/a[1]
        metric=GK.metric_seam(a[7:9],b[7:9])
        metric_error=metric.metric_relative_error
        steps=32cld(section*half_steps,32nfp)
        spacing=half_arc/steps
        attempt=Dict{String,Any}("turns"=>turns,"position_error_m"=>position_error,"field_relative_error"=>field_error,
            "metric_relative_error"=>metric_error,"spacing_m"=>spacing,"half_arc_m"=>half_arc,"section_phase_error_rad"=>abs(phase-target))
        attempt["field_periods"]=nfp
        attempt["section_index"]=section
        attempt["field_symmetry_error"]=symmetry.error
        attempt["stellarator_reflection_error"]=symmetry.reflection_error
        attempt["seam_rotation_rad"]=rotation
        attempt["twist"]=metric.twist
        attempt["raw_metric_relative_error"]=metric.raw_metric_relative_error
        attempt["endpoints_m"]=[copy(backward[:,1]),copy(forward[:,1])]
        attempt["strength_T"]=[a[1],b[1]]
        attempt["contravariant_metric"]=[a[7:9],b[7:9]]
        attempt["toroidal_direction"]=direction
        push!(attempts,attempt)
        # A coarse arc step may span most of the minor radius. Only accept
        # a local minimum of the section return distance. The launch itself
        # is the preceding section for k=1. Look ahead on temporary states,
        # without skipping any contact checks on the real trace.
        distance=hypot(hypot(backward[1,1],backward[2,1])-hypot(forward[1,1],forward[2,1]),
            backward[3,1]-forward[3,1])
        descending=distance<=previous_distance
        previous_distance=distance
        attempt["section_distance_m"]=distance
        position_error<=spacing || continue
        if distance>axis.length_m*eps(Float64)^(2/3)
            descending || continue
            if section<maximum_turns*nfp
                la,lb=backward,forward
                remaining=2π/nfp
                while remaining>1e-9
                    next_step=advance(la,lb,h)
                    next_step.monotone || return failed("nonmonotone next section")
                    if next_step.angle>remaining
                        next_step=advance(la,lb,h*remaining/next_step.angle)
                    end
                    la,lb=next_step.left,next_step.right
                    remaining-=next_step.angle
                end
                next_distance=hypot(hypot(la[1,1],la[2,1])-hypot(lb[1,1],lb[2,1]),la[3,1]-lb[3,1])
                attempt["next_section_distance_m"]=next_distance
                distance<=next_distance || continue
            end
        end
        # The launch is a physical observation station, not a prescribed
        # location for the periodic cut. Translate both ends together along
        # the same field line; keep s=0 on both strided kinetic grids.
        candidates=Tuple{Float64,Int,Float64}[]
        if field_error<=.02 && metric_error<=.02
            push!(candidates,(position_error,0,half_arc))
        end
        for sense in (-1,1)
            l,r=backward,forward
            for shift in 16:16:min(half_steps,steps-16)
                for _ in 1:16
                    l=GK.arc_step(rate,l,sense*spacing)
                    r=GK.arc_step(rate,r,sense*spacing)
                end
                # Correct the change of toroidal speed along the shifted arc.
                offset=-sense*shift
                dl=1+offset/steps;dr=1-offset/steps
                correction=0.
                left,right=l,r
                for _ in 1:5
                    gap=rem2pi(angle(left[:,1],right[:,1])-rotation,RoundNearest)
                    abs(gap)<1e-10 && break
                    angular(q)=(q[1,1]*rate(q)[2,1]-q[2,1]*rate(q)[1,1])/(q[1,1]^2+q[2,1]^2)
                    correction-=gap/(dl*angular(left)+dr*angular(right))
                    abs(correction)<=spacing || break
                    left=GK.arc_step(rate,l,-dl*correction)
                    right=GK.arc_step(rate,r,dr*correction)
                end
                abs(correction)<=spacing || continue
                δ=GK.seam_distance(left[:,1],right[:,1],rotation)
                δ<=(half_arc+correction)/(2steps) || continue
                u=GK.geometry_row(field.native,left);v=GK.geometry_row(field.native,right)
                abs(u[1]-v[1])<=.02u[1] && GK.metric_seam(u[7:9],v[7:9]).metric_relative_error<=.02 || continue
                push!(candidates,(δ,offset,half_arc+correction))
            end
        end
        for (_,offset,length_half) in sort!(candidates)
            # Reintegrate independently, including all extra wall segments.
            coarse=GK.trace_flux_tube(field.native,seed,radial;half_length_m=length_half,points=2steps+1,anchor_offset=offset)
            for _ in 1:4
                phase_gap=rem2pi(angle(coarse.position_m[:,1],coarse.position_m[:,end])-rotation,RoundNearest)
                abs(phase_gap)<1e-9 && break
                length_half-=phase_gap*axis.length_m/(4π*direction)
                coarse=GK.trace_flux_tube(field.native,seed,radial;half_length_m=length_half,points=2steps+1,anchor_offset=offset)
            end
            phase_error=abs(rem2pi(angle(coarse.position_m[:,1],coarse.position_m[:,end])-rotation,RoundNearest))
            phase_error<1e-7 || continue
            coarse=GK.FluxTubeGeometry((getfield(coarse,i) for i in 1:11)...,rotation)
            coarse_seam=kinetic_trace_seam(coarse)
            coarse_seam.passed || continue
            c=eachcol(coarse.position_m)
            all(i->contact(c[i-1],c[i])===nothing,2:length(c)) || continue
            tube=GK.trace_flux_tube(field.native,seed,radial;half_length_m=length_half,points=4steps+1,anchor_offset=2offset)
            tube=GK.FluxTubeGeometry((getfield(tube,i) for i in 1:11)...,rotation)
            seam=kinetic_trace_seam(tube)
            fine=eachcol(tube.position_m)
            inside=all(i->contact(fine[i-1],fine[i])===nothing,2:length(fine))
            samples(t)=Dict{String,Any}("endpoints_m"=>[t.position_m[:,1],t.position_m[:,end]],
                "strength_T"=>[first(t.strength_T),last(t.strength_T)],
                "contravariant_metric"=>[t.contravariant_metric[:,1],t.contravariant_metric[:,end]])
            checked=merge(attempt,samples(coarse),Dict(string(k)=>v for (k,v) in pairs(coarse_seam)))
            checked["half_arc_m"]=length_half
            checked["coarse_anchor_offset"]=offset
            checked["section_phase_error_rad"]=phase_error
            checked["independent_fine_seam"]=Dict(string(k)=>v for (k,v) in pairs(seam))
            checked["fine_samples"]=samples(tube)
            checked["fine_trace_inside_wall"]=inside
            # The provisional section and its first coarse/fine replay
            # describe one attempted return. Keep its search evidence
            # without counting the same cut twice.
            if last(attempts)===attempt
                checked["section_search"]=attempt
                attempts[end]=checked
            else
                push!(attempts,checked)
            end
            seam.passed && inside && return (;tube,attempts,reason="")
        end
    end
    failed("no measured return satisfied both coarse and fine position, field and metric seams")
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
    magnetic_axis=nothing
    if case["metric"]=="cylindrical"
        seed=(control.open_seed_fraction*radius,0.,0.)
        half_length=if hasproperty(control,:declared_open_half_length_m)
            evidence["open_trace_basis"]="declared local axial window on the solved terminal field"
            control.declared_open_half_length_m
        else
            connection=only(shared_wall_connections(assembly,[seed];field,arc_limit_m=2case["length_m"],
                maximum_step_m=control.connection_step_m,trace_end_apertures=true))
            branches=(connection.forward,connection.backward)
            all(b->b.status==:end_aperture,branches) ||
                throw(ArgumentError("terminal Hybrid field did not connect to both physical axial apertures"))
            lengths=map(b->b.arc_m,branches)
            connection_length_m=sum(lengths)/2
            evidence["axial_aperture_distances_m"]=collect(lengths)
            .95minimum(lengths)
        end
        tube=GK.trace_flux_tube(field.native,seed,radial;half_length_m=half_length,points=control.open_trace_points)
        parallel_boundary=:open
        reference_radius=radius
    elseif case["metric"]=="toroidal"
        started=time_ns()
        state=merge(hybrid,(;field=conservative_terminal_field(merge(hybrid,(;field)))))
        field=state.field
        axis=closed_terminal_axis(design,field)
        magnetic_axis=axis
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
        evidence["axis_mesh_discrepancy_m"]=axis.mesh_discrepancy_m
        parallel_boundary=:closed
        reference_radius=case["major_radius_m"]
    else
        throw(ArgumentError("unsupported physical topology for the terminal kinetic inputs"))
    end
    all(p->Neutronics.contains_point(wall,p),eachcol(tube.position_m)) ||
        throw(ArgumentError("kinetic trace leaves the physical first wall"))
    resolved_surface=get(control,:surface_angular_cells,nothing)!==nothing
    closed_region=resolved_surface ? something(get(hybrid,:startup_core,nothing),
        assembly.geometry.solids[assembly.plasma_boundary]) : nothing
    species=benchmark_k_kinetic_species(hybrid,seed;closed_region)
    reference=first(species)
    B=tube.strength_T[(length(tube.arc_m)+1)÷2]
    Ω=FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C*B/reference.mass_kg
    duration_s=hasproperty(control,:physical_duration_s) ? control.physical_duration_s : control.normalized_duration/Ω
    settling=get(control,:surface_angular_cells,nothing)===nothing ? 0. : get(control,:settling_duration_s,duration_s/2)
    imex_phase_limit=get(control,:imex_clock,false) ? control.normalized_maximum_step : nothing
    settings=(;seed_position=seed,radial_direction=radial,reference_radius_m=reference_radius,imex_phase_limit,
        physical_species=species,reference_mass_kg=reference.mass_kg,reference_temperature_J=reference.temperature_J,
        reference_density_m3=reference.density_m3,parallel_boundary,half_length_m=last(tube.arc_m),
        trace_points=length(tube.arc_m),measured_tube=tube,
        duration_s,settling_duration_s=settling,
        maximum_step_s=hasproperty(control,:physical_maximum_step_s) ? control.physical_maximum_step_s :
            imex_phase_limit===nothing ? control.normalized_maximum_step/Ω : duration_s/8)
    merge!(evidence,Dict("field_scope"=>field.scope,"sample_position_m"=>collect(seed),
        "parallel_boundary"=>string(parallel_boundary),"trace_points"=>settings.trace_points,
        "sample_species_density_m3"=>[p.density_m3 for p in species],
        "sample_species_temperature_J"=>[p.temperature_J for p in species]))
    (;settings,field,connection_length_m,evidence,magnetic_axis)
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
