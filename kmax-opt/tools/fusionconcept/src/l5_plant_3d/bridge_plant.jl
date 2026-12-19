"""Closed minimum-rotation frames with distributed periodic holonomy."""
function closed_coil_frames(vertices)
    n=size(vertices,2);n>=4 || throw(ArgumentError("at least four coil vertices needed for a sweep"))
    segments=vertices[:,[2:n;1]]-vertices;lengths=vec(sqrt.(sum(abs2,segments;dims=1)))
    all(>(0),lengths) || throw(ArgumentError("zero coil segment"))
    axes=segments./reshape(lengths,1,:);tangents=zeros(3,n)
    for i in 1:n
        v=axes[:,mod1(i-1,n)]+axes[:,i]
        norm(v)>1e-6 || throw(ArgumentError("reversing coil tangent"))
        tangents[:,i]=v/norm(v)
    end
    function transport(normal,a,b)
        v=cross(a,b);c=dot(a,b)
        c>-1+1e-10 || throw(ArgumentError("opposite coil sweep tangents"))
        out=normal+cross(v,normal)+cross(v,cross(v,normal))/(1+c)
        out-=b*dot(out,b);out/norm(out)
    end
    normals=zeros(3,n);t=tangents[:,1];reference=abs(t[3])<0.8 ? [0.,0.,1.] : [0.,1.,0.]
    normals[:,1]=normalize(cross(t,reference))
    for i in 2:n;normals[:,i]=transport(normals[:,i-1],tangents[:,i-1],tangents[:,i]);end
    returned=transport(normals[:,end],tangents[:,end],tangents[:,1])
    twist=atan(dot(tangents[:,1],cross(returned,normals[:,1])),dot(returned,normals[:,1]))
    distance=vcat(0.,cumsum(lengths))[1:n];total=sum(lengths)
    for i in 1:n
        angle=twist*distance[i]/total
        normals[:,i]=cos(angle)*normals[:,i]+sin(angle)*cross(tangents[:,i],normals[:,i])
    end
    binormals=reduce(hcat,[cross(tangents[:,i],normals[:,i]) for i in 1:n])
    (;normals,binormals,tangents,lengths,closure_twist_rad=twist)
end

"""Conforming circular winding and surrounding steel support swept along CurveCoil.

The core is a mapped quadrilateral disk, not an equal-area rectangular
substitute. Its polygonal area and exact circular area are both recorded.
The support annulus connects that disk to a square box or a concentric circular jacket. All sweep
stations are the actual CurveCoil vertices, including the periodic seam.
"""
function swept_winding_mesh(coil;core_cells=4,support_layers=2,support_half_width_m,
    support_half_width_direction=0.,support_profile::Symbol=:square)
    support_profile in (:square,:circular) || throw(ArgumentError("unsupported winding support profile"))
    core_cells>=2 && iseven(core_cells) && support_layers>=1 &&
        isfinite(support_half_width_m) && support_half_width_m>coil.radius_m &&
        isfinite(support_half_width_direction) || throw(ArgumentError("invalid winding section mesh"))
    n=Int(core_cells);r=coil.radius_m;h=Float64(support_half_width_m)
    index(i,j)=i+(n+1)*(j-1);points=Vector{Vector{Float64}}();directions=Vector{Vector{Float64}}()
    for v in range(-1,1;length=n+1),u in range(-1,1;length=n+1)
        push!(points,[r*u*sqrt(1-v^2/2),r*v*sqrt(1-u^2/2)]);push!(directions,zeros(2))
    end
    quads=Vector{Vector{Int}}();parts=Symbol[]
    for j in 1:n,i in 1:n
        push!(quads,[index(i,j),index(i+1,j),index(i+1,j+1),index(i,j+1)]);push!(parts,:winding)
    end
    boundary=vcat([index(i,1) for i in 1:n],[index(n+1,j) for j in 1:n],
        [index(i,n+1) for i in n+1:-1:2],[index(1,j) for j in n+1:-1:2])
    original=copy(boundary)
    for layer in 1:support_layers
        fraction=layer/support_layers;ring=Int[]
        for node in original
            direction=points[node]/norm(points[node])
            divisor=support_profile==:square ? maximum(abs,direction) : 1.
            outer=direction*h/divisor
            push!(points,(1-fraction)*points[node]+fraction*outer)
            push!(directions,fraction*direction/divisor*support_half_width_direction)
            push!(ring,length(points))
        end
        for i in eachindex(boundary)
            j=mod1(i+1,length(boundary))
            # Inner->outer->outer-next->inner-next is counterclockwise.
            push!(quads,[boundary[i],ring[i],ring[j],boundary[j]]);push!(parts,:support)
        end
        boundary=ring
    end
    section=reduce(hcat,points);dsection=reduce(hcat,directions)
    section_cells=reduce(hcat,quads)
    areas=[sum(section[1,q[i]]*section[2,q[mod1(i+1,4)]]-
        section[2,q[i]]*section[1,q[mod1(i+1,4)]] for i in 1:4)/2 for q in quads]
    all(>(0),areas) || error("inverted winding section cell")
    frames=closed_coil_frames(coil.vertices_m);stations=size(coil.vertices_m,2);np=length(points);nc=length(quads)
    coordinates=zeros(3,np*stations);dcoordinates=similar(coordinates)
    for s in 1:stations,i in 1:np
        node=i+np*(s-1)
        coordinates[:,node]=coil.vertices_m[:,s]+frames.normals[:,s]*section[1,i]+frames.binormals[:,s]*section[2,i]
        dcoordinates[:,node]=frames.normals[:,s]*dsection[1,i]+frames.binormals[:,s]*dsection[2,i]
    end
    cells=zeros(Int,8,nc*stations);region=Symbol[];station=Int[];section_cell=Int[]
    for s in 1:stations,c in 1:nc
        next=mod1(s+1,stations);e=c+nc*(s-1)
        cells[:,e]=vcat(section_cells[:,c].+np*(s-1),section_cells[:,c].+np*(next-1))
        push!(region,parts[c]);push!(station,s);push!(section_cell,c)
    end
    mesh=HexMesh(coordinates,cells);quality=element_quality(mesh)
    core_area=sum(areas[i] for i in eachindex(parts) if parts[i]==:winding)
    support_area=sum(areas[i] for i in eachindex(parts) if parts[i]==:support)
    (;mesh,coordinate_direction=dcoordinates,section_m=section,section_cells,section_parts=parts,
        section_cell,station,region,frames,core_area_m2=core_area,support_area_m2=support_area,
        circular_area_m2=π*r^2,core_area_relative_error=abs(core_area/(π*r^2)-1),
        quality,coil,outer_section_nodes=boundary,nodes_per_station=np)
end

"""Consistent J cross B load, preserving the current through every section.

The contravariant current map is divergence-free within each swept HEX8.
The cross-section flux is the declared ampere-turn current. B is the same
finite-core Biot-Savart field used by the mainline. This resolves geometry
and body-force distribution but inherits that field's finite-core model.
Current directions may perturb every source winding independently.
"""
function winding_lorentz_load(sweep,all_coils;current_direction_A=0.,
    source_current_directions_A=zeros(length(all_coils)))
    length(source_current_directions_A)==length(all_coils) && all(isfinite,source_current_directions_A) &&
        isfinite(current_direction_A) || throw(ArgumentError("invalid coil current direction"))
    mesh=sweep.mesh;points=Vector{Vector{Float64}}();entries=NamedTuple[]
    for e in axes(mesh.cells,2)
        sweep.region[e]==:winding || continue
        quadrature=hex_quadrature(mesh.coordinates[:,mesh.cells[:,e]])
        section=sweep.section_m[:,sweep.section_cells[:,sweep.section_cell[e]]]
        for (g,q) in enumerate(quadrature.samples)
            xi,eta,_=HEX_GAUSS[g]
            dshape=[-(1-eta) -(1-xi);(1-eta) -(1+xi);(1+eta) (1+xi);-(1+eta) (1-xi)]./4
            jacobian2=det(section*dshape)
            jacobian2>0 || error("inverted current section")
            vector=jacobian2*q.J[:,3]/(sweep.core_area_m2*q.determinant)
            push!(points,q.point);push!(entries,(;element=e,quadrature=q,current_map=vector))
        end
    end
    positions=reduce(hcat,points)
    fields=FusionConceptStage01.curve_coil_field(positions,all_coils).magnetic_field_T
    differentiated=[FusionConceptStage01.CurveCoil(c.vertices_m;current_A=d,radius_m=c.radius_m)
        for (c,d) in zip(all_coils,source_current_directions_A)]
    dfields=all(iszero,source_current_directions_A) ? zeros(size(fields)) :
        FusionConceptStage01.curve_coil_field(positions,differentiated).magnetic_field_T
    force=zeros(3size(mesh.coordinates,2));direction=zeros(length(force));integral=zeros(3);dIntegral=zeros(3)
    peakJ=0.;peakB=0.
    for (i,entry) in enumerate(entries)
        e=entry.element;q=entry.quadrature;nodes=mesh.cells[:,e]
        J=sweep.coil.current_A*entry.current_map;dJ=current_direction_A*entry.current_map
        body=cross(J,fields[:,i]);dbody=cross(dJ,fields[:,i])+cross(J,dfields[:,i])
        integral+=body*q.determinant;dIntegral+=dbody*q.determinant
        peakJ=max(peakJ,norm(J));peakB=max(peakB,norm(fields[:,i]))
        for a in 1:8,k in 1:3
            force[3nodes[a]-3+k]+=q.N[a]*body[k]*q.determinant
            direction[3nodes[a]-3+k]+=q.N[a]*dbody[k]*q.determinant
        end
    end
    (;force,force_direction=direction,integrated_force_N=integral,integrated_force_direction_N=dIntegral,
        peak_current_density_A_m2=peakJ,peak_field_T=peakB,
        current_integral_A=sweep.coil.current_A,field_model="mainline finite-core Biot-Savart")
end

"""Gradient of the active unsmoothed von Mises Gauss-point stress.

At an exact tie the maximum is nonsmooth; the returned active-branch
derivative must not be interpreted as a unique derivative of every tie.
Coordinate and material tangents use the same B-bar quadrature as K.
"""
function maximum_stress_adjoint(mesh,materials,solution;
    temperature=(x,e)->0.,coordinate_direction=zeros(size(mesh.coordinates)),
    temperature_direction=(x,dx,e)->0.,young_direction=e->0.,poisson_direction=e->0.,
    expansion_direction=e->0.,force_direction=solution.system.force_direction)
    stress=elastic_stress(mesh,materials,solution;temperature)
    i=argmax([q.von_mises_Pa for q in stress.points]);active=stress.points[i]
    e=active.element;local_index=mod1(i,8);nodes=mesh.cells[:,e];dofs=hex_dofs(nodes)
    material=element_material(materials,e)
    q=hex_quadrature(mesh.coordinates[:,nodes],coordinate_direction[:,nodes];bbar=solution.system.bbar).samples[local_index]
    elastic=elasticity_matrix(material;young_direction=young_direction(e),poisson_direction=poisson_direction(e))
    s=active.stress_Pa;vm=active.von_mises_Pa
    vm>0 || throw(DomainError(vm,"von Mises derivative undefined at zero stress"))
    weight=[(2s[1]-s[2]-s[3])/2,(2s[2]-s[1]-s[3])/2,(2s[3]-s[1]-s[2])/2,3s[4],3s[5],3s[6]]./vm
    gradient=zeros(length(solution.displacement_m));gradient[dofs]=q.B'*elastic.D'*weight
    dstrain=q.dB*solution.displacement_m[dofs]
    dstrain[1:3].-=expansion_direction(e)*temperature(q.point,e)+material.expansion_per_K*temperature_direction(q.point,q.dpoint,e)
    explicit=dot(weight,elastic.dD*active.elastic_strain+elastic.D*dstrain)
    adjoint=elasticity_adjoint(solution,gradient;force_direction,explicit_direction=explicit)
    (;derivative=adjoint.derivative,objective_Pa=vm,active_element=e,active_gauss_point=local_index,
        tied_points=count(p->abs(p.von_mises_Pa-vm)<=64eps(vm),stress.points),adjoint=adjoint.adjoint,
        stress_weight=weight,objective_gradient=gradient)
end

"""Winding and box thermal-electromagnetic solve with declared physical anchors.

Each anchor lists restrained Cartesian components or component/displacement
pairs for a support interface mounted to a moving cold frame.
"""
function evaluate_winding_fea(sweep,all_coils,winding_material,support_material;
    assembly_temperature_K,operating_temperature_K,anchor,
    current_direction_A=0.,source_current_directions_A=zeros(length(all_coils)),
    strain_limit=0.004,mainline_design,mainline_build)
    0<operating_temperature_K<=assembly_temperature_K && 0<strain_limit<1 || throw(ArgumentError("invalid cooldown or strain limit"))
    materials=[part==:winding ? winding_material : support_material for part in sweep.region]
    temperature=(x,e)->operating_temperature_K-assembly_temperature_K
    system=assemble_elasticity(sweep.mesh,materials;temperature,coordinate_direction=sweep.coordinate_direction)
    load=winding_lorentz_load(sweep,all_coils;current_direction_A,source_current_directions_A)
    bc=Dict{Int,Float64}()
    for s in axes(sweep.coil.vertices_m,2),i in sweep.outer_section_nodes
        node=i+sweep.nodes_per_station*(s-1);point=sweep.mesh.coordinates[:,node]
        for support in anchor(point,s,i)
            k,u=support isa Pair ? (first(support),last(support)) : (support,0.)
            k in 1:3 || throw(ArgumentError("anchor must list constrained Cartesian components"))
            isfinite(u) || throw(ArgumentError("nonfinite support displacement"))
            bc[3node-3+k]=u
        end
    end
    isempty(bc) && throw(ArgumentError("physical support anchors must be declared"))
    solution=solve_elasticity(system,bc;external_force=load.force)
    stress=elastic_stress(sweep.mesh,materials,solution;temperature)
    winding_points=filter(q->sweep.region[q.element]==:winding,stress.points)
    support_points=filter(q->sweep.region[q.element]==:support,stress.points)
    function strain_tensor(e)
        [e[1] e[4]/2 e[6]/2;e[4]/2 e[2] e[5]/2;e[6]/2 e[5]/2 e[3]]
    end
    elastic_peak=maximum(maximum(abs,eigvals(Symmetric(strain_tensor(q.elastic_strain)))) for q in winding_points)
    total_peak=maximum(maximum(abs,eigvals(Symmetric(strain_tensor(q.strain)))) for q in winding_points)
    axial_peak=0.;transverse_peak=0.
    for e in axes(sweep.mesh.cells,2)
        sweep.region[e]==:winding || continue
        quadrature=hex_quadrature(sweep.mesh.coordinates[:,sweep.mesh.cells[:,e]])
        for (g,geometry) in enumerate(quadrature.samples)
            q=stress.points[8(e-1)+g];tangent=normalize(geometry.J[:,3])
            tensor=strain_tensor(q.elastic_strain);P=Matrix{Float64}(I,3,3)-tangent*tangent'
            axial_peak=max(axial_peak,abs(dot(tangent,tensor*tangent)))
            transverse_peak=max(transverse_peak,maximum(abs,eigvals(Symmetric(P*tensor*P))))
        end
    end
    support_peak=maximum(q.von_mises_Pa for q in support_points)
    comparison=FusionConceptStage01.winding_loads(all_coils,mainline_design,mainline_build)
    magnetic_system=merge(system,(;force=zeros(length(system.force)),force_direction=zeros(length(system.force))))
    magnetic_solution=solve_elasticity(magnetic_system,Dict(dof=>0. for dof in keys(bc));
        external_force=load.force,cached_factor=solution.factor_cache)
    magnetic_stress=elastic_stress(sweep.mesh,materials,magnetic_solution)
    magnetic_support_peak=maximum(q.von_mises_Pa for q in magnetic_stress.points if sweep.region[q.element]==:support)
    net_force=vec(sum(reshape(solution.reaction_N+solution.force,3,:),dims=2))
    force_scale=max(norm(solution.reaction_N),norm(solution.force),floatmin())
    (;sweep,materials,system,load,solution,stress,temperature,magnetic_factorization_count=magnetic_solution.factorization_count,
        support_peak_von_mises_Pa=support_peak,winding_elastic_strain_peak=elastic_peak,
        winding_axial_elastic_strain_peak=axial_peak,winding_transverse_elastic_strain_peak=transverse_peak,
        winding_total_strain_peak=total_peak,strain_margin=strain_limit-elastic_peak,
        support_yield_margin=support_material.yield_Pa/support_peak-1,
        mainline_0d=comparison,magnetic_support_peak_von_mises_Pa=magnetic_support_peak,
        stress_concentration_factor=magnetic_support_peak/comparison.max_stress,
        combined_load_to_0d_ratio=support_peak/comparison.max_stress,
        net_force_relative_defect=norm(net_force)/force_scale,
        strain_basis="largest absolute principal elastic strain relative to local free cooldown",
        omitted_physics=["contact slip and pre-stress","plasticity and creep","orthotropic strand-scale material",
            "transverse-current redistribution beyond the finite-core field model"],
        full_physics_verified_net_gain=false)
end
