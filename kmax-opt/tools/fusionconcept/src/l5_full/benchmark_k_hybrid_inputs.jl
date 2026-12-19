function toroidal_startup_coordinate(design,nphi)
    case=design.mapping.geometry;assembly=design.assembly
    R=case["major_radius_m"]
    default_axis=get(get(case,"toroidal_equilibrium",Dict()),"vacuum_axis_seed_RZ_m",(R,0.))
    seed=get(design,:axis_seed_RZ_m,default_axis)
    candidate=(;assembly,design.mapping,axis_seed_RZ_m=seed)
    field=shared_reactor_field(assembly)
    axis=closed_terminal_axis(candidate,field)
    resolution=cld(nphi,2)
    outer=closed_emitting_flux_surface(candidate,(;field,magnetic_axis=axis),(resolution,resolution);startup_sampling=true)
    nested_flux_coordinate(candidate,field,axis,outer,R)
end

function nested_flux_coordinate(candidate,field,axis,outer,R)
    clearance=magnetic_surface_wall_check(candidate)
    n=size(outer.rings,2)
    # Independent immutable field traces. Preserve radial order for all
    # nesting, flux and displacement checks, including the first rejection.
    inner=Plant.independent_plant_map((.25,.5,.75)) do fraction
        traced_flux_surface_mesh(field,axis,fraction*outer.label,R,clearance,n;startup_sampling=true)
    end
    layers=[inner...,outer]
    for k in 1:length(layers)-1
        all(layers[k].rings) do x
            cut=flux_cut(layers[k+1],hypot(x[1],x[2]),atan(x[2],x[1]),x[3])
            cut.distance<flux_cut_chord(layers[k+1],cut).radius
        end || throw(DomainError(k,"startup field surfaces are not nested"))
    end
    function toroidal_flux(mesh)
        center=mesh.centers[1];ring=view(mesh.rings,:,1)
        sum(eachindex(ring)) do i
            p=ring[i];q=ring[mod1(i+1,n)]
            u,v=p[1]-center[1],p[3]-center[2]
            x,y=q[1]-center[1],q[3]-center[2]
            centroid=((center[1]+p[1]+q[1])/3,0.,(center[2]+p[3]+q[3])/3)
            shared_magnetic_field(field,centroid)[2]*(u*y-v*x)/2
        end
    end
    flux=abs.(toroidal_flux.(layers))
    all(isfinite,flux) && first(flux)>0 && all(>(0),diff(flux)) ||
        throw(DomainError(flux,"nonmonotone startup toroidal flux"))
    labels=[0.;sqrt.(flux./last(flux))]
    function rho(r,z,φ)
        outer_cut=flux_cut(outer,r,φ,z)
        radii=[0.;[flux_cut_chord(layer,flux_cut(layer,r,φ,z)).radius for layer in layers]]
        all(>(0),diff(radii)) || throw(DomainError((r,z,φ),"startup flux interpolation crosses adjacent surfaces"))
        i=clamp(searchsortedlast(radii,outer_cut.distance),1,length(labels)-1)
        w=(outer_cut.distance-radii[i])/(radii[i+1]-radii[i])
        (1-w)*labels[i]+w*labels[i+1]
    end
    # An independent short trace measures the coordinate error of the
    # interpolated surfaces. It is recorded rather than set to zero.
    sample=x->shared_magnetic_field(field,x)
    h=π/(4n)
    drift=maximum((i,j) for i in 1:4:n for j in 1:4:n) do (i,j)
        x=layers[2].rings[i,j];r=hypot(x[1],x[2]);z=x[3];φ=atan(x[2],x[1])
        next=FusionConceptStage01.Physics.vacuum_toroidal_step(sample,(r,z),φ,h).next
        abs(rho(next[1],next[2],φ+h)-rho(r,z,φ))
    end
    function clearance_m(r,z,φ)
        cut=flux_cut(outer,r,φ,z)
        cut.distance-flux_cut_chord(outer,cut).radius
    end
    (;rho,clearance_m,solid=outer.solid,evidence=(;axis_position_m=axis.position,toroidal_flux_Wb=flux,
        normalized_flux_radius=labels,startup_label_m=outer.label,mesh_points_per_angle=n,
        fitted_volume_m3=outer.solid.volume_m3,outer.volume_error,maximum_traced_rho_change=drift))
end

# Keep both physical walls and two exterior stencils. Across a closed
# core the one-cell guard on each side must leave at least two cell centres.
function hybrid_mesh_extent(design)
    case=design.mapping.geometry;assembly=design.assembly
    cyl=case["metric"]=="cylindrical"
    wall=assembly.geometry.solids[assembly.first_wall_boundary]
    box=first(wall.nodes);a=case["radius_m"];R=get(case,"major_radius_m",0.)
    padding=.15a
    rmin=cyl ? 0. : R-a-case["radial_build"]["sol_m"]-padding
    rmax=maximum(hypot(p[1],p[2]) for t in wall.triangles for p in wall_face_vertices(t))+padding
    zmin=box.lo[3]-padding;zmax=box.hi[3]+padding
    minimum_cells=map(w->2ceil(Int,w/a),(rmax-rmin,zmax-zmin))
    (;rmin,rmax,zmin,zmax,minimum_cells)
end

function guarded_hybrid_cells(cells,minimum_cells)
    nr,nz,nφ=cells
    base=closed_burn_grid(0).hybrid_cells
    (nr+max(0,minimum_cells[1]-base[1]),nz+max(0,minimum_cells[2]-base[2]),nφ)
end

"""Physical startup profiles for a declared finite-beta observation window.

Interior D–T densities and temperatures use the supplied axis/edge card.
Exterior cells carry a declared dilute computational atmosphere. The frozen
fluid solver retains its cylindrical outer boundary while the particle wall
is the actual same-case transport surface.
"""
function benchmark_k_hybrid_inputs(design,plasma;cells,duration_s,steps,markers,seed,
    exterior_temperature_eV=20.,exterior_padding_cells=0,fuel=GK.MHD3D.M.DT_FUEL,shell_start=nothing)
    F=FusionConceptStage01;SI=F.Types;H=GK.L5Hybrid;M=H.MHD3D;N=Neutronics
    case=design.mapping.geometry;assembly=design.assembly
    cyl=case["metric"]=="cylindrical"
    wall=assembly.geometry.solids[assembly.first_wall_boundary]
    box=first(wall.nodes)
    a=case["radius_m"];R=get(case,"major_radius_m",0.)
    (;rmin,rmax,zmin,zmax,minimum_cells)=hybrid_mesh_extent(design)
    exterior_padding_cells isa Integer && exterior_padding_cells>=0 && (iszero(exterior_padding_cells) || !cyl) ||
        throw(ArgumentError("exterior mesh extension requires a nonnegative cell count and a closed toroidal annulus"))
    p=exterior_padding_cells
    guarded=!cyl && get(assembly,:closed_target,nothing)!==nothing
    nr,nz,nphi=guarded ? guarded_hybrid_cells(cells,minimum_cells) : cells
    dr=(rmax-rmin)/nr;dz=(zmax-zmin)/nz
    grid=M.CylindricalGrid(nr+2p,nz+2p,nphi;
        rmin=rmin-p*dr,rmax=rmax+p*dr,zmin=zmin-p*dz,zmax=zmax+p*dz,periodic_z=false)
    n_axis=plasma["axis_density_m3"];n_edge=n_axis*plasma["edge_density_fraction"]
    Te_axis=plasma["initial_electron_axis_eV"];Ti_axis=plasma["initial_ion_axis_eV"]
    Te_edge=plasma["initial_electron_edge_eV"];Ti_edge=plasma["initial_ion_edge_eV"]
    isfinite(exterior_temperature_eV) && exterior_temperature_eV>0 || throw(ArgumentError("positive exterior temperature required"))
    n_exterior=.05n_axis;T_exterior_eV=exterior_temperature_eV
    magnetic=!cyl && get(assembly,:closed_target,nothing)!==nothing ? toroidal_startup_coordinate(design,nphi) : nothing
    if shell_start!==nothing
        centers=shell_start.centers
        length(centers)>1 && all(diff(centers).>0) && 0<=first(centers)<last(centers)<=a &&
            length(shell_start.profiles)==3 && all(v->length(v)==length(centers) &&
                all(x->isfinite(x)&&x>0,v),shell_start.profiles) ||
            throw(ArgumentError("invalid radial two-fluid startup samples"))
    end
    if magnetic!==nothing
        all(pair->first(pair)>=last(pair),((n_axis,n_edge),(Ti_axis,Ti_edge),(Te_axis,Te_edge))) &&
            (shell_start===nothing || all(p->all(<=(0),diff(p)),shell_start.profiles)) ||
            throw(ArgumentError("closed startup density and temperatures must be monotone in magnetic flux"))
    end
    function profile(r,z,φ)
        radius=magnetic!==nothing ? magnetic.rho(r,z,φ) : cyl ? r/a : hypot(r-R,z)/a
        inside=cyl ? max(radius,2abs(z)/case["length_m"]) : radius
        # Continue the edge derivative to zero before introducing the atmosphere.
        width=2max(dr,dz)
        distance=magnetic===nothing ? 0. : max(0.,magnetic.clearance_m(r,z,φ))
        u=min(1.,distance/width)
        fraction=if distance>0
            1+2*(radius-1)*(1-u/2)*width/max(width,distance)
        else
            min(1.,radius^2)
        end
        if shell_start===nothing
            n=(1-fraction)*n_axis+fraction*n_edge
            Te=(1-fraction)*Te_axis+fraction*Te_edge
            Ti=(1-fraction)*Ti_axis+fraction*Ti_edge
        else
            x=a*radius
            left=clamp(searchsortedlast(centers,x),1,length(centers)-1)
            ξ=clamp((x-centers[left])/(centers[left+1]-centers[left]),0.,1.)
            n,Ti,Te=map(p->(1-ξ)*p[left]+ξ*p[left+1],shell_start.profiles)
        end
        # A fixed physical collar connects edge values to the atmosphere.
        blend=magnetic===nothing ? clamp((inside-1)/.25,0.,1.) : clamp((distance-width)/width,0.,1.)
        blend=blend^2*(3-2blend)
        ((1-blend)*n+blend*n_exterior,(1-blend)*Te+blend*T_exterior_eV,(1-blend)*Ti+blend*T_exterior_eV)
    end
    initial=M.MHDState(grid)
    M.M.initialize_fluid!(initial,grid,(r,z,φ)->begin
        n,Te,Ti=profile(r,z,φ)
        (fuel.effective_mass_kg*n,(0.,0.,0.),Te*M.M.kelvins_per_eV,Ti*M.M.kelvins_per_eV)
    end;fuel)
    volumes=reactor_source_volumes(assembly)
    source=N.VolumeNeutronSource(assembly.geometry,assembly.source_shells,reshape(volumes,:,1),[F.BENCHMARK_DT_NEUTRON_EV])
    startup_core=magnetic===nothing ? nothing : magnetic.solid
    cohort_source=if startup_core===nothing
        source
    else
        g=assembly.geometry
        fitted=N.TransportGeometry3([g.solids;startup_core],g.regions;world=g.world)
        N.VolumeNeutronSource(fitted,[(outer=length(fitted.solids),inner=0)],reshape([startup_core.volume_m3],1,1),[F.BENCHMARK_DT_NEUTRON_EV])
    end
    particles=reactor_alpha_particles(assembly,cohort_source;count=1.,energy_eV=F.DT_ALPHA_ENERGY_J/SI.SI_ELEMENTARY_CHARGE_C,
        markers,seed,startup_core)
    # Stratify a prompt cohort by the local unperturbed D–T birth rate at each
    # sampled physical source location. This is an initial cohort, with its
    # count scaled to the declared observation time, not a live burn source.
    for i in eachindex(particles.weight)
        x,y,z=H.position(particles,i)
        n,_,Ti=profile(hypot(x,y),z,atan(y,x))
        reaction_rate=fuel.deuterium_fraction*(1-fuel.deuterium_fraction)*n^2*F.dt_bosch_hale_reactivity_m3_s(Ti*M.M.kelvins_per_eV)
        volume=startup_core===nothing ? sum(volumes) : startup_core.volume_m3
        particles.weight[i]=reaction_rate*volume*duration_s/markers
    end
    physics=M.TwoFluidPhysics(M.MHDPhysics(;fuel))
    outer_wall=M.ThermalWall(temperature=T_exterior_eV*M.M.kelvins_per_eV,electron_transfer=0.,ion_transfer=0.)
    startup_flux=magnetic===nothing ? nothing : magnetic.evidence
    parameters=(;grid,initial,physics,wall=outer_wall,drive=M.ZeroDrive(),duration_s,steps,particles,seed,startup_core,startup_flux)
    (;parameters,source,plasma_card=(;axis_density_m3=n_axis,edge_density_m3=n_edge,
        electron_axis_eV=Te_axis,electron_edge_eV=Te_edge,ion_axis_eV=Ti_axis,ion_edge_eV=Ti_edge,
        exterior_density_m3=n_exterior,exterior_temperature_eV=T_exterior_eV),
        startup_flux,
        initial_alpha_count=sum(particles.weight),initial_core_pressure_Pa=n_axis*(Te_axis+Ti_axis)*SI.SI_ELEMENTARY_CHARGE_C,
        limitations=[shell_start===nothing ? "axis/edge startup profiles use the declared reference card on the candidate geometry" :
             "two-fluid pressure-equivalent profiles interpolate the original FP shell moments, without trace-ion or subcell resolution",
            "positive dilute exterior is an explicit startup state; fluid uses the cylindrical outer boundary",
            "insulated computational outer wall and no active heating or live alpha births in this window"])
end

const K_TERMINAL_STATE_SCHEMA="l5_benchmark_k_hybrid_terminal_state_v1"

function write_k_terminal_state(output,assembly,run)
    F=FusionConceptStage01;M=GK.MHD3D.M
    audit=shared_hybrid_balance(run)
    audit.passed && audit.numerical_floor_injection_J==0 || throw(ArgumentError("checkpoint needs an audited Hybrid state"))
    g=run.model.mhd.grid
    N=Neutronics
    data=Dict("schema"=>K_TERMINAL_STATE_SCHEMA,"geometry_sha256"=>assembly.geometry_sha256,
        "coil_identity"=>F.winding_geometry_identity(F.canonical_winding.(assembly.mainline_coils)),
        "alpha_electron_drag"=>String(run.model.collisions.electron_drag),
        "duration_s"=>run.duration_s,"deuterium_number_fraction"=>run.model.mhd.physics.transport.fuel.deuterium_fraction,
        "relative_inventory_defect"=>audit.maximum_error,"numerical_floor_injection_J"=>0.,
        "cells"=>collect(g.cells),"r_bounds_m"=>[first(g.rf),last(g.rf)],"z_bounds_m"=>[first(g.zf),last(g.zf)],
        "state_arrays"=>[collect(vec(a)) for a in M.state_arrays(run.state)],
        "is_equilibrium"=>false,"full_physics_verified_net_gain"=>false)
    N.write_experiment_receipt(output,data)
end

function read_k_terminal_state(path,assembly;expected_fuel=nothing,expected_drag=GK.L5Hybrid.STIX_LOW_SPEED)
    F=FusionConceptStage01;M=GK.MHD3D;N=Neutronics
    data=N.read_experiment_receipt(path,K_TERMINAL_STATE_SCHEMA)
    # The historical K startup used equimolar D/T. Preserve that assumption in
    # replay metadata and never attribute such a file to a different mixture.
    alpha_electron_drag=get(data,"alpha_electron_drag","stix_low_speed_v1")
    alpha_electron_drag==String(GK.L5Hybrid.electron_drag_model(expected_drag)) ||
        throw(ArgumentError("checkpoint alpha drag differs from expected law"))
    recorded=haskey(data,"deuterium_number_fraction")
    fraction=get(data,"deuterium_number_fraction",.5)
    fraction isa Real && !(fraction isa Bool) || throw(ArgumentError("invalid checkpoint fuel mixture"))
    fuel=M.M.FuelSpec(fraction)
    expected_fuel===nothing || expected_fuel==fuel || throw(ArgumentError("checkpoint fuel differs from the requested candidate"))
    data["geometry_sha256"]==assembly.geometry_sha256 &&
        data["coil_identity"]==F.winding_geometry_identity(F.canonical_winding.(assembly.mainline_coils)) ||
        throw(ArgumentError("terminal state belongs to a different geometry or coil excitation"))
    0<=data["relative_inventory_defect"]<1e-6 && iszero(data["numerical_floor_injection_J"]) &&
        data["is_equilibrium"]===data["full_physics_verified_net_gain"]===false ||
        throw(ArgumentError("terminal state has an incompatible Hybrid audit"))
    rmin,rmax=data["r_bounds_m"];zmin,zmax=data["z_bounds_m"]
    grid=M.CylindricalGrid(data["cells"]...;rmin,rmax,zmin,zmax,periodic_z=false)
    state=M.MHDState(grid)
    arrays=M.M.state_arrays(state)
    length(arrays)==length(data["state_arrays"]) || throw(DimensionMismatch("Hybrid state inventory"))
    for (a,v) in zip(arrays,data["state_arrays"])
        length(a)==length(v) && all(isfinite,v) || throw(ArgumentError("Hybrid checkpoint array does not fit the grid"))
        copyto!(vec(a),v)
    end
    M.M.check_state(state,grid)
    C=GK.Coils
    wires=[C.Winding(c.vertices_m,c.current_A,c.radius_m) for c in assembly.mainline_coils]
    audit=(;passed=true,maximum_error=data["relative_inventory_defect"],numerical_floor_injection_J=0.)
    field=hybrid_terminal_field(wires,grid,state,audit)
    (;alpha_electron_drag,model=(;mhd=(;grid,fuel)),state,field,audit,geometry_sha256=data["geometry_sha256"],
        fuel_basis=recorded ? "declared_checkpoint_composition" : "historical_equimolar_K_startup_assumption")
end
