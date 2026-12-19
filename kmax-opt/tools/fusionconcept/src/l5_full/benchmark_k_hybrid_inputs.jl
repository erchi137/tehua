"""Physical startup profiles for a declared finite-beta observation window.

Interior D–T densities and temperatures use the supplied axis/edge card.
Exterior cells carry a declared dilute computational atmosphere. The frozen
fluid solver retains its cylindrical outer boundary while the particle wall
is the actual same-case transport surface.
"""
function benchmark_k_hybrid_inputs(design,plasma;cells,duration_s,steps,markers,seed,
    exterior_temperature_eV=20.,exterior_padding_cells=0,fuel=GK.MHD3D.M.DT_FUEL)
    F=FusionConceptStage01;SI=F.Types;H=GK.L5Hybrid;M=H.MHD3D;N=Neutronics
    case=design.mapping.geometry;assembly=design.assembly
    cyl=case["metric"]=="cylindrical"
    wall=assembly.geometry.solids[assembly.first_wall_boundary]
    box=first(wall.nodes)
    a=case["radius_m"];R=get(case,"major_radius_m",0.)
    padding=.15a
    rmin=cyl ? 0. : R-a-case["radial_build"]["sol_m"]-padding
    rmax=maximum(hypot(p[1],p[2]) for t in wall.triangles for p in wall_face_vertices(t))+padding
    zmin=box.lo[3]-padding;zmax=box.hi[3]+padding
    exterior_padding_cells isa Integer && exterior_padding_cells>=0 && (iszero(exterior_padding_cells) || !cyl) ||
        throw(ArgumentError("exterior mesh extension requires a nonnegative cell count and a closed toroidal annulus"))
    p=exterior_padding_cells
    nr,nz,nphi=cells
    dr=(rmax-rmin)/nr;dz=(zmax-zmin)/nz
    grid=M.CylindricalGrid(nr+2p,nz+2p,nphi;
        rmin=rmin-p*dr,rmax=rmax+p*dr,zmin=zmin-p*dz,zmax=zmax+p*dz,periodic_z=false)
    n_axis=plasma["axis_density_m3"];n_edge=n_axis*plasma["edge_density_fraction"]
    Te_axis=plasma["initial_electron_axis_eV"];Ti_axis=plasma["initial_ion_axis_eV"]
    Te_edge=plasma["initial_electron_edge_eV"];Ti_edge=plasma["initial_ion_edge_eV"]
    isfinite(exterior_temperature_eV) && exterior_temperature_eV>0 || throw(ArgumentError("positive exterior temperature required"))
    n_exterior=.05n_axis;T_exterior_eV=exterior_temperature_eV
    function profile(r,z)
        radius=cyl ? r/a : hypot(r-R,z)/a
        inside=cyl ? max(radius,2abs(z)/case["length_m"]) : radius
        fraction=min(1.,radius^2)
        n=(1-fraction)*n_axis+fraction*n_edge
        Te=(1-fraction)*Te_axis+fraction*Te_edge
        Ti=(1-fraction)*Ti_axis+fraction*Ti_edge
        # A fixed physical collar connects edge values to the atmosphere.
        blend=clamp((inside-1)/.25,0.,1.)
        blend=blend^2*(3-2blend)
        ((1-blend)*n+blend*n_exterior,(1-blend)*Te+blend*T_exterior_eV,(1-blend)*Ti+blend*T_exterior_eV)
    end
    initial=M.MHDState(grid)
    M.M.initialize_fluid!(initial,grid,(r,z,φ)->begin
        n,Te,Ti=profile(r,z)
        (fuel.effective_mass_kg*n,(0.,0.,0.),Te*M.M.kelvins_per_eV,Ti*M.M.kelvins_per_eV)
    end;fuel)
    volumes=reactor_source_volumes(assembly)
    source=N.VolumeNeutronSource(assembly.geometry,assembly.source_shells,reshape(volumes,:,1),[F.BENCHMARK_DT_NEUTRON_EV])
    particles=reactor_alpha_particles(assembly,source;count=1.,energy_eV=F.DT_ALPHA_ENERGY_J/SI.SI_ELEMENTARY_CHARGE_C,markers,seed)
    # Stratify a prompt cohort by the local unperturbed D–T birth rate at each
    # sampled physical source location. This is an initial cohort, with its
    # count scaled to the declared observation time, not a live burn source.
    for i in eachindex(particles.weight)
        x,y,z=H.position(particles,i)
        n,_,Ti=profile(hypot(x,y),z)
        reaction_rate=fuel.deuterium_fraction*(1-fuel.deuterium_fraction)*n^2*F.dt_bosch_hale_reactivity_m3_s(Ti*M.M.kelvins_per_eV)
        particles.weight[i]=reaction_rate*sum(volumes)*duration_s/markers
    end
    physics=M.TwoFluidPhysics(M.MHDPhysics(;fuel))
    outer_wall=M.ThermalWall(temperature=T_exterior_eV*M.M.kelvins_per_eV,electron_transfer=0.,ion_transfer=0.)
    parameters=(;grid,initial,physics,wall=outer_wall,drive=M.ZeroDrive(),duration_s,steps,particles,seed)
    (;parameters,source,plasma_card=(;axis_density_m3=n_axis,edge_density_m3=n_edge,
        electron_axis_eV=Te_axis,electron_edge_eV=Te_edge,ion_axis_eV=Ti_axis,ion_edge_eV=Ti_edge,
        exterior_density_m3=n_exterior,exterior_temperature_eV=T_exterior_eV),
        initial_alpha_count=sum(particles.weight),initial_core_pressure_Pa=n_axis*(Te_axis+Ti_axis)*SI.SI_ELEMENTARY_CHARGE_C,
        limitations=["axis/edge startup profiles use the declared reference card on the candidate geometry",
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
        "duration_s"=>run.duration_s,"relative_inventory_defect"=>audit.maximum_error,"numerical_floor_injection_J"=>0.,
        "cells"=>collect(g.cells),"r_bounds_m"=>[first(g.rf),last(g.rf)],"z_bounds_m"=>[first(g.zf),last(g.zf)],
        "state_arrays"=>[collect(vec(a)) for a in M.state_arrays(run.state)],
        "is_equilibrium"=>false,"full_physics_verified_net_gain"=>false)
    N.write_experiment_receipt(output,data)
end

function read_k_terminal_state(path,assembly)
    F=FusionConceptStage01;M=GK.MHD3D;N=Neutronics
    data=N.read_experiment_receipt(path,K_TERMINAL_STATE_SCHEMA)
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
    (;model=(;mhd=(;grid)),state,field,audit,geometry_sha256=data["geometry_sha256"])
end
