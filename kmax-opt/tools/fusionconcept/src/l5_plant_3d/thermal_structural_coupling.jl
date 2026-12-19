"""Index the very same physical cells used for transport heat and thermal FV.

Outside positions return zero, allowing unrelated coil heat to remain in
separate meshes. At an interior face the cell on its positive side owns the
point; the outermost positive face belongs to the last cell. A full-coverage
heat transfer explicitly rejects omitted energy instead of redistributing it.
"""
function thermal_cell_index(grid::ThermalGrid,point)
    length(point)==3 && all(isfinite,point) || throw(ArgumentError("invalid heat deposition point"))
    x,y,z=grid.edges_m
    px,py,pz=point
    first(x)<=px<=last(x) && first(y)<=py<=last(y) && first(z)<=pz<=last(z) || return 0
    ix=min(searchsortedlast(x,px),length(x)-1)
    iy=min(searchsortedlast(y,py),length(y)-1)
    iz=min(searchsortedlast(z,pz),length(z)-1)
    grid.cell_index[ix,iy,iz]
end

thermal_cell_index(grid::PartitionedThermalGrid{ThermalGrid},point)=thermal_cell_index(grid.shared_grid,point)

function thermal_cell_index(grid::PartitionedThermalGrid{Nothing},point)
    for (i,part) in pairs(grid.parts)
        cell=thermal_cell_index(part,point)
        cell>0 && return grid.cell_offsets[i]+cell
    end
    0
end

"""Convert raw MC energy tallies to cell powers without renormalization.

The independently supplied burn rate is the neutron source normalization.
The returned statistical errors are marginal cell errors, not independent
errors: summed or thermal-response errors require history-level projections.
This transfer does not make the transport's missing physics disappear.
"""
function transport_heat_source(transport,grid,source_rate_s;require_full_coverage=true,cell_map=nothing)
    isfinite(source_rate_s) && source_rate_s>0 || throw(ArgumentError("positive physical neutron rate required"))
    hasproperty(transport,:spatial_heat_conditioned) && !transport.spatial_heat_conditioned &&
        throw(ArgumentError("region-only conditioned heat cannot supply a spatial thermal solve"))
    n=length(grid.volumes_m3);energy=zeros(n);error=zeros(n)
    assigned=Set{Int}()
    for (source_cell,value) in transport.voxel_heat_eV_per_source
        cell=cell_map===nothing ? source_cell : get(cell_map,source_cell,0)
        cell==0 && cell_map!==nothing && continue
        1<=cell<=n && isfinite(value) || throw(ArgumentError("transport heat cell outside the thermal grid"))
        cell in assigned && throw(ArgumentError("rebinning correlated MC voxels needs joint covariance, not independent marginal errors"))
        push!(assigned,cell)
        energy[cell]=value;error[cell]=transport.voxel_heat_standard_error_eV[source_cell]
    end
    i=findfirst(==(:neutron_heat_eV),transport.global_observables)
    j=findfirst(==(:photon_heat_eV),transport.global_observables)
    i!==nothing && j!==nothing || throw(ArgumentError("transport heat observations absent"))
    total=transport.mean[i]+transport.mean[j];mapped=sum(energy)
    defect=abs(mapped-total)/max(abs(total),sum(abs,energy),floatmin(Float64))
    require_full_coverage && defect>1e-12 && throw(ArgumentError("heat voxel grid omits transport deposition"))
    conversion=source_rate_s*FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
    (;heat_W=energy*conversion,heat_density_W_m3=energy.*conversion./grid.volumes_m3,
        cell_standard_error_W=error*conversion,total_transport_heat_W=total*conversion,
        mapped_heat_W=mapped*conversion,coverage_relative_defect=defect,
        source_rate_s,transport_histories=transport.histories,transport_seed=transport.seed,
        transport_limitations=copy(transport.limitations),
        statistically_conditioned=hasproperty(transport,:spatial_heat_conditioned) && transport.spatial_heat_conditioned,
        statistical_errors_are_correlated=true,whole_gamma1_validated=transport.whole_gamma1_validated)
end

"""Integrate actual boundary heat-flux samples on their stated cell faces."""
function surface_heat_source(grid,face_fluxes)
    allunique(first.(face_fluxes)) || throw(ArgumentError("duplicate surface heat face"))
    heat=zeros(length(grid.volumes_m3))
    for (index,flux_W_m2) in face_fluxes
        1<=index<=length(grid.boundary) && isfinite(flux_W_m2) || throw(ArgumentError("invalid surface heat flux"))
        face=grid.boundary[index];value=face.area_m2*flux_W_m2
        heat[face.cell]+=value
    end
    (;heat_W=heat,total_power_W=sum(heat))
end

"""Map resolved fluid/wall Joule and viscous work at physical channel points.

Resistive work is split by the two actual half-cell resistances, including
conducting walls; viscous work belongs to fluid cells. The channel's section
centres are collocated onto the thermal cells with exact integrated power.
This conservative transfer still needs spatial refinement when the meshes
have different resolutions. Missing material coverage is an error.
"""
function channel_dissipation_source(grid,channels)
    n=length(grid.volumes_m3);joule=zeros(n);viscous=zeros(n)
    hydraulic=0.
    for channel in channels
        hydraulic+=channel.hydraulic_power_W
        for segment in channel.segments
            x=segment.x_edges_m;y=segment.y_edges_m;r=segment.result
            for I in CartesianIndices(r.joule_heat_W_m)
                j=r.joule_heat_W_m[I]*segment.length_m;v=r.viscous_heat_W_m[I]*segment.length_m
                j==v==0 && continue
                p=segment.middle_m+((x[I[1]]+x[I[1]+1])/2)*segment.normal+
                    ((y[I[2]]+y[I[2]+1])/2)*segment.binormal
                cell=thermal_cell_index(grid,p)
                cell>0 || throw(DomainError(p,"hydraulic dissipation lies outside the thermal material mesh"))
                joule[cell]+=j;viscous[cell]+=v
            end
        end
    end
    heat=joule+viscous
    defect=abs(sum(heat)-hydraulic)/max(abs(hydraulic),floatmin(Float64))
    defect<1e-12 || throw(DomainError((;hydraulic_W=hydraulic,mapped_W=sum(heat),relative_defect=defect),
        "mapped hydraulic heat and pump work disagree"))
    (;heat_W=heat,joule_heat_W=joule,viscous_heat_W=viscous,hydraulic_power_W=hydraulic,
        power_relative_defect=defect,transfer="conservative section-centre collocation; refinement required")
end

"""Conforming solid HEX8 subset of an actual 3D thermal mesh.

Coolant cells become holes, rather than elastic material. The map from each
solid element to its originating thermal cell is exact. Curved boundaries
represented on this Cartesian grid need a documented staircase convergence
study. Exposed faces retain their adjacent thermal cell, including coolant.
"""
function solid_thermal_mesh(grid::ThermalGrid,solid_cells)
    supplied=Bool.(solid_cells)
    active=size(supplied)==grid.shape ? vec(supplied)[grid.cartesian_cells] : vec(supplied)
    length(active)==length(grid.volumes_m3) && any(active) ||
        throw(ArgumentError("invalid solid thermal mask"))
    # Fragments carry local thermal DOFs, never overlapping HEX8 solids.
    cells=[c for c in findall(active) if grid.cell_index[grid.cartesian_cells[c]]==c]
    cartesian=CartesianIndices(grid.shape)
    node_cartesian=CartesianIndices(map(length,grid.edges_m));node_index=LinearIndices(node_cartesian)
    nodes=Matrix{Int}(undef,8,length(cells));used=falses(length(node_cartesian))
    for (element,cell) in enumerate(cells)
        i,j,k=Tuple(cartesian[grid.cartesian_cells[cell]])
        corners=(node_index[i,j,k],node_index[i+1,j,k],node_index[i+1,j+1,k],node_index[i,j+1,k],
            node_index[i,j,k+1],node_index[i+1,j,k+1],node_index[i+1,j+1,k+1],node_index[i,j+1,k+1])
        for (corner,node) in enumerate(corners)
            nodes[corner,element]=node
            used[node]=true
        end
    end
    retained=findall(used)
    coordinates=Matrix{Float64}(undef,3,length(retained));inverse=zeros(Int,length(used))
    for (local_node,global_node) in enumerate(retained)
        position=node_cartesian[global_node]
        for axis in 1:3
            coordinates[axis,local_node]=grid.edges_m[axis][position[axis]]
        end
        inverse[global_node]=local_node
    end
    for index in eachindex(nodes)
        nodes[index]=inverse[nodes[index]]
    end
    mesh=HexMesh(coordinates,nodes)
    exposed=NamedTuple[]
    for (element,cell) in enumerate(cells),axis in 1:3,side in (-1,1)
        I=cartesian[grid.cartesian_cells[cell]];J=CartesianIndex(ntuple(k->I[k]+(k==axis ? side : 0),3))
        neighbour=all(k->1<=J[k]<=grid.shape[k],1:3) ? grid.cell_index[J] : 0
        if neighbour==0 || !active[neighbour]
            push!(exposed,(;element,axis,side,thermal_cell=cell,neighbour_thermal_cell=neighbour))
        end
    end
    (;mesh,thermal_cells=cells,exposed_faces=exposed,grid,
        geometry_representation="Cartesian solid cells with explicitly excluded coolant cells")
end

"""First-wall/blanket thermal elasticity on the shared physical grid.

Pressures are (element,axis,side,Pa) on selected exposed solid faces; positive
pressure acts inward. All supports are explicit displacement constraints.
Cell-centred thermal temperatures are integrated as piecewise-constant
eigenstrains in the matching solid elements, with no invented surface load.
"""
function evaluate_wall_fea(solid,thermal_solution,materials;
    reference_temperature_K,dirichlet,pressure_faces=Tuple[],
    pressure_directions=zeros(length(pressure_faces)),body_force=(x,e)->zeros(3),
    body_force_direction=nothing,thermal_direction=zeros(length(solid.grid.volumes_m3)),
    retain_stress_points=true,element_batch_size::Int=40_000,element_partition_ends=nothing,
    direct_factor_budget_bytes::Int=0,equilibrate_direct::Bool=false,threaded_assembly=true,checkpoint=stage->nothing)
    thermal_solution.system.grid===solid.grid || throw(ArgumentError("thermal and structural grids differ"))
    n=length(solid.grid.volumes_m3)
    length(thermal_direction)==n && all(isfinite,thermal_direction) &&
        isfinite(reference_temperature_K) && reference_temperature_K>0 &&
        length(pressure_directions)==length(pressure_faces) && all(isfinite,pressure_directions) ||
        throw(ArgumentError("invalid thermomechanical controls"))
    temperature=(x,e)->thermal_solution.temperature_K[solid.thermal_cells[e]]-reference_temperature_K
    temperature_direction=(x,dx,e)->thermal_direction[solid.thermal_cells[e]]
    thermal_tangent=any(!iszero,thermal_direction) ? temperature_direction : nothing
    checkpoint("wall_assembly")
    system=assemble_elasticity(solid.mesh,materials;temperature,temperature_direction=thermal_tangent,
        body_force,body_force_direction,stiffness_direction=false,element_batch_size,element_partition_ends,
        threaded=threaded_assembly)
    load=zeros(length(system.force));dload=similar(load);fill!(dload,0.)
    coordinate_direction=zeros(size(solid.mesh.coordinates))
    seen=Set{Tuple{Int,Int,Int}}()
    allowed=Set((f.element,f.axis,f.side) for f in solid.exposed_faces)
    for (i,(element,axis,side,p)) in enumerate(pressure_faces)
        face=(element,axis,side)
        face in allowed && !(face in seen) && isfinite(p) || throw(ArgumentError("pressure on duplicate or non-exposed face"))
        push!(seen,face)
        accumulate_surface_load!(load,dload,solid.mesh,(face,);pressure=(x,e)->p,
            coordinate_direction,pressure_direction=(x,dx,e)->pressure_directions[i])
    end
    checkpoint("wall_factorization")
    solution=solve_elasticity(system,dirichlet;external_force=load,direct_factor_budget_bytes,equilibrate_direct,checkpoint,
        coordinates=solid.mesh.coordinates)
    checkpoint("wall_stress")
    evaluate_stress(u)=elastic_stress(solid.mesh,materials,u;temperature,retain_points=retain_stress_points,
        audit_body_force=body_force)
    stress=evaluate_stress(solution)
    balance=wall_force_balance(stress,solution,load)
    defect(a,u)=max(a.stress_equilibrium_relative_defect,a.net_force_relative_defect,u.relative_equilibrium_residual)
    iterative=solution.factor isa ElasticPCG
    for _ in 1:(iterative ? 8 : 2)
        checkpoint("wall_equilibrium")
        (isempty(solution.free) || defect(balance,solution)<1e-12) && break
        rhs=balance.residual[solution.free]
        iszero(norm(rhs)) && break
        # This is a correction to an already loaded wall. Its required absolute
        # accuracy comes from the force scale used by the independent balance.
        correction=-wall_force_correction(solution.factor,rhs,solution.equilibrium_force_scale;checkpoint)
        displacement=copy(solution.displacement_m)
        displacement[solution.free].+=correction
        reaction=compensated_product(system.K,displacement)-solution.force
        trial=merge(solution,(;displacement_m=displacement,reaction_N=reaction,
            relative_equilibrium_residual=norm(view(reaction,solution.free))/solution.equilibrium_force_scale,
            elastic_quadratic_energy_J=dot(displacement,system.K*displacement)/2,
            refinements=solution.refinements+1))
        trial_stress=evaluate_stress(trial)
        trial_balance=wall_force_balance(trial_stress,trial,load)
        defect(trial_balance,trial)<defect(balance,solution) || break
        solution=trial;stress=trial_stress;balance=trial_balance
    end
    (;solid,thermal_solution,materials,reference_temperature_K,temperature,temperature_direction,system,solution,stress,
        external_force=load,external_force_direction=dload,thermal_direction,
        peak_von_mises_Pa=stress.peak_von_mises_Pa,worst_yield_margin=stress.worst_yield_margin,
        balance.stress_equilibrium_relative_defect,balance.net_force_relative_defect,
        omitted_physics=["plasticity, creep, fatigue and contact","unresolved curved-boundary staircase error"],
        full_physics_verified_net_gain=false)
end

wall_force_correction(factor,rhs,force_scale;checkpoint=stage->nothing)=factor\rhs
function wall_force_correction(factor::ElasticPCG,rhs,force_scale;checkpoint=stage->nothing)
    tolerance=min(0.1,1e-13force_scale/norm(rhs))
    solve_elastic_pcg(factor,rhs,tolerance;checkpoint)
end

function wall_force_balance(stress,solution,surface_load)
    force_scale=max(norm(solution.force),norm(solution.reaction_N),floatmin(Float64))
    applied=stress.body_force_N+surface_load
    residual=stress.internal_force_N-applied
    # Only prescribed DOFs supply reaction forces. Insert the combined load
    # and reaction directly at those DOFs to avoid a subtract/add round trip.
    applied[solution.fixed].=stress.internal_force_N[solution.fixed]
    net_force=zeros(3);net_correction=zeros(3)
    for i in eachindex(applied)
        add_nodal_force!(net_force,net_correction,mod1(i,3),applied[i])
    end
    (;residual,stress_equilibrium_relative_defect=norm(view(residual,solution.free))/force_scale,
        net_force_relative_defect=norm(net_force+net_correction)/force_scale)
end

function wall_point_observation(wall,point;cell_offset=0)
    cell=wall.solid.thermal_cells[point.element]
    nodes=wall.solid.mesh.cells[:,point.element]
    coordinates=wall.solid.mesh.coordinates[:,nodes]
    widths=vec(maximum(coordinates;dims=2)-minimum(coordinates;dims=2))
    # A global force balance cannot establish the local material projection
    # or the shear contribution at a stair-stepped material interface.
    material=element_material(wall.materials,point.element)
    dofs=hex_dofs(nodes)
    fixed=findall(d->insorted(d,wall.solution.fixed),dofs)
    (;point.element,thermal_cell=cell+cell_offset,position_m=point.point_m,cell_widths_m=widths,
        point.stress_Pa,point.von_mises_Pa,temperature_K=wall.thermal_solution.temperature_K[cell],point.yield_margin,
        wall.reference_temperature_K,material.young_Pa,material.poisson,material.expansion_per_K,material.yield_Pa,
        point.strain,point.elastic_strain,voigt_order="xx yy zz xy yz zx; engineering shear strain",
        normal_strain_stress_floor_Pa=maximum(normal_strain_stress_floor(material,point.strain[i],point.strain[j])
            for (i,j) in ((1,2),(1,3),(2,3))),
        node_coordinates_m=collect.(eachcol(coordinates)),nodal_displacement_m=wall.solution.displacement_m[collect(dofs)],
        constrained_stencil_dofs=length(fixed),fixed_local_dofs=collect(fixed),bbar=wall.system.bbar)
end

function evaluate_partitioned_wall(model,thermal,grid::PartitionedThermalGrid{ThermalGrid};
    retain_stress_points=false,checkpoint=stage->nothing)
    # Map the cell ranges onto the ordered HEX8 elements. Shared global node
    # IDs keep the same displacement and force balance on both sides of each cut.
    cells=model.solid.thermal_cells
    issorted(cells) || throw(ArgumentError("connected HEX8 partitions require ordered thermal cell indices"))
    ends=unique!(filter(>(0),[searchsortedlast(cells,last(part)) for part in grid.parts]))
    evaluate_wall_fea(model.solid,thermal,model.materials;
        retain_stress_points,model.settings...,element_partition_ends=ends,checkpoint)
end

function evaluate_partitioned_wall(models,thermal,grid::PartitionedThermalGrid{Nothing};
        workers::Int=parse(Int,get(ENV,"L5_FEA_WORKERS",string(Threads.nthreads()))),
        heavy_workers::Int=parse(Int,get(ENV,"L5_FEA_HEAVY_WORKERS",string(min(2,Threads.nthreads())))),
        heavy_elements::Int=30_000,retain_displacements=false)
    workers>0 && heavy_workers>0 && heavy_elements>=0 || throw(ArgumentError("invalid wall FEA worker limits"))
    workers=min(workers,Threads.nthreads(),length(models))
    length(models)==length(grid.parts) || throw(DimensionMismatch("partitioned HEX8 models differ from thermal parts"))
    function solve_part(i)
        model=models[i];cells=thermal_part_cells(grid,i)
        local_thermal=(;system=(;grid=grid.parts[i]),temperature_K=view(thermal.temperature_K,cells))
        wall=evaluate_wall_fea(model.solid,local_thermal,model.materials;
            retain_stress_points=false,model.settings...,threaded_assembly=false)
        peak=wall_point_observation(wall,wall.stress.peak_point;cell_offset=grid.cell_offsets[i])
        worst_yield=wall_point_observation(wall,wall.stress.worst_margin_point;cell_offset=grid.cell_offsets[i])
        (;peak,worst_yield,wall.peak_von_mises_Pa,wall.worst_yield_margin,wall.net_force_relative_defect,
            free_equilibrium_relative_defect=max(wall.solution.relative_equilibrium_residual,wall.stress_equilibrium_relative_defect),
            wall.omitted_physics,displacement_m=retain_displacements ? wall.solution.displacement_m : nothing)
    end
    solved=Vector{NamedTuple}(undef,length(models))
    if workers<=1
        for i in eachindex(models)
            solved[i]=solve_part(i)
        end
    else
        sizes=[size(m.solid.mesh.cells,2) for m in models]
        order=sortperm(sizes;rev=true)
        heavy_count=count(>(heavy_elements),sizes)
        heavy_workers=min(heavy_workers,workers,heavy_count)
        # Only the heavy lane can hold large factorizations. All workers can
        # help with the ordered queue of smaller parts when their lane is done.
        next_heavy=Threads.Atomic{Int}(1)
        next_light=Threads.Atomic{Int}(heavy_count+1)
        errors=Vector{Any}(nothing,length(models))
        # Surface the first failed part immediately. A batch timeout must
        # not hide a residual that has already been measured.
        failed=Threads.Atomic{Bool}(false)
        function drain(queue,stop)
            while !failed[]
                job=Threads.atomic_add!(queue,1)
                job>stop && break
                i=order[job]
                try
                    solved[i]=solve_part(i)
                    if sizes[i]>heavy_elements
                        println("wall part=",i," free=",solved[i].free_equilibrium_relative_defect,
                            " force=",solved[i].net_force_relative_defect)
                        flush(stdout)
                    end
                catch err
                    failed[]=true
                    errors[i]=err
                    println(stderr,"wall part=",i," failed: ",sprint(showerror,err))
                    flush(stderr)
                end
            end
        end
        # A single large body must pass factor admission without competing
        # with the independent target factorizations for the same memory.
        if heavy_count==1
            GC.gc(true)
            drain(next_heavy,heavy_count)
            GC.gc(true)
        end
        @sync for worker in 1:workers
            Threads.@spawn begin
                worker<=heavy_workers && drain(next_heavy,heavy_count)
                drain(next_light,length(order))
            end
        end
        for err in errors
            isnothing(err) || throw(err)
        end
    end
    peak_part=argmax(getproperty.(solved,:peak_von_mises_Pa))
    yield_part=argmin(getproperty.(solved,:worst_yield_margin))
    free_equilibrium_relative_defect=maximum(w->w.free_equilibrium_relative_defect,solved)
    net_force_relative_defect=maximum(w->w.net_force_relative_defect,solved)
    force_part=argmax(getproperty.(solved,:net_force_relative_defect))
    max(free_equilibrium_relative_defect,net_force_relative_defect)<1e-12 ||
        throw(DomainError((;free_equilibrium_relative_defect,net_force_relative_defect,force_part,
            worst_yield=solved[yield_part].worst_yield),"independent HEX8 force balance failed"))
    summary=(;observations=(;peak=solved[peak_part].peak,worst_yield=solved[yield_part].worst_yield),
        peak_von_mises_Pa=solved[peak_part].peak_von_mises_Pa,worst_yield_margin=solved[yield_part].worst_yield_margin,
        free_equilibrium_relative_defect,net_force_relative_defect,
        omitted_physics=unique(reduce(vcat,getproperty.(solved,:omitted_physics))))
    retain_displacements ? merge(summary,(;displacements_m=getproperty.(solved,:displacement_m))) : summary
end

evaluate_partitioned_wall(models,thermal)=evaluate_partitioned_wall(models,thermal,thermal.system.grid)

"""Compose structural and thermal adjoints to every physical cell heat input.

The derivative includes both displacement relaxation and the explicit
thermal stress. Its heat weights may be passed directly to history-level MC
projections to propagate cross-cell correlations. At tied peak stresses it
is an active-branch derivative; switching maxima require separate bounds.
"""
function coupled_heat_stress_adjoint(wall)
    solid=wall.solid;mesh=solid.mesh
    mechanical=maximum_stress_adjoint(mesh,wall.materials,wall.solution;temperature=wall.temperature)
    g=zeros(length(solid.grid.volumes_m3))
    for e in axes(mesh.cells,2)
        nodes=mesh.cells[:,e];dofs=hex_dofs(nodes);material=element_material(wall.materials,e)
        D=elasticity_matrix(material).D;strain=material.expansion_per_K*[1.,1.,1.,0.,0.,0.]
        contribution=0.
        for q in hex_quadrature(mesh.coordinates[:,nodes];bbar=wall.system.bbar).samples
            contribution+=dot(mechanical.adjoint[dofs],q.B'*D*strain)*q.determinant
        end
        e==mechanical.active_element && (contribution-=dot(mechanical.stress_weight,D*strain))
        g[solid.thermal_cells[e]]+=contribution
    end
    thermal=thermal_adjoint(wall.thermal_solution,g)
    (;heat_weights_Pa_W=thermal.adjoint,temperature_weights_Pa_K=g,
        objective_Pa=mechanical.objective_Pa,mechanical,thermal,
        active_branch_only=mechanical.tied_points>1)
end

"""Exact linear heat-response weights for fixed-property thermal observations.

Each row of `temperature_weights` specifies a physical linear temperature
observation. The adjoints preserve correlations across all transport cells;
diagonal cell variances alone would not give a valid response uncertainty.
"""
function thermal_response_weights(solution,temperature_weights)
    size(temperature_weights,2)==length(solution.temperature_K) && all(isfinite,temperature_weights) ||
        throw(DimensionMismatch("thermal observation weights"))
    Matrix((solution.factor'\Matrix(temperature_weights'))')
end
