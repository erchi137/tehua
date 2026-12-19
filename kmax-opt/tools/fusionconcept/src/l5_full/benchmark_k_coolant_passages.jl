function coolant_boxes_overlap(a,b)
    all(i->a.lo[i]<=b.hi[i] && b.lo[i]<=a.hi[i],1:3)
end

function coolant_triangle_overlap(box,t)
    coolant_boxes_overlap(box,t) || return false
    N=Neutronics
    centre=N.mul3(N.add3(box.lo,box.hi),.5)
    half=N.mul3(N.sub3(box.hi,box.lo),.5)
    relative=N.sub3(t.a,centre)
    points=(relative,N.add3(relative,t.u),N.add3(relative,t.v))
    position_scale=max(N.norm3(centre),N.norm3(t.a),N.norm3(t.u),N.norm3(t.v),N.norm3(half),floatmin(Float64))
    function separated(axis)
        radius=N.dot3(abs.(axis),half)
        low,high=extrema(N.dot3(axis,p) for p in points)
        roundoff=64eps(position_scale)*N.norm3(axis)
        low>radius+roundoff || high< -radius-roundoff
    end
    separated(N.cross3(t.u,t.v)) && return false
    box_axes=((1.,0.,0.),(0.,1.,0.),(0.,0.,1.))
    edges=(t.u,t.v,N.sub3(t.v,t.u))
    !any(separated(N.cross3(e,a)) for e in edges for a in box_axes)
end

"""Build one Li–Pb coolant material in memory from the frozen isotope library."""
function benchmark_k_lipb_material(library;name,density_kg_m3,lithium_atom_fraction,lithium6_fraction=nothing)
    N=Neutronics
    0<lithium_atom_fraction<1 || throw(ArgumentError("the coolant needs both lithium and lead"))
    enrichment=lithium6_fraction===nothing ? Dict() :
        Dict("Li"=>Dict("Li6"=>lithium6_fraction,"Li7"=>1-lithium6_fraction))
    lithium=N.isotope_number_densities(library;density_kg_m3=1.,element_mass_fractions=Dict("Li"=>1.),
        isotope_atom_fractions=enrichment)
    lead=N.isotope_number_densities(library;density_kg_m3=1.,element_mass_fractions=Dict("Pb"=>1.))
    mli=lithium_atom_fraction/sum(values(lithium.number_density_m3))
    mpb=(1-lithium_atom_fraction)/sum(values(lead.number_density_m3))
    composition=N.isotope_number_densities(library;density_kg_m3,
        element_mass_fractions=Dict("Li"=>mli/(mli+mpb),"Pb"=>mpb/(mli+mpb)),isotope_atom_fractions=enrichment)
    material=N.material_from_composition(name,composition,library;displacement_threshold_eV=Dict("Li"=>25.,"Pb"=>25.))
    (;material,composition)
end

"""Insert declared rectangular coolant passages in the actual transport solids.

Placement is conservative: a passage must lie inside one warm material without
intersecting any of the triangles bounding that region. The same solids are
handed to transport and the thermal mesh.
"""
function benchmark_k_embed_coolant_passages(assembly,passages;required_edges=((),(),()))
    N=Neutronics
    geometry=assembly.geometry
    N.transport_geometry_digest(geometry)==assembly.geometry_sha256 ||
        throw(ArgumentError("coolant passages require the original physical geometry"))
    isempty(passages) && throw(ArgumentError("at least one physical coolant passage is required"))
    solids=copy(geometry.solids);regions=copy(geometry.regions)
    roles=copy(assembly.region_roles)
    fitted=NamedTuple[];edges=map(points->Float64[points...],required_edges)
    for p in passages
        host=p.host_region
        host in eachindex(geometry.regions) && host ∉ assembly.winding_regions ||
            throw(ArgumentError("a coolant passage needs a warm material host"))
        coolant=N.box_solid(p.lower_m,p.upper_m)
        box=first(coolant.nodes)
        mid=N.mul3(N.add3(box.lo,box.hi),.5)
        N.material_region(geometry,mid)==host || throw(DomainError(mid,"coolant passage centre is outside the declared host"))
        original=geometry.regions[host]
        boundaries=[original.outer;original.excluded]
        any(coolant_triangle_overlap(box,t) for s in boundaries for t in solids[s].triangles) &&
            throw(DomainError(p.name,"coolant passage may intersect a material or port boundary"))
        any(coolant_boxes_overlap(box,first(solids[q.solid].nodes)) for q in fitted) &&
            throw(DomainError(p.name,"coolant passages must be physically separate"))
        p.axis in 1:3 && p.direction in (-1,1) || throw(ArgumentError("a coolant passage needs a Cartesian flow direction"))
        p.material isa AbstractString && !isempty(p.material) || throw(ArgumentError("coolant transport material is required"))
        subdivisions=ntuple(a->a==p.axis ? 1 : 2,3)
        for a in 1:3
            append!(edges[a],range(box.lo[a],box.hi[a];length=subdivisions[a]+1))
        end
        push!(solids,coolant);solid=length(solids)
        current=regions[host]
        regions[host]=N.MaterialRegion3(current.name,current.material,current.outer,[current.excluded;solid])
        push!(regions,N.MaterialRegion3(p.name,p.material,solid,Int[]));push!(roles,:coolant)
        push!(fitted,merge(p,(;solid,region=length(regions),lower_m=box.lo,upper_m=box.hi)))
    end
    modified=N.TransportGeometry3(solids,regions;world=geometry.world)
    result=merge(assembly,(;geometry=modified,geometry_sha256=N.transport_geometry_digest(modified),region_roles=roles))
    (;assembly=result,passages=fitted,required_edges=map(x->sort!(unique!(x)),edges))
end

"""Build hydraulic paths and exact thermal columns for the embedded passages."""
function benchmark_k_coolant_paths(warm,passages)
    grid=Plant.shared_thermal_grid(warm.grid)
    if grid isa Plant.PartitionedThermalGrid
        maps=NamedTuple[]
        for (i,part) in pairs(warm.parts)
            owned=BitSet(part.cell_regions)
            selected=filter(p->p.region in owned,passages)
            for path in benchmark_k_coolant_paths(part,selected).maps
                columns=map(c->c.+grid.cell_offsets[i],path.columns)
                push!(maps,merge(path,(;columns)))
            end
        end
        length(maps)==length(passages) || throw(ArgumentError("each coolant passage must be assigned to one thermal part"))
        return (;channels=[p.channel for p in maps],maps,geometry_sha256=warm.geometry_sha256)
    end
    maps=Plant.independent_plant_map(passages) do p
        spans=ntuple(3) do a
            e=grid.edges_m[a];i=findfirst(==(p.lower_m[a]),e);j=findfirst(==(p.upper_m[a]),e)
            i!==nothing && j!==nothing && j>i || throw(ArgumentError("the thermal mesh must resolve every physical coolant interface"))
            i:j
        end
        axial=p.axis;normal=mod1(axial+1,3);binormal=mod1(axial+2,3)
        midpoint(a)=(p.lower_m[a]+p.upper_m[a])/2
        transverse(a)=grid.edges_m[a][spans[a]].-midpoint(a)
        x=transverse(normal);y=transverse(binormal)
        iz=spans[axial];iy=first(spans[binormal]):last(spans[binormal])-1
        if p.direction<0
            iz=reverse(iz);iy=reverse(iy);y=-reverse(y)
        end
        path=hcat(([a==axial ? grid.edges_m[a][k] : midpoint(a) for a in 1:3] for k in iz)...)
        ix=first(spans[normal]):last(spans[normal])-1
        along=p.direction==1 ? iz[1:end-1] : iz[2:end]
        columns=map(CartesianIndices((length(ix),length(iy)))) do I
            i,j=Tuple(I)
            col=[grid.cell_index[ntuple(a->a==axial ? k : a==normal ? ix[i] : iy[j],3)...] for k in along]
            all(c->c>0 && warm.cell_regions[c]==p.region,col) ||
                throw(DomainError(p.name,"coolant flow leaves its declared transport volume"))
            col
        end
        all(x->isfinite(x) && x>0,(p.inlet_K,p.heat_capacity_J_kg_K)) ||
            throw(ArgumentError("coolant inlet temperature and heat capacity must be positive"))
        isfinite(p.outlet_gauge_pressure_Pa) && p.outlet_gauge_pressure_Pa>=0 ||
            throw(ArgumentError("coolant outlet gauge pressure must be finite and nonnegative"))
        ref=[Float64(a==normal) for a in 1:3]
        parameters=merge(p.parameters,(;section_reference=ref))
        # Resolve each transverse hydraulic direction locally. Internal
        # hydraulic faces must not cut remote steel elements. Integrate
        # all subcolumn mass rates back onto the owning thermal column.
        hydraulic_edges(e)=length(e)>2 ? e : [first(e),sum(e)/2,last(e)]
        hx=hydraulic_edges(x);hy=hydraulic_edges(y)
        channel=(;path_m=path,x_edges=hx,y_edges=hy,fluid_mask=trues(length(hx)-1,length(hy)-1),parameters)
        primary_loop=get(p,:primary_loop,p.name)
        primary_loop isa AbstractString && !isempty(primary_loop) || throw(ArgumentError("coolant passage needs a primary loop identity"))
        (;channel,columns,areas=diff(x)*transpose(diff(y)),p.inlet_K,p.heat_capacity_J_kg_K,
            p.cycle_parameters,p.outlet_gauge_pressure_Pa,p.name,primary_loop,region=p.region)
    end
    (;channels=[p.channel for p in maps],maps,geometry_sha256=warm.geometry_sha256)
end

function benchmark_k_coolant_wall_load(walls::AbstractVector,fluid_pressure,grid::Plant.PartitionedThermalGrid{Nothing})
    length(walls)==length(grid.parts) || throw(DimensionMismatch("each thermal part needs a wall model"))
    local_pressures=[Dict{Int,Float64}() for _ in grid.parts]
    for (cell,pressure) in fluid_pressure
        i=Plant.thermal_part_index(grid,cell)
        local_pressures[i][cell-grid.cell_offsets[i]]=pressure
    end
    [benchmark_k_coolant_wall_load(walls[i],local_pressures[i],grid.parts[i]) for i in eachindex(walls)]
end

"""Size installed parallel supply/return pipes for the declared operating flow envelope."""
function benchmark_k_size_supply_pipe(pipe,passages,velocity_upper_m_s)
    sigma=maximum(p->p.parameters.electrical_conductivity_S_m,passages)
    flow_upper=velocity_upper_m_s*sum(benchmark_k_passage_area_m2,passages)
    pipe_area=π*pipe.diameter_m^2/4
    pipe_speed=.08/(4π*1e-7*sigma*pipe.velocity_ceiling_factor*pipe.diameter_m)
    merge(pipe,(;parallel_pipes=max(pipe.parallel_pipes,ceil(Int,flow_upper/(pipe_area*pipe_speed)))))
end

benchmark_k_passage_area_m2(p)=prod(p.upper_m[a]-p.lower_m[a] for a in 1:3 if a!=p.axis)

"""Install enough parallel pipes to keep a low-flow header within laminar closure."""
function benchmark_k_size_laminar_supply_pipe(pipe,passages)
    flow_upper=sum(p->benchmark_k_passage_area_m2(p)*p.parameters.mean_velocity_m_s,passages)
    minimum_kinematic_viscosity=minimum(p->p.parameters.viscosity_Pa_s/p.parameters.density_kg_m3,passages)
    max_flow_per_pipe=2000π*pipe.diameter_m*minimum_kinematic_viscosity/4
    merge(pipe,(;parallel_pipes=max(pipe.parallel_pipes,ceil(Int,flow_upper/max_flow_per_pipe))))
end

function benchmark_k_pipe_loss(pipe, volume_flow_m3_s, fluid)
    isfinite(volume_flow_m3_s) && volume_flow_m3_s>0 &&
        isfinite(fluid.electrical_conductivity_S_m) && fluid.electrical_conductivity_S_m>=0 ||
        throw(ArgumentError("external pipes require forward flow and nonnegative conductivity"))
    count=pipe.parallel_pipes
    count isa Integer && !(count isa Bool) && count>0 ||
        throw(ArgumentError("supply and return need a physical number of parallel pipes"))
    diameter=pipe.diameter_m
    isfinite(diameter) && diameter>0 || throw(ArgumentError("pipe diameter must be positive"))
    K=pipe.minor_loss_coefficient
    Kupper=pipe.minor_loss_coefficient_upper
    Bupper=pipe.transverse_field_upper_T
    speed_factor=pipe.velocity_ceiling_factor
    all(isfinite,(K,Kupper,Bupper,speed_factor)) && 0<=K<=Kupper && Bupper>=0 && speed_factor>=1 ||
        throw(ArgumentError("invalid declared pipe loss envelope"))
    area=π*diameter^2/4
    v=volume_flow_m3_s/(count*area)
    rho=fluid.density_kg_m3
    sigma=fluid.electrical_conductivity_S_m
    mu=fluid.viscosity_Pa_s
    nominal=Plant.darcy_pressure_drop(;length_m=pipe.length_m,diameter_m=diameter,density_kg_m3=rho,
        viscosity_Pa_s=mu,velocity_m_s=v,roughness_m=pipe.roughness_m,minor_loss_coefficient=K)
    velocity_upper=speed_factor*v
    Rm=4π*1e-7*sigma*velocity_upper*diameter
    Rm<=.1 || throw(DomainError(Rm,"external pipe exceeds the declared inductionless range"))
    minor_allowance=(Kupper-K)*rho*v^2/2
    magnetic_allowance=sigma*velocity_upper^2*Bupper^2*area*pipe.length_m*count/volume_flow_m3_s
    upper=nominal.pressure_drop_Pa+minor_allowance+magnetic_allowance
    (;velocity_m_s=v,Reynolds=nominal.Reynolds,magnetic_Re_upper=Rm,transverse_field_upper_T=Bupper,
        nominal_pressure_drop_Pa=nominal.pressure_drop_Pa,upper_pressure_drop_Pa=upper,
        minor_allowance_Pa=minor_allowance,magnetic_allowance_Pa=magnetic_allowance)
end

"""Compute common supply/return losses from the solved embedded passage flows.

Each card describes a primary loop's effective supply and return pipes. Card
loss coefficients include the external fittings and exchanger. The declared
transverse field envelope bounds the inductionless short-circuit allowance.
Throttling charges the extra head needed to distribute the prescribed flow
among parallel passages. Its dissipation stays outside the warm grid.
"""
function benchmark_k_external_coolant_loops(paths,hydraulics,cards)
    length(paths)==length(hydraulics)>0 || throw(DimensionMismatch("one MHD result required for each coolant passage"))
    names=sort!(unique(p.primary_loop for p in paths))
    Set(names)==Set(keys(cards)) || throw(ArgumentError("each warm primary loop needs one supply and return card"))
    regions=[p.region for p in paths if hasproperty(p,:region)]
    allunique(regions) || throw(ArgumentError("duplicate coolant passage region"))
    all(p->isfinite(p.outlet_gauge_pressure_Pa) && p.outlet_gauge_pressure_Pa>=0,paths) ||
        throw(ArgumentError("invalid receiver gauge pressure"))
    upper_return_drop_Pa=Dict{String,Float64}()
    loops=map(names) do name
        indices=findall(p->p.primary_loop==name,paths)
        first_path=paths[first(indices)]
        fluid(p)=(;p.density_kg_m3,p.viscosity_Pa_s,p.electrical_conductivity_S_m)
        properties=fluid(first_path.channel.parameters)
        all(i->fluid(paths[i].channel.parameters)==properties &&
            paths[i].outlet_gauge_pressure_Pa==first_path.outlet_gauge_pressure_Pa,indices) ||
            throw(ArgumentError("parallel passages require a common fluid and receiver pressure"))
        mass=[hydraulics[i].mass_flow_kg_s for i in indices]
        pressure=[hydraulics[i].pressure_drop_Pa for i in indices]
        all(x->isfinite(x)&&x>0,mass) && all(x->isfinite(x)&&x>=0,pressure) ||
            throw(DomainError(name,"external pipes require resolved passage flow and pressure"))
        branch_volume=mass./properties.density_kg_m3
        volume=sum(branch_volume)
        branch_head=maximum(pressure)
        balancing=dot(branch_volume,branch_head .- pressure)
        card=cards[name]
        supply,return_pipe=try
            (benchmark_k_pipe_loss(card.supply,volume,properties),benchmark_k_pipe_loss(card.return_pipe,volume,properties))
        catch err
            err isa DomainError || rethrow()
            throw(DomainError((;loop=name,volume_flow_m3_s=volume,value=err.val),err.msg))
        end
        extra=volume*(supply.minor_allowance_Pa+supply.magnetic_allowance_Pa+
            return_pipe.minor_allowance_Pa+return_pipe.magnetic_allowance_Pa)
        total=volume*(supply.nominal_pressure_drop_Pa+return_pipe.nominal_pressure_drop_Pa)+balancing
        upper_return_drop_Pa[name]=return_pipe.upper_pressure_drop_Pa
        (;name,mass_flow_kg_s=sum(mass),volume_flow_m3_s=volume,branch_head_Pa=branch_head,
            balancing_loss_W=balancing,supply,return_pipe,nominal_W=total,allowance_W=extra)
    end
    (;loops,upper_return_drop_Pa,nominal_W=sum(l.nominal_W for l in loops),allowance_W=sum(l.allowance_W for l in loops))
end

"""Connect the measured MHD duct mass flux to the thermal inlet and outlet.

The length-weighted velocity profile distributes the measured channel flow
over thermal columns. Each column has one conserved mass flow and each
thermal outlet feeds the declared primary cycle. External distribution and
return paths belong to the separate plant hydraulic boundary.
"""
function benchmark_k_coolant_connections(paths,hydraulics;upper_return_drop_Pa=Dict{String,Float64}())
    length(paths)==length(hydraulics)>0 || throw(DimensionMismatch("one MHD result required for each coolant passage"))
    if !isempty(upper_return_drop_Pa)
        Set(keys(upper_return_drop_Pa))==Set(p.primary_loop for p in paths) &&
            all(x->isfinite(x)&&x>=0,values(upper_return_drop_Pa)) ||
            throw(ArgumentError("return pressure envelope must cover every primary loop"))
    end
    flows=Tuple[];inlets=Tuple[];outlets=Tuple[];streams=NamedTuple[]
    fluid_pressure=Dict{Int,Float64}()
    groups=Dict{String,Int}()
    for (path,hydraulic) in zip(paths,hydraulics)
        segments=hydraulic.segments
        length(segments)==length(first(path.columns)) || throw(DimensionMismatch("hydraulic and thermal segment grids differ"))
        velocity=sum(s.length_m*s.result.velocity_m_s for s in segments)/sum(s.length_m for s in segments)
        size(velocity)==size(path.channel.fluid_mask) && all(u->isfinite(u)&&u>0,velocity) ||
            throw(DomainError(path.name,"thermal coolant connections require forward flow through every fluid cell"))
        mass=zeros(size(path.columns))
        hx=diff(path.channel.x_edges);hy=diff(path.channel.y_edges)
        for I in CartesianIndices(velocity)
            i,j=Tuple(I)
            mass[min(i,end),min(j,end)]+=path.channel.parameters.density_kg_m3*velocity[I]*hx[i]*hy[j]
        end
        isapprox(sum(mass),hydraulic.mass_flow_kg_s;rtol=1e-12,atol=0) ||
            throw(DomainError(path.name,"duct mass flow and thermal column mass flow differ"))
        drops=[s.result.pressure_gradient_Pa_m*s.length_m for s in segments]
        isapprox(sum(drops),hydraulic.pressure_drop_Pa;rtol=1e-12,atol=0) && all(>=(0),drops) ||
            throw(DomainError(path.name,"pressure integration differs from the resolved duct result"))
        receiver_pressure=path.outlet_gauge_pressure_Pa+get(upper_return_drop_Pa,path.primary_loop,0.)
        pressure=receiver_pressure .+ reverse(cumsum(reverse(drops))) .- drops./2
        cp=path.heat_capacity_J_kg_K
        first_inlet=length(inlets)+1;first_outlet=length(outlets)+1
        for I in CartesianIndices(path.columns)
            col=path.columns[I];m=mass[I]
            append!(flows,[(i,j,m,cp) for (i,j) in zip(col,col[2:end])])
            push!(inlets,(first(col),m,cp,path.inlet_K));push!(outlets,(last(col),m,cp))
            for (cell,value) in zip(col,pressure)
                haskey(fluid_pressure,cell) && throw(ArgumentError("coolant pressure is assigned to overlapping cells"))
                fluid_pressure[cell]=value
            end
        end
        index=get!(groups,path.primary_loop) do
            push!(streams,(;name=path.primary_loop,inlet=Int[],outlet=Int[],path.cycle_parameters))
            length(streams)
        end
        stream=streams[index]
        stream.cycle_parameters==path.cycle_parameters || throw(ArgumentError("passages sharing a primary loop require the same cycle"))
        append!(stream.inlet,first_inlet:length(inlets));append!(stream.outlet,first_outlet:length(outlets))
    end
    (;thermal_connections=(;flows,inlets,outlets),primary_streams=streams,fluid_pressure)
end

"""Apply resolved coolant pressures only to their adjacent solid HEX8 faces."""
function benchmark_k_coolant_wall_load(wall,fluid_pressure,grid)
    grid=Plant.shared_thermal_grid(grid)
    wall.solid.grid===grid || throw(ArgumentError("coolant pressure and HEX8 wall do not use the same grid"))
    solid_cells=BitSet(wall.solid.thermal_cells)
    all(cell->cell ∉ solid_cells,keys(fluid_pressure)) ||
        throw(ArgumentError("a coolant cell cannot also be a solid HEX8 wall element"))
    settings=wall.settings
    existing=get(settings,:pressure_faces,Tuple[])
    existing_keys=Set((i,a,s) for (i,a,s,p) in existing)
    pressure=Tuple[]
    for f in wall.solid.exposed_faces
        haskey(fluid_pressure,f.neighbour_thermal_cell) || continue
        key=(f.element,f.axis,f.side)
        key ∉ existing_keys || throw(ArgumentError("coolant pressure would apply a second load to the same solid face"))
        push!(pressure,(key...,fluid_pressure[f.neighbour_thermal_cell]))
    end
    isempty(pressure) && throw(ArgumentError("no solid HEX8 faces are exposed to the declared coolant pressure"))
    directions=get(settings,:pressure_directions,zeros(length(existing)))
    merge(wall,(;settings=merge(settings,(;pressure_faces=[existing;pressure],
        pressure_directions=[directions;zeros(length(pressure))]))))
end
