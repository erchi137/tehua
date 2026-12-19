"""Cell-centred orthogonal 3D control volumes. Boundary faces carry SI areas.

The solid and coolant occupy the same mesh; an optional active-cell mask
excludes vacuum and ports completely, including their conductance. Conductive face fluxes are
harmonic two-point fluxes; advection uses conservative first-order upwind
enthalpy. Geometrical voxel and advection errors require mesh convergence.
"""
mutable struct ThermalGrid
    edges_m::NTuple{3,Vector{Float64}}
    centres_m::Matrix{Float64}
    volumes_m3::Vector{Float64}
    neighbours::Vector{Tuple{Int,Int,Float64,Float64,Float64}}
    boundary::Vector{NamedTuple{(:cell,:axis,:side,:area_m2,:distance_m),Tuple{Int,Int,Int,Float64,Float64}}}
    shape::NTuple{3,Int}
    cell_index::Array{Int,3}
    cartesian_cells::Vector{Int}
    material_owner::Dict{Tuple{Int,Int},Int}
    components::Dict{Tuple{Int,Int},Vector{Int}}
end
ThermalGrid(args::Vararg{Any,8})=ThermalGrid(args...,Dict{Tuple{Int,Int},Int}(),Dict{Tuple{Int,Int},Vector{Int}}())

# One FV unknown per face-connected material fragment. Vacuum has none.
const CutColumn=Vector{Tuple{Float64,Float64,Int}}
function cut_thermal_cells!(grid,tags,cuts,weights;rules=nothing)
    dims=grid.shape;ids=LinearIndices(dims);indices=CartesianIndices(dims)
    widths=diff.(grid.edges_m)
    base=(;weights,nodes=cumsum(collect(weights)).-collect(weights)./2)
    rule(a,i)=rules===nothing ? base : rules[a][i]
    owner=grid.material_owner
    ordered=sort!(collect(keys(cuts)))
    old=length(grid.volumes_m3)
    function allocate(id)
        push!(grid.cartesian_cells,id)
        push!(grid.volumes_m3,0.)
        length(grid.volumes_m3)
    end
    # Label each interval by face connectivity, starting with the centre
    # component so the structural cell retains its physical material.
    for id in ordered
        cols=cuts[id];I=indices[id]
        labels=map(col->zeros(Int,length(col)),cols)
        stack=NTuple{3,Int}[]
        nx,ny=size(cols)
        for firstpass in (true,false),b in 1:ny,a in 1:nx
            firstpass && (a!=cld(nx,2) || b!=cld(ny,2)) && continue
            for (k,(lo,hi,r)) in pairs(cols[a,b])
                (r==0 || labels[a,b][k]!=0) && continue
                firstpass && !(lo<=widths[3][I[3]]/2<=hi) && continue
                key=(id,r)
                if haskey(owner,key)
                    c=allocate(id)
                    push!(get!(grid.components,key,Int[owner[key]]),c)
                else
                    c=tags[id]==r ? grid.cell_index[id] : allocate(id)
                    owner[key]=c
                end
                labels[a,b][k]=c
                push!(stack,(a,b,k))
                while !isempty(stack)
                    u,v,t=pop!(stack)
                    l,h,_=cols[u,v][t]
                    for (x,y) in ((u-1,v),(u+1,v),(u,v-1),(u,v+1),(u,v))
                        1<=x<=nx && 1<=y<=ny || continue
                        for (j,(low,high,zone)) in pairs(cols[x,y])
                            zone==r && labels[x,y][j]==0 || continue
                            overlap=min(h,high)-max(l,low)
                            (overlap>0 || (x==u && y==v && overlap==0)) || continue
                            labels[x,y][j]=c
                            push!(stack,(x,y,j))
                        end
                    end
                end
            end
        end
        for i in eachindex(cols),k in eachindex(cols[i])
            lo,hi,_=cols[i][k];cols[i][k]=(lo,hi,labels[i][k])
        end
    end
    grid.centres_m=hcat(grid.centres_m,zeros(3,length(grid.volumes_m3)-old))
    iscut=falses(dims)
    for id in keys(cuts)
        iscut[id]=true
        c=grid.cell_index[id]
        c>0 && (grid.volumes_m3[c]=0.)
    end
    filter!(edge->!iscut[grid.cartesian_cells[edge[1]]] && !iscut[grid.cartesian_cells[edge[2]]],grid.neighbours)
    filter!(face->!iscut[grid.cartesian_cells[face.cell]],grid.boundary)
    # Uncut neighbours retain their original exterior faces. A formerly
    # vacant neighbour that is now cut must have its common face replaced.
    adjacent(I,a,d)=CartesianIndex(ntuple(k->I[k]+(k==a ? d : 0),3))
    function touches_cut(face)
        J=adjacent(indices[grid.cartesian_cells[face.cell]],face.axis,face.side)
        checkbounds(Bool,iscut,J) && iscut[J]
    end
    filter!(!touches_cut,grid.boundary)
    contacts=Dict{Tuple{Int,Int},Float64}()
    function joinface(l,r,a,A,dl,dr)
        (l==r || A<=0) && return
        if l*r==0
            push!(grid.boundary,(cell=max(l,r),axis=a,side=l==0 ? -1 : 1,area_m2=A,distance_m=l==0 ? dr : dl))
        else
            pair=minmax(l,r)
            contacts[pair]=get(contacts,pair,0.)+A
        end
    end
    function lateral(left,right,a,w,dl,dr)
        for (z0,z1,l) in left,(z2,z3,r) in right
            joinface(l,r,a,w*(min(z1,z3)-max(z0,z2)),dl,dr)
        end
    end
    for id in ordered
        I=indices[id];dx,dy,dz=ntuple(a->widths[a][I[a]],3)
        primary=grid.cell_index[id]
        primary>0 && fill!(view(grid.centres_m,:,primary),0.)
        rx=rule(1,I[1]);ry=rule(2,I[2])
        for b in eachindex(ry.weights),a in eachindex(rx.weights)
            col=cuts[id][a,b];area=dx*dy*rx.weights[a]*ry.weights[b]
            for k in eachindex(col)
                lo,hi,c=col[k]
                if c>0
                    volume=area*(hi-lo)
                    grid.volumes_m3[c]+=volume
                    for (axis,offset) in enumerate((dx*rx.nodes[a],dy*ry.nodes[b],(lo+hi)/2))
                        grid.centres_m[axis,c]+=volume*(grid.edges_m[axis][I[axis]]+offset)
                    end
                end
                if k>1
                    z0,z1,prev=col[k-1]
                    joinface(prev,c,3,area,(z1-z0)/2,(hi-lo)/2)
                end
            end
        end
    end
    all(>(0),grid.volumes_m3) || throw(ArgumentError("thermal centre has no material volume"))
    for (c,id) in enumerate(grid.cartesian_cells)
        iscut[id] && (grid.centres_m[:,c]./=grid.volumes_m3[c])
    end
    for id in ordered
        I=indices[id];cols=cuts[id]
        dx,dy,dz=ntuple(a->widths[a][I[a]],3)
        wx=rule(1,I[1]).weights;wy=rule(2,I[2]).weights
        for b in eachindex(wy),a in eachindex(wx)
            col=cols[a,b]
            a<length(wx) && lateral(col,cols[a+1,b],1,dy*wy[b],dx*wx[a]/2,dx*wx[a+1]/2)
            b<length(wy) && lateral(col,cols[a,b+1],2,dx*wx[a],dy*wy[b]/2,dy*wy[b+1]/2)
        end
        for axis in 1:3,side in (-1,1)
            J=adjacent(I,axis,side)
            inside=checkbounds(Bool,tags,J)
            mixed=inside && iscut[J]
            mixed && side<0 && continue
            other=mixed ? cuts[ids[J]] : nothing
            cell=inside ? grid.cell_index[J] : 0
            otherwidth=inside ? widths[axis][J[axis]] : 0.
            if axis==3
                for b in eachindex(wy),a in eachindex(wx)
                    z0,z1,c=(side>0 ? last : first)(cols[a,b])
                    u,v,d=mixed ? first(other[a,b]) : (0.,otherwidth,cell)
                    A=dx*dy*wx[a]*wy[b]
                    side>0 ? joinface(c,d,3,A,(z1-z0)/2,(v-u)/2) : joinface(d,c,3,A,(v-u)/2,(z1-z0)/2)
                end
            else
                normal,tangent=axis==1 ? (wx,wy) : (wy,wx)
                edge=side>0 ? length(normal) : 1
                dl=widths[axis][I[axis]]*normal[edge]/2
                dr=otherwidth*(mixed ? first(rule(axis,J[axis]).weights) : 1.)/2
                for k in eachindex(tangent)
                    col=axis==1 ? cols[edge,k] : cols[k,edge]
                    rhs=mixed ? (axis==1 ? other[1,k] : other[k,1]) : [(0.,dz,cell)]
                    w=(axis==1 ? dy : dx)*tangent[k]
                    side>0 ? lateral(col,rhs,axis,w,dl,dr) : lateral(rhs,col,axis,w,dr,dl)
                end
            end
        end
    end
    # Use the material centroids of touching fragments.
    for (l,r) in sort!(collect(keys(contacts)))
        separation=sqrt(sum(a->abs2(grid.centres_m[a,l]-grid.centres_m[a,r]),1:3))
        separation>0 || throw(DomainError((l,r),"coincident material centroids require refinement"))
        vl=cbrt(grid.volumes_m3[l]);vr=cbrt(grid.volumes_m3[r])
        push!(grid.neighbours,(l,r,contacts[(l,r)],separation*vl/(vl+vr),separation*vr/(vl+vr)))
    end
    grid
end

"""Thermal partitions with global cell and face numbers for shared power ledgers.

Physically separate parts own complete FV grids. Assembly partitions of a
connected wall own disjoint cell ranges of the same FV grid, including every
original interface face and coolant connection.
"""
struct PartitionedThermalGrid{G,P}
    parts::P
    cell_offsets::Vector{Int}
    face_offsets::Vector{Int}
    centres_m::Matrix{Float64}
    volumes_m3::Vector{Float64}
    boundary::Vector{eltype(fieldtype(ThermalGrid,:boundary))}
    shared_grid::G
end

function PartitionedThermalGrid(parts::Vector{ThermalGrid})
    length(parts)>1 || throw(ArgumentError("a partitioned thermal grid needs separate physical parts"))
    cell_offsets=cumsum([0;length.(getproperty.(parts,:volumes_m3))])
    face_offsets=cumsum([0;length.(getproperty.(parts,:boundary))])
    centres=reduce(hcat,getproperty.(parts,:centres_m))
    volumes=reduce(vcat,getproperty.(parts,:volumes_m3))
    boundary=reduce(vcat,[[merge(face,(;cell=face.cell+cell_offsets[i])) for face in part.boundary]
        for (i,part) in pairs(parts)])
    PartitionedThermalGrid(parts,cell_offsets,face_offsets,centres,volumes,boundary,nothing)
end

function PartitionedThermalGrid(grid::ThermalGrid,cell_limit::Int)
    n=length(grid.volumes_m3)
    0<cell_limit<n || throw(ArgumentError("connected thermal partitions need a cell limit smaller than the grid"))
    parts=[first:min(first+cell_limit-1,n) for first in 1:cell_limit:n]
    PartitionedThermalGrid(parts,[0;last.(parts)],Int[],grid.centres_m,grid.volumes_m3,grid.boundary,grid)
end

shared_thermal_grid(grid)=grid
shared_thermal_grid(grid::PartitionedThermalGrid{ThermalGrid})=grid.shared_grid
thermal_grid_shape(grid::ThermalGrid)=grid.shape
thermal_grid_shape(grid::PartitionedThermalGrid{Nothing})=thermal_grid_shape.(grid.parts)
thermal_grid_shape(grid::PartitionedThermalGrid{ThermalGrid})=thermal_grid_shape(grid.shared_grid)
thermal_part_index(grid::PartitionedThermalGrid,cell)=searchsortedlast(grid.cell_offsets,cell-1)
thermal_part_cells(grid::PartitionedThermalGrid,i)=(grid.cell_offsets[i]+1):grid.cell_offsets[i+1]

function thermal_grid(x,y,z;active=nothing)
    all(a->length(a)>=2 && all(isfinite,a) && all(>(0),diff(a)),(x,y,z)) ||
        throw(ArgumentError("increasing finite thermal grid edges required"))
    edges=(Float64.(x),Float64.(y),Float64.(z));widths=diff.(edges)
    dims=Tuple(length.(widths))
    mask=active===nothing ? trues(dims) : Bool.(active)
    size(mask)==dims && any(mask) || throw(ArgumentError("nonempty thermal material mask must match the grid"))
    cartesian_cells=findall(vec(mask));index=zeros(Int,dims);index[cartesian_cells]=1:length(cartesian_cells)
    centres=zeros(3,length(cartesian_cells));volumes=zeros(length(cartesian_cells))
    neighbours=Tuple{Int,Int,Float64,Float64,Float64}[]
    boundary=NamedTuple{(:cell,:axis,:side,:area_m2,:distance_m),Tuple{Int,Int,Int,Float64,Float64}}[]
    for I in CartesianIndices(dims)
        i=index[I];i==0 && continue
        volumes[i]=prod(widths[a][I[a]] for a in 1:3)
        for a in 1:3
            centres[a,i]=(edges[a][I[a]]+edges[a][I[a]+1])/2
            area=volumes[i]/widths[a][I[a]];half=widths[a][I[a]]/2
            J=CartesianIndex(ntuple(k->I[k]+(k==a),3))
            if I[a]<dims[a] && index[J]>0
                push!(neighbours,(i,index[J],area,half,widths[a][J[a]]/2))
            else
                push!(boundary,(cell=i,axis=a,side=1,area_m2=area,distance_m=half))
            end
            before=CartesianIndex(ntuple(k->I[k]-(k==a),3))
            (I[a]==1 || index[before]==0) &&
                push!(boundary,(cell=i,axis=a,side=-1,area_m2=area,distance_m=half))
        end
    end
    ThermalGrid(edges,centres,volumes,neighbours,boundary,dims,index,cartesian_cells)
end

"""Conjugate conduction/advection assembly with explicit boundary powers.

`heat_W` is integrated physical power per cell, including volumetric nuclear
heat and surface power mapped by actual face area. No source is reconstructed
from a thermal residual. `flows` holds (upstream,downstream,mass_flow_kg_s,cp).
Inlets/outlets hold (cell,mass_flow_kg_s,cp,temperature_K) and (cell,mass_flow_kg_s,cp).
Each connected coolant stream must use a constant cp. A varying property
iteration must be performed outside this linear solve with its own evidence.
`boundaries` holds (face_index,film_W_m2_K,ambient_K); Inf film is Dirichlet.
Unlisted boundary faces are adiabatic. Every advective cell must conserve
both mass and heat capacity flow; mixing inconsistent cp is rejected.
"""
function assemble_thermal(grid::ThermalGrid,conductivity_W_m_K;
    heat_W=zeros(length(grid.volumes_m3)),flows=Tuple[],inlets=Tuple[],outlets=Tuple[],
    boundaries=Tuple[],conductivity_direction=zeros(length(grid.volumes_m3)))
    n=length(grid.volumes_m3);k=Float64.(conductivity_W_m_K);dk=Float64.(conductivity_direction)
    length(k)==length(dk)==length(heat_W)==n && all(x->isfinite(x)&&x>0,k) &&
        all(isfinite,dk) && all(isfinite,heat_W) || throw(ArgumentError("invalid thermal properties or heat"))
    rows=Int[];cols=Int[];values=Float64[];dvalues=Float64[]
    differentiate=any(!iszero,dk)
    function add(i,j,v,dv=0.)
        push!(rows,i);push!(cols,j);push!(values,v)
        differentiate && push!(dvalues,dv)
    end
    conductances=Float64[]
    for (i,j,area,di,dj) in grid.neighbours
        resistance=di/k[i]+dj/k[j];g=area/resistance
        dg=g/resistance*(di*dk[i]/k[i]^2+dj*dk[j]/k[j]^2)
        add(i,i,g,dg);add(j,j,g,dg);add(i,j,-g,-dg);add(j,i,-g,-dg)
        push!(conductances,g)
    end
    reference=isempty(inlets) ? (isempty(boundaries) ? 0. : Float64(first(boundaries)[3])) : Float64(first(inlets)[4])
    b=Float64.(heat_W);shifted_b=copy(b);db=zeros(n);mass=zeros(n);capacity=zeros(n);throughput=zeros(n)
    for (i,j,m,cp) in flows
        1<=i<=n && 1<=j<=n && i!=j && isfinite(m) && m>0 && isfinite(cp) && cp>0 ||
            throw(ArgumentError("invalid internal coolant flow"))
        c=m*cp;add(i,i,c);add(j,i,-c)
        mass[i]+=m;mass[j]-=m;capacity[i]+=c;capacity[j]-=c;throughput[i]+=c;throughput[j]+=c
    end
    inlet_power=0.
    for (i,m,cp,T) in inlets
        1<=i<=n && all(x->isfinite(x)&&x>0,(m,cp,T)) || throw(ArgumentError("invalid inlet"))
        c=m*cp;b[i]+=c*T;shifted_b[i]+=c*(T-reference)
        mass[i]-=m;capacity[i]-=c;throughput[i]+=c;inlet_power+=c*T
    end
    for (i,m,cp) in outlets
        1<=i<=n && all(x->isfinite(x)&&x>0,(m,cp)) || throw(ArgumentError("invalid outlet"))
        c=m*cp;add(i,i,c);mass[i]+=m;capacity[i]+=c;throughput[i]+=c
    end
    maximum(abs,mass)<=1e-12*max(sum(f[2] for f in inlets;init=0.),floatmin(Float64)) &&
        all(abs(capacity[i])<=1e-12*max(throughput[i],floatmin(Float64)) for i in 1:n) ||
        throw(ArgumentError("coolant mass or heat capacity flow does not close at every cell"))
    # Internal conduction has zero row sum. Preserve any allowed roundoff in the
    # advective row sums when shifting the coolant and ambient temperatures.
    shifted_b .-= reference .* capacity
    allunique(first.(boundaries)) || throw(ArgumentError("duplicate thermal boundary face"))
    boundary_terms=NamedTuple[]
    for (face_index,h,T) in boundaries
        1<=face_index<=length(grid.boundary) && h>0 && isfinite(T) && T>0 ||
            throw(ArgumentError("invalid thermal boundary"))
        face=grid.boundary[face_index];i=face.cell
        resistance=face.distance_m/k[i]+inv(h);g=face.area_m2/resistance
        dg=g/resistance*face.distance_m*dk[i]/k[i]^2
        add(i,i,g,dg);b[i]+=g*T;shifted_b[i]+=g*(T-reference);db[i]+=dg*T
        push!(boundary_terms,(;cell=i,conductance_W_K=g,ambient_K=T))
    end
    dA=differentiate ? sparse(rows,cols,dvalues,n,n) : spzeros(n,n)
    (;A=sparse(rows,cols,values,n,n),b,shifted_b,reference_temperature_K=reference,dA,db,grid,
        heat_W=Float64.(heat_W),flows,inlets,outlets,boundary_terms,conductances,inlet_power_W=inlet_power)
end

"""Independently measured heat inputs, outlet enthalpy and boundary heat loss."""
function thermal_energy_audit(input_W,outlet_rise_W,boundary_loss_W;power_scale_W=0.)
    F=FusionConceptStage01;SI=F.Types
    unit=SI.TypedPhysicalType(SI.parse_si_unit("J"),SI.FieldShape())
    typed(x)=F.TypedPhysicalValue(Float64(x),unit)
    # Audit a one-second control-volume interval, with zero steady storage.
    terms=Dict("external_heat"=>typed(input_W),"coolant_enthalpy"=>typed(-outlet_rise_W),
        "boundary_loss"=>typed(-boundary_loss_W))
    F.independent_balance(typed(0.),typed(0.),terms;required=collect(keys(terms)),
        scale=max(abs(input_W),abs(outlet_rise_W),abs(boundary_loss_W),power_scale_W,floatmin(Float64)),tolerance=1e-12)
end

function thermal_power_terms(system,relative_T,reference)
    coolant_reference=isempty(system.inlets) ? reference : first(system.inlets)[4]
    coolant_offset=coolant_reference-reference
    outlet=sum(m*cp*(relative_T[i]-coolant_offset) for (i,m,cp) in system.outlets;init=0.)-
        sum(m*cp*(Tin-coolant_reference) for (i,m,cp,Tin) in system.inlets;init=0.)
    boundary_powers=[b.conductance_W_K*(relative_T[b.cell]-(b.ambient_K-reference)) for b in system.boundary_terms]
    losses=sum(boundary_powers;init=0.)
    power=sum(system.heat_W)
    audit=thermal_energy_audit(power,outlet,losses;
        power_scale_W=max(sum(abs,system.heat_W),sum(abs,boundary_powers;init=0.)))
    (;power,outlet,losses,audit)
end

"""Evaluate the same shifted equations using paired face fluxes instead of a rounded sparse diagonal."""
function thermal_flux_residual(system,relative_T,rhs)
    residual=copy(rhs)
    for (g,(i,j,_,_,_)) in zip(system.conductances,system.grid.neighbours)
        heat=g*(relative_T[i]-relative_T[j])
        residual[i]-=heat
        residual[j]+=heat
    end
    for (i,j,m,cp) in system.flows
        heat=(m*cp)*relative_T[i]
        residual[i]-=heat
        residual[j]+=heat
    end
    for (i,m,cp) in system.outlets
        residual[i]-=(m*cp)*relative_T[i]
    end
    for b in system.boundary_terms
        residual[b.cell]-=b.conductance_W_K*relative_T[b.cell]
    end
    residual
end

function thermal_factor(A,reduce_fill)
    if reduce_fill
        umfpack=SparseArrays.UMFPACK
        control=umfpack.get_umfpack_control(eltype(A),eltype(A.rowval))
        control[umfpack.JL_UMFPACK_ORDERING]=SparseArrays.LibSuiteSparse.UMFPACK_ORDERING_METIS_GUARD
        lu(A;control)
    else
        lu(A)
    end
end

"""Reuse the assembled conduction, advection and boundary flux operator.

Heat capacities are extensive J/K for the same cells. Advance temperature
increments, so even a short step on a hot wall has a measured energy debit.
No steady temperature is substituted for an unknown initial condition.
"""
function thermal_time_operator(system,capacity_J_K,dt;reduce_fill=false)
    hasproperty(system,:A) && hasproperty(system,:shifted_b) ||
        throw(ArgumentError("transient thermal step requires an assembled flux operator"))
    n=length(system.heat_W)
    length(capacity_J_K)==n && all(c->isfinite(c)&&c>0,capacity_J_K) &&
        isfinite(dt) && dt>0 || throw(ArgumentError("positive cell heat capacities and time step required"))
    coefficients=Float64.(capacity_J_K)./dt
    all(isfinite,coefficients) || throw(ArgumentError("unresolved thermal step"))
    factor=thermal_factor(system.A+spdiagm(0=>coefficients),reduce_fill)
    (;system,dt,coefficients,factor)
end

function thermal_implicit_step(operator,previous_relative_K,heat_W)
    (;system,dt,coefficients,factor)=operator
    reference=system.reference_temperature_K
    length(previous_relative_K)==length(heat_W)==length(coefficients) &&
        all(t->isfinite(t)&&t+reference>0,previous_relative_K) && all(isfinite,heat_W) ||
        throw(ArgumentError("invalid transient thermal fields"))
    rhs=(system.shifted_b.-system.heat_W).+heat_W
    deficit=thermal_flux_residual(system,previous_relative_K,rhs)
    change=factor\deficit
    current=previous_relative_K.+change
    temperature=current.+reference
    all(t->isfinite(t)&&t>0,temperature) ||
        throw(DomainError(extrema(temperature),"invalid temperature after thermal advance"))
    storage=coefficients.*change
    flux=thermal_flux_residual(system,current,rhs)
    terms=thermal_power_terms(merge(system,(;heat_W)),current,reference)
    input=sum(heat_W)*dt
    outlet=terms.outlet*dt
    loss=terms.losses*dt
    stored=sum(storage)*dt
    defect=input-outlet-loss-stored
    scale=max(sum(abs,storage)*dt,sum(abs,heat_W)*dt,abs(outlet),abs(loss),floatmin(Float64))
    residual=max(abs(defect),sum(abs,flux.-storage)*dt)/scale
    isfinite(residual) && residual<1e-6 ||
        throw(DomainError(residual,"transient thermal inventory differs from the face and enthalpy meters"))
    (;system,temperature_K=temperature,relative_temperature_K=current,increment_K=change,
        outlet_enthalpy_rise_W=terms.outlet,relative_defect=residual,source_J=input,
        outlet_J=outlet,boundary_J=loss,storage_change_J=stored,defect_J=defect)
end

"""Solve the same sparse balance with optional guarded METIS ordering for large warm meshes."""
function solve_thermal(system;reduce_fill=false)
    factor=thermal_factor(system.A,reduce_fill)
    reference=get(system,:reference_temperature_K,0.)
    rhs=get(system,:shifted_b,system.b)
    relative_T=factor\rhs
    residual=rhs-compensated_product(system.A,relative_T)
    for _ in 1:3
        trial=relative_T+factor\residual;next=rhs-compensated_product(system.A,trial)
        norm(next)<norm(residual) || break
        relative_T=trial;residual=next
    end
    powers=thermal_power_terms(system,relative_T,reference)
    balance_refinements=0
    if powers.audit.relative_defect>=1e-12
        physical=thermal_flux_residual(system,relative_T,rhs)
        for _ in 1:3
            trial=relative_T+factor\physical
            next=thermal_flux_residual(system,trial,rhs)
            norm(next)<norm(physical) || break
            candidate=thermal_power_terms(system,trial,reference)
            candidate.audit.relative_defect<powers.audit.relative_defect || break
            relative_T=trial;physical=next;powers=candidate
            balance_refinements+=1
            powers.audit.relative_defect<1e-12 && break
        end
        balance_refinements>0 && (residual=rhs-compensated_product(system.A,relative_T))
    end
    T=reference .+ relative_T
    bad=findfirst(t->!isfinite(t)||t<=0,T)
    bad===nothing || throw(DomainError((;cell=bad,temperature_K=T[bad],
        centre_m=Tuple(system.grid.centres_m[:,bad])),"nonpositive thermal solution"))
    faces=[g*(relative_T[e[1]]-relative_T[e[2]]) for (g,e) in zip(system.conductances,system.grid.neighbours)]
    (;temperature_K=T,relative_temperature_K=relative_T,outlet_enthalpy_rise_W=powers.outlet,boundary_heat_loss_W=powers.losses,
        external_heat_W=powers.power,face_conduction_W=faces,balance=powers.audit,balance_refinements,
        relative_linear_residual=norm(residual)/max(norm(system.b),floatmin(Float64)),system,factor)
end

function solve_partitioned_thermal(grid::PartitionedThermalGrid{ThermalGrid},conductivity,heat;
    reduce_fill=false,threaded=true,connections...)
    system=assemble_thermal(grid.shared_grid,conductivity;heat_W=heat,connections...)
    solve_thermal(system;reduce_fill)
end

function solve_partitioned_thermal(grid::PartitionedThermalGrid{Nothing},conductivity,heat;
    flows=Tuple[],inlets=Tuple[],outlets=Tuple[],boundaries=Tuple[],reduce_fill=false,threaded=true)
    n=length(grid.volumes_m3)
    length(conductivity)==length(heat)==n || throw(DimensionMismatch("partitioned thermal inputs differ from the cell map"))
    nf=length(grid.boundary)
    cell_owner=Vector{Int}(undef,n);face_owner=Vector{Int}(undef,nf)
    for i in eachindex(grid.parts)
        cell_owner[thermal_part_cells(grid,i)].=i
        face_owner[grid.face_offsets[i]+1:grid.face_offsets[i+1]].=i
    end
    flow_type=eltype(flows)<:Tuple ? eltype(flows) : Tuple
    flow_parts=[flow_type[] for _ in grid.parts]
    for (a,b,m,cp) in flows
        1<=a<=n && 1<=b<=n && cell_owner[a]==cell_owner[b] ||
            throw(ArgumentError("advective flow crosses separate physical thermal parts"))
        i=cell_owner[a];offset=grid.cell_offsets[i]
        push!(flow_parts[i],(a-offset,b-offset,m,cp))
    end
    function port_parts(records,owner,offsets)
        port_type=eltype(records)<:Tuple ? eltype(records) : Tuple
        buckets=[port_type[] for _ in grid.parts]
        for record in records
            global_id=first(record)
            checkbounds(Bool,owner,global_id) ||
                throw(ArgumentError("thermal ports refer to cells or faces outside the partition"))
            i=owner[global_id]
            push!(buckets[i],(global_id-offsets[i],Base.tail(record)...))
        end
        buckets
    end
    inlet_parts=port_parts(inlets,cell_owner,grid.cell_offsets)
    outlet_parts=port_parts(outlets,cell_owner,grid.cell_offsets)
    boundary_parts=port_parts(boundaries,face_owner,grid.face_offsets)
    relative=zeros(n);temperatures=zeros(n)
    reference=isempty(inlets) ? (isempty(boundaries) ? 0. : first(boundaries)[3]) : first(inlets)[4]
    # Factor the largest independent block alone. Discard its factor before
    # allocating the next block, keeping the physical interfaces unchanged.
    largest=argmax(length.(getproperty.(grid.parts,:volumes_m3)))
    function solve_part(i)
        cells=thermal_part_cells(grid,i)
        part=assemble_thermal(grid.parts[i],view(conductivity,cells);heat_W=view(heat,cells),
            flows=flow_parts[i],inlets=inlet_parts[i],outlets=outlet_parts[i],boundaries=boundary_parts[i])
        result=solve_thermal(part;reduce_fill)
        relative[cells].=result.relative_temperature_K.+(part.reference_temperature_K-reference)
        temperatures[cells].=result.temperature_K
        (;result.external_heat_W,result.outlet_enthalpy_rise_W,result.boundary_heat_loss_W,
            result.balance_refinements,result.relative_linear_residual,relative_defect=result.balance.relative_defect)
    end
    summaries=Vector{NamedTuple}(undef,length(grid.parts))
    summaries[largest]=solve_part(largest)
    if length(grid.parts[largest].volumes_m3)>100_000
        GC.gc()
    end
    rest=filter(!=(largest),eachindex(grid.parts))
    summaries[rest]=independent_plant_map(solve_part,rest;threaded)
    external_heat_W=sum(s.external_heat_W for s in summaries)
    outlet_enthalpy_rise_W=sum(s.outlet_enthalpy_rise_W for s in summaries)
    boundary_heat_loss_W=sum(s.boundary_heat_loss_W for s in summaries)
    balance=thermal_energy_audit(external_heat_W,outlet_enthalpy_rise_W,boundary_heat_loss_W;power_scale_W=sum(abs,heat))
    system=(;grid,inlets,outlets,reference_temperature_K=reference)
    (;temperature_K=temperatures,relative_temperature_K=relative,outlet_enthalpy_rise_W,boundary_heat_loss_W,
        external_heat_W,balance,balance_refinements=sum(s.balance_refinements for s in summaries),
        relative_linear_residual=maximum(s.relative_linear_residual for s in summaries),
        subdomain_relative_defects=[s.relative_defect for s in summaries],system)
end

"""Integrate resolved liquid-metal duct losses along a physical 3D path.

The caller supplies the same magnetic-field function used by the reactor
coil/plasma solve. Every cross-section samples it at actual spatial points.
Segment Joule and viscous dissipation are returned as separate heat sources
for the thermal mesh. Pump efficiency belongs to the electrical plant, not
to this hydraulic model. Bends/entry/axial-current corrections are not hidden
in a fitted multiplier; their omission is declared in the returned limits.
"""
function liquid_metal_channel(path_m,x_edges,y_edges,fluid_mask;
    viscosity_Pa_s,electrical_conductivity_S_m,density_kg_m3,
    mean_velocity_m_s,magnetic_field,section_reference=[1.,0.,0.])
    size(path_m,1)==3 && size(path_m,2)>=2 && all(isfinite,path_m) &&
        isfinite(density_kg_m3) && density_kg_m3>0 && length(section_reference)==3 ||
        throw(ArgumentError("invalid channel path or density"))
    reference=Float64.(section_reference);norm(reference)>0 || throw(ArgumentError("zero section reference"))
    pressure=0.;joule=0.;viscous=0.;segments=NamedTuple[]
    for s in 1:size(path_m,2)-1
        start=path_m[:,s];stop=path_m[:,s+1];direction=stop-start;length_m=norm(direction)
        length_m>0 || throw(ArgumentError("duplicate channel point"))
        tangent=direction/length_m;normal=reference-tangent*dot(reference,tangent)
        norm(normal)>1e-10*norm(reference) || throw(ArgumentError("section reference parallel to channel"))
        normal/=norm(normal);binormal=cross(tangent,normal);middle=(start+stop)/2
        function local_field(p)
            field=magnetic_field(middle+p[1]*normal+p[2]*binormal)
            [dot(field,normal),dot(field,binormal),dot(field,tangent)]
        end
        result=mhd_duct_cross_section(x_edges,y_edges,fluid_mask;viscosity_Pa_s,
            electrical_conductivity_S_m,magnetic_field_T=local_field,mean_velocity_m_s)
        B0=magnetic_field(start);B1=magnetic_field(stop)
        variation=norm(B1-B0)/max(norm(B0),norm(B1),floatmin(Float64))
        pressure+=result.pressure_gradient_Pa_m*length_m
        joule+=result.joule_W_m*length_m;viscous+=result.viscous_W_m*length_m
        push!(segments,(;start_m=collect(start),stop_m=collect(stop),length_m,result,
            middle_m=middle,normal,binormal,x_edges_m=Float64.(x_edges),y_edges_m=Float64.(y_edges),
            axial_field_relative_change=variation))
    end
    flow=first(segments).result.flow_m3_s
    hydraulic=pressure*flow
    width=max(last(x_edges)-first(x_edges),last(y_edges)-first(y_edges))
    sigma=electrical_conductivity_S_m isa Number ? electrical_conductivity_S_m :
        maximum(electrical_conductivity_S_m[fluid_mask])
    (;pressure_drop_Pa=pressure,hydraulic_power_W=hydraulic,flow_m3_s=flow,
        mass_flow_kg_s=flow*density_kg_m3,joule_heat_W=joule,viscous_heat_W=viscous,segments,
        relative_energy_defect=abs(hydraulic-joule-viscous)/max(hydraulic,floatmin(Float64)),
        Reynolds=density_kg_m3*mean_velocity_m_s*width/viscosity_Pa_s,
        magnetic_Reynolds=4π*1e-7*sigma*mean_velocity_m_s*width,
        omitted_physics=["developing flow and bend currents","axial electric-current closure",
            "turbulence","magnetic induction at non-small magnetic Reynolds number"],
        numerical_floor_injection_J=0.)
end

function thermal_adjoint(solution,objective_gradient;
    matrix_direction=solution.system.dA,rhs_direction=solution.system.db,explicit_direction=0.)
    length(objective_gradient)==length(solution.temperature_K) || throw(DimensionMismatch("thermal adjoint"))
    lambda=solution.factor'\objective_gradient
    (;derivative=explicit_direction+dot(lambda,rhs_direction-matrix_direction*solution.temperature_K),adjoint=lambda)
end

"""Resolved inductionless laminar flow in a rectangular duct cross-section.

The coupled unknowns are axial fluid velocity and electric potential in
both fluid and conducting wall. A conservative face-current discretization
solves div(j)=0 and -mu Laplacian(u)+(j cross B)_drag=pressure_gradient.
No-slip applies at fluid/wall interfaces. Exterior walls are electrically
insulating. `periodic_y` represents an ideal periodic span with zero mean
electric field, useful for the exact short-circuit Hartmann benchmark.

This is a fully developed segment model, not 3D Navier-Stokes. Axial field
gradients, bends, turbulence and entry currents need further models or an
explicit model-error bound. The segment driver evaluates the actual 3D
magnetic field and records its variation. It never replaces B by a fitted
device value. References: Shercliff's quasi-static duct equations and the
UKAEA PROCESS blanket-library MHD pressure-drop model.
"""
function mhd_duct_cross_section(x_edges,y_edges,fluid_mask;
    viscosity_Pa_s,electrical_conductivity_S_m,magnetic_field_T,
    mean_velocity_m_s,periodic_y=false)
    x=Float64.(x_edges);y=Float64.(y_edges);nx=length(x)-1;ny=length(y)-1
    nx>=2 && ny>=2 && all(>(0),diff(x)) && all(>(0),diff(y)) &&
        all(isfinite,x) && all(isfinite,y) && size(fluid_mask)==(nx,ny) && any(fluid_mask) ||
        throw(ArgumentError("invalid duct grid"))
    μ=Float64(viscosity_Pa_s);U=Float64(mean_velocity_m_s)
    isfinite(μ) && μ>0 && isfinite(U) && U>0 || throw(ArgumentError("invalid fluid velocity or viscosity"))
    sigma=electrical_conductivity_S_m isa Number ? fill(Float64(electrical_conductivity_S_m),nx,ny) :
        Matrix{Float64}(electrical_conductivity_S_m)
    size(sigma)==(nx,ny) && all(v->isfinite(v)&&v>=0,sigma) && all(sigma[fluid_mask].>0) ||
        throw(ArgumentError("invalid duct electrical conductivity"))
    B=magnetic_field_T isa AbstractVector ? (point->magnetic_field_T) : magnetic_field_T
    dx=diff(x);dy=diff(y);areas=dx*dy';velocity_index=zeros(Int,nx,ny);potential_index=zeros(Int,nx,ny)
    fluid=findall(fluid_mask);conductor=findall(sigma.>0)
    for (i,I) in enumerate(fluid);velocity_index[I]=i;end
    for (i,I) in enumerate(conductor);potential_index[I]=i;end
    nv=length(fluid);np=length(conductor)
    H=spzeros(nv,nv);Drow=Int[];Dcol=Int[];Dval=Float64[]
    Erow=Int[];Ecol=Int[];Eval=Float64[];g=Float64[];edge_cells=Tuple{CartesianIndex{2},CartesianIndex{2}}[]
    half_resistances=Tuple{Float64,Float64}[]
    viscous_connections=Tuple{Int,Int,Float64,Float64}[]
    fields=Dict{CartesianIndex{2},Vector{Float64}}()
    for I in conductor
        v=collect(B([(x[I[1]]+x[I[1]+1])/2,(y[I[2]]+y[I[2]+1])/2]))
        length(v)==3 && all(isfinite,v) || throw(ArgumentError("invalid sampled magnetic field"))
        fields[I]=v
    end
    # Each interior electrical connection is counted once; an edge EMF is
    # the sum of half-cell line integrals, preserving the velocity-work dual.
    function edge(I,J,axis,periodic=false)
        di=axis==1 ? dx[I[1]]/2 : dy[I[2]]/2
        dj=axis==1 ? dx[J[1]]/2 : dy[J[2]]/2
        face=axis==1 ? dy[I[2]] : dx[I[1]]
        a,b=velocity_index[I],velocity_index[J]
        if a>0 && b>0
            h=μ*face/(di+dj);H[a,a]+=h;H[b,b]+=h;H[a,b]-=h;H[b,a]-=h
            push!(viscous_connections,(a,b,h,di/(di+dj)))
        elseif a>0
            H[a,a]+=μ*face/di
            push!(viscous_connections,(a,0,μ*face/di,1.))
        elseif b>0
            H[b,b]+=μ*face/dj
            push!(viscous_connections,(b,0,μ*face/dj,1.))
        end
        p,q=potential_index[I],potential_index[J]
        p>0 && q>0 || return
        push!(g,face/(di/sigma[I]+dj/sigma[J]));r=length(g)
        push!(half_resistances,(di/(sigma[I]*face),dj/(sigma[J]*face)))
        append!(Drow,[r,r]);append!(Dcol,[p,q]);append!(Dval,[-1.,1.])
        # z-hat cross B = (-By,Bx,0).
        for (cell,c,d) in ((I,a,di),(J,b,dj))
            if c>0
                value=(axis==1 ? -fields[cell][2] : fields[cell][1])*d
                push!(Erow,r);push!(Ecol,c);push!(Eval,value)
            end
        end
        push!(edge_cells,(I,J))
    end
    for j in 1:ny,i in 1:nx
        I=CartesianIndex(i,j)
        i<nx && edge(I,CartesianIndex(i+1,j),1)
        j<ny && edge(I,CartesianIndex(i,j+1),2)
    end
    periodic_y && foreach(i->edge(CartesianIndex(i,ny),CartesianIndex(i,1),2,true),1:nx)
    for I in fluid
        i,j=Tuple(I);a=velocity_index[I]
        if i==1 || i==nx
            h=2μ*dy[j]/dx[i];H[a,a]+=h;push!(viscous_connections,(a,0,h,1.))
        end
        if !periodic_y && (j==1 || j==ny)
            h=2μ*dx[i]/dy[j];H[a,a]+=h;push!(viscous_connections,(a,0,h,1.))
        end
    end
    D=sparse(Drow,Dcol,Dval,length(g),np);E=sparse(Erow,Ecol,Eval,length(g),nv);G=spdiagm(0=>g)
    # Fix one gauge per connected conductor component; isolated conductor
    # cells also have a gauge, avoiding artificial leakage conductance.
    adjacency=[Int[] for _ in 1:np]
    for (I,J) in edge_cells
        p,q=potential_index[I],potential_index[J];push!(adjacency[p],q);push!(adjacency[q],p)
    end
    visited=falses(np);gauges=Int[]
    for p in 1:np
        visited[p] && continue
        push!(gauges,p);stack=[p];visited[p]=true
        while !isempty(stack)
            q=pop!(stack)
            for r in adjacency[q]
                if !visited[r];visited[r]=true;push!(stack,r);end
            end
        end
    end
    free_phi=setdiff(1:np,gauges);Df=D[:,free_phi]
    C=E'*G*Df;K=[H+E'*G*E -C;-C' Df'*G*Df]
    volume=[areas[I] for I in fluid];rhs=vcat(volume,zeros(length(free_phi)))
    # Symmetric diagonal equilibration retains the physical equations but
    # avoids velocity/potential units setting the factorization scale.
    scale=1 ./sqrt.(diag(K));S=spdiagm(0=>scale)
    factor=cholesky(Symmetric(S*K*S));state=S*(factor\(S*rhs))
    Et=sparse(transpose(E));Dft=sparse(transpose(Df))
    for _ in 1:3
        velocity=view(state,1:nv);potential=view(state,nv+1:length(state))
        current=g.*(compensated_product(E,velocity)-compensated_product(Df,potential))
        # Form the defect using the viscous force and the resolved current.
        # The assembled magnetic blocks lose the small drag in this subtraction
        # when the flow is close to current-free in a strong transverse field.
        residual=vcat(volume-compensated_product(H,velocity)-compensated_product(Et,current),
            compensated_product(Dft,current))
        state+=S*(factor\(S*residual))
    end
    u=state[1:nv];unit_mean=dot(volume,u)/sum(volume)
    unit_mean>0 || error("nonpositive duct mobility")
    gradient=U/unit_mean;state.*=gradient;u=state[1:nv]
    phi=zeros(np);phi[free_phi]=state[nv+1:end]
    emf=compensated_product(E,u);current=g.*(emf-compensated_product(D,phi))
    joule=sum(current.^2 ./g);viscous=dot(u,H*u);work=gradient*dot(volume,u)
    lorentz=dot(current,emf)
    charge=D'*current
    vmap=zeros(nx,ny);pmap=fill(NaN,nx,ny)
    for (i,I) in enumerate(fluid);vmap[I]=u[i];end
    for (i,I) in enumerate(conductor);pmap[I]=phi[i];end
    joule_map=zeros(nx,ny);viscous_map=zeros(nx,ny)
    for (edge,(I,J)) in enumerate(edge_cells)
        ri,rj=half_resistances[edge]
        joule_map[I]+=current[edge]^2*ri;joule_map[J]+=current[edge]^2*rj
    end
    for (a,b,h,fraction) in viscous_connections
        heat=h*(u[a]-(b==0 ? 0. : u[b]))^2
        viscous_map[fluid[a]]+=fraction*heat
        b>0 && (viscous_map[fluid[b]]+=(1-fraction)*heat)
    end
    max(abs(sum(joule_map)-joule),abs(sum(viscous_map)-viscous))<=1e-12*max(work,floatmin(Float64)) ||
        error("resolved hydraulic dissipation does not integrate to the independently measured work")
    u0=H\volume;gradient0=U/(dot(volume,u0)/sum(volume))
    (;velocity_m_s=vmap,potential_V=pmap,pressure_gradient_Pa_m=gradient,
        hydrodynamic_gradient_Pa_m=gradient0,mhd_excess_gradient_Pa_m=gradient-gradient0,
        flow_m3_s=U*sum(volume),joule_W_m=joule,viscous_W_m=viscous,
        joule_heat_W_m=joule_map,viscous_heat_W_m=viscous_map,
        lorentz_work_W_m=lorentz,pump_work_W_m=work,
        mechanical_energy_relative_defect=abs(work-viscous-joule)/max(work,floatmin(Float64)),
        electric_energy_relative_defect=abs(lorentz-joule)/max(abs(lorentz),joule,floatmin(Float64)),
        charge_relative_defect=norm(charge)/max(norm(current),floatmin(Float64)),
        model="inductionless fully developed laminar duct with resolved conducting walls",
        source="https://ukaea.github.io/PROCESS/source/reference/process/models/blankets/blanket_library/")
end

"""Exact parallel-plate Hartmann pressure gradient at zero imposed E.

`half_width_m` is in the magnetic-field direction. This is an independent
analytic benchmark, not a substitute for the resolved wall-current solve.
"""
function hartmann_short_circuit_gradient(half_width_m,viscosity_Pa_s,conductivity_S_m,B_T,velocity_m_s)
    a,μ,σ,B,U=Float64.((half_width_m,viscosity_Pa_s,conductivity_S_m,B_T,velocity_m_s))
    a>0 && μ>0 && σ>0 && U>=0 && all(isfinite,(a,μ,σ,B,U)) || throw(ArgumentError("Hartmann parameters"))
    Ha=abs(B)*a*sqrt(σ/μ)
    if Ha<1e-3
        return 3μ*U/a^2*(1+2Ha^2/5-Ha^4/525)
    end
    σ*B^2*U/(1-tanh(Ha)/Ha)
end

"""Nested tanh mesh with the same physical endpoints and fixed clustering.

Keeping `strength` fixed while doubling the cell count refines both the
core and the Hartmann layers. The caller must compare the first-cell width
with a/Ha and demonstrate convergence; clustering alone is not a certificate.
"""
function wall_clustered_edges(half_width_m,cells;strength=4.)
    isfinite(half_width_m)&&half_width_m>0 && cells>=4 && iseven(cells) &&
        isfinite(strength)&&0<=strength<=12 || throw(ArgumentError("invalid clustered duct grid"))
    t=collect(range(-1.,1.;length=cells+1))
    edges=strength==0 ? half_width_m*t : half_width_m*tanh.(strength*t)/tanh(strength)
    edges[1]=-half_width_m;edges[end]=half_width_m
    all(>(0),diff(edges)) || throw(ArgumentError("duct layers are below floating-point mesh resolution"))
    edges
end

"""Exact Hartmann cell-average velocity and wall shear, stable at large Ha."""
function hartmann_short_circuit_profile(edges,viscosity_Pa_s,conductivity_S_m,B_T,velocity_m_s)
    x=Float64.(edges);a=last(x)
    first(x)==-a && all(>(0),diff(x)) || throw(ArgumentError("symmetric Hartmann interval required"))
    gradient=hartmann_short_circuit_gradient(a,viscosity_Pa_s,conductivity_S_m,B_T,velocity_m_s)
    Ha=abs(B_T)*a*sqrt(conductivity_S_m/viscosity_Pa_s)
    if Ha<1e-3
        # The regular Ha^4 expansion avoids subtracting cosh values or
        # changing global BigFloat precision inside concurrent plant solves.
        moment(lo,hi,p)=sum((hi/a)^k*(lo/a)^(p-k) for k in 0:p)/(p+1)
        velocity=map(zip(x[1:end-1],x[2:end])) do (lo,hi)
            m2,m4,m6=(moment(lo,hi,p) for p in (2,4,6))
            velocity_m_s*(1.5*(1-m2)+Ha^2*(-5m4+6m2-1)/40+
                Ha^4*(-35m6+105m4-81m2+11)/8400)
        end
    else
        ratio(t)=sign(t)*(exp(Ha*(abs(t)-1))-exp(-Ha*(abs(t)+1)))/(1+exp(-2Ha))
        factor=velocity_m_s/(1-tanh(Ha)/Ha)
        velocity=[factor*(1-a*(ratio(hi/a)-ratio(lo/a))/(Ha*(hi-lo)))
            for (lo,hi) in zip(x[1:end-1],x[2:end])]
    end
    wall_shear=Ha==0 ? 3viscosity_Pa_s*velocity_m_s/a :
        gradient*a*tanh(Ha)/Ha
    (;mean_velocity_m_s=velocity,wall_shear_Pa=wall_shear,pressure_gradient_Pa_m=gradient,Hartmann=Ha)
end

"""Darcy-Weisbach pressure loss; laminar or Colebrook turbulent round pipe.

The transitional 2300 <= Re < 4000 range is explicitly unsupported, since
an arbitrary interpolation would conceal an unresolved flow regime.
"""
function darcy_pressure_drop(;length_m,diameter_m,density_kg_m3,viscosity_Pa_s,
    velocity_m_s,roughness_m=0.,minor_loss_coefficient=0.)
    all(x->isfinite(x)&&x>0,(length_m,diameter_m,density_kg_m3,viscosity_Pa_s,velocity_m_s)) &&
        isfinite(roughness_m) && 0<=roughness_m<diameter_m && isfinite(minor_loss_coefficient) &&
        minor_loss_coefficient>=0 || throw(ArgumentError("invalid pipe parameters"))
    Re=density_kg_m3*velocity_m_s*diameter_m/viscosity_Pa_s
    if Re<2300
        f=64/Re
    elseif Re>=4000
        invsqrt=7.
        for _ in 1:30
            next=-2log10(roughness_m/(3.7diameter_m)+2.51invsqrt/Re)
            abs(next-invsqrt)<4eps(invsqrt) && (invsqrt=next;break)
            invsqrt=next
        end
        f=inv(invsqrt^2)
    else
        throw(DomainError(Re,"transitional pipe flow needs a validated closure"))
    end
    pressure=(f*length_m/diameter_m+minor_loss_coefficient)*density_kg_m3*velocity_m_s^2/2
    flow=π*diameter_m^2/4*velocity_m_s
    (;Reynolds=Re,Darcy_factor=f,pressure_drop_Pa=pressure,hydraulic_power_W=pressure*flow,flow_m3_s=flow)
end
