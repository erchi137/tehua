"""A surface of revolution and piecewise-linear current-potential basis.

The meridional profile and basis values are physical design inputs.  The
polygonal loops, mesh and quadrature are generated execution data.  Open
profiles have two circular physical boundaries; closed profiles are tori.
The implemented potential varies along the meridian and is constant around a
ring. It is not a general non-axisymmetric surface-current representation.
"""
abstract type AbstractSurfaceDesign end

struct RevolvedSurfaceDesign <: AbstractSurfaceDesign
    profile_rz::Matrix{Float64}       # 2 × N physical knots, r > 0
    closed::Bool
    potential_basis::Matrix{Float64} # N × M, dimensionless; current coefficients in A
    center::Vector{Float64}          # axis is parallel to z
    wire_radius::Float64             # explicit softened source model
end

function _r3_orientation(a,b,c)
    (b[1]-a[1])*(c[2]-a[2])-(b[2]-a[2])*(c[1]-a[1])
end
function _r3_segments_intersect(a,b,c,d,tol)
    x1=_r3_orientation(a,b,c);x2=_r3_orientation(a,b,d)
    x3=_r3_orientation(c,d,a);x4=_r3_orientation(c,d,b)
    on(p,q,r)=abs(_r3_orientation(p,q,r))<=tol &&
        min(p[1],q[1])-tol<=r[1]<=max(p[1],q[1])+tol &&
        min(p[2],q[2])-tol<=r[2]<=max(p[2],q[2])+tol
    ((x1>tol && x2< -tol)||(x1< -tol && x2>tol)) &&
        ((x3>tol && x4< -tol)||(x3< -tol && x4>tol)) && return true
    on(a,b,c)||on(a,b,d)||on(c,d,a)||on(c,d,b)
end
function RevolvedSurfaceDesign(profile::AbstractMatrix,closed::Bool,basis::AbstractMatrix;
                               center=[0.,0.,0.],wire_radius::Real)
    p=Matrix{Float64}(profile);b=Matrix{Float64}(basis);c=Float64.(center);a=Float64(wire_radius)
    size(p,1)==2 && size(p,2)>=(closed ? 3 : 2) || throw(ArgumentError("profile requires 2×N knots, N>=3 closed or N>=2 open"))
    size(b,1)==size(p,2) && size(b,2)>0 || throw(DimensionMismatch("each basis must give a value at each profile knot"))
    length(c)==3 && all(isfinite,p) && all(isfinite,b) && all(isfinite,c) && isfinite(a) && a>0 ||
        throw(ArgumentError("geometry, basis, center and positive core radius must be finite"))
    all(>(0),p[1,:]) || throw(ArgumentError("surface of revolution cannot touch or cross its axis"))
    n=size(p,2);ne=closed ? n : n-1
    scale=max(maximum(abs,p),1.0);tol=1e-12*scale^2
    edges=[(i, i==n ? 1 : i+1) for i in 1:ne]
    for (i,j) in edges
        norm(p[:,i]-p[:,j])>1e-10*scale || throw(ArgumentError("degenerate profile edge"))
    end
    for k in 1:ne, l in k+1:ne
        i,j=edges[k];u,v=edges[l]
        length(Set((i,j,u,v)))<4 && continue
        _r3_segments_intersect(p[:,i],p[:,j],p[:,u],p[:,v],tol) && throw(ArgumentError("self-intersecting meridian"))
    end
    if closed
        area=sum(p[1,i]*p[2,j]-p[1,j]*p[2,i] for (i,j) in edges)/2
        abs(area)>tol || throw(ArgumentError("closed profile encloses zero area"))
    end
    # Subtract the arbitrary potential gauge before testing independence.
    b .-= b[1:1,:]
    slopes=reduce(vcat,[reshape(b[j,:]-b[i,:],1,:) for (i,j) in edges])
    rank(slopes)==size(b,2) || throw(ArgumentError("current-potential basis contains a zero or dependent mode"))
    RevolvedSurfaceDesign(p,closed,b,c,a)
end

"""Physical identity excludes mesh/quadrature and includes external physical inputs.

No floating-point tolerance or output similarity is used to merge designs.
The caller must supply all other semantic physical inputs (including initial
currents) for whole-design identity.
"""
function revolved_design_identity(d::RevolvedSurfaceDesign,physical_inputs)
    (geometry=:revolved_polyline,profile=copy(d.profile_rz),closed=d.closed,
     basis=copy(d.potential_basis),center=copy(d.center),wire_radius=d.wire_radius,
     physical_inputs=deepcopy(physical_inputs))
end
function revolved_evaluation_identity(d::RevolvedSurfaceDesign,physical_inputs,discretization,model,task)
    (design=revolved_design_identity(d,physical_inputs),discretization=deepcopy(discretization),
     model=deepcopy(model),task=deepcopy(task))
end

"""Discretize the streamfunction into individually closed, oriented rings.

Current on each ring for mode m is the oriented -Δψ_m.  Each closed ring has
zero endpoint divergence independently, including at an open profile boundary.
This is a piecewise-constant meridional quadrature, not a proof of convergence.
"""
function revolved_surface_rings(d::RevolvedSurfaceDesign;meridian_subdivisions::Integer,azimuth_segments::Integer)
    meridian_subdivisions>=1 && azimuth_segments>=3 || throw(ArgumentError("positive meridian subdivisions and at least three azimuth segments required"))
    n=size(d.profile_rz,2);ne=d.closed ? n : n-1
    result=NamedTuple[]
    for i in 1:ne
        j=i==n ? 1 : i+1
        delta=-(d.potential_basis[j,:]-d.potential_basis[i,:])/meridian_subdivisions
        for k in 1:meridian_subdivisions
            t=(k-0.5)/meridian_subdivisions
            r,z=(1-t).*d.profile_rz[:,i] .+ t.*d.profile_rz[:,j]
            ring=zeros(3,2*azimuth_segments)
            for q in 1:azimuth_segments
                theta0=2π*(q-1)/azimuth_segments;theta1=2π*q/azimuth_segments
                ring[:,2q-1].=d.center.+[r*cos(theta0),r*sin(theta0),z]
                ring[:,2q].=d.center.+[r*cos(theta1),r*sin(theta1),z]
            end
            _em_validate_closed_wire(em_segments(ring))
            push!(result,(segments=ring,weights=copy(delta),profile_edge=i))
        end
    end
    result
end

function revolved_box_mesh(bounds::AbstractMatrix, subdivisions::Integer)
    size(bounds)==(3,2) && all(isfinite,bounds) && all(bounds[:,2].>bounds[:,1]) ||
        throw(ArgumentError("physical box bounds must be a finite 3×2 matrix with upper > lower"))
    subdivisions>=1 || throw(ArgumentError("box subdivisions must be positive"))
    n=Int(subdivisions); X=zeros(3,(n+1)^3)
    index(i,j,k)=1+i+(n+1)*j+(n+1)^2*k
    for k in 0:n,j in 0:n,i in 0:n
        X[:,index(i,j,k)].=bounds[:,1].+([i,j,k]./n).*(bounds[:,2]-bounds[:,1])
    end
    cells=Vector{Vector{Int}}()
    # Freudenthal triangulation shares the same diagonal on adjoining faces.
    for k in 0:n-1,j in 0:n-1,i in 0:n-1
        for perm in ((1,2,3),(1,3,2),(2,1,3),(2,3,1),(3,1,2),(3,2,1))
            cur=[i,j,k];nodes=[index(cur...)]
            for axis in perm
                cur=copy(cur);cur[axis]+=1;push!(nodes,index(cur...))
            end
            push!(cells,nodes)
        end
    end
    simplex_geometry(X,hcat(cells...))
end

_r3_rows(x,label)=begin
    x isa AbstractVector && !isempty(x) && all(r->r isa AbstractVector && length(r)==length(x[1]),x) ||
        throw(ArgumentError("$label must be nonempty, rectangular rows"))
    permutedims(hcat([Float64.(r) for r in x]...))
end

function semantic_add_surface_basis(d::RevolvedSurfaceDesign,values::AbstractVector)
    length(values)==size(d.potential_basis,1) || throw(DimensionMismatch("basis must match physical profile knots"))
    RevolvedSurfaceDesign(d.profile_rz,d.closed,hcat(d.potential_basis,Float64.(values));center=d.center,wire_radius=d.wire_radius)
end

surface_source_rings(d::RevolvedSurfaceDesign;kwargs...)=revolved_surface_rings(d;kwargs...)
