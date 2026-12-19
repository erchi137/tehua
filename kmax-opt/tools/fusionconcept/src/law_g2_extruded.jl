"""A piecewise-linear polygon extruded in z with a meridional potential basis.

The physical polygon and potential knots are design inputs. Ring subdivision
is numerical. This is an open-ended surface with no current crossing its ends;
non-axisymmetric potential variation and arbitrary 3-D lofts are not implied.
"""
struct ExtrudedSurfaceDesign <: AbstractSurfaceDesign
    polygon_xy::Matrix{Float64}
    z_knots::Vector{Float64}
    potential_basis::Matrix{Float64}
    center::Vector{Float64}
    wire_radius::Float64
end
function ExtrudedSurfaceDesign(polygon::AbstractMatrix,z::AbstractVector,basis::AbstractMatrix;
                               center=[0.,0.,0.],wire_radius::Real)
    p=Matrix{Float64}(polygon);zs=Float64.(z);b=Matrix{Float64}(basis);c=Float64.(center);a=Float64(wire_radius)
    size(p,1)==2 && size(p,2)>=3 || throw(ArgumentError("polygon requires 2×N vertices and N>=3"))
    length(zs)>=2 && size(b,1)==length(zs) && size(b,2)>0 || throw(DimensionMismatch("basis values must match extrusion knots"))
    length(c)==3 && all(isfinite,p) && all(isfinite,zs) && all(isfinite,b) && all(isfinite,c) && isfinite(a) && a>0 || throw(ArgumentError("extrusion data must be finite and core radius positive"))
    all(diff(zs).>0) || throw(ArgumentError("extrusion knots must increase"))
    n=size(p,2);scale=max(maximum(abs,p),1.);tol=1e-12*scale^2
    edges=[(i,mod1(i+1,n)) for i in 1:n]
    for (i,j) in edges
        norm(p[:,i]-p[:,j])>1e-10*scale || throw(ArgumentError("degenerate polygon edge"))
    end
    for i in 1:n,j in i+1:n
        a0,a1=edges[i];b0,b1=edges[j]
        length(Set((a0,a1,b0,b1)))<4 && continue
        _r3_segments_intersect(p[:,a0],p[:,a1],p[:,b0],p[:,b1],tol) && throw(ArgumentError("self-intersecting polygon"))
    end
    abs(sum(p[1,i]*p[2,j]-p[1,j]*p[2,i] for (i,j) in edges))>tol || throw(ArgumentError("polygon has zero area"))
    b .-= b[1:1,:]
    rank(diff(b;dims=1))==size(b,2) || throw(ArgumentError("extruded current-potential basis is dependent"))
    ExtrudedSurfaceDesign(p,zs,b,c,a)
end
function surface_source_rings(d::ExtrudedSurfaceDesign;meridian_subdivisions::Integer,azimuth_segments::Integer)
    meridian_subdivisions>=1 && azimuth_segments>=3 || throw(ArgumentError("invalid source discretization"))
    n=size(d.polygon_xy,2);per_edge=max(1,cld(azimuth_segments,n));result=NamedTuple[]
    for i in 1:length(d.z_knots)-1
        delta=-(d.potential_basis[i+1,:]-d.potential_basis[i,:])/meridian_subdivisions
        for k in 1:meridian_subdivisions
            t=(k-.5)/meridian_subdivisions;z=(1-t)*d.z_knots[i]+t*d.z_knots[i+1]
            ring=zeros(3,2*n*per_edge);q=0
            for edge in 1:n
                p=d.polygon_xy[:,edge];v=d.polygon_xy[:,mod1(edge+1,n)]-p
                for j in 1:per_edge
                    q+=1; a=p.+((j-1)/per_edge).*v;b=p.+(j/per_edge).*v
                    ring[:,2q-1].=d.center.+[a[1],a[2],z]
                    ring[:,2q].=d.center.+[b[1],b[2],z]
                end
            end
            _em_validate_closed_wire(em_segments(ring))
            push!(result,(segments=ring,weights=copy(delta),profile_edge=i))
        end
    end
    result
end

function semantic_add_surface_basis(d::ExtrudedSurfaceDesign,values::AbstractVector)
    length(values)==size(d.potential_basis,1) || throw(DimensionMismatch("basis must match physical extrusion knots"))
    ExtrudedSurfaceDesign(d.polygon_xy,d.z_knots,hcat(d.potential_basis,Float64.(values));center=d.center,wire_radius=d.wire_radius)
end
