# Parameterized numerical primitive. Included by a caller which binds `F` to
# FusionConceptStage01; this file alone does not register any model.
using LinearAlgebra

function corrected_tetrahedral_flux(values)
    field,coordinates,connectivity,velocity,mesh_velocity,diffusivity,boundary,
        boundary_vertices,boundary_kinds,periodic_pair_vertices,region_ids=values
    all(isinteger,connectivity) && all(isinteger,boundary_vertices) &&
        all(isinteger,boundary_kinds) && all(isinteger,periodic_pair_vertices) &&
        all(isinteger,region_ids) || throw(ArgumentError("non-integral mesh declaration"))
    mesh=F.simplex_geometry(coordinates,Int.(connectivity);region_ids=Int.(region_ids))
    mesh.dimension==3 || throw(ArgumentError("tetrahedral 3-D mesh required"))
    nc=length(mesh.cell_measures);nf=length(mesh.face_owner)
    q=Float64.(vec(field));u=Matrix{Float64}(velocity);w=Matrix{Float64}(mesh_velocity);D=Float64.(vec(diffusivity))
    length(q)==nc && size(u)==(3,nc) && size(w)==size(mesh.coordinates) && length(D)==nc ||
        throw(DimensionMismatch("field, velocity or diffusivity shape mismatch"))
    all(isfinite,q) && all(isfinite,u) && all(isfinite,w) && all(isfinite,D) && all(>=(0),D) ||
        throw(ArgumentError("nonfinite field or negative diffusivity"))
    all(j->w[:,j]==w[:,1],axes(w,2)) || throw(ArgumentError("rigid mesh translation required"))
    all(==(D[1]),D) || throw(ArgumentError("spatially uniform scalar diffusivity required"))
    names=Dict(1=>"wall",2=>"open",3=>"periodic")
    all(x->haskey(names,Int(x)),boundary_kinds) || throw(ArgumentError("unknown face kind"))
    size(periodic_pair_vertices,1)==3 && iseven(size(periodic_pair_vertices,2)) ||
        throw(ArgumentError("periodic face vertices must form pairs"))
    pairs=[Dict("face_a"=>collect(Int.(periodic_pair_vertices[:,j])),
                "face_b"=>collect(Int.(periodic_pair_vertices[:,j+1])))
           for j in 1:2:size(periodic_pair_vertices,2)]
    metadata=Dict{String,Any}("boundary_faces"=>[collect(Int.(boundary_vertices[:,i])) for i in axes(boundary_vertices,2)],
        "boundary_kinds"=>[names[Int(i)] for i in boundary_kinds],"periodic_pairs"=>pairs)
    kinds,periodic,_=F.Physics.spatial_boundary_map(mesh,metadata)
    b=vec(F.Physics.spatial_boundary_components(boundary,(),nf,"boundary values"))
    all(isfinite,b) || throw(ArgumentError("nonfinite boundary trace"))
    lookup=Dict{Int,Tuple{Int,Vector{Float64}}}()
    for p in periodic
        a,c=p.face_a,p.face_b;shift=p.shift
        A=mesh.coordinates[:,mesh.face_vertices[:,a]]
        B=mesh.coordinates[:,mesh.face_vertices[:,c]].+shift
        scale=max(1.,norm(shift))
        all(i->minimum(norm(A[:,i]-B[:,j]) for j in axes(B,2))<=1e-10*scale,axes(A,2)) ||
            throw(ArgumentError("periodic triangles are not translations"))
        norm(mesh.face_area_vectors[:,a]+mesh.face_area_vectors[:,c])<=1e-10*max(mesh.face_measures[a],mesh.face_measures[c]) ||
            throw(ArgumentError("periodic area vectors differ"))
        lookup[a]=(c,shift);lookup[c]=(a,-shift)
    end
    rows=[Vector{Vector{Float64}}() for _ in 1:nc];rhs=[Float64[] for _ in 1:nc]
    function add!(i,d,dq)
        n=norm(d);n>0 || throw(ArgumentError("zero gradient direction"))
        push!(rows[i],d./n);push!(rhs[i],dq/n)
    end
    for f in 1:nf
        i=mesh.face_owner[f];j=mesh.face_neighbor[f]
        if j!=0
            d=mesh.cell_centers[:,j]-mesh.cell_centers[:,i]
            add!(i,d,q[j]-q[i]);add!(j,-d,q[i]-q[j])
        elseif kinds[f]==:open
            add!(i,mesh.face_centers[:,f]-mesh.cell_centers[:,i],b[f]-q[i])
        elseif kinds[f]==:wall
            add!(i,mesh.face_area_vectors[:,f],0.)
        elseif kinds[f]==:periodic
            other,shift=lookup[f];j=mesh.face_owner[other]
            add!(i,mesh.cell_centers[:,j]+shift-mesh.cell_centers[:,i],q[j]-q[i])
        else
            throw(ArgumentError("unknown face boundary"))
        end
    end
    grad=zeros(3,nc)
    for i in 1:nc
        A=reduce(vcat,(permutedims(row) for row in rows[i]))
        rank(A)==3 || throw(ArgumentError("gradient stencil does not span 3-D"))
        grad[:,i]=A\rhs[i]
    end
    adv=zeros(nf);diff=zeros(nf);done=falses(nf)
    function flux!(f,i,j,d,qn,gf)
        S=mesh.face_area_vectors[:,f];den=dot(S,d);den>0 || throw(ArgumentError("face direction is not outward"))
        scale=dot(S,S)/den;E=scale*d
        diff[f]=-D[i]*(scale*(qn-q[i])+dot(S-E,gf))
        uf=j==0 ? u[:,i] : (u[:,i]+u[:,j])/2
        rel=dot(uf-w[:,1],S);adv[f]=rel*(rel>=0 ? q[i] : qn)
    end
    function face_gradient(f,i,j,shift)
        normal=mesh.face_area_vectors[:,f]/mesh.face_measures[f]
        di=dot(mesh.face_centers[:,f]-mesh.cell_centers[:,i],normal)
        dj=dot(mesh.cell_centers[:,j]+shift-mesh.face_centers[:,f],normal)
        di>0 && dj>0 || throw(ArgumentError("face is not between projected cell centers"))
        (dj*grad[:,i]+di*grad[:,j])/(di+dj)
    end
    for f in 1:nf
        done[f] && continue
        i=mesh.face_owner[f];j=mesh.face_neighbor[f]
        if j!=0
            flux!(f,i,j,mesh.cell_centers[:,j]-mesh.cell_centers[:,i],q[j],face_gradient(f,i,j,zeros(3)))
        elseif kinds[f]==:open
            flux!(f,i,0,mesh.face_centers[:,f]-mesh.cell_centers[:,i],b[f],grad[:,i])
        elseif kinds[f]==:periodic
            other,shift=lookup[f];j=mesh.face_owner[other]
            flux!(f,i,j,mesh.cell_centers[:,j]+shift-mesh.cell_centers[:,i],q[j],face_gradient(f,i,j,shift))
            adv[other]=-adv[f];diff[other]=-diff[f];done[other]=true
        end
        done[f]=true
    end
    return (advective=adv,diffusive=diff,mesh=mesh,gradient=grad)
end
