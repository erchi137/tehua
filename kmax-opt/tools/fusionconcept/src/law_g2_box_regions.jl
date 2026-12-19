"""Derive one conforming tetrahedral box split by declared x interfaces.

Each interface connects the two explicitly named adjacent regions; there is no
implicit transport or material exchange through it.
"""
function surface_partitioned_box_mesh(bounds::AbstractMatrix,subdivisions::Integer,interfaces::AbstractVector)
    size(bounds)==(3,2) && all(isfinite,bounds) && all(bounds[:,2].>bounds[:,1]) || throw(ArgumentError("invalid physical box bounds"))
    n=Int(subdivisions);n>=1 || throw(ArgumentError("box subdivisions must be positive"))
    cuts=Float64.(interfaces);all(isfinite,cuts) && issorted(cuts) && length(unique(cuts))==length(cuts) && all(x->bounds[1,1]<x<bounds[1,2],cuts) || throw(ArgumentError("region interfaces must be strictly ordered inside box bounds"))
    edges=vcat(bounds[1,1],cuts,bounds[1,2]);nx=n*(length(edges)-1)
    xx=Float64[]
    for i in 1:length(edges)-1
        append!(xx,[edges[i]+(edges[i+1]-edges[i])*j/n for j in 0:n-1])
    end
    push!(xx,edges[end]);X=zeros(3,(nx+1)*(n+1)^2)
    index(i,j,k)=1+i+(nx+1)*j+(nx+1)*(n+1)*k
    for k in 0:n,j in 0:n,i in 0:nx
        X[:,index(i,j,k)].=[xx[i+1],bounds[2,1]+(bounds[2,2]-bounds[2,1])*j/n,bounds[3,1]+(bounds[3,2]-bounds[3,1])*k/n]
    end
    cells=Vector{Vector{Int}}();region_ids=Int[]
    for k in 0:n-1,j in 0:n-1,i in 0:nx-1
        for perm in ((1,2,3),(1,3,2),(2,1,3),(2,3,1),(3,1,2),(3,2,1))
            cur=[i,j,k];nodes=[index(cur...)]
            for axis in perm;cur=copy(cur);cur[axis]+=1;push!(nodes,index(cur...));end
            push!(cells,nodes);push!(region_ids,div(i,n)+1)
        end
    end
    simplex_geometry(X,hcat(cells...);region_ids)
end
