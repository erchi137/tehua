"""Conforming HEX8 mesh, with three translational degrees of freedom per node.

Local nodes: (-,-,-),(+,-,-),(+,+,-),(-,+,-),(-,-,+),(+,-,+),(+,+,+),(-,+,+).
All coordinates and loads use SI. An inverted or degenerate element is an
error. This is a small-strain model; geometric buckling, plasticity, creep
and contact require their own constitutive and equilibrium formulations.
"""
struct HexMesh
    coordinates::Matrix{Float64}
    cells::Matrix{Int}
    function HexMesh(coordinates,cells)
        size(coordinates,1)==3 && size(cells,1)==8 && size(cells,2)>0 &&
            all(isfinite,coordinates) && all(i->1<=i<=size(coordinates,2),cells) &&
            all(c->allunique(c),eachcol(cells)) || throw(ArgumentError("invalid HEX8 mesh"))
        new(Matrix{Float64}(coordinates),Matrix{Int}(cells))
    end
end

struct ElasticMaterial
    young_Pa::Float64
    poisson::Float64
    expansion_per_K::Float64
    yield_Pa::Float64
    function ElasticMaterial(young_Pa,poisson;expansion_per_K=0.0,yield_Pa=Inf)
        isfinite(young_Pa) && young_Pa>0 && isfinite(poisson) && -1<poisson<0.5 &&
            isfinite(expansion_per_K) && yield_Pa>0 || throw(ArgumentError("invalid elastic material"))
        new(young_Pa,poisson,expansion_per_K,yield_Pa)
    end
end

"""Necessary von Mises stress (Pa) from two orthogonal in-plane normal strains.
For the same isotropic elastic point with isotropic thermal expansion,
sigma_x - sigma_y = 2G (exx - eyy). Minimizing over all missing normal
and shear stresses gives sqrt(3)/2 times its magnitude. Absolute strain
error bounds may reduce this lower bound, never certify a pass. For an
incremental strain measurement this bounds the stress *increment* only.
"""
function normal_strain_stress_floor(material::ElasticMaterial,exx,eyy;absolute_errors=(0.,0.))
    length(absolute_errors)==2 && all(x->x isa Real && isfinite(x) && x>=0,absolute_errors) &&
        all(x->x isa Real && isfinite(x),(exx,eyy)) || throw(ArgumentError("invalid in-plane strain or error"))
    contrast=max(0.,abs(exx-eyy)-sum(absolute_errors))
    sqrt(3.)/2 * (material.young_Pa/(1+material.poisson)) * contrast
end

function elasticity_matrix(material::ElasticMaterial;young_direction=0.0,poisson_direction=0.0)
    E,ν=material.young_Pa,material.poisson
    μ=E/(2(1+ν));λ=E*ν/((1+ν)*(1-2ν))
    dμ=young_direction/(2(1+ν))-E*poisson_direction/(2(1+ν)^2)
    dλ=young_direction*ν/((1+ν)*(1-2ν))+
        E*(1+2ν^2)*poisson_direction/((1+ν)^2*(1-2ν)^2)
    D=zeros(6,6);dD=zeros(6,6)
    D[1:3,1:3].=λ;dD[1:3,1:3].=dλ
    for i in 1:3
        D[i,i]+=2μ;dD[i,i]+=2dμ
        D[i+3,i+3]=μ;dD[i+3,i+3]=dμ
    end
    (;D,dD)
end

const HEX_SIGNS = [-1 1 1 -1 -1 1 1 -1;
                   -1 -1 1 1 -1 -1 1 1;
                   -1 -1 -1 -1 1 1 1 1]
const HEX_GAUSS = [(x,y,z) for z in (-1/sqrt(3.),1/sqrt(3.))
    for y in (-1/sqrt(3.),1/sqrt(3.)) for x in (-1/sqrt(3.),1/sqrt(3.))]

function hex_shape(point)
    N=zeros(8);dN=zeros(8,3)
    for a in 1:8
        s=HEX_SIGNS[:,a]
        N[a]=prod(1+s[i]*point[i] for i in 1:3)/8
        for i in 1:3
            dN[a,i]=s[i]*prod(1+s[j]*point[j] for j in 1:3 if j!=i)/8
        end
    end
    N,dN
end

function strain_matrix(grad)
    strain_matrix!(zeros(6,24),grad)
end

function strain_matrix!(B,grad)
    fill!(B,0.0)
    for a in 1:8
        x,y,z=grad[a,1],grad[a,2],grad[a,3];i=3a-2
        B[1,i]=x;B[2,i+1]=y;B[3,i+2]=z
        B[4,i]=y;B[4,i+1]=x
        B[5,i+1]=z;B[5,i+2]=y
        B[6,i]=z;B[6,i+2]=x
    end
    B
end

const HEX_REFERENCE = Tuple(hex_shape.(HEX_GAUSS))

function inverse_hex_jacobian!(out,J)
    a,b,c=J[1,1],J[1,2],J[1,3]
    d,e,f=J[2,1],J[2,2],J[2,3]
    g,h,i=J[3,1],J[3,2],J[3,3]
    out[1,1]=e*i-f*h; out[1,2]=c*h-b*i; out[1,3]=b*f-c*e
    out[2,1]=f*g-d*i; out[2,2]=a*i-c*g; out[2,3]=c*d-a*f
    out[3,1]=d*h-e*g; out[3,2]=b*g-a*h; out[3,3]=a*e-b*d
    determinant=a*out[1,1]+b*out[2,1]+c*out[3,1]
    determinant>0 && isfinite(determinant) || throw(DomainError(determinant,"inverted or degenerate HEX8"))
    out ./= determinant
    determinant
end

hex_primal_workspace()=(;X=zeros(3,8),offset=zeros(3,8),J=zeros(3,3),invJ=zeros(3,3),
    grad=zeros(8,3),average=zeros(24),samples=ntuple(i->(;N=HEX_REFERENCE[i][1],
        B=zeros(6,24),point=zeros(3),dpoint=zeros(3)),8),determinants=zeros(8))

function hex_cuboid_half_lengths(offset)
    half=(offset[1,2]/2,offset[2,4]/2,offset[3,5]/2)
    all(>(0),half) || return nothing
    for a in 1:8,j in 1:3
        offset[j,a]==(HEX_SIGNS[j,a]>0 ? 2half[j] : 0.) || return nothing
    end
    determinant=prod(half)
    isfinite(determinant) && determinant>0 ? half : nothing
end

function hex_primal_quadrature!(work,mesh,nodes,bbar)
    for a in 1:8, j in 1:3
        work.X[j,a]=mesh.coordinates[j,nodes[a]]
        work.offset[j,a]=work.X[j,a]-work.X[j,1]
    end
    half=hex_cuboid_half_lengths(work.offset)
    fill!(work.average,0.0)
    for (i,q) in pairs(work.samples)
        derivative=HEX_REFERENCE[i][2]
        detJ=if half===nothing
            mul!(work.J,work.offset,derivative)
            determinant=inverse_hex_jacobian!(work.invJ,work.J)
            mul!(work.grad,derivative,work.invJ)
            determinant
        else
            for j in 1:3,a in 1:8
                work.grad[a,j]=derivative[a,j]/half[j]
            end
            prod(half)
        end
        work.determinants[i]=detJ
        strain_matrix!(q.B,work.grad)
        mul!(q.point,work.X,q.N)
        if bbar
            for j in 1:24
                work.average[j]+=(q.B[1,j]+q.B[2,j]+q.B[3,j])*detJ
            end
        end
    end
    volume=sum(work.determinants)
    if bbar
        work.average ./= volume
        for q in work.samples, j in 1:24
            correction=(work.average[j]-(q.B[1,j]+q.B[2,j]+q.B[3,j]))/3
            for i in 1:3
                q.B[i,j]+=correction
            end
        end
    end
    volume
end

function hex_quadrature(X,dX=zeros(3,8);bbar=true)
    # Jacobians are translation invariant. Local differences avoid subtracting
    # metre-scale coordinates to recover a thin element's dimensions.
    offsets=X.-view(X,:,1:1)
    doffsets=dX.-view(dX,:,1:1)
    samples=map(HEX_REFERENCE) do reference
        N,dN=reference
        J=offsets*dN;dJ=doffsets*dN
        determinant=det(J)
        determinant>0 && isfinite(determinant) || throw(DomainError(determinant,"inverted or degenerate HEX8"))
        invJ=inv(J);gradient=dN*invJ
        dgradient=-gradient*dJ*invJ
        ddeterminant=determinant*tr(invJ*dJ)
        (;N,point=X*N,dpoint=dX*N,determinant,ddeterminant,
            B=strain_matrix(gradient),dB=strain_matrix(dgradient),J)
    end
    volume=sum(q.determinant for q in samples)
    dvolume=sum(q.ddeterminant for q in samples)
    if bbar
        average=sum(vec(sum(q.B[1:3,:];dims=1))*q.determinant for q in samples)/volume
        daverage=(sum(vec(sum(q.dB[1:3,:];dims=1))*q.determinant+
            vec(sum(q.B[1:3,:];dims=1))*q.ddeterminant for q in samples)-average*dvolume)/volume
        for q in samples
            local_divergence=vec(sum(q.B[1:3,:];dims=1))
            dlocal=vec(sum(q.dB[1:3,:];dims=1))
            for k in 1:3
                q.B[k,:].+=(average-local_divergence)/3
                q.dB[k,:].+=(daverage-dlocal)/3
            end
        end
    end
    (;samples,volume,dvolume)
end

"""Grid generated by a physical map of three independent reference arrays."""
function structured_hex_mesh(u,v,w;map=(a,b,c)->(a,b,c))
    all(x->length(x)>=2 && all(isfinite,x) && all(>(0),diff(x)),(u,v,w)) ||
        throw(ArgumentError("strictly increasing mesh coordinates required"))
    nu,nv,nw=length(u),length(v),length(w)
    index(i,j,k)=i+nu*(j-1)+nu*nv*(k-1)
    coordinates=reduce(hcat,[collect(map(a,b,c)) for c in w for b in v for a in u])
    cells=Matrix{Int}(undef,8,(nu-1)*(nv-1)*(nw-1));e=0
    for k in 1:nw-1,j in 1:nv-1,i in 1:nu-1
        cells[:,e+=1]=[index(i,j,k),index(i+1,j,k),index(i+1,j+1,k),index(i,j+1,k),
            index(i,j,k+1),index(i+1,j,k+1),index(i+1,j+1,k+1),index(i,j+1,k+1)]
    end
    HexMesh(coordinates,cells)
end

function element_quality(mesh::HexMesh)
    determinants=Float64[];scaled=Float64[];volumes=Float64[]
    for cell in eachcol(mesh.cells)
        q=hex_quadrature(mesh.coordinates[:,cell])
        push!(volumes,q.volume)
        for sample in q.samples
            push!(determinants,sample.determinant)
            push!(scaled,sample.determinant/prod(norm(c) for c in eachcol(sample.J)))
        end
    end
    (;minimum_determinant=minimum(determinants),minimum_scaled_jacobian=minimum(scaled),volumes_m3=volumes)
end

element_material(materials::ElasticMaterial,e)=materials
element_material(materials::AbstractVector,e)=materials[e]
hex_dofs(nodes)=[3n-3+k for n in nodes for k in 1:3]

function merge_elasticity_batch!(batches,matrix)
    level=0
    # Merge equal-sized groups so each contribution is copied logarithmically.
    while !isempty(batches) && last(batches).level==level
        matrix=pop!(batches).matrix+matrix
        level+=1
    end
    push!(batches,(;level,matrix))
end

function complete_rigid_translation_blocks!(element)
    independent=view(element,1:21,1:21)
    for component in 1:3
        # The last node is dependent in the relative-displacement basis.
        # Form its coupling from the same reduced stiffness contributions.
        column=view(element,1:21,21+component)
        for i in 1:21
            v=-sum(view(independent,i,component:3:21))
            column[i]=v
            element[21+component,i]=v
        end
        for other in 1:component
            value=-sum(view(column,other:3:21))
            element[21+other,21+component]=value
            element[21+component,21+other]=value
        end
    end
    element
end

function symmetrize_element!(matrix)
    for j in axes(matrix,2), i in 1:j-1
        value=(matrix[i,j]+matrix[j,i])/2
        matrix[i,j]=value
        matrix[j,i]=value
    end
    matrix
end

# B-bar populates the three normal rows. The two shears for each
# Cartesian displacement are unchanged by that projection.
const HEX_SHEARS=((4,6),(4,5),(5,6))
@inline hex_shears(i)=HEX_SHEARS[mod1(i,3)]

function hex_stiffness!(ke,DB,B,D,detJ)
    @inbounds for b in 1:21
        x,y,z=B[1,b],B[2,b],B[3,b]
        DB[1,b]=D[1,1]*x+D[1,2]*y+D[1,3]*z
        DB[2,b]=D[2,1]*x+D[2,2]*y+D[2,3]*z
        DB[3,b]=D[3,1]*x+D[3,2]*y+D[3,3]*z
        for s in 4:6
            DB[s,b]=D[s,s]*B[s,b]
        end
        for a in 1:b
            s,t=hex_shears(a)
            product=B[1,a]*DB[1,b]+B[2,a]*DB[2,b]+B[3,a]*DB[3,b]+B[s,a]*DB[s,b]+B[t,a]*DB[t,b]
            ke[a,b]+=product*detJ
        end
    end
    nothing
end

@inline function hex_strain!(strain,B,u)
    fill!(strain,0.)
    @inbounds for a in eachindex(u)
        s,t=hex_shears(a)
        for i in (1,2,3,s,t)
            strain[i]+=B[i,a]*u[a]
        end
    end
end

@inline function hex_stress_force!(force,B,stress,detJ)
    @inbounds for a in eachindex(force)
        s,t=hex_shears(a)
        v=B[1,a]*stress[1]+B[2,a]*stress[2]+B[3,a]*stress[3]+B[s,a]*stress[s]+B[t,a]*stress[t]
        force[a]+=v*detJ
    end
end

"""Assemble 2x2x2 HEX8 elasticity and an analytic directional derivative.

The mean-dilatation B-bar projection avoids volumetric locking; all shear
terms retain full quadrature. Bending still requires a converged mesh.
Directions describe one scalar parameter and must include every dependence
of the prescribed fields (including their spatial dependence under mesh
motion). No finite difference or external automatic differentiation is used.
"""
function assemble_elasticity(mesh::HexMesh,materials;
    temperature=(x,e)->0.0,body_force=(x,e)->(0.,0.,0.),bbar=true,
    coordinate_direction=nothing,temperature_direction=nothing,body_force_direction=nothing,
    young_direction=nothing,poisson_direction=nothing,expansion_direction=nothing,
    stiffness_direction=true,element_batch_size::Int=262_144,element_partition_ends=nothing,threaded=true,
    compute_tangents::Bool=any(!isnothing,(coordinate_direction,temperature_direction,body_force_direction,
        young_direction,poisson_direction,expansion_direction)))
    coordinate_direction===nothing ||
        (size(coordinate_direction)==size(mesh.coordinates) && all(isfinite,coordinate_direction)) ||
        throw(ArgumentError("invalid mesh direction"))
    element_batch_size>0 || throw(ArgumentError("positive HEX8 assembly batch size required"))
    ne=size(mesh.cells,2);ndof=3size(mesh.coordinates,2)
    element_partition_ends===nothing || (!isempty(element_partition_ends) &&
        first(element_partition_ends)>0 && last(element_partition_ends)==ne &&
        all(>(0),diff(element_partition_ends))) ||
        throw(ArgumentError("HEX8 partitions must cover all elements in assembly order"))
    if !compute_tangents && threaded && Threads.nthreads()>1 && ne>=4096
        return threaded_elasticity(mesh,materials,temperature,body_force,bbar,element_batch_size,element_partition_ends)
    end
    assemble_elasticity_range(mesh,materials,1:ne;temperature,body_force,bbar,coordinate_direction,
        temperature_direction,body_force_direction,young_direction,poisson_direction,expansion_direction,
        stiffness_direction,element_batch_size,element_partition_ends,compute_tangents)
end

function assemble_elasticity_range(mesh,materials,elements;temperature,body_force,bbar,element_batch_size,
        element_partition_ends=nothing,compute_tangents=false,coordinate_direction=nothing,
        temperature_direction=nothing,body_force_direction=nothing,young_direction=nothing,
        poisson_direction=nothing,expansion_direction=nothing,stiffness_direction=false)
    ne=length(elements);ndof=3size(mesh.coordinates,2)
    rows=Vector{Int}(undef,min(ne,element_batch_size)*(24*25÷2));cols=similar(rows)
    values=Vector{Float64}(undef,length(rows));tangent_stiffness=compute_tangents && stiffness_direction
    dvalues=tangent_stiffness ? similar(values) : Float64[]
    batches=NamedTuple{(:level,:matrix),Tuple{Int,SparseMatrixCSC{Float64,Int}}}[]
    directional_batches=similar(batches,0)
    f=zeros(ndof);df=zeros(ndof);volumes=zeros(ne);dvolumes=zeros(ne)
    work=hex_primal_workspace()
    ke=zeros(24,24);dke=similar(ke);fe=zeros(24);dfe=similar(fe)
    strain=zeros(6);dstrain=zeros(6);thermal_stress=similar(strain)
    DB=zeros(6,24);integrand=zeros(24,24);thermal=zeros(24)
    zero_direction=zeros(3,8)
    material_cache=Dict{ElasticMaterial,Matrix{Float64}}()
    cursor=0;partition=1
    for (local_element,e) in enumerate(elements)
        nodes=view(mesh.cells,:,e)
        dofs=ntuple(i->3*(nodes[(i-1)÷3+1]-1)+(i-1)%3+1,24)
        material=element_material(materials,e)
        dquadrature=if compute_tangents
            direction=coordinate_direction===nothing ? zero_direction : coordinate_direction[:,nodes]
            hex_quadrature(mesh.coordinates[:,nodes],direction;bbar)
        else
            nothing
        end
        if compute_tangents
            volumes[local_element]=dquadrature.volume;dvolumes[local_element]=dquadrature.dvolume
            c=elasticity_matrix(material;young_direction=young_direction===nothing ? 0.0 : young_direction(e),
                poisson_direction=poisson_direction===nothing ? 0.0 : poisson_direction(e))
            D,dD=c.D,c.dD
        else
            volumes[local_element]=hex_primal_quadrature!(work,mesh,nodes,bbar)
            D=get!(material_cache,material) do
                elasticity_matrix(material).D
            end
            dD=nothing
        end
        fill!(ke,0.0);fill!(fe,0.0);fill!(dke,0.0);fill!(dfe,0.0)
        for i in eachindex(work.samples)
            q=compute_tangents ? dquadrature.samples[i] : work.samples[i]
            detJ=compute_tangents ? q.determinant : work.determinants[i]
            temp=temperature(q.point,e)
            expansion=material.expansion_per_K
            for j in 1:3; strain[j]=expansion*temp; end
            force=body_force(q.point,e)
            length(force)==3 && all(isfinite,force) && isfinite(temp) || throw(ArgumentError("invalid prescribed field"))
            mul!(thermal_stress,D,strain)
            if compute_tangents
                mul!(DB,D,q.B)
                mul!(integrand,transpose(q.B),DB)
                @. ke+=integrand*detJ
                mul!(thermal,transpose(q.B),thermal_stress)
                @. fe+=thermal*detJ
            else
                hex_stiffness!(ke,DB,q.B,D,detJ)
                hex_stress_force!(fe,q.B,thermal_stress,detJ)
            end
            for a in 1:8,k in 1:3
                fe[3a-3+k]+=q.N[a]*force[k]*detJ
            end
            if compute_tangents
                dtemp=temperature_direction===nothing ? 0.0 : temperature_direction(q.point,q.dpoint,e)
                dexpansion=expansion_direction===nothing ? 0.0 : expansion_direction(e)
                dforce=body_force_direction===nothing ? (0.,0.,0.) : body_force_direction(q.point,q.dpoint,e)
                length(dforce)==3 && all(isfinite,dforce) && isfinite(dtemp) || throw(ArgumentError("invalid prescribed field direction"))
                for j in 1:3; dstrain[j]=dexpansion*temp+expansion*dtemp; end
                dthermal=q.dB'*thermal_stress+q.B'*(dD*strain+D*dstrain)
                @. dfe+=dthermal*detJ+thermal*q.ddeterminant
                if tangent_stiffness
                    dDB=dD*q.B+D*q.dB
                    dke.+=(q.dB'*DB+q.B'*dDB)*detJ+integrand*q.ddeterminant
                end
                for a in 1:8,k in 1:3
                    dfe[3a-3+k]+=q.N[a]*(dforce[k]*detJ+force[k]*q.ddeterminant)
                end
            end
        end
        if compute_tangents
            symmetrize_element!(ke)
        else
            for b in 1:21,a in 1:b-1
                ke[b,a]=ke[a,b]
            end
        end
        complete_rigid_translation_blocks!(ke)
        tangent_stiffness && complete_rigid_translation_blocks!(symmetrize_element!(dke))
        for b in 1:24,a in 1:b
            cursor+=1
            rows[cursor],cols[cursor]=minmax(dofs[a],dofs[b])
            values[cursor]=ke[a,b]
            tangent_stiffness && (dvalues[cursor]=dke[a,b])
        end
        for i in eachindex(dofs)
            f[dofs[i]]+=fe[i]
            df[dofs[i]]+=dfe[i]
        end
        at_partition_end=element_partition_ends!==nothing && e==element_partition_ends[partition]
        if cursor==length(rows) || local_element==ne || at_partition_end
            entries=1:cursor
            ii=view(rows,entries);jj=view(cols,entries)
            merge_elasticity_batch!(batches,sparse(ii,jj,view(values,entries),ndof,ndof))
            if tangent_stiffness
                merge_elasticity_batch!(directional_batches,sparse(ii,jj,view(dvalues,entries),ndof,ndof))
            end
            cursor=0
        end
        at_partition_end && (partition+=1)
    end
    K=sparse(Symmetric(foldl(+, (b.matrix for b in batches)),:U))
    dK=tangent_stiffness ? sparse(Symmetric(foldl(+, (b.matrix for b in directional_batches)),:U)) : spzeros(ndof,ndof)
    (;K,force=f,dK,force_direction=df,
        volumes_m3=volumes,volume_directions_m3=dvolumes,bbar)
end

function threaded_elasticity(mesh,materials,temperature,body_force,bbar,element_batch_size,partition_ends)
    ne=size(mesh.cells,2);ndof=3size(mesh.coordinates,2)
    ends=partition_ends===nothing ? (ne,) : partition_ends
    chunks=UnitRange{Int}[]
    start=1;chunk_size=min(2048,element_batch_size)
    for stop in ends
        append!(chunks,(i:min(i+chunk_size-1,stop) for i in start:chunk_size:stop))
        start=stop+1
    end
    batches=NamedTuple{(:level,:matrix),Tuple{Int,SparseMatrixCSC{Float64,Int}}}[]
    force=zeros(ndof);volumes=zeros(ne)
    for group in Iterators.partition(chunks,Threads.nthreads())
        matrices=independent_plant_map(group) do elements
            assemble_elasticity_range(mesh,materials,elements;temperature,body_force,bbar,element_batch_size)
        end
        for (elements,result) in zip(group,matrices)
            merge_elasticity_batch!(batches,result.K)
            force .+= result.force
            volumes[elements].=result.volumes_m3
        end
    end
    K=foldl(+, (b.matrix for b in batches))
    (;K,force,dK=spzeros(ndof,ndof),force_direction=zeros(ndof),
        volumes_m3=volumes,volume_directions_m3=zeros(ne),bbar)
end

"""Consistent face load and shape derivative on (element,axis,side) faces.

Positive pressure acts into the solid; side is -1 or +1. Traction is an
additional Cartesian force per area. Its derivative receives both the
position and outward-normal derivatives. Face directions include changes
in area and normal. Supplying an interior face intentionally models an
interface load; callers own face selection and interface cancellation.
"""
function surface_load(mesh::HexMesh,faces;kwargs...)
    force=zeros(3size(mesh.coordinates,2));force_direction=zeros(length(force))
    accumulate_surface_load!(force,force_direction,mesh,faces;kwargs...)
    (;force,force_direction)
end

function accumulate_surface_load!(f,df,mesh::HexMesh,faces;
    pressure=(x,e)->0.0,traction=(x,n,e)->zeros(3),
    coordinate_direction=zeros(size(mesh.coordinates)),
    pressure_direction=(x,dx,e)->0.0,traction_direction=(x,n,dx,dn,e)->zeros(3))
    allunique(faces) || throw(ArgumentError("duplicate loaded face"))
    for (e,axis,side) in faces
        1<=e<=size(mesh.cells,2) && axis in 1:3 && side in (-1,1) ||
            throw(ArgumentError("invalid loaded face"))
        nodes=mesh.cells[:,e];X=mesh.coordinates[:,nodes];dX=coordinate_direction[:,nodes]
        a,b=mod1(axis+1,3),mod1(axis+2,3)
        for ξ in (-1/sqrt(3.),1/sqrt(3.)),η in (-1/sqrt(3.),1/sqrt(3.))
            reference=zeros(3);reference[axis]=side;reference[a]=ξ;reference[b]=η
            N,dN=hex_shape(reference);J=X*dN;dJ=dX*dN
            area_vector=side*cross(J[:,a],J[:,b])
            darea_vector=side*(cross(dJ[:,a],J[:,b])+cross(J[:,a],dJ[:,b]))
            area=norm(area_vector);area>0 || error("degenerate loaded face")
            n=area_vector/area;darea=dot(n,darea_vector);dn=(darea_vector-n*darea)/area
            x=X*N;dx=dX*N;p=pressure(x,e);dp=pressure_direction(x,dx,e)
            t=traction(x,n,e);dt=traction_direction(x,n,dx,dn,e)
            force=t*area-p*area_vector
            dforce=dt*area+t*darea-dp*area_vector-p*darea_vector
            all(isfinite,force) && all(isfinite,dforce) || error("nonfinite boundary load")
            for i in 1:8,k in 1:3
                f[3nodes[i]-3+k]+=N[i]*force[k]
                df[3nodes[i]-3+k]+=N[i]*dforce[k]
            end
        end
    end
    nothing
end

"""Sparse dot products retaining both multiplication and summation roundoff.

FMA supplies the exact product's low part and TwoSum retains the addition's
low part. Merely compensating additions loses the product error when large
opposing element forces cancel in a slender structure.
"""
function compensated_product(A::SparseMatrixCSC,x)
    y=zeros(size(A,1));correction=zeros(length(y))
    for j in axes(A,2),k in nzrange(A,j)
        i=rowvals(A)[k];a=nonzeros(A)[k];value=a*x[j]
        low_product=fma(a,x[j],-value)
        total=y[i]+value;part=total-y[i]
        low_sum=(y[i]-(total-part))+(value-part)
        correction[i]+=low_product+low_sum;y[i]=total
    end
    y+correction
end

function add_nodal_force!(values,correction,i,force)
    total=values[i]+force
    part=total-values[i]
    correction[i]+=(values[i]-(total-part))+(force-part)
    values[i]=total
end

struct ElasticPCG
    stiffness::SparseMatrixCSC{Float64,Int}
    inverse_blocks::Vector{NTuple{9,Float64}}
    block_starts::Vector{Int}
    rtol::Float64
    max_iterations::Int
end

function ElasticPCG(stiffness,free,rtol,max_iterations)
    starts=Int[1]
    for i in 2:length(free)
        (free[i]-1)÷3==(free[i-1]-1)÷3 || push!(starts,i)
    end
    push!(starts,length(free)+1)
    blocks=Vector{NTuple{9,Float64}}(undef,length(starts)-1)
    diagonal=zeros(3,3)
    rows=rowvals(stiffness);values=nonzeros(stiffness)
    for i in eachindex(blocks)
        start=starts[i];stop=starts[i+1]-1
        fill!(diagonal,0.)
        for col in start:stop, ptr in nzrange(stiffness,col)
            row=rows[ptr]
            if start<=row<=col
                diagonal[row-start+1,col-start+1]=values[ptr]
            end
        end
        blocks[i]=invert_elastic_block(diagonal,stop-start+1)
    end
    ElasticPCG(stiffness,blocks,starts,rtol,max_iterations)
end

# Invert the upper Cholesky factor in-place, then form U⁻¹U⁻ᵀ.
# Padding is zero, so every result has the same contiguous nine-value layout.
function invert_elastic_block(block,n)
    for j in 1:n
        d=block[j,j]-sum(k->abs2(block[k,j]),1:j-1;init=0.)
        d>0 && isfinite(d) || throw(PosDefException(j))
        block[j,j]=sqrt(d)
        for col in j+1:n
            p=sum(k->block[k,j]*block[k,col],1:j-1;init=0.)
            block[j,col]=(block[j,col]-p)/block[j,j]
        end
    end
    for j in 1:n
        block[j,j]=inv(block[j,j])
        for i in 1:j-1
            p=sum(k->block[i,k]*block[k,j],i:j-1)
            block[i,j]=-p*block[j,j]
        end
    end
    ntuple(Val(9)) do k
        a,b=mod1(k,3),(k-1)÷3+1
        sum(j->block[a,j]*block[b,j],max(a,b):n;init=0.)
    end
end

function elastic_precondition!(z,pcg::ElasticPCG,residual)
    # Symmetric block Gauss-Seidel: (D+U)^-1 D (D+L)^-1.
    # In the backward sweep retain y and subtract D^-1 U z.
    K=pcg.stiffness
    rows=rowvals(K);values=nonzeros(K)
    blocks=pcg.inverse_blocks
    @inbounds for forward in (true,false)
        for i in (forward ? (1:length(blocks)) : (length(blocks):-1:1))
            block=blocks[i];start=pcg.block_starts[i];stop=pcg.block_starts[i+1]-1
            a=b=c=0.
            for j in start:stop
                v=forward ? residual[j] : 0.
                # CSC row indices are sorted. Visit each strict triangular
                # entry once across both sweeps, without scanning the other half.
                range=nzrange(K,j)
                if forward
                    for ptr in range
                        row=rows[ptr]
                        row>=start && break
                        v-=values[ptr]*z[row]
                    end
                else
                    for ptr in last(range):-1:first(range)
                        row=rows[ptr]
                        row<=stop && break
                        v-=values[ptr]*z[row]
                    end
                end
                if j==start
                    a=v
                elseif j==start+1
                    b=v
                else
                    c=v
                end
            end
            for j in 1:(stop-start+1)
                l=start+j-1
                z[l]=(forward ? 0. : z[l])+block[j]*a+block[j+3]*b+block[j+6]*c
            end
        end
    end
    z
end

# A symmetric assembled stiffness has identical sorted column and row
# entries. Give each destination to one task, visiting source DOFs in the
# serial CSC order. This avoids both atomic additions and private copies of
# the full displacement vector. Keep the serial kernel for small systems.
function elastic_column_product!(out,A::SparseMatrixCSC{Float64,Int},x)
    length(out)==size(A,2) && length(x)==size(A,1) || throw(DimensionMismatch("elastic column product"))
    values=nonzeros(A)
    rows=rowvals(A)
    Threads.@threads for j in axes(A,2)
        total=0.0
        @inbounds for k in nzrange(A,j)
            total+=values[k]*x[rows[k]]
        end
        @inbounds out[j]=total
    end
    out
end

function solve_elastic_pcg(pcg::ElasticPCG,rhs::AbstractVector,rtol;checkpoint=stage->nothing,
        threaded=Threads.nthreads()>1 && nnz(pcg.stiffness)>=1_048_576)
    x=zeros(length(rhs))
    r=copy(rhs);z=similar(x);direction=similar(x);a_direction=similar(x)
    scale=max(norm(rhs),1e-30)
    norm(r)<=rtol*scale && return x
    elastic_precondition!(z,pcg,r)
    copyto!(direction,z)
    rz=dot(r,z)
    parallel=threaded && issymmetric(pcg.stiffness)
    for i in 1:pcg.max_iterations
        isone(mod1(i,16)) && checkpoint("wall_pcg")
        if parallel
            elastic_column_product!(a_direction,pcg.stiffness,direction)
        else
            mul!(a_direction,pcg.stiffness,direction)
        end
        curvature=dot(direction,a_direction)
        isfinite(curvature) && curvature>0 || throw(PosDefException(0))
        step=rz/curvature
        @. x+=step*direction
        @. r-=step*a_direction
        if iszero(i%100)
            println("elastic PCG dofs=",length(rhs)," iteration=",i," relative=",norm(r)/scale)
            flush(stdout)
        end
        norm(r)<=rtol*scale && break
        elastic_precondition!(z,pcg,r)
        next_rz=dot(r,z)
        @. direction=z+(next_rz/rz)*direction
        rz=next_rz
    end
    x
end

function Base.:\(pcg::ElasticPCG,rhs::AbstractVector)
    x=solve_elastic_pcg(pcg,rhs,pcg.rtol)
    defect=norm(compensated_product(pcg.stiffness,x)-rhs)/max(norm(rhs),1e-30)
    defect<=min(1e-8,10pcg.rtol) || error("elasticity PCG did not converge: relative residual $defect")
    x
end

struct EquilibratedElasticFactor{F}
    factor::F
    scale::Vector{Float64}
end

function Base.:\(factor::EquilibratedElasticFactor,rhs::AbstractVector)
    factor.scale.*(factor.factor\(factor.scale.*rhs))
end

# A dedicated, sequential worker can lend its idle Julia threads to
# CHOLMOD's dense kernels. BLAS settings are process-wide, so never change
# them for library callers or tasks in a partitioned/parallel solve.
function with_elastic_blas(f)
    scope=get(task_local_storage(),:fusionconcept_isolated_factor,nothing)
    scope===nothing && return f()
    scope.owner===current_task() || return f()
    n=min(scope.threads,Threads.nthreads())
    n>1 || return f()
    prior=BLAS.get_num_threads()
    prior==1 || return f()
    try
        BLAS.set_num_threads(n)
        f()
    finally
        BLAS.set_num_threads(prior)
    end
end

function elastic_symbolic_storage(factor)
        cholmod=SparseArrays.CHOLMOD
        GC.@preserve factor begin
            symbolic=unsafe_load(cholmod.typedpointer(factor))
            n=Int(symbolic.n)
            if iszero(symbolic.is_super)
                counts=unsafe_wrap(Vector{Int},symbolic.ColCount,n;own=false)
                2.0*((sizeof(Int)+sizeof(Float64))*sum(counts;init=0.0)+12sizeof(Int)*n)
            else
                numeric=Float64(symbolic.xsize)+symbolic.maxcsize+symbolic.maxesize
                index=Float64(symbolic.ssize)+4symbolic.nsuper+12n
                2.0*(sizeof(Float64)*numeric+sizeof(Int)*index)
            end
        end
end

# Nested dissection on Cartesian brick meshes. Order free *nodes* so
# partial clamps do not split the remaining displacement components.
# Lexicographic leaves and a fixed axis tie-break give a reproducible
# permutation. For distorted grids this is only an ordering proposal.
function elastic_separator_order(xyz,free)
    nodes=unique(cld.(free,3))
    starts=searchsortedfirst.(Ref(free),3 .* nodes .- 2)
    push!(starts,length(free)+1)
    ranks=map(1:3) do d
        x=xyz[d,nodes]
        grid=sort!(unique(x))
        searchsortedfirst.(Ref(grid),x)
    end
    order=sizehint!(Int[],length(free))
    function visit(indices)
        isempty(indices) && return
        limits=map(r->extrema(view(r,indices)),ranks)
        spans=map(t->last(t)-first(t),limits)
        axis=argmax(spans)
        if length(indices)<=32 || spans[axis]<2
            for i in indices
                append!(order,starts[i]:starts[i+1]-1)
            end
            return
        end
        plane=sum(limits[axis])÷2
        parts=(Int[],Int[],Int[])
        for i in indices
            x=ranks[axis][i]
            push!(parts[x<plane ? 1 : x>plane ? 2 : 3],i)
        end
        for part in parts
            visit(part)
        end
    end
    visit(eachindex(nodes))
    order
end

function elastic_symbolic_work(factor)
    GC.@preserve factor begin
        info=unsafe_load(SparseArrays.CHOLMOD.typedpointer(factor))
        counts=unsafe_wrap(Vector{Int},info.ColCount,Int(info.n);own=false)
        sum(x->Float64(x)^2,counts)
    end
end

function elastic_cholesky(stiffness;budget_bytes=nothing,equilibrate=false,geometry=nothing)
    budget_bytes===nothing && !equilibrate && return cholesky(Symmetric(stiffness))
    cholmod=SparseArrays.CHOLMOD
    matrix=cholmod.Sparse(Symmetric(stiffness))
    factor=cholmod.symbolic(matrix)
    if budget_bytes!==nothing
        if geometry!==nothing && size(stiffness,1)>100_000
            order=elastic_separator_order(geometry.coordinates,geometry.free)
            alternative=cholmod.symbolic(matrix;perm=order,postorder=true)
            # Compare the actual elimination trees before allocating either
            # numeric factor. Work scales with squared column counts.
            if elastic_symbolic_storage(alternative)<=elastic_symbolic_storage(factor) &&
                    elastic_symbolic_work(alternative)<elastic_symbolic_work(factor)
                factor=alternative
            end
        end
        estimated_bytes=elastic_symbolic_storage(factor)
        # Check symbolic fill and workspace before allocating the numeric factor.
        scale_bytes=equilibrate ? 3sizeof(Float64)*size(stiffness,1) : 0
        # The configured cap applies per factor. Reserve memory for the
        # assembled operator, the active simulation and other worker processes.
        if Sys.free_memory()÷3 < estimated_bytes+scale_bytes <= budget_bytes
            GC.gc(true)
        end
        available=min(budget_bytes,Sys.free_memory()÷3)
        if size(stiffness,1)>100_000
            println("wall factor dofs=",size(stiffness,1)," estimated_bytes=",estimated_bytes+scale_bytes," available=",available)
            flush(stdout)
        end
        estimated_bytes+scale_bytes<=available || return nothing
    end
    numeric()=cholesky!(factor,matrix)
    solve()=budget_bytes===nothing ? numeric() : with_elastic_blas(numeric)
    equilibrate || return solve()
    scale=collect(diag(stiffness))
    all(x->isfinite(x)&&x>0,scale) || throw(PosDefException(0))
    @. scale=inv(sqrt(scale))
    # CHOLMOD owns this matrix copy. Force balance is evaluated on the original stiffness.
    cholmod.scale!(cholmod.Dense(scale),cholmod.CHOLMOD_SYM,matrix)
    EquilibratedElasticFactor(solve(),scale)
end

"""Symmetric constrained solve with an independent free-equilibrium residual."""
function solve_elasticity(system,dirichlet::AbstractDict;external_force=zeros(length(system.force)),
    solver::Symbol=:auto,cg_rtol::Real=1e-9,max_cg_iters::Int=2000,direct_dof_limit::Int=25_000,
    direct_factor_budget_bytes::Int=0,equilibrate_direct::Bool=false,cached_factor=nothing,checkpoint=stage->nothing,
    coordinates=nothing)
    solver in (:auto,:direct,:pcg) && 0<cg_rtol<=1e-8 && max_cg_iters>0 &&
        direct_dof_limit>=0 && direct_factor_budget_bytes>=0 ||
        throw(ArgumentError("invalid elasticity solver configuration"))
    n=length(system.force)
    all(i->1<=i<=n,keys(dirichlet)) && all(isfinite,values(dirichlet)) &&
        length(external_force)==n && all(isfinite,external_force) || throw(ArgumentError("invalid boundary conditions"))
    fixed=sort!(Int.(collect(keys(dirichlet))));free=setdiff(1:n,fixed)
    u=zeros(n);u[fixed]=[dirichlet[i] for i in fixed]
    f=system.force+external_force
    large_auto=solver==:auto && length(free)>direct_dof_limit
    allow_direct=solver!=:pcg && (!large_auto || direct_factor_budget_bytes>0)
    reuse=cached_factor!==nothing && cached_factor.stiffness===system.K && cached_factor.free==free &&
        get(cached_factor,:direct_factor_budget_bytes,0)==direct_factor_budget_bytes &&
        get(cached_factor,:equilibrate_direct,false)==equilibrate_direct &&
        (cached_factor.factor isa ElasticPCG ? solver!=:direct && cached_factor.factor.rtol==cg_rtol &&
            cached_factor.factor.max_iterations==max_cg_iters : allow_direct)
    Kfree=reuse ? cached_factor.reduced : system.K[free,free]
    Kfixed=system.K[free,fixed]
    factor=if isempty(free)
        nothing
    elseif reuse
        cached_factor.factor
    elseif !allow_direct
        ElasticPCG(Kfree,free,Float64(cg_rtol),max_cg_iters)
    else
        try
            direct=elastic_cholesky(Kfree;budget_bytes=large_auto ? direct_factor_budget_bytes : nothing,
                equilibrate=equilibrate_direct,geometry=coordinates===nothing ? nothing : (;coordinates,free))
            direct===nothing ? ElasticPCG(Kfree,free,Float64(cg_rtol),max_cg_iters) : direct
        catch err
            solver==:auto && (err isa OutOfMemoryError ||
                (err isa SparseArrays.CHOLMOD.CHOLMODException && occursin("memory",lowercase(sprint(showerror,err))))) || rethrow()
            ElasticPCG(Kfree,free,Float64(cg_rtol),max_cg_iters)
        end
    end
    refinements=0
    if !isempty(free)
        rhs=f[free]-compensated_product(Kfixed,u[fixed])
        iterative=factor isa ElasticPCG
        checkpoint(iterative ? "wall_pcg" : "wall_direct")
        if length(rhs)>direct_dof_limit
            println("wall solver=",iterative ? "block-SSOR PCG" : "CHOLMOD"," dofs=",length(rhs))
            flush(stdout)
        end
        uf=iterative ? solve_elastic_pcg(factor,rhs,cg_rtol;checkpoint) : factor\rhs
        r=rhs-compensated_product(Kfree,uf)
        for _ in 1:(iterative ? 2 : 5)
            correction=if iterative
                target=min(0.01cg_rtol,2.5e-13)*norm(rhs)
                norm(r)<=2target && break
                solve_elastic_pcg(factor,r,target/norm(r);checkpoint)
            else
                factor\r
            end
            trial=uf+correction
            next_residual=rhs-compensated_product(Kfree,trial)
            norm(next_residual)<norm(r) || break
            uf=trial;r=next_residual;refinements+=1
        end
        if iterative
            defect=norm(r)/max(norm(rhs),1e-30)
            defect<=min(1e-12,10cg_rtol) || error("elasticity PCG did not converge: relative residual $defect")
        end
        u[free]=uf
    end
    residual=compensated_product(system.K,u)-f
    scale=max(norm(f[free]),norm(compensated_product(Kfree,u[free])),
        norm(compensated_product(Kfixed,u[fixed])),floatmin(Float64))
    relative_residual=isempty(free) ? 0.0 : norm(residual[free])/scale
    factor_cache=(;stiffness=system.K,reduced=Kfree,free,factor,direct_factor_budget_bytes,equilibrate_direct)
    (;displacement_m=u,reaction_N=residual,fixed,free,factor,factor_cache,force=f,system,refinements,
        factorization_count=isempty(free) || reuse ? 0 : 1,
        relative_equilibrium_residual=relative_residual,equilibrium_force_scale=scale,
        elastic_quadratic_energy_J=dot(u,system.K*u)/2)
end

function stress_tensor(s)
    [s[1] s[4] s[6];s[4] s[2] s[5];s[6] s[5] s[3]]
end

function von_mises(s)
    sqrt(((s[1]-s[2])^2+(s[2]-s[3])^2+(s[3]-s[1])^2)/2+3*(abs2(s[4])+abs2(s[5])+abs2(s[6])))
end

function tresca_stress(s)
    center=(s[1]+s[2]+s[3])/3
    a,b,c=s[1]-center,s[2]-center,s[3]-center
    d,e,f=s[4],s[5],s[6]
    scale=sqrt((a*a+b*b+c*c+2*(d*d+e*e+f*f))/6)
    iszero(scale) && return 0.0
    a,b,c,d,e,f=a/scale,b/scale,c/scale,d/scale,e/scale,f/scale
    halfdet=(a*b*c+2*d*e*f-a*e*e-b*f*f-c*d*d)/2
    angle=acos(clamp(halfdet,-1.0,1.0))/3
    2*scale*(cos(angle)-cos(angle+2π/3))
end

"""Evaluate unsmoothed Gauss stresses. A summary keeps the first peak and minimum-margin points."""
function elastic_stress(mesh::HexMesh,materials,solution;temperature=(x,e)->0.0,retain_points=true,
    audit_body_force=nothing)
    points=NamedTuple[];peak=0.0;worst_margin=Inf;energy=0.0
    peak_point=worst_margin_point=nothing
    audit=audit_body_force!==nothing
    n=length(solution.displacement_m)
    internal=audit ? zeros(n) : Float64[]
    body=similar(internal);fill!(body,0.)
    internal_correction=copy(internal);body_correction=copy(body)
    local_internal=zeros(21);local_body=zeros(24)
    work=hex_primal_workspace()
    ue=zeros(24);strain=zeros(6);elastic=zeros(6);stress=zeros(6)
    material_cache=Dict{ElasticMaterial,Matrix{Float64}}()
    for e in axes(mesh.cells,2)
        material=element_material(materials,e)
        D=get!(material_cache,material) do
            elasticity_matrix(material).D
        end
        nodes=view(mesh.cells,:,e)
        dofs=ntuple(i->3*(nodes[(i-1)÷3+1]-1)+(i-1)%3+1,24)
        for i in eachindex(ue)
            ue[i]=solution.displacement_m[dofs[i]]-solution.displacement_m[dofs[22+(i-1)%3]]
        end
        fill!(local_internal,0.);fill!(local_body,0.)
        hex_primal_quadrature!(work,mesh,nodes,solution.system.bbar)
        for (i,q) in pairs(work.samples)
            detJ=work.determinants[i]
            hex_strain!(strain,q.B,ue);copyto!(elastic,strain)
            expansion=material.expansion_per_K*temperature(q.point,e)
            for j in 1:3; elastic[j]-=expansion; end
            mul!(stress,D,elastic);vm=von_mises(stress)
            if audit
                hex_stress_force!(local_internal,q.B,stress,detJ)
                applied=audit_body_force(q.point,e)
                for a in 1:8,c in 1:3
                    local_body[3a-3+c]+=q.N[a]*applied[c]*detJ
                end
            end
            margin=material.yield_Pa/vm-1
            is_peak=peak_point===nothing || vm>peak
            is_worst=worst_margin_point===nothing || margin<worst_margin
            energy+=dot(elastic,stress)*detJ/2
            if retain_points || is_peak || is_worst
                point=(;element=e,point_m=copy(q.point),stress_Pa=copy(stress),strain=copy(strain),
                    elastic_strain=copy(elastic),von_mises_Pa=vm,tresca_Pa=tresca_stress(stress),
                    yield_margin=margin,integration_volume_m3=detJ)
                retain_points && push!(points,point)
                is_peak && (peak_point=point)
                is_worst && (worst_margin_point=point)
            end
            peak=max(peak,vm)
            worst_margin=min(worst_margin,margin)
        end
        if audit
            for i in 1:24
                add_nodal_force!(body,body_correction,dofs[i],local_body[i])
            end
            for i in 1:21
                add_nodal_force!(internal,internal_correction,dofs[i],local_internal[i])
            end
            # The dependent node follows from the HEX8 shape functions'
            # partition of unity in the same relative-displacement basis.
            for c in 1:3
                dependent=-sum(view(local_internal,c:3:21))
                add_nodal_force!(internal,internal_correction,dofs[21+c],dependent)
            end
        end
    end
    summary=(;points,peak_point,worst_margin_point,peak_von_mises_Pa=peak,worst_yield_margin=worst_margin,elastic_energy_J=energy)
    audit ? merge(summary,(;internal_force_N=internal+internal_correction,body_force_N=body+body_correction)) : summary
end

"""Exact discrete adjoint for one parameter, including moving constraints.

`objective_gradient` is dJ/du. `explicit_direction` contains all objective
dependence at fixed u. Derivatives of nonzero Dirichlet values are retained.
The returned lambda has zero entries on prescribed degrees of freedom.
"""
function elasticity_adjoint(solution,objective_gradient;
    stiffness_direction=solution.system.dK,force_direction=solution.system.force_direction,
    prescribed_direction=zeros(length(solution.displacement_m)),explicit_direction=0.0)
    n=length(solution.displacement_m)
    length(objective_gradient)==length(force_direction)==length(prescribed_direction)==n &&
        size(stiffness_direction)==(n,n) || throw(DimensionMismatch("adjoint direction"))
    all(iszero,prescribed_direction[solution.free]) || throw(ArgumentError("constraint direction on free dofs"))
    λ=zeros(n)
    isempty(solution.free) || (λ[solution.free]=solution.factor\objective_gradient[solution.free])
    residual_direction=force_direction-stiffness_direction*solution.displacement_m-
        solution.system.K*prescribed_direction
    derivative=explicit_direction+dot(λ,residual_direction)+dot(objective_gradient,prescribed_direction)
    (;derivative,adjoint=λ)
end
