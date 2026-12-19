# Three disjoint stencil colours recover the exact nearest-neighbour
# blocks of the linear action without forming a dense phase matrix.
function gk_reflecting_blocks(kin,mode)
    phase=kin.phase
    phase.periodic && throw(ArgumentError("periodic wraps require a cyclic factorization"))
    ns=phase.shape[1]
    d=prod(phase.shape[2:end])
    z=zeros(ComplexF64,phase.shape)
    viewz=reshape(z,ns,d)
    blocks=[zeros(ComplexF64,d,d) for j=1:ns,side=1:3]
    for color=1:3,k=1:d
        viewz[color:3:end,k].=1
        t=gk_linear_terms(z,kin,mode)
        rhs=reshape(t.conservative+t.drive+t.collision,ns,d)
        for j=color:3:ns, i=max(j-1,1):min(ns,j+1)
            blocks[i,j-i+2][:,k].=view(rhs,i,:)
        end
        viewz[color:3:end,k].=0
    end
    blocks
end

function gk_shift_solve(blocks,shift)
    ns=size(blocks,1)
    d=size(blocks[1,2],1)
    factors=LU{ComplexF64,Matrix{ComplexF64},Vector{Int}}[]
    upper=Matrix{ComplexF64}[]
    for i=1:ns
        D=blocks[i,2]-shift*I
        i>1 && mul!(D,blocks[i,1],upper[end],-1.,1.)
        push!(factors,lu!(D))
        i<ns && push!(upper,factors[end]\blocks[i,3])
    end
    function solve(v)
        w=permutedims(reshape(v,ns,d))
        for i=1:ns
            row=view(w,:,i)
            i>1 && mul!(row,blocks[i,1],view(w,:,i-1),-1.,1.)
            ldiv!(factors[i],row)
        end
        for i=ns-1:-1:1
            mul!(view(w,:,i),upper[i],view(w,:,i+1),-1.,1.)
        end
        vec(permutedims(w))
    end
end

function gk_mode_parity(h,dim)
    n=size(h,dim)
    x=reshape(permutedims(h,[dim;setdiff(collect(1:ndims(h)),dim)]),n,:)
    iszero(norm(x)) && throw(ArgumentError("zero kinetic mode"))
    # Orthonormal cell-centred cosine basis. Sum the upper quarter, and
    # independently project the alternating checkerboard component.
    # Sum orthogonal components in both subspaces so pure parity
    # eigenvectors do not exceed unity through a second norm reduction.
    rows=0:n-1
    basis=[sqrt((k==0 ? 1 : 2)/n)*cospi(k*(j-.5)/n) for k in rows,j in 1:n]
    split=floor(Int,3n/4)
    coeff=basis*x
    hi=sum(abs2,view(coeff,split+1:n,:))
    lo=sum(abs2,view(coeff,1:split,:))
    parity=(-1.).^(1:n)./sqrt(n)
    projection=transpose(parity)*x
    alt=sum(abs2,projection)
    rest=sum(abs2,x-parity*projection)
    (;high=hi/(hi+lo),alternating=alt/(alt+rest))
end

"""Shift-invert Arnoldi. Report only Ritz pairs checked by the uncompressed action."""
function gk_ritz_scan(kin,mode,shifts;dimension=48,keep=6,tolerance=1e-8)
    blocks=gk_reflecting_blocks(kin,mode)
    n=prod(kin.phase.shape)
    1<=keep<=dimension<n || throw(ArgumentError("invalid Arnoldi dimension"))
    results=NamedTuple[]
    for shift in shifts
        solve=gk_shift_solve(blocks,shift)
        V=zeros(ComplexF64,n,dimension+1)
        H=zeros(ComplexF64,dimension+1,dimension)
        V[:,1]=normalize(randn(MersenneTwister(4821),ComplexF64,n))
        for j=1:dimension
            y=solve(view(V,:,j))
            Q=view(V,:,1:j)
            for pass=1:2
                w=Q'*y
                H[1:j,j].+=w
                mul!(y,Q,w,-1.,1.)
            end
            H[j+1,j]=norm(y)
            V[:,j+1].=y./H[j+1,j]
        end
        eig=eigen(H[1:dimension,:])
        for i in sortperm(abs.(eig.values);rev=true)[1:keep]
            value=shift+inv(eig.values[i])
            z=reshape(view(V,:,1:dimension)*eig.vectors[:,i],kin.phase.shape)
            t=gk_linear_terms(z,kin,mode)
            residual=norm(t.conservative+t.drive+t.collision-value*z)/max(abs(value)*norm(z),eps())
            residual<=tolerance || continue
            any(x->abs(x.value-value)<=tolerance*abs(value),results) && continue
            h=t.fields.h
            push!(results,(;value,residual,along=gk_mode_parity(h,1),velocity=gk_mode_parity(h,2),
                moment=gk_mode_parity(h,3)))
        end
    end
    isempty(results) && throw(ArgumentError("no converged GK Ritz pairs"))
    sort!(results;by=x->real(x.value),rev=true)
end

"""Electrostatic homogeneous pair plasma, no gradients or collisions.

Howes et al. (2006) electrostatic response A=0 becomes 1+Γ₀ ξZ(ξ)=0.
Choose Γ₀=0.8, giving the kλD=0.5 Maxwellian dispersion. Frequencies
are reported in units of 2 k_parallel sqrt(T/m). The sinusoidal streaming
symbol retains the actual second-order parallel truncation error.
"""
function gk_slab_dispersion(;ns=64,nv=128,nmu=6,dt=.0125)
    kpar=.005
    ky=.4869856914533362
    sp=[GKSpecies(1.,q,1.,1.,0.,0.,0.) for q in (1.,-1.)]
    tube=slab_geometry(nodes=ns+1,half_length=π/kpar)
    tube.position_m.=0 # periodic slab identification
    units=GKScales(1.,1.,1.,1.,1.)
    phase=gk_phase_grid(tube,units,sp;parallel_cells=nv,magnetic_moment_cells=nmu,
        velocity_extent=8.,periodic=true)
    kin=GKKinetics(phase,sp)
    mode=gyrokinetic_mode(kin,0.,ky)
    u=mode.orbit_factor
    # At each velocity the sole field-active direction is u(v,μ,p).
    coupling=[norm(view(u,1,k,:,:)) for k=1:nv]
    polar=mode.potential_diagonal[1]
    wave=cis.(2π.*(0:ns-1)./ns)
    z=complex.(u).*wave
    terms=gk_linear_terms(z,kin,mode)
    symbol=sin(2π/ns)/phase.ds
    response=dot(coupling,coupling)/polar
    exact=(-im*symbol*(1+response)).*reshape(phase.v[:,1],1,nv,1,1).*z
    defect=norm(terms.conservative-exact)/norm(exact)
    defect<1e-10 && iszero(norm(terms.drive)) && iszero(norm(terms.collision)) ||
        error("homogeneous slab does not reduce to the dispersion operator")
    reference=complex(1.415661888604551,-.15335946690961064)
    fit=landau_rank_one(phase.v[:,1],coupling,symbol/(2kpar),polar,dt,reference)
    (;fit...,defect,field_error=abs(response/4-1))
end
