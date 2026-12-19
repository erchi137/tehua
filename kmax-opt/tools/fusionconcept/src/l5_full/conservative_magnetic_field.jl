"""Reconstruct a smooth field from the same constrained-transport face fluxes.

The face and cell spline bases differ by one degree. The derivative of the
face basis is the difference of its adjacent cell bases, so the reconstructed
divergence is the same spline average of the discrete flux divergence.
"""
struct ConservativeMagneticField{V,G}
    vacuum::V
    grid::G
    flux_density::NTuple{3,Array{Float64,3}}
end

function ConservativeMagneticField(vacuum,g,f::GK.MHD3D.M.FaceFluxes)
    # Cylindrical contravariant components weighted by the volume Jacobian.
    flux_density=(f.r/(g.dz*g.dφ),f.z/(g.dr*g.dφ),f.φ/(g.dr*g.dz))
    ConservativeMagneticField(vacuum,g,flux_density)
end

function magnetic_spline(t,face)
    a=abs(t);s=sign(t)
    if face
        a<1 && return ((4-6a^2+3a^3)/6,s*(-2a+1.5a^2))
        return ((2-a)^3/6,-s*(2-a)^2/2)
    end
    a<.5 && return (.75-a^2,-2t)
    ((1.5-a)^2/2,-s*(1.5-a))
end

function magnetic_spline_stencil(coordinate,spacing,count;face,periodic=false)
    index=coordinate/spacing-(face ? 0. : .5)
    support=face ? 2. : 1.5
    low,high=floor(Int,index-support)+1,ceil(Int,index+support)-1
    ntuple(face ? Val(4) : Val(3)) do step
        k=low+step-1
        k>high && return (1,0.0,0.0)
        weight,slope=magnetic_spline(index-k,face)
        (periodic || 0<=k<count) || throw(DomainError(coordinate,"magnetic reconstruction stencil reaches the MHD boundary"))
        (mod(k,count)+1,weight,slope/spacing)
    end
end

function magnetic_spline_component(values,r,z,φ,::Val{Derivative}) where {Derivative}
    total=0.;dr=0.;dz=0.;dφ=0.
    for (k,wφ,pφ) in φ,(j,wz,pz) in z,(i,wr,pr) in r
        v=values[i,j,k]
        total+=v*wr*wz*wφ
        if Derivative
            dr+=v*pr*wz*wφ
            dz+=v*wr*pz*wφ
            dφ+=v*wr*wz*pφ
        end
    end
    total,dr,dz,dφ
end

function reconstruct_magnetic_field(field::ConservativeMagneticField,position,derivative::Val{Derivative}) where {Derivative}
    g=field.grid
    x,y,Z=position
    r=hypot(x,y);r>0 || throw(DomainError(r,"cylindrical magnetic reconstruction requires positive radius"))
    c=x/r;s=y/r;φ=mod2pi(atan(y,x))
    nr,nz,nφ=g.cells
    R=r-first(g.rf);z=Z-first(g.zf)
    rc=magnetic_spline_stencil(R,g.dr,nr;face=false)
    zc=magnetic_spline_stencil(z,g.dz,nz;face=false)
    pc=magnetic_spline_stencil(φ,g.dφ,nφ;face=false,periodic=true)
    rf=magnetic_spline_stencil(R,g.dr,nr+1;face=true)
    zf=magnetic_spline_stencil(z,g.dz,nz+1;face=true)
    pf=magnetic_spline_stencil(φ,g.dφ,nφ;face=true,periodic=true)
    a,ar,az,ap=magnetic_spline_component(field.flux_density[1],rf,zc,pc,derivative)
    b,br,bz,bp=magnetic_spline_component(field.flux_density[2],rc,zf,pc,derivative)
    p,pr,pz,pp=magnetic_spline_component(field.flux_density[3],rc,zc,pf,derivative)
    rotate(rcomp,pcomp,zcomp)=(c*rcomp-s*pcomp,s*rcomp+c*pcomp,zcomp)
    B=rotate(a/r,p,b/r)
    if !Derivative
        vacuum=GK.magnetic_field_only(field.vacuum,position)
        return ntuple(i->vacuum[i]+B[i],Val(3))
    end
    ∂r=rotate((ar-a/r)/r,pr,(br-b/r)/r)
    ∂z=rotate(az/r,pz,bz/r)
    ∂φ=rotate(ap/r,pp,bp/r).+(-B[2],B[1],0.)
    vacuum_B,vacuum_J=GK.field_sample(field.vacuum,position)
    J=similar(vacuum_J)
    for i in 1:3
        J[i,1]=vacuum_J[i,1]+c*∂r[i]-s/r*∂φ[i]
        J[i,2]=vacuum_J[i,2]+s*∂r[i]+c/r*∂φ[i]
        J[i,3]=vacuum_J[i,3]+∂z[i]
    end
    vacuum_B.+B,J
end

GK.field_sample(field::ConservativeMagneticField,position)=reconstruct_magnetic_field(field,position,Val(true))
GK.magnetic_field_only(field::ConservativeMagneticField,position)=reconstruct_magnetic_field(field,position,Val(false))
