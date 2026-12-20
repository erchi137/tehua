"""Parameter-dependent scalar FV fluxes on tetrahedra with gradient correction.

Prototype numerical operator, not a registered or validated physical model.
Uses a least-squares cell gradient and the over-relaxed area-vector split.
Boundary face values are keyed by sorted, zero-based vertex triples. Rigid
translation is assumed; carrier velocity and scalar diffusivity are per cell.
Periodic pairs are translations of entire triangular faces, not rotations.
"""
from dataclasses import dataclass
from itertools import combinations
import numpy as np


@dataclass(frozen=True)
class Face:
    vertices: tuple
    owner: int
    neighbor: int | None
    center: np.ndarray
    area: np.ndarray


class CorrectedTetraFlux:
    def __init__(self, coordinates, cells, boundary_kinds, periodic_pairs=()):
        self.x=np.asarray(coordinates,dtype=float)
        raw=np.asarray(cells)
        if self.x.ndim!=2 or self.x.shape[1]!=3 or not np.isfinite(self.x).all():
            raise ValueError('coordinates must be finite vertices by three')
        if raw.ndim!=2 or raw.shape[1]!=4 or not np.isfinite(raw).all() or not np.equal(raw,np.floor(raw)).all():
            raise ValueError('cells must have four integer vertex indices')
        self.cells=raw.astype(int)
        if np.any(self.cells<0) or np.any(self.cells>=len(self.x)):
            raise ValueError('cell vertex index out of range')
        if any(len(set(row))!=4 for row in self.cells):
            raise ValueError('repeated tetrahedron vertex')
        pts=self.x[self.cells]
        self.centers=pts.mean(axis=1)
        self.volumes=np.abs(np.linalg.det(np.stack((pts[:,1]-pts[:,0],pts[:,2]-pts[:,0],pts[:,3]-pts[:,0]),axis=2)))/6
        if np.any(self.volumes<=0) or not np.isfinite(self.volumes).all():
            raise ValueError('degenerate tetrahedron')
        faces={}
        for i,cell in enumerate(self.cells):
            for f in combinations(cell,3):faces.setdefault(tuple(sorted(f)),[]).append(i)
        if any(len(owners)>2 for owners in faces.values()):raise ValueError('non-manifold face')
        self.faces=[]
        for vertices,owners in faces.items():
            v=self.x[list(vertices)];center=v.mean(axis=0)
            area=np.cross(v[1]-v[0],v[2]-v[0])/2
            if np.dot(area,center-self.centers[owners[0]])<0:area=-area
            if np.linalg.norm(area)==0:raise ValueError('degenerate face')
            self.faces.append(Face(vertices,owners[0],owners[1] if len(owners)==2 else None,center,area))
        self.face_index={f.vertices:i for i,f in enumerate(self.faces)}
        bkeys={f.vertices for f in self.faces if f.neighbor is None}
        self.kinds={tuple(sorted(k)):v for k,v in boundary_kinds.items()}
        if set(self.kinds)!=bkeys or any(v not in ('open','wall','periodic') for v in self.kinds.values()):
            raise ValueError('boundary must cover precisely all external faces with known kinds')
        self.pairs={}
        for a,b in periodic_pairs:
            a,b=tuple(sorted(a)),tuple(sorted(b))
            if a==b or a in self.pairs or b in self.pairs or self.kinds.get(a)!='periodic' or self.kinds.get(b)!='periodic':
                raise ValueError('periodic faces must form distinct one-to-one pairs')
            fa,fb=self.faces[self.face_index[a]],self.faces[self.face_index[b]]
            scale=max(np.linalg.norm(fa.area),np.linalg.norm(fb.area))
            if np.linalg.norm(fa.area+fb.area)>1e-10*scale:
                raise ValueError('periodic face area vectors must oppose')
            shift=fa.center-fb.center
            av=self.x[list(a)];bv=self.x[list(b)]+shift
            if any(np.min(np.linalg.norm(bv-p,axis=1))>1e-10*max(1.,np.linalg.norm(shift)) for p in av):
                raise ValueError('periodic triangles must coincide under translation')
            self.pairs[a]=b;self.pairs[b]=a
        if {a for a,k in self.kinds.items() if k=='periodic'}!=set(self.pairs):
            raise ValueError('every periodic face must have a partner')

    def gradient(self,field,boundary):
        q=np.asarray(field,dtype=float);n=len(self.cells)
        if q.shape!=(n,) or not np.isfinite(q).all():raise ValueError('field must be finite per-cell scalar')
        rows=[[] for _ in range(n)];rhs=[[] for _ in range(n)]
        def add(cell,d,dq):
            size=np.linalg.norm(d)
            if size<=0:raise ValueError('zero gradient stencil direction')
            rows[cell].append(d/size);rhs[cell].append(dq/size)
        for f in self.faces:
            i=f.owner
            if f.neighbor is not None:
                j=f.neighbor;d=self.centers[j]-self.centers[i]
                add(i,d,q[j]-q[i]);add(j,-d,q[i]-q[j])
            elif self.kinds[f.vertices]=='open':
                if f.vertices not in boundary or not np.isfinite(boundary[f.vertices]):raise ValueError('open-face trace missing')
                add(i,f.center-self.centers[i],float(boundary[f.vertices])-q[i])
            elif self.kinds[f.vertices]=='wall':
                # Homogeneous normal derivative, consistent with zero diffusive wall flux.
                add(i,f.area,0.)
            else:
                other=self.faces[self.face_index[self.pairs[f.vertices]]]
                d=self.centers[other.owner]+f.center-other.center-self.centers[i]
                add(i,d,q[other.owner]-q[i])
        gradients=[]
        for mat,b in zip(rows,rhs):
            g,_,rank,_=np.linalg.lstsq(np.asarray(mat),np.asarray(b),rcond=None)
            if rank<3:raise ValueError('gradient stencil does not span three dimensions')
            gradients.append(g)
        return np.asarray(gradients)

    def flux(self,field,boundary,velocity,mesh_velocity,diffusivity):
        q=np.asarray(field,dtype=float);u=np.asarray(velocity,dtype=float)
        w=np.asarray(mesh_velocity,dtype=float);D=np.asarray(diffusivity,dtype=float)
        n=len(self.cells)
        if u.shape!=(n,3) or w.shape!=(3,) or D.shape!=(n,) or not all(np.isfinite(x).all() for x in (u,w,D)) or np.any(D<0):
            raise ValueError('velocity, translation or nonnegative scalar diffusion invalid')
        if not np.all(D==D[0]):
            raise ValueError('this corrected operator currently requires spatially uniform scalar diffusivity')
        g=self.gradient(q,boundary); adv=np.zeros(len(self.faces));diff=np.zeros(len(self.faces));done=set()
        def corrected(i,j,d,S,qd,grad,coef):
            dot=float(np.dot(S,d));area2=float(np.dot(S,S))
            if dot<=0:raise ValueError('face center direction is not outward')
            E=area2/dot*d
            return -coef*(area2/dot*qd+np.dot(S-E,grad))
        def face_gradient(i,j,face,shift):
            normal=face.area/np.linalg.norm(face.area)
            di=float(np.dot(face.center-self.centers[i],normal))
            dj=float(np.dot(self.centers[j]+shift-face.center,normal))
            if di<=0 or dj<=0:raise ValueError('face must lie between projected cell centers')
            return (dj*g[i]+di*g[j])/(di+dj)
        for k,f in enumerate(self.faces):
            i=f.owner;S=f.area
            if f.neighbor is not None:
                j=f.neighbor;d=self.centers[j]-self.centers[i];gj=face_gradient(i,j,f,np.zeros(3))
                coef=0. if D[i]+D[j]==0 else 2*D[i]*D[j]/(D[i]+D[j])
                diff[k]=corrected(i,j,d,S,q[j]-q[i],gj,coef)
                rel=np.dot((u[i]+u[j])/2-w,S);adv[k]=rel*(q[i] if rel>=0 else q[j])
            elif self.kinds[f.vertices]=='open':
                d=f.center-self.centers[i];qb=float(boundary[f.vertices])
                diff[k]=corrected(i,None,d,S,qb-q[i],g[i],D[i])
                rel=np.dot(u[i]-w,S);adv[k]=rel*(q[i] if rel>=0 else qb)
            elif self.kinds[f.vertices]=='periodic':
                if k in done:continue
                l=self.face_index[self.pairs[f.vertices]];other=self.faces[l];j=other.owner
                d=self.centers[j]+f.center-other.center-self.centers[i]
                coef=0. if D[i]+D[j]==0 else 2*D[i]*D[j]/(D[i]+D[j])
                diff[k]=corrected(i,j,d,S,q[j]-q[i],face_gradient(i,j,f,f.center-other.center),coef)
                rel=np.dot((u[i]+u[j])/2-w,S);adv[k]=rel*(q[i] if rel>=0 else q[j])
                adv[l]=-adv[k];diff[l]=-diff[k];done.update((k,l))
        return adv,diff

    def divergence(self,flux):
        flux=np.asarray(flux,dtype=float)
        if flux.shape!=(len(self.faces),):raise ValueError('face flux size differs from mesh')
        result=np.zeros(len(self.cells))
        for f,value in zip(self.faces,flux):
            result[f.owner]+=value
            if f.neighbor is not None:result[f.neighbor]-=value
        return result
