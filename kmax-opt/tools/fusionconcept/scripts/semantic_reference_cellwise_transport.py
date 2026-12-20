"""Independent 3-D diffusion reference for a declared rigid comoving mesh.

Each tetrahedron is integrated with a separately constructed face-transport
matrix and scipy's matrix exponential. Only uniform rigid mesh motion and
time-independent cellwise material velocity, constant boundary traces, and scalar diffusion
are supported. The two conserved channels retain their own diffusivities.
"""
import argparse,json,tomllib
from pathlib import Path
import numpy as np
from scipy.linalg import expm

parser=argparse.ArgumentParser()
parser.add_argument('source',type=Path);parser.add_argument('out',type=Path)
parser.add_argument('--dt',type=float,default=0.001);parser.add_argument('--steps',type=int,default=4)
args=parser.parse_args();source,out=args.source,args.out
assert not out.exists() and np.isfinite(args.dt) and args.dt>0 and args.steps>0
with source.open('rb') as f: raw=tomllib.load(f)
s=raw['semantic']; task=s['physical_task']; motion=task['mesh_motion']
assert motion['mode']=='rigid_translation'
p={v['id']:v for v in s['parameters']}; stores={v['id']:v for v in s['stores']}
def value(ref):
    kind,name=ref.split(':',1); assert kind=='parameter';return np.asarray(p[name]['value'],float)
fluxes=[x for x in s['computed_processes'] if x.get('required_closure_category') in ('r02_fv_face_flux_energy','r02_fv_face_flux_species')]
assert len(fluxes)>=2
base=fluxes[0]['inputs'];coords=value(base['coordinates']).T;cells=value(base['connectivity']).T.astype(int)-1
w=value(base['mesh_velocity']).T;u=value(base['velocity']).T
assert np.all(w==w[0]) and np.any(w[0]!=0)
assert all(x['inputs']['coordinates']==base['coordinates'] and x['inputs']['velocity']==base['velocity'] and x['inputs']['mesh_velocity']==base['mesh_velocity'] for x in fluxes)
nc=len(cells); centers=np.mean(coords[cells],axis=1);vol=[];faces={}
for c,cell in enumerate(cells):
    a,b,c0,d=coords[cell];vol.append(abs(np.linalg.det(np.stack((b-a,c0-a,d-a),axis=1)))/6)
    for omit in range(4):
        key=tuple(sorted(np.delete(cell,omit).tolist()));faces.setdefault(key,[]).append(c)
vol=np.array(vol);assert np.all(vol>0)
def geom(face,owner,coordinates=coords):
    points=coordinates[list(face)];center=points.mean(axis=0);area=np.cross(points[1]-points[0],points[2]-points[0])/2
    if np.dot(area,center-coordinates[cells[owner]].mean(axis=0))<0:area=-area
    return center,area
bv=value(base['boundary_vertices']).T.astype(int)-1;bk=value(base['boundary_kinds']).astype(int)
kinds={tuple(sorted(row)):int(kind) for row,kind in zip(bv,bk)}
periodic=value(base['periodic_pair_vertices']).T.astype(int)-1
assert len(periodic)==2
fa,fb=[tuple(sorted(row)) for row in periodic]; assert kinds[fa]==kinds[fb]==3
assert len(faces[fa])==len(faces[fb])==1
ca,Aa=geom(fa,faces[fa][0]);cb,Ab=geom(fb,faces[fb][0]);assert np.linalg.norm(Aa+Ab)<1e-12
# A translating mesh preserves its face vectors, volumes and pair translation.
endtime=args.dt*args.steps
for t in (0.0,endtime):
    xyz=coords+t*w[0]
    for face,owners in faces.items():
        _,av=geom(face,owners[0],xyz);_,av0=geom(face,owners[0]);assert np.allclose(av,av0,rtol=1e-12,atol=1e-12)
for cell in range(nc):
    sweep=sum(float(np.dot(w[0],geom(face,cell)[1])) for face,owners in faces.items() if cell in owners)
    assert abs(sweep)<1e-12

def reference(proc):
    inp=proc['inputs'];field=inp['field'].split(':',1)[1];q0=np.array(stores[field]['initial_value'],float)
    diff=value(inp['diffusivity']);boundary=value(inp['boundary']);assert np.all(diff>=0) and np.all(boundary==boundary[0])
    A=np.zeros((nc,nc));b=np.zeros(nc);out_row=np.zeros(nc);out_const=0.
    face_order=list(faces);face_index={face:k for k,face in enumerate(face_order)}
    face_adv=np.zeros((len(face_order),nc));face_diff=np.zeros((len(face_order),nc))
    boundary_adv=np.zeros(len(face_order));boundary_diff=np.zeros(len(face_order))
    def link(i,j,area,distance,area_vector,face,paired=None):
        assert distance>0
        di,dj=diff[i],diff[j];df=0 if di+dj==0 else 2*di*dj/(di+dj)
        g=df*area/distance; rel=float(np.dot((u[i]+u[j])/2-w[0],area_vector))
        from_i=g+max(rel,0.);from_j=g+max(-rel,0.)
        A[i,i]-=from_i/vol[i];A[i,j]+=from_j/vol[i]
        A[j,j]-=from_j/vol[j];A[j,i]+=from_i/vol[j]
        k=face_index[face]
        face_adv[k,i]+=max(rel,0.);face_adv[k,j]-=max(-rel,0.)
        face_diff[k,i]+=g;face_diff[k,j]-=g
        if paired is not None:
            face_adv[face_index[paired],:]=-face_adv[k,:]
            face_diff[face_index[paired],:]=-face_diff[k,:]
    for face,owners in faces.items():
        if len(owners)==2:
            i,j=owners;_,av=geom(face,i);area=np.linalg.norm(av);n=av/area
            link(i,j,area,float(np.dot(centers[j]-centers[i],n)),av,face)
        elif kinds[face]==2:
            i=owners[0];center,av=geom(face,i);area=np.linalg.norm(av);dist=float(np.dot(center-centers[i],av/area));assert dist>0
            g=diff[i]*area/dist;rel=float(np.dot(u[i]-w[0],av))
            from_i=g+max(rel,0.);from_boundary=g+max(-rel,0.)
            A[i,i]-=from_i/vol[i];b[i]+=from_boundary*boundary[0]/vol[i]
            out_row[i]+=from_i;out_const-=from_boundary*boundary[0]
            k=face_index[face]
            face_adv[k,i]+=max(rel,0.);face_diff[k,i]+=g
            boundary_adv[k]-=max(-rel,0.);boundary_diff[k]-=g
        else: assert kinds[face] in (1,3)
    i,j=faces[fa][0],faces[fb][0];area=np.linalg.norm(Aa);dist=float(np.dot(centers[j]+ca-cb-centers[i],Aa/area))
    link(i,j,area,dist,Aa,fa,fb)
    face_matrix=face_adv+face_diff
    boundary_gain=boundary_adv+boundary_diff
    face_offset=boundary_gain*boundary[0]
    # Export the independently assembled affine face operator for a model
    # construction step. Vertices and owner indices are one-based, and each
    # row is oriented outward from the listed owner.
    for k,face in enumerate(face_order):
        if kinds.get(face)==3:
            assert np.allclose(face_matrix[face_index[fa]],-face_matrix[face_index[fb]],rtol=0,atol=1e-15)
    incidence=np.zeros((nc,len(face_order)))
    for k,face in enumerate(face_order):
        owners=faces[face];incidence[owners[0],k]=1
        if len(owners)==2:incidence[owners[1],k]=-1
    reconstructed_A=-(incidence@face_matrix)/vol[:,None]
    reconstructed_b=-(incidence@face_offset)/vol
    assert np.allclose(reconstructed_A,A,rtol=1e-12,atol=1e-14)
    assert np.allclose(reconstructed_b,b,rtol=1e-12,atol=1e-14)
    # Augment an affine ODE with time-integrated outward open-face flux.
    M=np.zeros((nc+2,nc+2));M[:nc,:nc]=A;M[:nc,nc]=b;M[nc+1,:nc]=out_row;M[nc+1,nc]=out_const
    initial=np.r_[q0,1.,0.]; times=[i*args.dt for i in range(args.steps+1)]
    states=[expm(M*t)@initial for t in times]
    delta=float(np.dot(vol,states[-1][:nc]-q0)); integrated=float(states[-1][-1])
    assert abs(delta+integrated)<1e-11*max(abs(delta),abs(integrated),1.)
    return {'process':proc['id'],'field':field,'times_s':times,'cell_values':[z[:nc].tolist() for z in states],
            'initial_inventory':float(np.dot(vol,q0)),'final_inventory':float(np.dot(vol,states[-1][:nc])),
            'integrated_outward_flux':integrated,'balance_defect':delta+integrated,
            'diffusivity':diff.tolist(),'boundary_value':float(boundary[0]),
            'face_operator':{'vertices_1based':[[v+1 for v in face] for face in face_order],
                             'owner_1based':[faces[face][0]+1 for face in face_order],
                             'neighbor_1based':[faces[face][1]+1 if len(faces[face])==2 else 0 for face in face_order],
                             'boundary_kind':[0 if len(faces[face])==2 else kinds[face] for face in face_order],
                             'matrix':face_matrix.tolist(),'offset':face_offset.tolist(),
                             'advective_matrix':face_adv.tolist(),'diffusive_matrix':face_diff.tolist(),
                             'advective_boundary_gain':boundary_adv.tolist(),'diffusive_boundary_gain':boundary_diff.tolist(),
                             'meaning':'face flux = matrix times cell field + offset; outward from owner'}}
rows=[reference(f) for f in fluxes]
report={'status':'computed','input':str(source.resolve()),'method':'independently reconstructed tetrahedral face advection-diffusion matrix with exact affine matrix exponential',
        'scope':'rigid translating control volume and declared cellwise carrier; fixed shape and co-moving uniform boundary traces; drive mechanics excluded',
        'mesh_velocity_m_s':w[0].tolist(),'fluid_velocity_by_cell_m_s':u.tolist(),'cell_volumes_m3':vol.tolist(),
        'geometric_conservation':'verified rigid translation and zero per-cell swept volume rate','channels':rows,
        'limitations':'continuum discretization and actual material, boundary and device errors unknown; same spatial mesh, no continuum error bound'}
with out.open('x',encoding='utf8') as f:json.dump(report,f,indent=2);f.write('\n')
print(json.dumps(report,ensure_ascii=False))
