"""Freeze a changed-input holdout and compute its semidiscrete FV reference.

The reference uses an independent Python implementation and matrix
exponentials. It measures agreement for this scheme and window only; it does
not establish a continuum discretization or device error bound.
"""
import argparse
import copy
import hashlib
import json
import tomllib
from pathlib import Path

import numpy as np
from scipy.linalg import expm
import toml
from semantic_fv_nonorthogonal import CorrectedTetraFlux


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def prepare(source,out):
    raw=tomllib.loads(source.read_text(encoding='utf8'));hold=copy.deepcopy(raw)
    sem=hold['semantic'];params={p['id']:p for p in sem['parameters']};stores={s['id']:s for s in sem['stores']}
    processes=[p for p in sem['computed_processes'] if p.get('required_closure_category') in
               ('r02_fv_face_flux_energy','r02_fv_face_flux_species')]
    touched=set()
    for proc in processes:
        for port,mult in (('field',0.8),('boundary',1.2),('velocity',1.15),('diffusivity',1.3)):
            binding=proc['inputs'][port];kind,name=binding.split(':',1)
            if (kind,name) in touched:continue
            obj=stores[name] if kind=='store' else params[name]
            key='initial_value' if kind=='store' else 'value'
            value=np.asarray(obj[key],float)*mult
            obj[key]=value.tolist();touched.add((kind,name))
    if not touched:raise ValueError('no actual transport inputs were changed')
    text=toml.dumps(hold)
    if tomllib.loads(text)!=hold:raise ValueError('holdout declarations did not round trip')
    with out.open('x',encoding='utf8') as stream:stream.write(text)
    return {'status':'holdout_frozen','source':str(source.resolve()),'source_sha256':sha(source),
            'holdout':str(out.resolve()),'holdout_sha256':sha(out),
            'changes':'scale initial field 0.8, declared boundary 1.2, carrier velocity 1.15 and homogeneous diffusivity 1.3',
            'unchanged':'geometry, moving-frame declaration and time window'}


def reference(source,dt,steps):
    if not np.isfinite(dt) or dt<=0 or steps<=0:raise ValueError('invalid time window')
    sem=tomllib.loads(source.read_text(encoding='utf8'))['semantic']
    params={p['id']:p for p in sem['parameters']};stores={s['id']:s for s in sem['stores']}
    processes=[p for p in sem['computed_processes'] if p.get('required_closure_category') in
               ('r02_fv_face_flux_energy','r02_fv_face_flux_species')]
    rows=[]
    for proc in processes:
        def value(name):return np.asarray(params[proc['inputs'][name].split(':',1)[1]]['value'],float)
        x=value('coordinates').T;cells=value('connectivity').T.astype(int)-1
        kinds={tuple(sorted(row)):{1:'wall',2:'open',3:'periodic'}[int(k)]
               for row,k in zip(value('boundary_vertices').T.astype(int)-1,value('boundary_kinds'))}
        pair=value('periodic_pair_vertices').T.astype(int)-1
        op=CorrectedTetraFlux(x,cells,kinds,[(pair[0],pair[1])])
        q0=np.asarray(stores[proc['inputs']['field'].split(':',1)[1]]['initial_value'],float)
        bv=value('boundary')
        if not np.all(bv==bv[0]):raise ValueError('reference adapter currently requires uniform face trace')
        b={k:float(bv[0]) for k,kind in kinds.items() if kind=='open'}
        u=value('velocity').T;w=value('mesh_velocity').T;D=value('diffusivity')
        if not np.all(w==w[0]):raise ValueError('reference requires rigid translation')
        def flux(q):
            a,d=op.flux(q,b,u,w[0],D);return a+d
        n=len(q0);f0=flux(np.zeros(n));basis=np.eye(n)
        matrix=np.column_stack([flux(row)-f0 for row in basis])
        incidence=np.column_stack([op.divergence(np.eye(len(op.faces))[i]) for i in range(len(op.faces))])
        A=-(incidence@matrix)/op.volumes[:,None];c=-(incidence@f0)/op.volumes
        open_mask=np.asarray([f.neighbor is None and kinds[f.vertices]=='open' for f in op.faces],float)
        M=np.zeros((n+2,n+2));M[:n,:n]=A;M[:n,n]=c
        M[n+1,:n]=open_mask@matrix;M[n+1,n]=open_mask@f0
        initial=np.r_[q0,1.,0.];times=[dt*i for i in range(steps+1)]
        states=[expm(M*t)@initial for t in times]
        defect=float(np.dot(op.volumes,states[-1][:n]-q0)+states[-1][-1])
        if abs(defect)>1e-10*max(1.,abs(float(np.dot(op.volumes,q0)))):raise ValueError('integrated balance failed')
        rows.append({'process':proc['id'],'field':proc['inputs']['field'].split(':',1)[1],
                     'times_s':times,'cell_values':[v[:n].tolist() for v in states],
                     'cell_volumes':op.volumes.tolist(),'initial_inventory':float(np.dot(op.volumes,q0)),
                     'final_inventory':float(np.dot(op.volumes,states[-1][:n])),
                     'integrated_open_outflow':float(states[-1][-1]),'balance_defect':defect,
                     'eigenvalues_real':np.linalg.eigvals(A).real.tolist(),
                     'semidiscrete_matrix':A.tolist(),'semidiscrete_offset':c.tolist(),
                     'face_vertices_1based':[[int(i)+1 for i in f.vertices] for f in op.faces],
                     'face_owner_1based':[f.owner+1 for f in op.faces],
                     'face_neighbor_1based':[f.neighbor+1 if f.neighbor is not None else 0 for f in op.faces],
                     'initial_face_flux':flux(q0).tolist()})
    return {'status':'computed','input':str(source.resolve()),'input_sha256':sha(source),
            'method':'independent Python corrected FV flux basis, exact affine semidiscrete matrix exponential',
            'channels':rows,'limitations':['same spatial discretization; not independent continuum validation',
                'initial, boundary, velocity and diffusion varied within declared assumptions',
                'continuous, material, boundary and physical-device errors unknown']}


if __name__=='__main__':
    parser=argparse.ArgumentParser();sub=parser.add_subparsers(dest='action',required=True)
    p=sub.add_parser('prepare');p.add_argument('input',type=Path);p.add_argument('output',type=Path);p.add_argument('report',type=Path)
    p=sub.add_parser('reference');p.add_argument('input',type=Path);p.add_argument('output',type=Path);p.add_argument('--dt',type=float,required=True);p.add_argument('--steps',type=int,required=True)
    a=parser.parse_args()
    if a.action=='prepare':result=prepare(a.input,a.output);out=a.report
    else:result=reference(a.input,a.dt,a.steps);out=a.output
    with out.open('x',encoding='utf8') as stream:json.dump(result,stream,indent=2,allow_nan=False)
    print(json.dumps({'status':result['status'],'output':str(out)},ensure_ascii=False))
