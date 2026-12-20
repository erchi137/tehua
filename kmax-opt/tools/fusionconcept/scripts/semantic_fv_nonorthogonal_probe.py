"""Independent affine patch and declared periodic geometry tests for the FV prototype.

This is development evidence only. It neither publishes a model nor validates
the continuum error for the candidate trajectory.
"""
import argparse
import json
import tomllib
from pathlib import Path

import numpy as np
from semantic_fv_nonorthogonal import CorrectedTetraFlux


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('candidate',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    if args.output.exists():raise ValueError('output already exists')
    raw=tomllib.loads(args.candidate.read_text(encoding='utf8'))
    s=raw['semantic'];p={x['id']:x for x in s['parameters']};stores={x['id']:x for x in s['stores']}
    process=next(x for x in s['computed_processes'] if x.get('required_closure_category')=='r02_fv_face_flux_energy')
    def value(port):return np.asarray(p[process['inputs'][port].split(':',1)[1]]['value'],dtype=float)
    x=value('coordinates').T;cells=value('connectivity').T.astype(int)-1
    boundary_vertices=value('boundary_vertices').T.astype(int)-1;kinds=value('boundary_kinds').astype(int)
    boundary_map={tuple(sorted(face)): {1:'wall',2:'open',3:'periodic'}[kind] for face,kind in zip(boundary_vertices,kinds)}
    pair=value('periodic_pair_vertices').T.astype(int)-1
    # Manufactured affine solution with independent exact face-gradient flux;
    # all external traces are prescribed solely for this development patch.
    patch=CorrectedTetraFlux(x,cells,{key:'open' for key in boundary_map})
    exact_g=np.array([0.63,-1.17,0.48]);intercept=2.4;coef=0.37
    field=intercept+patch.centers@exact_g
    trace={f.vertices:intercept+f.center@exact_g for f in patch.faces if f.neighbor is None}
    g=patch.gradient(field,trace)
    _,numeric=patch.flux(field,trace,np.zeros((len(cells),3)),np.zeros(3),np.full(len(cells),coef))
    expected=np.array([-coef*np.dot(f.area,exact_g) for f in patch.faces])
    gradient_error=float(np.max(np.abs(g-exact_g)));flux_error=float(np.max(np.abs(numeric-expected)))
    balance_error=float(np.max(np.abs(patch.divergence(numeric))))
    if max(gradient_error,flux_error,balance_error)>1e-11:raise ValueError('manufactured affine patch failed')
    # Actual geometry and declared constant face traces, periodic identification,
    # initial fields and carrier velocity. Conservation is algebraically exact.
    actual=CorrectedTetraFlux(x,cells,boundary_map,[(pair[0],pair[1])])
    q=np.asarray(stores[process['inputs']['field'].split(':',1)[1]]['initial_value'],float)
    values=value('boundary')
    if not np.all(values==values[0]):raise ValueError('probe expects declared uniform traces')
    actual_trace={key:float(values[0]) for key,kind in boundary_map.items() if kind=='open'}
    u=value('velocity').T;w=value('mesh_velocity').T
    if not np.all(w==w[0]):raise ValueError('probe requires rigid translation')
    D=value('diffusivity');adv,diff=actual.flux(q,actual_trace,u,w[0],D)
    la=actual.face_index[tuple(sorted(pair[0]))];lb=actual.face_index[tuple(sorted(pair[1]))]
    seam=float(abs(adv[la]+adv[lb])+abs(diff[la]+diff[lb]))
    total=adv+diff;open_flux=sum(total[i] for i,f in enumerate(actual.faces) if f.neighbor is None and boundary_map[f.vertices]=='open')
    balance=float(abs(actual.divergence(total).sum()-open_flux))
    adv_changed,diff_changed=actual.flux(q*0.7,{k:v*1.3 for k,v in actual_trace.items()},u*1.2,w[0],D*1.4)
    sensitivity=float(np.linalg.norm((adv_changed+diff_changed)-total))
    if seam>1e-12 or balance>1e-12 or sensitivity<=1e-12:raise ValueError('periodic conservation or input sensitivity failed')
    report={'status':'development_probe_passed_not_registered',
            'candidate':str(args.candidate.resolve()),
            'manufactured_case':{'scope':'actual tetrahedral geometry, all-open affine test traces; not the candidate boundary task',
                'field_intercept':intercept,'field_gradient':exact_g.tolist(),'diffusivity':coef,
                'reference':'analytic Fick flux -D * gradient dot oriented face area',
                'max_gradient_abs_error':gradient_error,'max_flux_abs_error':flux_error,
                'max_cell_flux_balance_abs_error':balance_error},
            'declared_periodic_case':{'scope':'actual geometry and initial inputs, semidiscrete flux only',
                'periodic_pair_flux_defect':seam,'global_balance_defect':balance,
                'changed_field_boundary_velocity_diffusivity_flux_norm':sensitivity},
            'limitations':['development operator only','trajectory, stability, model selection and independent holdout not yet tested',
                           'no continuum discretization or physical error bound']}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open('x',encoding='utf8') as stream:json.dump(report,stream,indent=2,allow_nan=False)
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
