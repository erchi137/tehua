"""Validate a staged face operator on a pre-frozen independent input.

Validation is evidence only.  The staged model is not registered here.
"""
import copy
import hashlib
import json
import subprocess
import sys
import time
import tomllib
from pathlib import Path

import numpy as np
from scipy.linalg import expm
import toml
from semantic_julia_command import julia_command


def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def model_matches(card, raw):
    sem=raw['semantic'];task=sem.get('physical_task',{});motion=task.get('mesh_motion',{})
    if (motion.get('mode')!='rigid_translation' or
        motion.get('time_law')!='x(t)=x_initial+mesh_velocity*(t-t_initial)' or
        not (motion.get('boundary_frame')=='comoving' or motion.get('boundary_traces')==
             'declared uniform traces move with the control-volume faces')):
        return False
    params={p['id']:p for p in sem['parameters']};stores={s['id']:s for s in sem['stores']}
    available=sem['computed_processes']
    for c in card['process_channels']:
        matches=[]
        for p in available:
            if p.get('required_closure_category')!=c['category']:
                continue
            inputs=p.get('inputs',{})
            if set(inputs)!=set(c['fixed_inputs'])|{'field','boundary'}:
                continue
            if motion.get('coordinates_at_initial_time')!=inputs.get('coordinates') or motion.get('mesh_velocity')!=inputs.get('mesh_velocity'):
                continue
            try:
                fk,fn=inputs['field'].split(':',1);bk,bn=inputs['boundary'].split(':',1)
                if fk!='store' or bk!='parameter':continue
                field=stores[fn];boundary=params[bn]
                ft={k:field[k] for k in c['field_type']};bt={k:boundary[k] for k in c['boundary_type']}
                if ft!=c['field_type'] or bt!=c['boundary_type']:continue
                b=boundary['value']
                q=field['initial_value']
                if (len(b)!=len(c['face_operator']['vertices_1based']) or
                    len(q)!=len(c['face_operator']['matrix'][0]) or
                    not b or any(not np.isfinite(x) or x!=b[0] for x in b) or
                    any(not np.isfinite(x) for x in q)):
                    continue
                matched=True
                for port, expected in c['fixed_inputs'].items():
                    kind,name=inputs[port].split(':',1)
                    if kind!='parameter':matched=False;break
                    actual={k:v for k,v in params[name].items() if k!='id'}
                    if actual!=expected:matched=False;break
                if matched:matches.append(p)
            except (KeyError,TypeError,ValueError):
                continue
        if len(matches)!=1:return False
    return True


def validate(gap_path, stage_dir, out):
    gap_path,stage_dir,out=map(lambda x:Path(x).resolve(),(gap_path,stage_dir,out))
    out.mkdir(parents=True,exist_ok=False);started=time.time()
    gap=json.loads(gap_path.read_text(encoding='utf8'))
    plan=json.loads((stage_dir/'holdout_plan.json').read_text(encoding='utf8'))
    stage_status=json.loads((stage_dir/'stage_status.json').read_text(encoding='utf8'))
    model_path=stage_dir/'model_staged.json'; hold_path=Path(plan['holdout_input'])
    if (plan['status']!='frozen_before_holdout_reference' or not plan.get('production_acceptance') or
        digest(model_path)!=plan['staged_model_sha256'] or
        digest(stage_dir/'holdout_plan.json')!=stage_status['holdout_plan_sha256'] or
        digest(model_path)!=stage_status['model_sha256'] or
        digest(hold_path)!=plan['holdout_input_sha256']):
        raise ValueError('frozen model or holdout input changed')
    frozen_sources={'validation_source_sha256':Path(__file__),
                    'trial_source_sha256':Path(__file__).with_name('semantic_reference_model_trial.jl'),
                    'reference_source_sha256':Path(__file__).with_name('semantic_reference_cellwise_transport.py'),
                    'reference_adapter_sha256':Path(__file__).with_name('semantic_reference_rigid_adapter.py'),
                    'reference_registry_sha256':Path(__file__).with_name('semantic_reference_registry.py'),
                    'registration_source_sha256':Path(__file__).with_name('semantic_reference_model_library.jl')}
    if any(digest(path)!=plan.get(key) for key,path in frozen_sources.items()):
        raise ValueError('a frozen validation source changed before holdout reference execution')
    card=json.loads(model_path.read_text(encoding='utf8'))
    raw=tomllib.loads(hold_path.read_text(encoding='utf8'))
    if not model_matches(card,raw):raise ValueError('holdout input does not satisfy staged model domain')
    negative=copy.deepcopy(raw)
    first=card['process_channels'][0];proc=next(p for p in negative['semantic']['computed_processes']
                                                if p.get('required_closure_category')==first['category'])
    mesh_id=proc['inputs']['mesh_velocity'].split(':',1)[1]
    mesh=next(p for p in negative['semantic']['parameters'] if p['id']==mesh_id)
    mesh['value'][0][0]=float(mesh['value'][0][0])+1.0
    if model_matches(card,negative):raise ValueError('out-of-domain mesh velocity was accepted')
    hold_gap=copy.deepcopy(gap);hold_gap['candidate']={'path':str(hold_path),'sha256':digest(hold_path)}
    hold_gap['purpose']='frozen independent validation input; not a search candidate'
    hold_gap_path=out/'holdout_gap.json';hold_gap_path.write_text(json.dumps(hold_gap,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
    command=[sys.executable,str(Path(__file__).with_name('semantic_reference_run.py')),str(hold_gap_path),str(out/'reference')]
    with (out/'holdout_reference.log').open('x',encoding='utf8') as log:
        result=subprocess.run(command,stdout=log,stderr=subprocess.STDOUT)
    attempt_path=out/'reference'/'attempt.json'
    if result.returncode or not attempt_path.is_file():raise RuntimeError('holdout reference did not complete')
    attempt=json.loads(attempt_path.read_text(encoding='utf8'))
    if attempt.get('status')!='reference_computed':raise RuntimeError('holdout reference failed numerical checks')
    if any(attempt.get(key)!=plan[expected] for key,expected in
           (('reference_source_sha256','reference_source_sha256'),('adapter_source_sha256','reference_adapter_sha256'),
            ('registry_source_sha256','reference_registry_sha256'))):
        raise ValueError('holdout reference used sources other than the frozen versions')
    reference=Path(attempt['output'])
    if digest(reference)!=attempt['output_sha256']:raise ValueError('holdout reference output changed')
    ref=json.loads(reference.read_text(encoding='utf8'))
    # The production trial and its acceptance were frozen in the holdout plan
    # before the independent reference above was run. This is process-local;
    # it does not add the staged model to the formal model library.
    text=toml.dumps(card)
    if tomllib.loads(text)!=card:raise ValueError('staged card cannot be represented exactly for Julia')
    card_toml=out/'trial_card.toml';card_toml.write_text(text,encoding='utf8')
    solver=gap['solver_contract'];dt=float(solver['dt_s']);steps=int(solver.get('steps',solver.get('requested_steps')))
    tol=float(solver.get('tolerance',solver.get('acceptance_tolerance')))
    trajectory_tol=float(solver.get('trajectory_tolerance',solver.get('trajectory_numerical_tolerance')))
    trial=Path(__file__).with_name('semantic_reference_model_trial.jl');trial_dir=out/'production_trial'
    negative_path=out/'production_domain_negative.toml'
    production_command=julia_command()+[str(trial),str(card_toml),str(hold_path),
                        str(trial_dir),str(dt),str(steps),str(tol),str(trajectory_tol),str(negative_path)]
    with (out/'production_trial.log').open('x',encoding='utf8') as log:
        production=subprocess.run(production_command,cwd=Path(__file__).resolve().parent.parent,stdout=log,stderr=subprocess.STDOUT)
    result_path=trial_dir/'result.toml'
    if production.returncode or not result_path.is_file() or not negative_path.is_file():
        raise RuntimeError('production trial or out-of-domain check failed; inspect production_trial.log')
    if any(digest(path)!=plan[key] for key,path in frozen_sources.items()):
        raise ValueError('a frozen validation source changed during holdout execution')
    negative_report=tomllib.loads(negative_path.read_text(encoding='utf8'))
    result=tomllib.loads(result_path.read_text(encoding='utf8'));actual_solver=result['solver'];semantic=result['semantic_reference']
    if (negative_report.get('status')!='rejected' or actual_solver.get('status')!='converged' or
        actual_solver.get('completed_steps')!=steps or actual_solver.get('requested_steps')!=steps or
        actual_solver.get('dt_s')!=dt or actual_solver.get('acceptance_tolerance')!=tol or
        actual_solver.get('trajectory_numerical_tolerance')!=trajectory_tol or
        semantic['capabilities']['full_evaluation']['status']!='computed_for_declared_task'):
        raise ValueError('production trial is incomplete or differs from its original solver contract')
    selected=[x for x in semantic['model_applicability']['checks']
              if str(x.get('contract_id','')).startswith('reference_face_operator_')]
    if len(selected)!=len(card['process_channels']):raise ValueError('trial models were not actually selected')
    processes={p['id']:p for p in raw['semantic']['computed_processes']};params={p['id']:p for p in raw['semantic']['parameters']}
    stores={s['id']:s for s in raw['semantic']['stores']};rows=[]
    for observed in ref['channels']:
        p=processes[observed['process']]; matches=[c for c in card['process_channels'] if c['category']==p['required_closure_category']]
        if len(matches)!=1:raise ValueError('model channel is ambiguous for validation')
        c=matches[0];o=c['face_operator'];h=observed['face_operator']
        for key in ('vertices_1based','owner_1based','neighbor_1based','boundary_kind'):
            if o[key]!=h[key]:raise ValueError('holdout geometry or face topology differs')
        Aadv=np.asarray(o['advective_matrix']);Adiff=np.asarray(o['diffusive_matrix'])
        badv=np.asarray(o['advective_boundary_gain']);bdiff=np.asarray(o['diffusive_boundary_gain'])
        Hadv=np.asarray(h['advective_matrix']);Hdiff=np.asarray(h['diffusive_matrix'])
        hadv=np.asarray(h['advective_boundary_gain']);hdiff=np.asarray(h['diffusive_boundary_gain'])
        n=len(ref['cell_volumes_m3']);nf=len(o['owner_1based']);incidence=np.zeros((n,nf))
        for i,(owner,neighbor) in enumerate(zip(o['owner_1based'],o['neighbor_1based'])):
            incidence[owner-1,i]=1
            if neighbor:incidence[neighbor-1,i]=-1
        boundary=params[p['inputs']['boundary'].split(':',1)[1]]['value'][0]
        q0=np.asarray(stores[p['inputs']['field'].split(':',1)[1]]['initial_value'],dtype=float)
        volumes=np.asarray(ref['cell_volumes_m3']);M=np.zeros((n+1,n+1))
        M[:n,:n]=-(incidence@(Aadv+Adiff))/volumes[:,None]
        M[:n,n]=-(incidence@((badv+bdiff)*boundary))/volumes
        worst=0.;worst_trajectory=0.
        for t,qvalues in zip(observed['times_s'],observed['cell_values']):
            q=np.asarray(qvalues);pred=(expm(M*t)@np.r_[q0,1.])[:n]
            worst_trajectory=max(worst_trajectory,float(np.max(np.abs(pred-q))))
            for left,right in ((Aadv@q+badv*boundary,Hadv@q+hadv*boundary),
                               (Adiff@q+bdiff*boundary,Hdiff@q+hdiff*boundary)):
                diff=float(np.max(np.abs(left-right)));scale=max(float(np.max(np.abs(right))),1e-300)
                worst=max(worst,diff/scale)
                if diff>1e-10*scale+1e-13*max(float(np.max(np.abs(left))),scale):
                    raise ValueError('holdout face flux mismatch')
        qscale=max(float(np.max(np.abs(q0))),1e-300)
        if worst_trajectory>1e-10*qscale+1e-13*qscale:raise ValueError('holdout trajectory mismatch')
        indices=[i-1 for i in result['states']['semantic_state_'+observed['field']]['indices']]
        actual_initial=np.asarray(actual_solver['trajectory_initial_state'])[indices]
        if not np.array_equal(actual_initial,q0):raise ValueError('production trial initial field differs from holdout')
        reconstructed=q0.copy();worst_production=0.
        for sample in result['implicit_trajectory']:
            reconstructed=np.linalg.solve(np.eye(n)-dt*M[:n,:n],reconstructed+dt*M[:n,n])
            actual=np.asarray(sample['y'])[indices]
            worst_production=max(worst_production,float(np.max(np.abs(actual-reconstructed))))
        if len(result['implicit_trajectory'])!=steps or worst_production>1e-10*qscale+1e-13*qscale:
            raise ValueError('production implicit-Euler trajectory differs from independent reconstruction')
        rows.append({'category':c['category'],'max_relative_face_flux_difference':worst,
                     'max_absolute_trajectory_difference':worst_trajectory,
                     'max_absolute_production_implicit_euler_difference':worst_production})
    report={'status':'independent_holdout_passed_not_registered','model_sha256':digest(model_path),
            'validator_source_sha256':digest(__file__),
            'holdout_plan_sha256':digest(stage_dir/'holdout_plan.json'),'holdout_reference':str(attempt_path),
            'holdout_reference_sha256':digest(reference),'domain_negative':'nonuniform mesh velocity rejected',
            'production_trial_command':production_command,'production_trial_source_sha256':digest(trial),
            'production_result':str(result_path),'production_result_sha256':digest(result_path),
            'production_domain_negative':str(negative_path),'production_domain_negative_sha256':digest(negative_path),
            'production_result_status':semantic['capabilities']['result_status'],
            'channels':rows,'elapsed_s':time.time()-started,
            'limitations':'fixed mesh and coefficients; numerical comparison is not a physical error bound; production integration not verified'}
    (out/'validation.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf8')


if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit('usage: semantic_model_validate.py GAP STAGE_DIR NEW_DIRECTORY')
    validate(*sys.argv[1:])
