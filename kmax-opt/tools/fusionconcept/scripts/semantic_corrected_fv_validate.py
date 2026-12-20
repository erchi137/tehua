"""Independent changed-input, analytic patch and common solver FV validation."""
import hashlib
import json
import subprocess
import sys
import time
import tomllib
from pathlib import Path

import numpy as np
from semantic_model_provenance import evaluator_source_digest
from semantic_julia_command import julia_command

ROOT=Path(__file__).resolve().parent.parent


def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(command,log):
    with log.open('x',encoding='utf8') as f:
        completed=subprocess.run(command,cwd=ROOT,stdout=f,stderr=subprocess.STDOUT)
    if completed.returncode:raise RuntimeError(f'command failed ({completed.returncode}); inspect {log}')


def validate(gap_path,stage_path,out):
    gap_path,stage_path,out=map(lambda p:Path(p).resolve(),(gap_path,stage_path,out))
    out.mkdir(parents=True,exist_ok=False);started=time.time()
    gap=json.loads(gap_path.read_text(encoding='utf8'));status=json.loads((stage_path/'stage_status.json').read_text(encoding='utf8'))
    card_path=stage_path/'model_staged.toml';card=tomllib.loads(card_path.read_text(encoding='utf8'))
    if (status.get('status')!='staged_unvalidated' or digest(card_path)!=status['model_sha256'] or
        card.get('source_gap_sha256')!=digest(gap_path)):
        raise ValueError('staged card is not bound to the real gap')
    source=Path(gap['candidate']['path']);source_info=status['selected_source']
    if (digest(source)!=gap['candidate']['sha256'] or digest(source_info['source_pdf'])!=source_info['source_sha256'] or
        digest(source_info['pages_path'])!=source_info['pages_sha256']):
        raise ValueError('candidate or selected source changed')
    names=('semantic_corrected_fv_stage.py','semantic_corrected_fv_validate.py','semantic_corrected_fv_holdout.py',
           'semantic_corrected_fv_trial.jl','semantic_corrected_fv_negative.jl','semantic_corrected_fv_registration.jl',
           'semantic_fv_nonorthogonal.py','semantic_fv_nonorthogonal_operator.jl','semantic_fv_nonorthogonal_probe.py')
    frozen={name:digest(ROOT/'scripts'/name) for name in names};evaluator=evaluator_source_digest()
    hold=out/'holdout.toml';plan=out/'holdout_plan.json';reference=out/'holdout_reference.json'
    patch=out/'analytic_patch.json';negative=out/'domain_negative.toml';trial=out/'production_trial'
    holdout=str(ROOT/'scripts/semantic_corrected_fv_holdout.py')
    commands={
        'freeze':[sys.executable,holdout,'prepare',str(source),str(hold),str(plan)],
        'patch':[sys.executable,str(ROOT/'scripts/semantic_fv_nonorthogonal_probe.py'),str(source),str(patch)],
    }
    for name in ('freeze','patch'):run(commands[name],out/(name+'.log'))
    solver=gap['solver_contract'];dt=float(solver['dt_s']);steps=int(solver.get('steps',solver.get('requested_steps')))
    tol=float(solver.get('tolerance',solver.get('acceptance_tolerance')))
    trajectory_tol=float(solver.get('trajectory_tolerance',solver.get('trajectory_numerical_tolerance')))
    hold_sha=digest(hold)
    commands['reference']=[sys.executable,holdout,'reference',str(hold),str(reference),'--dt',str(dt),'--steps',str(steps)]
    commands['negative']=julia_command()+[str(ROOT/'scripts/semantic_corrected_fv_negative.jl'),
                          str(card_path),str(source),str(negative)]
    commands['production']=julia_command()+[str(ROOT/'scripts/semantic_corrected_fv_trial.jl'),
                            str(card_path),str(hold),str(trial),str(dt),str(steps),str(tol),str(trajectory_tol)]
    for name in ('reference','negative','production'):run(commands[name],out/(name+'.log'))
    if (digest(hold)!=hold_sha or digest(card_path)!=status['model_sha256'] or
        any(digest(ROOT/'scripts'/name)!=h for name,h in frozen.items())):
        raise ValueError('model, holdout or validation source changed during validation')
    patch_data=json.loads(patch.read_text(encoding='utf8'));neg=tomllib.loads(negative.read_text(encoding='utf8'))
    if patch_data.get('status')!='development_probe_passed_not_registered' or neg.get('status')!='rejected':
        raise ValueError('analytic patch or out-of-domain rejection failed')
    ref=json.loads(reference.read_text(encoding='utf8'));result_path=trial/'result.toml'
    result=tomllib.loads(result_path.read_text(encoding='utf8'));sem=result['semantic_reference'];actual=result['solver']
    if (ref.get('status')!='computed' or ref.get('input_sha256')!=hold_sha or actual.get('status')!='converged' or
        actual.get('requested_steps')!=steps or actual.get('completed_steps')!=steps or actual.get('dt_s')!=dt or
        actual.get('acceptance_tolerance')!=tol or actual.get('trajectory_numerical_tolerance')!=trajectory_tol or
        sem['capabilities']['full_evaluation']['status']!='computed_for_declared_task'):
        raise ValueError('reference or common production task incomplete')
    prefix=card['model_key'];checks=sem['model_applicability']['checks']
    selected=[x for x in checks if str(x.get('contract_id','')).startswith(prefix) and
              x.get('status')=='within_executable_declared_domains']
    if len(selected)!=len(ref['channels']):raise ValueError('production trial did not select all new model channels')
    rows=[]
    for channel in ref['channels']:
        field=channel['field'];idx=np.asarray(result['states']['semantic_state_'+field]['indices'],dtype=int)-1
        q=np.asarray(channel['cell_values'][0]);A=np.asarray(channel['semidiscrete_matrix']);b=np.asarray(channel['semidiscrete_offset'])
        if not np.array_equal(np.asarray(actual['trajectory_initial_state'])[idx],q):raise ValueError('holdout initial state differs')
        worst=0.
        for sample in result['implicit_trajectory']:
            q=np.linalg.solve(np.eye(len(q))-dt*A,q+dt*b)
            worst=max(worst,float(np.max(np.abs(np.asarray(sample['y'])[idx]-q))))
        scale=max(float(np.max(np.abs(channel['cell_values'][0]))),1e-300)
        if len(result['implicit_trajectory'])!=steps or worst>1e-10*scale+1e-13*scale:
            raise ValueError('production trajectory disagrees with independent implicit-Euler reconstruction')
        rows.append({'process':channel['process'],'max_abs_implicit_euler_difference':worst,
                     'end_implicit_vs_exponential_difference':float(np.max(np.abs(q-np.asarray(channel['cell_values'][-1])))),
                     'reference_inventory_balance_defect':channel['balance_defect']})
    report={'schema':'corrected_fv_validation_v1','status':'independent_holdout_passed_not_registered',
            'gap':str(gap_path),'gap_sha256':digest(gap_path),'model_key':prefix,'model_card':str(card_path),
            'model_card_sha256':digest(card_path),'stage_status':str(stage_path/'stage_status.json'),
            'stage_status_sha256':digest(stage_path/'stage_status.json'),'source_pdf':source_info['source_pdf'],
            'source_pdf_sha256':source_info['source_sha256'],'holdout_input':str(hold),'holdout_input_sha256':hold_sha,
            'holdout_plan':str(plan),'holdout_plan_sha256':digest(plan),'holdout_reference':str(reference),
            'holdout_reference_sha256':digest(reference),'analytic_patch':str(patch),'analytic_patch_sha256':digest(patch),
            'domain_negative':str(negative),'domain_negative_sha256':digest(negative),'production_result':str(result_path),
            'production_result_sha256':digest(result_path),'validation_sources_sha256':frozen,
            'evaluator_source_sha256':evaluator,'commands':commands,'channels':rows,
            'full_evaluation':'computed_for_declared_task','selected_model_channels':len(selected),
            'limitations':'finite discrete tests; no continuum, physical or device error bound',
            'elapsed_s':time.time()-started}
    (out/'validation.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf8')
    return report


if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit('usage: GAP STAGE_DIRECTORY NEW_DIRECTORY')
    result=validate(*sys.argv[1:]);print(json.dumps({'status':result['status'],'model_key':result['model_key']}))
