"""Stage a typed, fixed-domain face operator from an actual checked reference.

This produces evidence and a frozen holdout input only; it never registers a
model.  Reference coefficients are process data, not a device template.
"""
import copy
import hashlib
import json
import sys
import time
import tomllib
from pathlib import Path

import toml
from semantic_model_provenance import evaluator_source_digest
from semantic_gap_contract import problem_contract


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def stage(gap_path, attempt_path, out):
    gap_path, attempt_path, out = map(lambda p: Path(p).resolve(), (gap_path, attempt_path, out))
    out.mkdir(parents=True, exist_ok=False)
    started=time.time()
    gap=json.loads(gap_path.read_text(encoding='utf8'))
    attempt=json.loads(attempt_path.read_text(encoding='utf8'))
    if (attempt.get('status')!='reference_computed' or attempt.get('gap_sha256')!=digest(gap_path) or
        attempt.get('selection',{}).get('selected')!='tetrahedral_cellwise_carrier_matrix_exponential_v1'):
        raise ValueError('no matching checked cellwise reference for this gap')
    source=Path(gap['candidate']['path'])
    reference=Path(attempt['output'])
    if digest(source)!=gap['candidate']['sha256'] or digest(reference)!=attempt['output_sha256']:
        raise ValueError('candidate or reference changed after the checked run')
    raw=tomllib.loads(source.read_text(encoding='utf8'))
    ref=json.loads(reference.read_text(encoding='utf8'))
    sem=raw['semantic'];params={p['id']:p for p in sem['parameters']};stores={s['id']:s for s in sem['stores']}
    processes={p['id']:p for p in sem['computed_processes']}
    channels=[]
    for channel in ref['channels']:
        proc=processes[channel['process']];inputs=proc['inputs'];field=stores[inputs['field'].split(':',1)[1]]
        boundary=params[inputs['boundary'].split(':',1)[1]]
        static={}
        for port, binding in inputs.items():
            if port in ('field','boundary'):
                continue
            kind,name=binding.split(':',1)
            if kind!='parameter':
                raise ValueError(f'{port} must have a declared fixed parameter')
            static[port]=copy.deepcopy(params[name])
            static[port].pop('id',None)
        field_type={k:copy.deepcopy(field[k]) for k in ('unit','shape','space','component_extents','spatial_extents') if k in field}
        boundary_type={k:copy.deepcopy(boundary[k]) for k in ('unit','shape','space','component_extents','spatial_extents') if k in boundary}
        channels.append({'category':proc['required_closure_category'],'field_type':field_type,
                         'boundary_type':boundary_type,'fixed_inputs':static,'face_operator':channel['face_operator'],
                         'output_unit':'W' if proc['required_closure_category']=='r02_fv_face_flux_energy' else '1/s'})
    if not channels:
        raise ValueError('reference has no process operators')
    if len({c['category'] for c in channels})!=len(channels):
        raise ValueError('staged template requires one unambiguous process per category')
    card={'schema':'staged_reference_face_operator_v1','status':'unvalidated',
          'problem_contract_json':json.dumps(problem_contract(gap),ensure_ascii=False,sort_keys=True),
          'process_channels':channels,'source_gap_sha256':digest(gap_path),
          'builder_source_sha256':digest(__file__),
          'reference_output_sha256':digest(reference), 'reference_attempt_sha256':digest(attempt_path),
          'assumptions':['fixed tetrahedral geometry and topology','time-independent prescribed cellwise carrier and uniform rigid mesh velocity',
                         'fixed per-cell diffusivity','uniform co-moving boundary traces','carrier continuity, momentum and mechanical drive excluded'],
          'domain':'exact declared geometry, velocities, diffusivity and topology; field and uniform boundary values may vary',
          'reference_numerical_error':'matrix exponential numerical roundoff and fixed-mesh discretization not bounded',
          'model_approximation_error':'unknown until independent holdout',
          'physical_error':'unknown; no physical-device validation'}
    (out/'model_staged.json').write_text(json.dumps(card,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf8')
    hold=copy.deepcopy(raw);hold_params={p['id']:p for p in hold['semantic']['parameters']}
    hold_stores={s['id']:s for s in hold['semantic']['stores']}
    changed_fields=set();changed_bounds=set()
    for channel in ref['channels']:
        proc=processes[channel['process']];f=proc['inputs']['field'].split(':',1)[1];b=proc['inputs']['boundary'].split(':',1)[1]
        if f not in changed_fields:
            hold_stores[f]['initial_value']=[float(x)*0.6 for x in hold_stores[f]['initial_value']];changed_fields.add(f)
        if b not in changed_bounds:
            hold_params[b]['value']=[float(x)*1.4 for x in hold_params[b]['value']];changed_bounds.add(b)
    if hold==raw:
        raise ValueError('independent holdout inputs did not change')
    hold_path=out/'holdout_input.toml';text=toml.dumps(hold)
    if tomllib.loads(text)!=hold:
        raise ValueError('holdout input could not be represented without changing declarations')
    hold_path.write_text(text,encoding='utf8')
    plan={'schema':'independent_face_operator_holdout_v1','status':'frozen_before_holdout_reference',
          'holdout_input':str(hold_path),'holdout_input_sha256':digest(hold_path),
          'changed_inputs':'multiply initial conserved cell fields by 0.6 and uniform boundary traces by 1.4',
          'unchanged_inputs':'geometry, cell/mesh velocity, diffusion, topology and time window',
          'acceptance':'compare independent reference face flux components and exact semidiscrete trajectory against staged affine operator; numerical tolerance 1e-10 relative plus 1e-13 of the corresponding face-flux scale, or initial-field scale for trajectory; check exact fixed-input applicability and reject changed mesh velocity',
          'tolerance_is':'numerical implementation check, not physical error bound',
          'production_acceptance':'in a separate trial-only process, register staged model, reject one-vertex mesh-velocity domain violation, solve the heldout input with the original dt, steps and both solver tolerances; require complete common evaluation and compare every saved step with an independent implicit-Euler matrix reconstruction to 1e-10 relative plus 1e-13 of initial-field scale',
          'validation_source_sha256':digest(Path(__file__).with_name('semantic_model_validate.py')),
          'trial_source_sha256':digest(Path(__file__).with_name('semantic_reference_model_trial.jl')),
          'reference_source_sha256':digest(Path(__file__).with_name('semantic_reference_cellwise_transport.py')),
          'reference_adapter_sha256':digest(Path(__file__).with_name('semantic_reference_rigid_adapter.py')),
          'reference_registry_sha256':digest(Path(__file__).with_name('semantic_reference_registry.py')),
          'registration_source_sha256':digest(Path(__file__).with_name('semantic_reference_model_library.jl')),
          'bootstrap_source_sha256':digest(Path(__file__).with_name('semantic_model_registry_bootstrap.jl')),
          'provenance_source_sha256':digest(Path(__file__).with_name('semantic_model_provenance.py')),
          'evaluator_source_sha256':evaluator_source_digest(),
          'staged_model_sha256':digest(out/'model_staged.json'),'created_unix':time.time()}
    (out/'holdout_plan.json').write_text(json.dumps(plan,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
    result={'status':'staged_unvalidated','model':str(out/'model_staged.json'),'model_sha256':digest(out/'model_staged.json'),
            'holdout_plan':str(out/'holdout_plan.json'),'holdout_plan_sha256':digest(out/'holdout_plan.json'),
            'elapsed_s':time.time()-started,'note':'not registered and not usable in formal search'}
    (out/'stage_status.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':
    if len(sys.argv)!=4:
        raise SystemExit('usage: semantic_model_stage.py GAP ATTEMPT NEW_DIRECTORY')
    stage(*sys.argv[1:])
