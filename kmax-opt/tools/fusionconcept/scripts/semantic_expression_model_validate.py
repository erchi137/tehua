"""Validate a staged expression with independent samples and the common solver.

The reference sample adapter must supply an independently obtained, traceable
sample file. This script does not infer missing physical conditions or promote
a model when either comparison or common evaluation fails.
"""
import hashlib
import subprocess
import sys
import tomllib
from pathlib import Path

import toml
from semantic_model_provenance import evaluator_source_digest
from semantic_julia_command import julia_command

ROOT=Path(__file__).resolve().parent.parent


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def validate(gap_path, stage_dir, reference_samples, directory):
    gap_path,stage_dir,reference_samples,directory=map(
        lambda p:Path(p).resolve(),(gap_path,stage_dir,reference_samples,directory))
    directory.mkdir(parents=True,exist_ok=False)
    report={'schema':'independent_expression_validation_v1','status':'validation_failed',
            'gap':str(gap_path),'staged_model':str(stage_dir/'model_staged.toml'),
            'holdout_reference':str(reference_samples)}
    def finish():
        (directory/'validation.toml').write_text(toml.dumps(report),encoding='utf8')
    try:
        import json
        gap=json.loads(gap_path.read_text(encoding='utf8'))
        status=json.loads((stage_dir/'stage_status.json').read_text(encoding='utf8'))
        card_path=stage_dir/'model_staged.toml'
        if (status.get('status')!='staged_unvalidated' or digest(card_path)!=status.get('model_sha256') or
            status.get('gap_sha256')!=digest(gap_path)):
            raise ValueError('expression model is not the staged unvalidated artifact')
        if status.get('validation_samples_sha256')!=digest(reference_samples):
            raise ValueError('independent reference samples were not bound by the reference adapter at staging')
        card=tomllib.loads(card_path.read_text(encoding='utf8'))
        if card.get('status')!='unvalidated':
            raise ValueError('validation only accepts an unvalidated card')
        if (not Path(card.get('reference_content_path','')).is_file() or
            digest(card['reference_content_path'])!=card.get('reference_content_sha256')):
            raise ValueError('model-forming reference content is absent or changed')
        candidate=Path(gap['candidate']['path'])
        if digest(candidate)!=gap['candidate']['sha256']:
            raise ValueError('original candidate differs from the recorded gap')
        reference=tomllib.loads(reference_samples.read_text(encoding='utf8'))
        artifact=Path(reference.get('source_artifact',''))
        if (not artifact.is_file() or not reference.get('source_artifact_sha256') or
            digest(artifact)!=reference['source_artifact_sha256']):
            raise ValueError('independent reference source artifact is absent or differs from its record')
        if not reference.get('source') or not reference.get('method') or not reference.get('absolute_tolerance_unit'):
            raise ValueError('independent reference source, method and absolute tolerance unit are required')
        if reference['source']==card.get('source') or digest(artifact)==card.get('reference_content_sha256'):
            raise ValueError('independent reference source must differ from the model-forming source')
        report.update(model_key=card['model_key'],staged_model_sha256=digest(card_path),
                      holdout_reference_sha256=digest(reference_samples),
                      reference_source_artifact=str(artifact),reference_source_artifact_sha256=digest(artifact),
                      reference_source=str(reference['source']),reference_method=str(reference['method']),
                      evaluator_source_sha256=evaluator_source_digest(),
                      sample_trial_source_sha256=digest(ROOT/'scripts/semantic_expression_samples_trial.jl'),
                      production_trial_source_sha256=digest(ROOT/'scripts/semantic_expression_production_trial.jl'))
        sample_out=directory/'samples_result.toml'
        sample_command=julia_command()+['scripts/semantic_expression_samples_trial.jl',
                        str(card_path),str(candidate),str(reference_samples),str(sample_out)]
        portable_draft = directory/(card['model_key']+'.toml') if 'portable_admission' in card else None
        if portable_draft:
            sample_command.append(str(portable_draft))
        report['sample_command']=sample_command
        with (directory/'samples.log').open('x',encoding='utf8') as log:
            result=subprocess.run(sample_command,cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
        if result.returncode!=0 or not sample_out.is_file():
            raise ValueError('independent sample trial failed; see samples.log')
        samples=tomllib.loads(sample_out.read_text(encoding='utf8'))
        if (samples.get('status')!='reference_samples_consistent_not_registered' or
            not all(samples.get(k) is True for k in ('input_changed','output_changed','outside_domain_rejected'))):
            raise ValueError('independent samples, varying input or domain rejection did not pass')
        if portable_draft:
            if not portable_draft.is_file():
                raise ValueError('portable model-card admission did not produce a draft')
            report.update(portable_draft=str(portable_draft),portable_draft_sha256=digest(portable_draft))
        report.update(independent_reference_passed=True,input_changed=True,output_changed=True,
                      outside_domain_rejected=True,samples_result=str(sample_out),
                      samples_result_sha256=digest(sample_out))
        solver=gap.get('solver_contract') or {}
        if not all(k in solver for k in ('dt_s','steps','tolerance','trajectory_tolerance')):
            raise ValueError('original candidate solver contract is incomplete')
        production=directory/'production_trial';result_path=production/'result.toml'
        command=julia_command()+['scripts/semantic_expression_production_trial.jl',
                 str(card_path),str(candidate),str(production),str(solver['dt_s']),str(solver['steps']),
                 str(solver['tolerance']),str(solver['trajectory_tolerance'])]
        report['production_command']=command
        with (directory/'production.log').open('x',encoding='utf8') as log:
            result=subprocess.run(command,cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
        if result.returncode!=0 or not result_path.is_file():
            raise ValueError('common production trial failed; see production.log')
        data=tomllib.loads(result_path.read_text(encoding='utf8'))
        actual=data.get('solver',{});semantic=data.get('semantic_reference',{})
        checks=semantic.get('model_applicability',{}).get('checks',[])
        selected=any(x.get('contract_id')==card['model_key'] and
                     x.get('status')=='within_executable_declared_domains' for x in checks)
        failures=[]
        if actual.get('status')!='converged' or actual.get('completed_steps')!=solver['steps']:
            failures.append('common solver did not converge through the requested steps')
        if (actual.get('requested_steps')!=solver['steps'] or actual.get('dt_s')!=solver['dt_s'] or
            actual.get('acceptance_tolerance')!=solver['tolerance'] or
            actual.get('trajectory_numerical_tolerance')!=solver['trajectory_tolerance']):
            failures.append('common solver contract differs from the original candidate')
        full=semantic.get('capabilities',{}).get('full_evaluation',{})
        if full.get('status')!='computed_for_declared_task':
            failures.append('common evaluation incomplete: '+', '.join(str(x) for x in full.get('gaps',[])))
        if semantic.get('model_applicability',{}).get('status')!='within_executable_declared_domains':
            failures.append('model applicability is not established throughout the trajectory')
        if not selected:
            failures.append('staged model was not selected by the common evaluator')
        if failures:
            raise ValueError('; '.join(failures))
        if (evaluator_source_digest()!=report['evaluator_source_sha256'] or
            digest(card_path)!=report['staged_model_sha256'] or
            digest(ROOT/'scripts/semantic_expression_samples_trial.jl')!=report['sample_trial_source_sha256'] or
            digest(ROOT/'scripts/semantic_expression_production_trial.jl')!=report['production_trial_source_sha256'] or
            digest(candidate)!=gap['candidate']['sha256']):
            raise ValueError('candidate, model or evaluator changed during validation')
        report.update(status='independent_holdout_passed_not_registered',production_complete=True,
                      production_selected_model=True,production_result=str(result_path),
                      production_result_sha256=digest(result_path),
                      registration_source_sha256=digest(ROOT/'scripts/semantic_expression_registration.jl'),
                      expression_source_sha256=digest(ROOT/'scripts/semantic_typed_expression.jl'),
                      validator_source_sha256=digest(__file__),
                      scope='reference samples and declared finite-window task only; physical and device error unknown')
    except (OSError,ValueError,TypeError,KeyError,subprocess.SubprocessError) as exc:
        report['reason']=str(exc)
    finish()


if __name__=='__main__':
    if len(sys.argv)!=5:
        raise SystemExit('usage: semantic_expression_model_validate.py GAP STAGE SAMPLES NEW_DIRECTORY')
    validate(*sys.argv[1:])
