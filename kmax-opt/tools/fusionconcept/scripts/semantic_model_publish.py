"""Publish an independently validated staged operator into a search-local library.

Only data and provenance are written. The Julia model loader still performs
normal typed process selection and executable domain checks.
"""
import hashlib
import json
import os
import sys
import time
import tomllib
from pathlib import Path

import toml


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def publish(stage_dir, validation_dir, library):
    stage_dir,validation_dir,library=map(lambda x:Path(x).resolve(),(stage_dir,validation_dir,library))
    model=stage_dir/'model_staged.json';plan_path=stage_dir/'holdout_plan.json'
    validation_path=validation_dir/'validation.json'
    card=json.loads(model.read_text(encoding='utf8'));plan=json.loads(plan_path.read_text(encoding='utf8'))
    report=json.loads(validation_path.read_text(encoding='utf8'))
    if (card.get('status')!='unvalidated' or report.get('status')!='independent_holdout_passed_not_registered' or
        digest(model)!=report.get('model_sha256') or digest(plan_path)!=report.get('holdout_plan_sha256') or
        digest(model)!=plan.get('staged_model_sha256') or not plan.get('production_acceptance') or
        report.get('validator_source_sha256')!=plan.get('validation_source_sha256') or
        report.get('production_trial_source_sha256')!=plan.get('trial_source_sha256')):
        raise ValueError('staged operator and independently frozen validation do not match')
    ref_attempt=json.loads(Path(report['holdout_reference']).read_text(encoding='utf8'))
    if (ref_attempt.get('status')!='reference_computed' or
        digest(ref_attempt['output'])!=report.get('holdout_reference_sha256') or
        ref_attempt.get('output_sha256')!=report.get('holdout_reference_sha256') or
        digest(report['production_result'])!=report.get('production_result_sha256') or
        digest(report['production_domain_negative'])!=report.get('production_domain_negative_sha256')):
        raise ValueError('holdout, production result or domain rejection evidence changed')
    # A changed implementation must be revalidated; success of an older
    # implementation cannot authorize the newly edited one.
    trial=Path(__file__).with_name('semantic_reference_model_trial.jl')
    registration=Path(__file__).with_name('semantic_reference_model_library.jl')
    if digest(trial)!=plan['trial_source_sha256'] or digest(registration)!=plan['registration_source_sha256']:
        raise ValueError('the model registration implementation changed since holdout validation')
    model_key='refop_'+digest(model)[:24]
    card['status']='validated';card['model_key']=model_key
    card['holdout_validation_sha256']=digest(validation_path)
    text=toml.dumps(card)
    if tomllib.loads(text)!=card:raise ValueError('validated model card cannot be encoded exactly')
    library.mkdir(parents=True,exist_ok=True)
    destination=library/model_key
    if destination.exists():
        proof=tomllib.loads((destination/'proof.toml').read_text(encoding='utf8'))
        if proof.get('model_card_sha256')!=digest(destination/'model.toml') or proof.get('staged_model_sha256')!=digest(model):
            raise ValueError('existing model publication differs')
        return
    temporary=library/(model_key+'.publishing-'+str(os.getpid()))
    temporary.mkdir(exist_ok=False)
    card_path=temporary/'model.toml';card_path.write_text(text,encoding='utf8')
    proof={'schema':'validated_reference_model_publication_v1','status':'validated',
           'model_key':model_key,'model_card_sha256':digest(card_path),
           'staged_model':str(model),'staged_model_sha256':digest(model),
           'holdout_plan':str(plan_path),'holdout_plan_sha256':digest(plan_path),
           'validation':str(validation_path),'validation_sha256':digest(validation_path),
           'registration_source':str(registration),'registration_source_sha256':digest(registration),
           'bootstrap_source_sha256':plan.get('bootstrap_source_sha256',''),
           'evaluator_source_sha256':plan.get('evaluator_source_sha256',''),
           'publisher_source_sha256':digest(__file__),'published_unix':time.time()}
    (temporary/'proof.toml').write_text(toml.dumps(proof),encoding='utf8')
    temporary.rename(destination)


if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit('usage: semantic_model_publish.py STAGE_DIR VALIDATION_DIR LIBRARY_DIR')
    publish(*sys.argv[1:])
