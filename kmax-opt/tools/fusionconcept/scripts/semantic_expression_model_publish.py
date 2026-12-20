"""Publish an expression only after independent and common-pipeline checks."""
import hashlib
import math
import sys
import tomllib
from pathlib import Path

import toml

ROOT=Path(__file__).resolve().parent.parent


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def publish(stage_dir, validation_dir, library):
    stage_dir,validation_dir,library=map(lambda p:Path(p).resolve(),(stage_dir,validation_dir,library))
    staged=stage_dir/'model_staged.toml';validation_path=validation_dir/'validation.toml'
    card=tomllib.loads(staged.read_text(encoding='utf8'))
    validation=tomllib.loads(validation_path.read_text(encoding='utf8'))
    required=('independent_reference_passed','input_changed','output_changed','outside_domain_rejected',
              'production_complete','production_selected_model')
    if (card.get('status')!='unvalidated' or validation.get('schema')!='independent_expression_validation_v1' or
        validation.get('status')!='independent_holdout_passed_not_registered' or
        validation.get('model_key')!=card.get('model_key') or
        validation.get('staged_model_sha256')!=digest(staged) or
        not all(validation.get(k) is True for k in required)):
        raise ValueError('expression validation has not passed for this staged model')
    if (not Path(card.get('reference_content_path','')).is_file() or
        digest(card['reference_content_path'])!=card.get('reference_content_sha256')):
        raise ValueError('model-forming reference content is missing or changed')
    paths={key:Path(validation[key]) for key in ('holdout_reference','production_result',
                                                 'reference_source_artifact','samples_result')}
    if 'portable_admission' in card:
        paths['portable_draft']=Path(validation['portable_draft'])
    for key,path in paths.items():
        if not path.is_file() or digest(path)!=validation[key+'_sha256']:
            raise ValueError('expression validation artifact changed: '+key)
    registration=ROOT/'scripts/semantic_expression_registration.jl';expression=ROOT/'scripts/semantic_typed_expression.jl'
    if (digest(registration)!=validation['registration_source_sha256'] or
        digest(expression)!=validation['expression_source_sha256'] or
        digest(ROOT/'scripts/semantic_expression_samples_trial.jl')!=validation['sample_trial_source_sha256'] or
        digest(ROOT/'scripts/semantic_expression_production_trial.jl')!=validation['production_trial_source_sha256']):
        raise ValueError('expression or validation trial changed after validation')
    sample_result=tomllib.loads(paths['samples_result'].read_text(encoding='utf8'))
    rows=sample_result.get('samples',[])
    if len(rows)<2 or any(row.get('passed') is not True for row in rows):
        raise ValueError('independent sample results are incomplete')
    observed=max(float(row['absolute_error']) for row in rows)
    if not math.isfinite(observed) or observed < 0:
        raise ValueError('invalid independent sample discrepancy')
    sample_unit=str(sample_result['output_unit'])
    card['uncertainty']=(str(card['uncertainty'])+' Independent reference sample maximum absolute difference '
        +str(observed)+' '+sample_unit+' over '+str(len(rows))+
        ' declared samples; this is not a physical, continuous-domain or device error bound.')
    card['validation_sample_maximum_absolute_difference']=observed
    card['validation_sample_output_unit']=sample_unit
    card['validation_sample_count']=len(rows)
    card['validation_sample_reference']=str(paths['holdout_reference'])
    card['status']='validated'
    encoded=toml.dumps(card)
    if tomllib.loads(encoded)!=card:
        raise ValueError('published expression card cannot be encoded without change')
    library.mkdir(parents=True,exist_ok=True)
    card_path=library/(card['model_key']+'.expression.toml')
    proof_path=library/(card['model_key']+'.expression.proof.toml')
    proof={'schema':'validated_typed_expression_publication_v1','status':'validated',
           'model_card_sha256':hashlib.sha256(encoded.encode('utf8')).hexdigest(),
           'staged_model':str(staged),'staged_model_sha256':digest(staged),
           'validation':str(validation_path),'validation_sha256':digest(validation_path),
           'holdout_reference':str(paths['holdout_reference']),
           'holdout_reference_sha256':digest(paths['holdout_reference']),
           'production_result':str(paths['production_result']),
           'production_result_sha256':digest(paths['production_result']),
           'reference_source_artifact':str(paths['reference_source_artifact']),
           'reference_source_artifact_sha256':digest(paths['reference_source_artifact']),
           'samples_result':str(paths['samples_result']),
           'samples_result_sha256':digest(paths['samples_result']),
           'model_reference_content':str(Path(card['reference_content_path']).resolve()),
           'model_reference_content_sha256':card['reference_content_sha256'],
           'registration_source_sha256':digest(registration),'expression_source_sha256':digest(expression),
           'evaluator_source_sha256':validation.get('evaluator_source_sha256','')}
    if 'portable_draft' in paths:
        proof.update(portable_draft=str(paths['portable_draft']),portable_draft_sha256=validation['portable_draft_sha256'])
    # The loader only considers a card after its proof is present.
    if card_path.exists():
        if digest(card_path)!=proof['model_card_sha256']:
            raise ValueError('existing expression card differs; preserve previous evidence')
    else:
        with card_path.open('x',encoding='utf8',newline='\n') as stream:stream.write(encoded)
    if proof_path.exists():
        if tomllib.loads(proof_path.read_text(encoding='utf8'))!=proof:
            raise ValueError('existing expression proof differs; preserve previous evidence')
    else:
        with proof_path.open('x',encoding='utf8',newline='\n') as stream:stream.write(toml.dumps(proof))


if __name__=='__main__':
    if len(sys.argv)!=4:
        raise SystemExit('usage: semantic_expression_model_publish.py STAGE VALIDATION LIBRARY')
    publish(*sys.argv[1:])
