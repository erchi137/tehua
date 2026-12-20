"""Publish a validated corrected FV card into the common process library."""
import hashlib
import json
import sys
import tomllib
from pathlib import Path

import toml

ROOT=Path(__file__).resolve().parent.parent


def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def publish(stage,validation,library):
    stage,validation,library=map(lambda p:Path(p).resolve(),(stage,validation,library))
    card_path=stage/'model_staged.toml';validation_path=validation/'validation.json'
    card=tomllib.loads(card_path.read_text(encoding='utf8'));v=json.loads(validation_path.read_text(encoding='utf8'))
    if (card.get('status')!='unvalidated' or v.get('status')!='independent_holdout_passed_not_registered' or
        v.get('model_card_sha256')!=digest(card_path) or v.get('model_key')!=card.get('model_key') or
        v.get('full_evaluation')!='computed_for_declared_task' or v.get('selected_model_channels',0)<1):
        raise ValueError('validation does not bind the staged card and complete common evaluation')
    fields=('stage_status','source_pdf','holdout_input','holdout_plan','holdout_reference','analytic_patch',
            'domain_negative','production_result')
    for field in fields:
        if digest(v[field])!=v[field+'_sha256']:raise ValueError(f'validation evidence changed: {field}')
    for name in ('semantic_corrected_fv_registration.jl','semantic_fv_nonorthogonal_operator.jl'):
        if digest(ROOT/'scripts'/name)!=v['validation_sources_sha256'][name]:
            raise ValueError(f'model implementation changed: {name}')
    library.mkdir(parents=True,exist_ok=True);published=dict(card,status='validated')
    card_text=toml.dumps(published)
    if tomllib.loads(card_text)!=published:raise ValueError('published card cannot round trip')
    target=library/(card['model_key']+'.corrected_fv.toml');proof=library/(card['model_key']+'.corrected_fv.proof.toml')
    if target.exists():
        if tomllib.loads(target.read_text(encoding='utf8'))!=published:
            raise ValueError('existing publication card differs; preserve existing evidence')
    else:
        with target.open('x',encoding='utf8') as stream:stream.write(card_text)
    record={'schema':'validated_corrected_fv_publication_v1','status':'validated',
            'model_key':card['model_key'],'model_card_sha256':digest(target),
            'validation':str(validation_path),'validation_sha256':digest(validation_path),
            'evaluator_source_sha256':v.get('evaluator_source_sha256',''),
            'staged_model':str(card_path),'staged_model_sha256':digest(card_path),
            'validation_sources_sha256':v['validation_sources_sha256']}
    for field in fields:record[field]=v[field];record[field+'_sha256']=v[field+'_sha256']
    if proof.exists():
        if tomllib.loads(proof.read_text(encoding='utf8'))!=record:
            raise ValueError('existing publication proof differs; preserve existing evidence')
    else:
        with proof.open('x',encoding='utf8') as stream:stream.write(toml.dumps(record))
    return {'status':'published_validated','model':str(target),'proof':str(proof)}


if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit('usage: STAGE VALIDATION LIBRARY')
    print(json.dumps(publish(*sys.argv[1:]),indent=2))
