"""Form an unvalidated typed model proposal from a mapped reference equation.

This stage never invents missing bindings, units, or reference applicability.
It cannot by itself validate, publish, or make a model eligible for search.
"""
import hashlib
import json
import sys
import tomllib
import xml.etree.ElementTree as ET
from pathlib import Path

import toml
from semantic_gap_contract import problem_contract
from semantic_mathml_expression import bind_symbols
from semantic_reference_content import map_formula_proposals
from semantic_reference_radial_applicability import derive as derive_radial_reference
from semantic_reference_textbook import bind_document


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def portable_admission(source, inputs, output, samples):
    admission = dict(source.get('portable_admission') or {})
    required = {'domain', 'uncertainty', 'verification_tier', 'checks'}
    if not required <= admission.keys() or admission.keys() - required - {'calibration', 'calibration_sources'}:
        raise ValueError('an inline closure requires the complete portable model-card admission contract')
    if any(source.get(k) for k in ('required_conditions', 'predicates', 'trajectory_check',
                                  'temperature_from_domain_K', 'applicability')):
        raise ValueError('portable admission must express all applicability through typed SI port bounds')
    if not samples:
        raise ValueError('portable admission requires a bound independent sample artifact')
    independent = tomllib.loads(samples.read_text(encoding='utf8'))
    holdouts = []
    for sample in independent['samples']:
        bindings = sample['inputs']
        expected = sample['expected']
        if (bindings.keys() != inputs.keys() or expected['unit'] != output['unit'] or
            any(bindings[name]['unit'] != spec['unit'] for name, spec in inputs.items())):
            raise ValueError('portable holdouts must use exactly the coherent SI port units')
        holdouts.append({'inputs': {k: v['value'] for k, v in bindings.items()}, 'expected': expected['value'],
                         'source': independent['source'], 'basis': sample['basis'], 'locator': sample['locator']})
    return {**admission, 'holdout': holdouts}


def stage(gap_path, attempt_path, directory):
    gap_path, attempt_path, directory = map(lambda p: Path(p).resolve(), (gap_path, attempt_path, directory))
    directory.mkdir(parents=True, exist_ok=False)
    report = {'schema': 'typed_expression_stage_v1', 'status': 'no_constructible_reference',
              'gap_path': str(gap_path), 'attempt_path': str(attempt_path), 'rejections': []}
    def finish():
        (directory/'stage_status.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    try:
        report.update(gap_sha256=digest(gap_path),attempt_sha256=digest(attempt_path))
        gap=json.loads(gap_path.read_text(encoding='utf8'))
        attempt=json.loads(attempt_path.read_text(encoding='utf8'))
        if attempt.get('gap_sha256') != digest(gap_path):
            raise ValueError('reference attempt is not bound to this gap')
        candidate=Path(gap['candidate']['path'])
        if digest(candidate) != gap['candidate']['sha256']:
            raise ValueError('candidate differs from the recorded gap')
        contract=problem_contract(gap)
        inline=bool(gap.get('compiled_process_ports'))
        inputs={}
        for item in contract['inputs']:
            spec={'unit':item['unit'],'shape':item['shape']}
            if inline:
                spec.update({k:item[k] for k in ('space','location','spatial_extents','component_extents')
                             if item.get(k) is not None})
            if item['port'] in inputs and inputs[item['port']] != spec:
                raise ValueError('same port has conflicting types across matching processes')
            inputs[item['port']]=spec
        if not inputs or any(not x['unit'] or not x['shape'] for x in inputs.values()):
            raise ValueError('expression stage requires declared input shapes and units')
        if not inline and any(x['shape']!='scalar' for x in inputs.values()):
            raise ValueError('field expressions require the compiled inline port contract')
        outputs=contract['outputs']
        output_units={x.get('output_unit') for x in outputs}
        if not outputs or None in output_units or len(output_units)!=1:
            raise ValueError('matching processes must have one common declared or derived output unit')
        output=outputs[0].get('output_type') if inline else {'unit':outputs[0]['output_unit'],'shape':'scalar'}
        if inline and (not output or any(row.get('output_type') != output for row in outputs)):
            raise ValueError('inline closure processes require one compiled output type')
        candidates=[]
        for content in attempt.get('external_discovery',{}).get('content_attempts',[]):
            if content.get('adapter') == 'cnxml_textbook_v1':
                try:
                    mapped = bind_document(content, contract)
                    if mapped != content.get('textbook_mapping'):
                        raise ValueError('textbook mapping differs from reference evidence')
                except (OSError, ValueError, TypeError, KeyError, ET.ParseError) as exc:
                    report['rejections'].append({'source':content.get('source_url'), 'reasons':[str(exc)]})
                    continue
                if mapped['status'] != 'mapped_unvalidated':
                    report['rejections'].append({'source':content['source_url'], 'reasons':[mapped['reason']]})
                else:
                    mapping = {**mapped, 'source_formula_id':mapped['formula_id'],
                               'independent_reference':content.get('independent_reference')}
                    candidates.append((content,mapping,mapped['source_model_contract'],mapped['expression']))
                continue
            derived=content.get('derived_expression_model')
            if derived:
                source=Path(content['fulltext_path']);pages=Path(content['pages_path'])
                if digest(source)!=content['content_sha256'] or digest(pages)!=content['pages_sha256']:
                    raise ValueError('reference report or page extraction changed')
                regenerated=derive_radial_reference(gap,content)
                if regenerated!=derived:
                    raise ValueError('source-derived model no longer matches its gap and reference')
                if derived.get('status')!='mapped_unvalidated':
                    report['rejections'].append({'source':content.get('source_url'),
                        'reasons':derived.get('preflight',{}).get('reasons',[])})
                else:
                    source_contract=derived['source_model_contract']
                    text=' '.join(' '.join(x['text'] for x in json.loads(pages.read_text(encoding='utf8'))['pages']).split())
                    if any(' '.join(x.split()) not in text for x in source_contract['supporting_passages']):
                        raise ValueError('reference supporting passage is absent from the report')
                    mapping={'source_formula_id':derived['formula_id'],
                             'independent_reference':content.get('independent_reference',{})}
                    candidates.append((content,mapping,source_contract,derived['expression']))
                continue
            analysis=content.get('formula_analysis') or {}
            if not analysis.get('path'):
                continue
            source=Path(content['fulltext_path']); formulas=Path(analysis['path'])
            if digest(source)!=content['content_sha256'] or digest(formulas)!=analysis['sha256']:
                raise ValueError('reference content or equation extraction changed')
            parsed=json.loads(formulas.read_text(encoding='utf8'))['proposals']
            old_mappings={(m.get('formula_index'),m.get('source_formula_id')):m
                          for m in content.get('contract_mapping',[])}
            for mapping in map_formula_proposals(analysis,contract):
                old=old_mappings.get((mapping.get('formula_index'),mapping.get('source_formula_id')), {})
                if old.get('symbol_bindings')==mapping.get('symbol_bindings') and old.get('source_model_contract'):
                    mapping['source_model_contract']=old['source_model_contract']
                    if old.get('independent_reference'):
                        mapping['independent_reference']=old['independent_reference']
                label={'source':content.get('source_url'),'formula_id':mapping.get('source_formula_id')}
                reasons=list(mapping.get('reasons',[]))
                source_contract=mapping.get('source_model_contract') or {}
                if not source_contract.get('assumptions'):
                    reasons.append('reference assumptions are not machine-declared')
                if not any(source_contract.get(k) for k in ('applicability','predicates','portable_admission')):
                    reasons.append('reference applicability is not machine-declared')
                if 'temperature_from' in inputs and not source_contract.get('temperature_from_domain_K'):
                    reasons.append('reference temperature_from domain is not machine-declared')
                passages=source_contract.get('supporting_passages') or []
                if not passages:
                    reasons.append('source passages supporting model assumptions and domain are not declared')
                else:
                    source_text=' '.join(' '.join(ET.fromstring(source.read_bytes()).itertext()).split())
                    if any(not isinstance(x,str) or not x.strip() or
                           ' '.join(x.split()) not in source_text for x in passages):
                        reasons.append('a declared supporting passage is not present in the referenced source')
                if mapping.get('status')!='mapped_unvalidated' or reasons:
                    report['rejections'].append({**label,'reasons':reasons or ['formula is not mapped']})
                    continue
                matches=[p for p in parsed if p['formula_index']==mapping['formula_index'] and
                         p.get('source_formula_id')==mapping.get('source_formula_id')]
                if len(matches)!=1:
                    raise ValueError('mapped formula does not identify exactly one extracted source equation')
                expression=bind_symbols(matches[0]['expression'],mapping['symbol_bindings'])
                if expression!=mapping.get('expression'):
                    raise ValueError('mapped expression differs from the extracted equation')
                candidates.append((content,mapping,source_contract,expression))
        if len(candidates)!=1:
            report['status']='ambiguous_constructible_references' if candidates else 'no_constructible_reference'
            report['reason']=f'{len(candidates)} references have complete mapped declarations; exactly one is required for this stage'
            finish();return
        content,mapping,source_contract,expression=candidates[0]
        reference=mapping.get('independent_reference') or {}
        samples=None
        if reference:
            samples=Path(reference.get('samples_path',''))
            if not samples.is_file() or digest(samples)!=reference.get('samples_sha256'):
                raise ValueError('declared independent sample artifact is missing or changed')
        admission=portable_admission(source_contract,inputs,output,samples) if inline else None
        ident={'category':contract['required_process'],'inputs':inputs,'output_unit':outputs[0]['output_unit'],
               'expression':expression,'source_content_sha256':content['content_sha256'],
               'source_formula_id':mapping['source_formula_id'],'applicability':source_contract.get('applicability',[]),
               'predicates':source_contract.get('predicates',[]),
               'assumptions':source_contract.get('assumptions',[]),
               'trajectory_check':source_contract.get('trajectory_check'),
               'temperature_from_domain_K':source_contract.get('temperature_from_domain_K')}
        if inline:
            ident.update(output_type=output,portable_admission=admission)
        if source_contract.get('required_conditions'):
            ident['required_conditions']=source_contract['required_conditions']
        key='reference_expression_'+hashlib.sha256(json.dumps(ident,sort_keys=True,ensure_ascii=False).encode('utf8')).hexdigest()[:24]
        observations=(contract.get('known_model_diagnostics') or {}).get('observations',[])
        known_priorities=[x['priority'] for x in observations
                          if isinstance(x.get('priority'),int) and not isinstance(x['priority'],bool)]
        priority=max([0,*known_priorities])+1 if inline else min(known_priorities)-1 if known_priorities else 0
        card={'schema':'typed_reference_expression_v1','status':'unvalidated','model_key':key,
              'category':contract['required_process'],'input_order':sorted(inputs),'inputs':inputs,
              'output':output,'expression':expression,
              'assumptions':source_contract['assumptions'],'applicability':source_contract.get('applicability',[]),
              'predicates':source_contract.get('predicates',[]),'priority':priority,
              'fidelity':'source-derived expression; pending independent validation',
              'uncertainty':'unknown; no physical error bound established',
              'source':content['source_url'],'applicability_description':source_contract.get('description','declared reference conditions'),
              'problem_contract_json':json.dumps(contract,ensure_ascii=False,sort_keys=True),
              'reference_content_path':content['fulltext_path'],
              'reference_content_sha256':content['content_sha256'],'reference_formula_id':str(mapping['source_formula_id']),
              'reference_supporting_passages':source_contract['supporting_passages']}
        if inline:
            card['portable_admission']=admission
            card['fidelity']=source_contract.get('description') or 'source-derived portable process closure'
        if source_contract.get('required_conditions'):
            card['required_conditions']=source_contract['required_conditions']
        if mapping.get('symbol_bindings'):
            card['reference_symbol_bindings_json']=json.dumps(mapping['symbol_bindings'],ensure_ascii=False,sort_keys=True)
        application_error = [p['model_error'] for p in gap.get('matching_processes',[])
                             if p.get('model_error',{}).get('status') == 'bounded']
        if application_error and content.get('adapter') == 'cnxml_textbook_v1':
            card['application_model_error']=application_error
        for field in ('accessed_utc','published','title','doi','article_url'):
            if content.get(field):
                card['reference_'+field]=str(content[field])
        if 'temperature_from' in inputs:
            card['temperature_from_domain_K']=source_contract['temperature_from_domain_K']
        if source_contract.get('trajectory_check'):
            card['trajectory_check']=source_contract['trajectory_check']
        path=directory/'model_staged.toml';path.write_text(toml.dumps(card),encoding='utf8')
        report.update(status='staged_unvalidated',model=str(path),model_sha256=digest(path),
                      source_url=content['source_url'],formula_id=mapping['source_formula_id'])
        if samples is not None:
            report.update(validation_samples=str(samples.resolve()),validation_samples_sha256=digest(samples))
        else:
            report['validation_reference_status']='independent_reference_not_available'
    except (OSError,ValueError,TypeError,KeyError,ET.ParseError) as exc:
        report.update(status='no_constructible_reference',reason=str(exc))
    finish()


if __name__=='__main__':
    if len(sys.argv)!=4:
        raise SystemExit('usage: semantic_expression_model_stage.py GAP ATTEMPT NEW_DIRECTORY')
    stage(*sys.argv[1:])
