"""Check whether a related Fourier-cylinder reference covers a real gap.

This is an optional physics adapter, not a search or evaluation path. It does
not derive plasma-to-wall boundary conditions, create a model, or relax the
existing quasi-steady timescale requirement.
"""
import copy
import hashlib
import json
import math
import re
import tomllib
from pathlib import Path

import toml
from semantic_gap_contract import problem_contract


REQUIRED_PORTS={'inner_radius','outer_radius','axial_length','conductivity','diffusivity',
                'variation_time','temperature_from','temperature_to'}


def inspect(gap, content):
    result={'adapter':'radial_fourier_reference_preflight_v1','status':'not_applicable','reasons':[]}
    try:
        if not content.get('pages_path'):
            raise ValueError('reference has no page-indexed source text')
        pages=json.loads(Path(content['pages_path']).read_text(encoding='utf8'))['pages']
        candidates=[x for x in pages if all(k in x['text'].lower() for k in
                    ('fourier','cylindrical geometry','log mean cross-sectional'))]
        if not candidates:
            raise ValueError('reference text does not establish the required radial Fourier construction')
        page=candidates[0]
        result.update(source_url=content['source_url'],source_sha256=content['content_sha256'],
                      source_page_index=page['page_index'],
                      reference_content='Fourier conduction with log-mean cylindrical area, neglecting pipe ends')
        operation=(gap.get('lineage') or {}).get('operation') or {}
        if operation.get('rule')!='scale_declared_geometry_parameter':
            raise ValueError('candidate did not retain an already evaluated geometry-linked surface-temperature task')
        parent_path=Path(gap['lineage']['parent_input']);candidate_path=Path(gap['candidate']['path'])
        parent=tomllib.loads(parent_path.read_text(encoding='utf8'));candidate=tomllib.loads(candidate_path.read_text(encoding='utf8'))
        before=copy.deepcopy(parent);after=copy.deepcopy(candidate)
        for item in (before,after):
            item.pop('candidate',None);sem=item['semantic'];sem.pop('model_id',None)
            sem.get('physical_task',{}).pop('geometry_parameter_edit',None)
        param_id=operation.get('process');ref='parameter:'+str(param_id)
        for item in (before,after):
            rows=[p for p in item['semantic']['parameters'] if p.get('id')==param_id]
            if len(rows)!=1:raise ValueError('edited geometry parameter is not unique')
            rows[0].pop('value',None)
        if before!=after:
            raise ValueError('candidate differs from its parent beyond the declared geometry edit')
        task=candidate['semantic'].get('physical_task',{})
        if not any('quasi-steady' in str(x).lower() for x in task.get('missing_physics',[])):
            raise ValueError('task does not declare the inherited quasi-steady assumption')
        processes=[p for p in gap.get('matching_processes',[]) if p.get('inputs',{}).get(operation.get('port'))==ref]
        if not processes or any(set(p.get('inputs',{}))!=REQUIRED_PORTS for p in processes):
            raise ValueError('affected processes do not declare the radial conduction ports')
        contract=problem_contract(gap)
        if not contract['outputs'] or any(x.get('balance_kind')!='internal_exchange' or
            x.get('output_unit')!='(J)/(s*(1))' for x in contract['outputs']):
            raise ValueError('candidate does not declare a compatible internal energy-rate contract')
        for process in processes:
            inputs=process['inputs'];from_id=inputs['temperature_from'].partition(':')[2]
            to_id=inputs['temperature_to'].partition(':')[2]
            contributions=process.get('contributions',[])
            signs={(x.get('store'),x.get('coefficient'),x.get('unit')) for x in contributions}
            if signs!={(from_id,-1.0,'1'),(to_id,1.0,'1')}:
                raise ValueError('candidate energy contributions do not match the two temperature endpoints')
        parent_result=tomllib.loads(Path(gap['lineage']['parent_result']).read_text(encoding='utf8'))
        models=parent_result.get('semantic_reference',{}).get('selected_models',{})
        temperature_domains=[];diffusion_factors=[]
        for p in processes:
            model=models.get(p['id'],{});assumptions=' '.join(map(str,model.get('assumptions',[]))).lower()
            if not all(x in assumptions for x in ('homogeneous','prescribed surface temperatures','quasi-steady')):
                raise ValueError('parent has not evaluated the affected process under matching surface assumptions')
            identifier=content.get('identifier')
            if not identifier or identifier not in str(model.get('source','')):
                raise ValueError('parent process does not cite the discovered report')
            selection=model.get('selection_report',{});selected=selection.get('selected')
            selected_rows=[x for x in selection.get('models',[]) if x.get('model')==selected and x.get('status')=='applicable']
            if len(selected_rows)!=1:raise ValueError('parent selected-model applicability is unavailable')
            row=selected_rows[0];domain=row.get('temperature_from_domain_K',[])
            if len(domain)!=2:raise ValueError('parent temperature domain is unavailable')
            temperature_domains.append(tuple(float(x) for x in domain))
            match=re.search(r'>=\s*([0-9]+(?:\.[0-9]+)?)\s+diffusion times',str(row.get('declared_predicate','')))
            if not match:raise ValueError('parent diffusion-times condition is unavailable')
            diffusion_factors.append(float(match.group(1)))
        params={p['id']:p for p in candidate['semantic'].get('parameters',[])}
        expected_units={'inner_radius':'m','outer_radius':'m','axial_length':'m',
                        'conductivity':'W/(m K)','diffusivity':'m^2/s','variation_time':'s'}
        values={}
        for port in REQUIRED_PORTS-{'temperature_from','temperature_to'}:
            refs={p['inputs'][port] for p in processes}
            if len(refs)!=1:raise ValueError('affected processes have different geometry or material parameters')
            binding=only(refs)
            if not binding.startswith('parameter:'):raise ValueError('reference requires explicit parameter '+port)
            item=params[binding.split(':',1)[1]];v=item.get('value')
            if item.get('unit')!=expected_units[port] or item.get('shape')!='scalar':
                raise ValueError(port+' does not have the expected declared scalar SI unit')
            if not isinstance(v,(int,float)) or isinstance(v,bool) or not math.isfinite(v) or v<=0:
                raise ValueError(port+' must be a positive finite scalar')
            values[port]=float(v)
        inner,outer=values['inner_radius'],values['outer_radius']
        if outer<=inner:raise ValueError('outer radius is not larger than inner radius')
        if len(set(diffusion_factors))!=1:raise ValueError('parent diffusion-times conditions differ')
        factor=diffusion_factors[0]
        tmin=max(x[0] for x in temperature_domains);tmax=min(x[1] for x in temperature_domains)
        if not (0<tmin<tmax):raise ValueError('parent temperature domains do not overlap')
        stores={s['id']:s for s in candidate['semantic'].get('stores',[])}
        temperatures=[]
        for p in processes:
            pair=[]
            for port in ('temperature_from','temperature_to'):
                ref=p['inputs'][port]
                if not ref.startswith('temperature:'):raise ValueError('reference requires thermal inventory temperatures')
                store=stores[ref.split(':',1)[1]]
                if (not store.get('thermal') or store.get('unit')!='J' or
                    store.get('heat_capacity_unit')!='J/K' or store.get('shape')!='scalar'):
                    raise ValueError('temperature source lacks explicit energy and heat-capacity SI declarations')
                capacity=store.get('heat_capacity');energy=store.get('initial_value')
                if not isinstance(capacity,(int,float)) or capacity<=0 or not isinstance(energy,(int,float)):
                    raise ValueError('temperature source has no usable declared initial state')
                temperature=float(energy)/float(capacity)
                if not tmin<=temperature<=tmax:raise ValueError('initial temperature is outside the inherited model domain')
                pair.append(temperature)
            temperatures.append(pair)
        required=factor*(outer-inner)**2/values['diffusivity']
        result.update(declared_variation_time_s=values['variation_time'],
                      inherited_minimum_variation_time_s=required,
                      geometry_ratio=(outer-inner)/inner,
                      affected_processes=[p['id'] for p in processes],
                      inherited_temperature_domain_K=[tmin,tmax],inherited_diffusion_factor=factor,
                      parameter_values=values,declared_initial_temperatures_K=temperatures)
        if values['variation_time']<required:
            raise ValueError('declared variation time is shorter than the inherited ten-diffusion-times condition')
        result.update(status='reference_related_conditions_partially_matched',
                      remaining=['verify actual trajectory variation and prior transient',
                                 'form a parameterized model and validate against an independent reference'])
    except (OSError,ValueError,TypeError,KeyError,StopIteration) as exc:
        result['reasons'].append(str(exc))
    return result


def only(items):
    return next(iter(items))


def derive(gap, content):
    """Compose Fourier and log-area relations into a parameterized expression."""
    preflight=inspect(gap,content)
    if preflight['status']!='reference_related_conditions_partially_matched':
        return {'status':'not_constructible','preflight':preflight}
    def inp(name):return {'op':'input','name':name}
    def node(op,*args):return {'op':op,'args':list(args)}
    def const(value,unit='1'):return {'op':'constant','value':value,'unit':unit}
    dr=node('subtract',inp('outer_radius'),inp('inner_radius'))
    expression=node('divide',node('multiply',node('multiply',node('multiply',const(2*math.pi),
        inp('axial_length')),inp('conductivity')),node('subtract',inp('temperature_from'),inp('temperature_to'))),
        node('log',node('divide',inp('outer_radius'),inp('inner_radius'))))
    tmin,tmax=preflight['inherited_temperature_domain_K'];factor=preflight['inherited_diffusion_factor']
    applicability=[{'input':name,'comparison':'>','value':0.0,'unit':unit} for name,unit in
        [('inner_radius','m'),('outer_radius','m'),('axial_length','m'),('conductivity','W/(m K)'),
         ('diffusivity','m^2/s'),('variation_time','s')]]
    applicability += [{'input':'temperature_to','comparison':'>=','value':tmin,'unit':'K'},
                      {'input':'temperature_to','comparison':'<=','value':tmax,'unit':'K'}]
    predicates=[{'left':inp('outer_radius'),'comparison':'>','right':inp('inner_radius')},
                {'left':inp('variation_time'),'comparison':'>=',
                 'right':node('divide',node('multiply',const(factor),
                            {'op':'power','args':[dr],'exponent':2}),inp('diffusivity'))}]
    source_contract={'assumptions':['homogeneous constant conductivity','prescribed surface temperatures',
        'negligible axial/end heat flow','quasi-steady use assumes prior transients have decayed; timescale criterion alone does not prove this'],
        'applicability':applicability,'predicates':predicates,'temperature_from_domain_K':[tmin,tmax],
        'trajectory_check':'temperature_variation_time',
        'supporting_passages':['This expression for log mean area can be inserted into Equation 2-5, allowing us to calculate the heat transfer rate for cylindrical geometries.'],
        'description':'positive geometry and material parameters; inherited temperature and diffusion-time conditions; actual trajectory variation checked separately'}
    return {'status':'mapped_unvalidated','adapter':'radial_fourier_composition_v1',
            'formula_id':'fourier_conduction_and_log_mean_area', 'expression':expression,
            'source_model_contract':source_contract,'preflight':preflight,
            'construction':'composition of source Fourier conduction and cylindrical log-mean area; parameterized inputs, no fitted coefficients'}


def independent_samples(gap, derived, output_dir):
    """Generate separate radial-FV comparison data using declared geometry."""
    from r05_transient_cylinder_reference import calculate
    p=derived['preflight'];v=p['parameter_values'];t0,t1=p['declared_initial_temperatures_K'][0]
    lo,hi=p['inherited_temperature_domain_K']
    # Verification uses two declared-domain operating points and does not
    # modify the candidate. A steady wall profile is explicit test data only.
    step=max(abs(t0-t1)*0.1,1.0);alternative=t0+step if t0+step<=hi else t0-step
    if not lo<=alternative<=hi or alternative==t0 or t0==t1:
        raise ValueError('could not form two nondegenerate in-domain reference temperatures')
    spec={'inner_radius_m':v['inner_radius'],'outer_radius_m':v['outer_radius'],
          'axial_length_m':v['axial_length'],'conductivity_W_mK':v['conductivity'],
          'diffusivity_m2_s':v['diffusivity'],'outer_temperature_K':t1,
          'initial_temperature_K':t1,'initial_profile':'steady_logarithmic'}
    dt=float((gap.get('solver_contract') or {}).get('dt_s',0))
    if not math.isfinite(dt) or dt<=0:raise ValueError('reference sampling needs declared positive dt')
    duration=dt*4; samples=[];cases=[]
    for hot in (t0,alternative):
        case=dict(spec,inner_temperature_K=hot);n=40;prior=None;previous_difference=None;stalled=0
        while True:
            now=calculate(case,n,dt,duration)
            if not math.isfinite(now['inner_power_W']) or not math.isfinite(now['balance_relative']):
                raise ValueError('independent FV result is nonfinite')
            if now['balance_relative']>1e-5:raise ValueError('independent FV balance did not pass')
            if prior is not None:
                scale=max(abs(now['inner_power_W']),abs(prior['inner_power_W']),1e-300)
                difference=abs(now['inner_power_W']-prior['inner_power_W'])/scale
                if difference<0.001:break
                stalled=stalled+1 if previous_difference is not None and difference>=previous_difference else 0
                if stalled>=2:raise ValueError('independent FV refinement is not converging')
                previous_difference=difference
            prior=now;n*=2
        cases.append({'input':case,'coarse':prior,'fine':now,'successive_relative_difference':difference})
        values={**v,'temperature_from':hot,'temperature_to':t1}
        units={'inner_radius':'m','outer_radius':'m','axial_length':'m','conductivity':'W/(m K)',
               'diffusivity':'m^2/s','variation_time':'s','temperature_from':'K','temperature_to':'K'}
        samples.append({'label':'declared' if hot==t0 else 'changed_temperature',
            'inputs':{name:{'value':values[name],'unit':units[name]} for name in sorted(units)},
            'expected':{'value':now['inner_power_W'],'unit':'W'}})
    negative=copy.deepcopy(samples[0]['inputs']);negative['outer_radius']['value']=v['inner_radius']*0.5
    out=Path(output_dir);out.mkdir(parents=True,exist_ok=True)
    artifact=out/'independent_fv_reference.json'
    module_path=Path(__file__).with_name('r05_transient_cylinder_reference.py').resolve()
    payload={'status':'independent_fv_computed','method':'radial finite volume and backward Euler',
             'implementation':str(module_path),'implementation_sha256':hashlib.sha256(module_path.read_bytes()).hexdigest(),
             'cases':cases,'scope':'steady logarithmic initial profile and constant surface temperatures; not physical error bound'}
    artifact.write_text(json.dumps(payload,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    reference={'schema':'independent_expression_samples_v1','source':str(module_path),
        'source_artifact':str(artifact.resolve()),'source_artifact_sha256':hashlib.sha256(artifact.read_bytes()).hexdigest(),
        'method':'independent radial finite-volume calculation with refinement',
        'relative_tolerance':0.001,'absolute_tolerance':1e-12,'absolute_tolerance_unit':'W',
        'samples':samples,'outside_domain':{'inputs':negative}}
    path=out/'independent_samples.toml';path.write_text(toml.dumps(reference),encoding='utf8')
    return {'samples_path':str(path.resolve()),'samples_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'scope':payload['scope']}
