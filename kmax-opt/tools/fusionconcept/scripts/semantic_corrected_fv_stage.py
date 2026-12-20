"""Form an unvalidated parameterized FV recipe from a recorded real gap.

The source supports the diffusion reconstruction; upwind moving-grid
transport is reused from the existing semantic transport operator. This stage
does not claim that the paper proves the coupled or periodic problem.
"""
import hashlib
import json
import sys
import time
import tomllib
import unicodedata
from pathlib import Path

import numpy as np
import toml
from semantic_fv_nonorthogonal import CorrectedTetraFlux
from semantic_gap_contract import problem_contract
from semantic_reference_registry import _rigid_match


def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def normalize(text):
    return ' '.join(unicodedata.normalize('NFKD',text).lower().replace('-',' ').split())


def stage(gap_path,attempt_path,out):
    gap_path,attempt_path,out=map(lambda p:Path(p).resolve(),(gap_path,attempt_path,out))
    out.mkdir(parents=True,exist_ok=False)
    gap=json.loads(gap_path.read_text(encoding='utf8'));attempt=json.loads(attempt_path.read_text(encoding='utf8'))
    def fail(reason):
        result={'schema':'corrected_fv_stage_v1','status':'not_constructible','reason':reason}
        (out/'stage_status.json').write_text(json.dumps(result,indent=2),encoding='utf8');return result
    if attempt.get('gap_sha256')!=digest(gap_path):return fail('attempt is not bound to this gap')
    source=Path(gap['candidate']['path'])
    if digest(source)!=gap['candidate']['sha256']:return fail('candidate changed since gap')
    raw=tomllib.loads(source.read_text(encoding='utf8'))
    missing,outside=_rigid_match(raw,gap['solver_contract'],cellwise_carrier=True)
    if missing or outside:return fail('candidate motion/input contract: '+str({'missing':missing,'outside':outside}))
    selected=[]
    for item in attempt.get('external_discovery',{}).get('content_attempts',[]):
        if not item.get('pages_path') or not item.get('fulltext_path'):continue
        pdf=Path(item['fulltext_path']);pages=Path(item['pages_path'])
        if digest(pdf)!=item.get('content_sha256') or digest(pages)!=item.get('pages_sha256'):continue
        parsed=json.loads(pages.read_text(encoding='utf8'))['pages']
        normalized=[normalize(p['text']) for p in parsed]
        joined=' '.join(normalized)
        terms=('finite volume','non orthogonal','diffusion','least squa','gradient','gauss corrected')
        title=normalize(item.get('title',''))
        if all(term in joined for term in terms) and all(term in title for term in ('diffusion','non orthogonal')):
            selected.append({'url':item['source_url'],'title':item.get('title',''),
                'source_pdf':str(pdf),'source_sha256':digest(pdf),'pages_path':str(pages),'pages_sha256':digest(pages),
                'accessed_utc':item.get('accessed_utc'),
                'relevant_pages':[p['page_index'] for p,t in zip(parsed,normalized)
                                  if 'least squa' in t or ('non orthogonal' in t and 'corrected' in t)]})
    if not selected:return fail('no retrieved source states a corrected nonorthogonal diffusion and gradient construction')
    # The explicit source must be selected from the recorded runtime results;
    # metadata alone never supplies an equation.
    selected=selected[0]
    sem=raw['semantic'];params={p['id']:p for p in sem['parameters']};stores={s['id']:s for s in sem['stores']}
    processes=[p for p in sem['computed_processes'] if p.get('required_closure_category') in
               ('r02_fv_face_flux_energy','r02_fv_face_flux_species')]
    summaries=[]
    try:
        for proc in processes:
            def value(name):return np.asarray(params[proc['inputs'][name].split(':',1)[1]]['value'],float)
            x=value('coordinates').T;cells=value('connectivity').T.astype(int)-1
            kinds={tuple(sorted(row)):{1:'wall',2:'open',3:'periodic'}[int(k)]
                   for row,k in zip(value('boundary_vertices').T.astype(int)-1,value('boundary_kinds'))}
            pair=value('periodic_pair_vertices').T.astype(int)-1
            operator=CorrectedTetraFlux(x,cells,kinds,[(pair[0],pair[1])])
            q=np.asarray(stores[proc['inputs']['field'].split(':',1)[1]]['initial_value'],float)
            trace=value('boundary');b={k:trace[0] for k,kind in kinds.items() if kind=='open'}
            u=value('velocity').T;w=value('mesh_velocity').T
            if not np.all(w==w[0]):raise ValueError('mesh motion is not rigid')
            adv,diff=operator.flux(q,b,u,w[0],value('diffusivity'))
            summaries.append({'process':proc['id'],'cells':len(cells),'faces':len(operator.faces),
                              'finite_initial_flux':bool(np.isfinite(adv+diff).all())})
    except (KeyError,ValueError,TypeError,IndexError,np.linalg.LinAlgError) as exc:
        return fail('parameterized geometry and boundary preflight: '+str(exc))
    key='reference_face_operator_corrected_'+hashlib.sha256(
        (selected['source_sha256']+'|weighted-lsq|area-vector-split|rigid-ale-upwind-v1').encode()).hexdigest()[:20]
    card={'schema':'reference_corrected_fv_v1','status':'unvalidated','model_key':key,
          'reference_urls':[selected['url']], 'reference_sha256':[selected['source_sha256']],
          'problem_contract_json':json.dumps(problem_contract(gap),sort_keys=True,ensure_ascii=False),
          'construction':'compose cell least-squares gradient, corrected face-normal scalar diffusion, existing ALE upwind advection and conservative faces',
          'applicability':'3D tetrahedra, declared rigid translation and comoving traces, full-rank gradient stencils, homogeneous nonnegative scalar diffusivity per channel, translational periodic pairing; prescribed nonuniform carrier',
          'source_scope':'external paper supports corrected scalar diffusion and discusses LS gradients; ALE advection, time evolution, periodic extension and physical validation are not established by the paper',
          'uncertainty':'continuum, model, discretization and real-device errors unknown',
          'source_gap_sha256':digest(gap_path),'reference_attempt_sha256':digest(attempt_path)}
    (out/'model_staged.toml').write_text(toml.dumps(card),encoding='utf8')
    result={'schema':'corrected_fv_stage_v1','status':'staged_unvalidated','selected_source':selected,
            'candidate_preflight':summaries,'model':str(out/'model_staged.toml'),
            'model_sha256':digest(out/'model_staged.toml'),'created_unix':time.time(),
            'note':'not registered; independent validation and common production evaluation required'}
    (out/'stage_status.json').write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding='utf8')
    return result


if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit('usage: GAP ATTEMPT NEW_DIRECTORY')
    print(json.dumps(stage(*sys.argv[1:]),indent=2,ensure_ascii=False))
