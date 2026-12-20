"""Search external bibliographic providers from a recorded problem contract.

Search hits are leads, not executable reference selection. Their full text,
equations and applicability must be checked by a subsequent adapter.
"""
import datetime
import hashlib
import json
import re
import sys
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from pypdf.errors import PdfReadError

from semantic_gap_contract import problem_contract
from semantic_reference_content import europe_pmc, retrieve_pmc, analyze_reference_formulas, map_formula_proposals
from semantic_reference_report_sources import related_sources, identifiers, osti_identifier, doe_handbook, open_pdf
from semantic_reference_radial_applicability import (inspect as inspect_radial_reference,
    derive as derive_radial_reference, independent_samples as radial_independent_samples)
from semantic_reference_fv_applicability import inspect as inspect_fv_reference
from semantic_reference_textbook import retrieve_document, bind_document
from semantic_expression_independent_reference import independent_samples


def query_for(contract):
    category = contract.get('required_process') or ''
    category = category.lower().replace('_', ' ')
    category = re.sub(r'\bfv\b', ' finite volume ', category)
    category = re.sub(r'\br\d+\b', ' ', category)
    names = [p['port'].replace('_', ' ') for p in contract['inputs']]
    ports={p['port'] for p in contract['inputs']}
    # Expand physical terms from declared ports, not candidate/device names.
    extra=[]
    if {'field','velocity','diffusivity'} <= ports:extra += ['advection','diffusion']
    if 'mesh_velocity' in ports:extra += ['moving','mesh']
    if 'conductivity' in ports:extra += ['conduction']
    # Long lists of mesh and port bookkeeping names drown out the actual
    # physics in bibliographic search. Preserve them in the contract; use
    # them in the query only when no physical expansion is available.
    terms=extra if extra else names
    return ' '.join(dict.fromkeys(re.findall(r'[a-z]+', category + ' ' + ' '.join(terms))))


def crossref(query):
    endpoint = 'https://api.crossref.org/works?' + urllib.parse.urlencode(
        {'query.bibliographic': query, 'rows': 5, 'select': 'DOI,title,URL,published,publisher,type'})
    request = urllib.request.Request(endpoint, headers={'User-Agent': 'FusionConceptResearch/1.0 (bibliographic discovery)'})
    with urllib.request.urlopen(request, timeout=20) as response:
        data = json.load(response)
    return endpoint, [{'title': (x.get('title') or [''])[0], 'doi': x.get('DOI'),
                       'url': x.get('URL'), 'published': x.get('published'),
                       'publisher': x.get('publisher'), 'type': x.get('type')}
                      for x in data['message']['items']]


def openalex(query):
    endpoint = 'https://api.openalex.org/works?' + urllib.parse.urlencode({'search': query, 'per-page': 5})
    request = urllib.request.Request(endpoint, headers={'User-Agent': 'FusionConceptResearch/1.0 (bibliographic discovery)'})
    with urllib.request.urlopen(request, timeout=20) as response:
        data = json.load(response)
    return endpoint, [{'title': x.get('display_name'), 'doi': x.get('doi'),
                       'url': x.get('id'), 'published': x.get('publication_date'),
                       'type': x.get('type'),
                       'open_access_url': (x.get('open_access') or {}).get('oa_url'),
                       'alternate_pdf_urls': list(dict.fromkeys(y['pdf_url'] for y in x.get('locations',[])
                           if y.get('is_oa') and y.get('pdf_url')))}
                      for x in data['results']]


def arxiv(query):
    endpoint='https://export.arxiv.org/api/query?'+urllib.parse.urlencode(
        {'search_query':query,'start':0,'max_results':10})
    request=urllib.request.Request(endpoint,headers={'User-Agent':'FusionConceptResearch/1.0 (reference discovery)'})
    with urllib.request.urlopen(request,timeout=30) as response:
        root=ET.fromstring(response.read())
    ns={'a':'http://www.w3.org/2005/Atom'}
    hits=[]
    for entry in root.findall('a:entry',ns):
        identity=entry.findtext('a:id',default='',namespaces=ns)
        match=re.search(r'/abs/([0-9]{4}\.[0-9]{4,5}(?:v[0-9]+)?)$',identity)
        if not match:continue
        hits.append({'title':' '.join(entry.findtext('a:title',default='',namespaces=ns).split()),
                     'url':identity,'published':entry.findtext('a:published',default='',namespaces=ns),
                     'open_access_url':'https://arxiv.org/pdf/'+match.group(1),
                     'alternate_pdf_urls':[]})
    return endpoint,hits


PROVIDERS = {'crossref': crossref, 'openalex': openalex, 'europe_pmc': europe_pmc}


def discover_external(gap, providers=None, cache_dir=None, content_dir=None, artifact_dir=None):
    contract = problem_contract(gap)
    query = query_for(contract)
    result = {'schema': 'semantic_external_discovery_v1',
              'accessed_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
              'contract': contract, 'query': query, 'providers': [], 'selected': None,
              'status': 'no_usable_reference',
              'selection_reason': 'Search metadata alone does not establish equations, applicability or an executable mapping.'}
    result['related_model_sources'] = related_sources(gap)
    if not contract['required_process'] or not query:
        result['selection_reason'] = 'Process identification is missing; an external query cannot establish the contract.'
        return result
    if content_dir:
        result['content_attempts'] = []
        for url in contract['declared_physical_task'].get('reference_documents', []):
            try:
                content = retrieve_document(url, content_dir)
                result['content_attempts'].append(content)
                mapping = bind_document(content, contract)
                content['textbook_mapping'] = mapping
                if mapping['status'] == 'mapped_unvalidated' and artifact_dir:
                    content['independent_reference'] = independent_samples(
                        gap, contract, mapping, Path(artifact_dir) / content['content_sha256'])
            except (OSError, ValueError, TypeError, KeyError, ArithmeticError, ET.ParseError) as exc:
                result['content_attempts'].append({'status':'content_or_reference_unavailable',
                    'source_url':url, 'reason':f'{type(exc).__name__}: {exc}'})
        matched = [x for x in result['content_attempts'] if x.get('independent_reference')]
        if matched:
            result.update(status='reference_candidates_for_unvalidated_model',
                          selection_reason='Structured document and independent checks available; staging resolves admissible candidates.')
            return result
    for name, provider in (providers or PROVIDERS).items():
        try:
            key = hashlib.sha256((name + '\0v2\0' + query).encode('utf8')).hexdigest()
            cache = Path(cache_dir) / (key + '.json') if cache_dir else None
            if cache and cache.is_file():
                entry = json.loads(cache.read_text(encoding='utf8'))
                if entry.get('query') != query or entry.get('provider') != name:
                    raise ValueError('cached search does not match the query and provider')
                entry['cache_reused'] = True
            else:
                endpoint, hits = provider(query)
                entry = {'provider': name, 'query': query, 'request': endpoint,
                         'status': 'completed', 'hits': hits,
                         'accessed_utc': result['accessed_utc'], 'cache_reused': False}
                if cache:
                    cache.parent.mkdir(parents=True, exist_ok=True)
                    with cache.open('x', encoding='utf8') as stream:
                        json.dump(entry, stream, ensure_ascii=False, indent=2)
            result['providers'].append(entry)
        except (OSError, ValueError, KeyError, urllib.error.URLError) as exc:
            result['providers'].append({'provider': name, 'status': 'failed',
                                        'reason': f'{type(exc).__name__}: {exc}'})
    # Bibliographic search can return zero when all port names are included.
    # A broader process-only query is evidence gathering, not model matching.
    broad = ' '.join(re.findall(r'[a-z]+', re.sub(
        r'\br\d+\b|\bfv\b', ' ', str(contract['required_process']).lower().replace('_', ' '))))
    pmc = next((p for p in result['providers'] if p['provider'] == 'europe_pmc'), None)
    if pmc and pmc['status'] == 'completed' and not pmc.get('hits') and broad and broad != query:
        try:
            endpoint, hits = europe_pmc(broad)
            result['providers'].append({'provider': 'europe_pmc_broader', 'query': broad,
                                        'request': endpoint, 'status': 'completed', 'hits': hits,
                                        'accessed_utc': datetime.datetime.now(datetime.timezone.utc).isoformat()})
        except (OSError, ValueError, KeyError, urllib.error.URLError) as exc:
            result['providers'].append({'provider': 'europe_pmc_broader', 'query': broad,
                                        'status': 'failed', 'reason': f'{type(exc).__name__}: {exc}'})
    ports={p['port'] for p in contract['inputs']}
    if providers is None and {'velocity','mesh_velocity'} <= ports:
        ale_query=' '.join(dict.fromkeys((query+' arbitrary lagrangian eulerian geometric conservation').split()))
        try:
            key=hashlib.sha256(('openalex_ale\0v2\0'+ale_query).encode('utf8')).hexdigest()
            cache=Path(cache_dir)/(key+'.json') if cache_dir else None
            if cache and cache.is_file():
                entry=json.loads(cache.read_text(encoding='utf8'));entry['cache_reused']=True
            else:
                endpoint,hits=openalex(ale_query)
                entry={'provider':'openalex_ale','query':ale_query,'request':endpoint,'status':'completed',
                       'hits':hits,'accessed_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'cache_reused':False}
                if cache:
                    cache.parent.mkdir(parents=True,exist_ok=True)
                    with cache.open('x',encoding='utf8') as stream:json.dump(entry,stream,ensure_ascii=False,indent=2)
            result['providers'].append(entry)
        except (OSError,ValueError,TypeError,KeyError,urllib.error.URLError) as exc:
            result['providers'].append({'provider':'openalex_ale','query':ale_query,'status':'failed',
                                        'reason':f'{type(exc).__name__}: {exc}'})
    if providers is None and {'coordinates','connectivity','diffusivity'} <= ports:
        mesh_query='non orthogonality correction finite volume diffusion gradient reconstruction'
        try:
            endpoint,hits=openalex(mesh_query)
            result['providers'].append({'provider':'openalex_mesh','query':mesh_query,'request':endpoint,
                'status':'completed','hits':hits,'accessed_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()})
        except (OSError,ValueError,TypeError,KeyError,urllib.error.URLError) as exc:
            result['providers'].append({'provider':'openalex_mesh','query':mesh_query,'status':'failed',
                                        'reason':f'{type(exc).__name__}: {exc}'})
        arxiv_query='all:"non-orthogonal" AND all:diffusion AND all:"finite volume"'
        try:
            endpoint,hits=arxiv(arxiv_query)
            result['providers'].append({'provider':'arxiv_mesh','query':arxiv_query,'request':endpoint,
                'status':'completed','hits':hits,'accessed_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()})
        except (OSError,ValueError,TypeError,KeyError,ET.ParseError,urllib.error.URLError) as exc:
            result['providers'].append({'provider':'arxiv_mesh','query':arxiv_query,'status':'failed',
                                        'reason':f'{type(exc).__name__}: {exc}'})
    if any(p.get('hits') for p in result['providers']):
        result['status'] = 'leads_require_full_text_and_contract_mapping'
    result.setdefault('content_attempts', [])
    if content_dir:
        for provider in result['providers']:
            if provider['provider'] not in ('openalex','openalex_ale','openalex_mesh','arxiv_mesh'):continue
            for hit in provider.get('hits',[]):
                urls=list(dict.fromkeys(x for x in ([hit.get('open_access_url')]+hit.get('alternate_pdf_urls',[])) if x))
                for url in urls:
                    try:
                        result['content_attempts'].append(open_pdf({**hit,'open_access_url':url},content_dir))
                        break
                    except (OSError, ValueError, TypeError, KeyError, PdfReadError, urllib.error.URLError) as exc:
                        result['content_attempts'].append({'status':'content_unavailable','source_url':url,
                                                           'reason':f'{type(exc).__name__}: {exc}'})
        for identifier in identifiers(result['related_model_sources']['sources']):
            try:
                result['providers'].append(osti_identifier(identifier))
            except (OSError, ValueError, TypeError, KeyError, urllib.error.URLError) as exc:
                result['providers'].append({'provider':'osti_identifier','identifier':identifier,
                                            'status':'failed','reason':f'{type(exc).__name__}: {exc}'})
            if identifier.startswith('DOE-HDBK-'):
                try:
                    result['content_attempts'].append(doe_handbook(identifier,content_dir))
                except (OSError, ValueError, TypeError, KeyError, PdfReadError, urllib.error.URLError) as exc:
                    result['content_attempts'].append({'status':'content_unavailable','identifier':identifier,
                                                       'reason':f'{type(exc).__name__}: {exc}'})
        for provider in result['providers']:
            if provider['provider'] not in ('europe_pmc', 'europe_pmc_broader'):
                continue
            for hit in provider.get('hits', []):
                if not hit.get('pmcid'):
                    continue
                try:
                    content = retrieve_pmc(hit, content_dir)
                    content['formula_analysis'] = analyze_reference_formulas(content)
                    content['contract_mapping'] = map_formula_proposals(content['formula_analysis'], contract)
                    result['content_attempts'].append(content)
                except (OSError, ValueError, TypeError, KeyError, urllib.error.URLError) as exc:
                    result['content_attempts'].append({'status': 'content_unavailable',
                        'pmcid': hit.get('pmcid'), 'reason': f'{type(exc).__name__}: {exc}'})
        result['reference_preflights'] = [inspect_radial_reference(gap, content)
            for content in result['content_attempts'] if content.get('pages_path')]
        result['fv_reference_checks'] = [check for content in result['content_attempts'] if content.get('pages_path')
            for check in [inspect_fv_reference(gap,content)] if check['status']!='unidentified']
        for content in result['content_attempts']:
            if not content.get('pages_path'):
                continue
            derived=derive_radial_reference(gap,content)
            content['derived_expression_model']=derived
            if derived['status']=='mapped_unvalidated' and artifact_dir:
                try:
                    content['independent_reference']=radial_independent_samples(gap,derived,artifact_dir)
                except (OSError, ValueError, TypeError, KeyError, ArithmeticError, RuntimeError) as exc:
                    content['independent_reference_failure']=f'{type(exc).__name__}: {exc}'
        matched=[x for x in result['content_attempts']
                 if x.get('derived_expression_model',{}).get('status')=='mapped_unvalidated']
        if len(matched)==1:
            result.update(status='reference_selected_for_unvalidated_model',selected=matched[0]['source_url'],
                          selection_reason='reference matches the declared restricted ideal task; independent validation remains required')
    return result


if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit('usage: semantic_external_discovery.py GAP_JSON NEW_OUTPUT_JSON')
    gap = json.loads(Path(sys.argv[1]).read_text(encoding='utf8'))
    report = discover_external(gap)
    with Path(sys.argv[2]).open('x', encoding='utf8', newline='\n') as out:
        json.dump(report, out, ensure_ascii=False, indent=2, allow_nan=False)
        out.write('\n')
