"""Obtain machine-readable open reference content without asserting applicability.

JATS XML is one content adapter; discovery and model construction do not depend
on a particular publisher or on this adapter. Formulae are evidence, not code.
"""
import datetime
import hashlib
import json
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from collections import Counter

from semantic_mathml_expression import parse_equation, bind_symbols


def europe_pmc(query):
    endpoint = 'https://www.ebi.ac.uk/europepmc/webservices/rest/search?' + urllib.parse.urlencode({
        'query': 'OPEN_ACCESS:y AND (' + query + ')', 'format': 'json', 'pageSize': 5})
    req = urllib.request.Request(endpoint, headers={'User-Agent': 'FusionConceptResearch/1.0'})
    with urllib.request.urlopen(req, timeout=20) as response:
        data = json.load(response)
    hits = [{'title': x.get('title'), 'doi': x.get('doi'), 'pmcid': x.get('pmcid'),
             'published': x.get('firstPublicationDate'),
             'url': 'https://europepmc.org/articles/' + x['pmcid'] if x.get('pmcid') else None,
             'open_access': x.get('isOpenAccess')}
            for x in data.get('resultList', {}).get('result', [])]
    return endpoint, hits


def localname(tag):
    return tag.rsplit('}', 1)[-1]


def extract_jats(raw):
    """Return formulae with adjacent paragraph context and raw MathML/TeX.

    Preserve source expressions as XML, never execute or guess their meaning.
    """
    root = ET.fromstring(raw)
    formulas = []
    parents = {child: parent for parent in root.iter() for child in parent}
    for node in root.iter():
        if localname(node.tag) not in ('disp-formula', 'inline-formula'):
            continue
        math_nodes = [x for x in node.iter() if localname(x.tag) in ('math', 'tex-math')]
        if not math_nodes:
            continue
        parent = parents.get(node)
        while parent is not None and localname(parent.tag) not in ('p', 'sec', 'abstract'):
            parent = parents.get(parent)
        if parent is not None and localname(parent.tag) == 'p':
            context = ' '.join(' '.join(parent.itertext()).split())
        elif parent is not None:
            siblings = list(parent)
            try:
                index = siblings.index(node)
            except ValueError:
                index = -1
            near = siblings[max(0, index-1):index+2] if index >= 0 else []
            context = ' '.join(' '.join(' '.join(x.itertext()).split()) for x in near if localname(x.tag) == 'p')
        else:
            context = ''
        formulas.append({'id': node.get('id'), 'kind': localname(node.tag),
                         'source_markup': [ET.tostring(x, encoding='unicode') for x in math_nodes],
                         'context': context})
    title = next((x for x in root.iter() if localname(x.tag) == 'article-title'), None)
    licenses = [' '.join(' '.join(x.itertext()).split()) for x in root.iter()
                if localname(x.tag) == 'license']
    return {'title': ' '.join(' '.join(title.itertext()).split()) if title is not None else None,
            'licenses': licenses, 'formulae': formulas}


def retrieve_pmc(hit, evidence_dir):
    pmcid = hit.get('pmcid')
    if not isinstance(pmcid, str) or not pmcid.startswith('PMC') or not pmcid[3:].isdigit():
        raise ValueError('search hit has no valid PMCID')
    dest = Path(evidence_dir) / pmcid
    dest.mkdir(parents=True, exist_ok=True)
    raw_path = dest / 'fulltext.xml'
    metadata_path = dest / 'content.json'
    if metadata_path.is_file() and raw_path.is_file():
        info = json.loads(metadata_path.read_text(encoding='utf8'))
        if hashlib.sha256(raw_path.read_bytes()).hexdigest() != info['content_sha256']:
            raise ValueError('stored reference content differs from its record')
        return {**info, 'cache_reused': True}
    url = 'https://www.ebi.ac.uk/europepmc/webservices/rest/' + pmcid + '/fullTextXML'
    req = urllib.request.Request(url, headers={'User-Agent': 'FusionConceptResearch/1.0'})
    with urllib.request.urlopen(req, timeout=30) as response:
        raw = response.read()
        content_type = response.headers.get('Content-Type', '')
    try:
        extracted = extract_jats(raw)
    except ET.ParseError as exc:
        raise ValueError('reference response is not valid JATS XML') from exc
    info = {'adapter': 'europe_pmc_jats_xml_v1', 'source_url': url,
            'accessed_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
            'content_type': content_type, 'content_sha256': hashlib.sha256(raw).hexdigest(),
            'fulltext_path': str(raw_path.resolve()), 'title': extracted['title'],
            'article_url': hit.get('url'), 'doi': hit.get('doi'), 'published': hit.get('published'),
            'licenses': extracted['licenses'],
            'formula_count': len(extracted['formulae']),
            'formulae_path': str((dest / 'formulae.json').resolve()),
            'status': 'content_available_unmapped', 'cache_reused': False}
    raw_path.write_bytes(raw)
    (dest / 'formulae.json').write_text(json.dumps(extracted, ensure_ascii=False, indent=2) + '\n', encoding='utf8')
    metadata_path.write_text(json.dumps(info, ensure_ascii=False, indent=2) + '\n', encoding='utf8')
    return info


def analyze_reference_formulas(info):
    """Parse display equations; keep symbols unbound until semantics are known."""
    path = Path(info['formulae_path'])
    data = json.loads(path.read_text(encoding='utf8'))
    parsed, rejected = [], Counter()
    for index, formula in enumerate(data['formulae']):
        if formula['kind'] != 'disp-formula':
            continue
        success = False
        for markup in formula['source_markup']:
            try:
                result = parse_equation(markup)
                parsed.append({'formula_index': index, 'source_formula_id': formula['id'],
                               'context': formula['context'], **result})
                success = True
                break
            except (ET.ParseError, ValueError, TypeError, KeyError) as exc:
                rejected[str(exc)] += 1
        if not success and not formula['source_markup']:
            rejected['no machine-readable equation'] += 1
    output = path.with_name('parsed_formulae_v1.json')
    payload = {'schema': 'unbound_mathml_formula_proposals_v1',
               'source_content_sha256': info['content_sha256'], 'source_formulae_path': str(path),
               'proposals': parsed, 'unsupported_reasons': dict(rejected),
               'status': 'unbound_not_validated'}
    encoded = json.dumps(payload, ensure_ascii=False, indent=2) + '\n'
    if output.exists():
        if json.loads(output.read_text(encoding='utf8')) != payload:
            raise ValueError('existing parsed formula evidence differs; use a new parser revision')
    else:
        output.write_text(encoded, encoding='utf8')
    return {'status': payload['status'], 'proposal_count': len(parsed),
            'unsupported_reasons': dict(rejected), 'path': str(output.resolve()),
            'sha256': hashlib.sha256(output.read_bytes()).hexdigest()}


def map_formula_proposals(analysis, contract):
    """Attempt exact symbol bindings; mismatches are explicit, never inferred."""
    data = json.loads(Path(analysis['path']).read_text(encoding='utf8'))
    aliases = {}
    for item in contract['inputs']:
        for alias in [item['port']] + list(item.get('reference_symbols') or []):
            aliases.setdefault(alias, set()).add((item['port'], item.get('unit'), item.get('shape'),
                                                  item.get('binding_kind')))
    outputs = {x for output in contract['outputs']
               for x in (output.get('output_symbol'), output.get('output_name')) if x}
    mapped = []
    for proposal in data['proposals']:
        bindings, missing, ambiguous = {}, [], []
        for symbol in proposal['symbols']:
            options = aliases.get(symbol, set())
            if len(options) == 1:
                bindings[symbol] = next(iter(options))[0]
            elif options:
                ambiguous.append(symbol)
            else:
                missing.append(symbol)
        reasons = []
        if not outputs:
            reasons.append('output symbol is not declared by the candidate contract')
        elif proposal['subject'] not in outputs:
            reasons.append('reference equation output does not match the declared output')
        if missing:
            reasons.append('input symbols lack explicit contract bindings: ' + ', '.join(missing))
        if ambiguous:
            reasons.append('input symbols have ambiguous bindings: ' + ', '.join(ambiguous))
        if not contract['outputs'] or any(not x.get('output_unit') for x in contract['outputs']):
            reasons.append('candidate output unit is unknown')
        item = {'source_formula_id': proposal['source_formula_id'], 'formula_index': proposal['formula_index'],
                'symbol_bindings': bindings, 'missing_symbols': missing, 'reasons': reasons,
                'status': 'contract_mapping_incomplete' if reasons else 'mapped_unvalidated'}
        if not missing and not ambiguous:
            item['expression'] = bind_symbols(proposal['expression'], bindings)
        mapped.append(item)
    return mapped
