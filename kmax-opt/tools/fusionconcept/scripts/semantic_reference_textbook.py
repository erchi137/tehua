"""Structured textbook evidence for the existing typed-expression stage.

The supported source dialect uses presentation MathML and nearby verbal
definitions. Quantity vocabulary describes port meanings, never a right-hand
side. A source outside the vocabulary remains unresolved.
"""
import datetime
import hashlib
import math
import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

from semantic_mathml_expression import bind_symbols, identifier, local, parse_equation


# Match a semantic quantity on each side, rather than matching the source's
# notation to the spelling of a port. Definitions are parsed in document order.
QUANTITIES = {
    'body_temperature': (r'(?:an object with a temperature|temperature of the (?:object|body))', 'K'),
    'surroundings_temperature': (r'environment with uniform temperature', 'K'),
    'surface_area': (r'surface area of the (?:object|body)', 'm^2'),
    'emissivity': (r'emissivity of the (?:object|body)', '1'),
}
CONDITION = 'uniform_temperature_enclosure'


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def text(element):
    def flatten(node):
        if local(node) == 'math':
            children = list(node)
            while len(children) == 1 and local(children[0]) == 'mrow':
                children = list(children[0])
            if len(children) == 1:
                try:
                    return ' ' + identifier(children[0]) + ' '
                except ValueError:
                    pass
            return ' ' + ''.join(node.itertext()) + ' '
        return (node.text or '') + ''.join(flatten(child) + (child.tail or '') for child in node)
    return ' '.join(flatten(element).split())


def retrieve_document(url, directory):
    if urllib.parse.urlsplit(url).scheme != 'https':
        raise ValueError('reference documents require HTTPS')
    path = Path(directory) / (hashlib.sha256(url.encode()).hexdigest() + '.cnxml')
    if not path.exists():
        request = urllib.request.Request(url, headers={'User-Agent': 'FusionConceptResearch/1.0'})
        with urllib.request.urlopen(request, timeout=25) as response:
            if urllib.parse.urlsplit(response.geturl()).scheme != 'https':
                raise ValueError('reference document redirected outside HTTPS')
            raw = response.read(8 * 1024 * 1024 + 1)
        if len(raw) > 8 * 1024 * 1024:
            raise ValueError('reference document exceeds the XML adapter size limit')
        ET.fromstring(raw)
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open('xb') as stream:
            stream.write(raw)
    root = ET.parse(path).getroot()
    if local(root) != 'document' or not root.tag.startswith('{http://cnx.rice.edu/cnxml}'):
        raise ValueError('expected CNXML document')
    title = next((text(child) for child in root if local(child) == 'title'), '')
    return {'adapter': 'cnxml_textbook_v1', 'source_url': url, 'fulltext_path': str(path.resolve()),
            'content_sha256': digest(path), 'title': title,
            'accessed_utc': datetime.datetime.now(datetime.timezone.utc).isoformat()}


def source_constant(symbol, paragraphs):
    """Read a numerical literal with a recognised constant name and SI type."""
    if not re.fullmatch(r'[\w]+', symbol):
        raise ValueError('unsupported constant symbol')
    pattern = (rf'(?<!\w){re.escape(symbol)}\s*=\s*(\d+(?:\.\d+)?)\s*×\s*10\s*[−-](\d+)'
               r'\s*J/s[·⋅]m2[·⋅]K4\s+is the Stefan-Boltzmann constant\b')
    values = {float(m[1]) * 10 ** -int(m[2]) for p in paragraphs for m in re.finditer(pattern, p)}
    if len(values) != 1:
        raise ValueError(f'no unique numerical definition for {symbol}')
    # The typography in the source omits grouping of the denominator. The
    # named constant's SI type is independently available from CODATA/SciPy.
    from scipy.constants import unit
    if unit('Stefan-Boltzmann constant') != 'W m^-2 K^-4':
        raise ValueError('unrecognised SI type for the named constant')
    return {'op': 'constant', 'value': values.pop(), 'unit': 'W/(m^2 K^4)'}


def scalar_applicability(inputs, states):
    """Use declared state domains and the recognized physical quantity ranges."""
    bounds = []
    for name, port in sorted(inputs.items()):
        unit = port['unit']
        if unit == 'K':
            domain = states.get(name, {}).get('temperature_domain_K')
            if not (isinstance(domain, list) and len(domain) == 2
                    and all(isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) for v in domain)
                    and 0 < domain[0] < domain[1]):
                raise ValueError(f'no finite declared absolute temperature domain for {name}')
            limits = [('>=', domain[0]), ('<=', domain[1])]
        elif unit == 'm^2':
            limits = [('>', 0.)]
        elif name == 'emissivity' and unit == '1':
            limits = [('>=', 0.), ('<=', 1.)]
        else:
            raise ValueError(f'no supported physical range for {name}')
        bounds.extend({'input':name,'comparison':op,'value':value,'unit':unit}
                      for op,value in limits)
    return bounds


def bind_document(content, contract):
    """Find a supported equation and bind by explicit source meanings."""
    path = Path(content['fulltext_path'])
    if digest(path) != content['content_sha256']:
        raise ValueError('stored textbook changed')
    root = ET.parse(path).getroot()
    paragraphs = [text(x) for x in root.iter() if local(x) == 'para']
    contexts = []
    inputs = {x['port']: x for x in contract['inputs']}
    outputs = contract['outputs']
    quantity = outputs[0].get('output_name') if len(outputs) == 1 else None
    if not isinstance(quantity, str) or not quantity.strip() or outputs[0]['output_unit'] != 'W':
        return {'status': 'unmapped', 'reason': 'no matching declared output quantity and unit'}
    conditions = contract.get('declared_conditions', [])
    required = [CONDITION, 'gray_surface', 'nonparticipating_medium']
    if not set(required) <= set(conditions):
        return {'status': 'unmapped', 'reason': 'uniform enclosure, gray surface and nonparticipating medium must be declared'}
    if set(inputs) != set(QUANTITIES) or any(inputs[k]['unit'] != v[1] or inputs[k]['shape'] != 'scalar'
                                           for k,v in QUANTITIES.items()):
        return {'status': 'unmapped', 'reason': 'no complete typed binding for source quantities'}
    applicability = scalar_applicability(inputs, {s['port']:s for s in contract['states']})
    for section in root.iter():
        if local(section) != 'section':
            continue
        siblings = list(section)
        for index, entry in enumerate(siblings):
            if local(entry) not in ('equation','note') or index == 0 or index+1 >= len(siblings):
                continue
            before, after = text(siblings[index-1]), text(siblings[index+1])
            if quantity.lower() not in before.lower() or 'hot to cold' not in after.lower():
                continue
            definitions = [p for p in paragraphs if all(re.search(pattern, p, re.I)
                           for pattern in ('surface area of the object', 'emissivity of the object', 'temperature in kelvins'))]
            for equation in entry.iter():
                if local(equation) != 'equation':
                    continue
                for markup in equation:
                    if local(markup) != 'math':
                        continue
                    formula = parse_equation(ET.tostring(markup, encoding='unicode'), textbook=True)
                    symbol_bindings = {}
                    for port, (meaning, _) in QUANTITIES.items():
                        if port.endswith('temperature'):
                            found = re.findall(meaning + r'\s+(\w+)', before, re.I)
                        else:
                            found = [s for p in definitions for s in re.findall(r'(\w+)\s+is the\s+' + meaning, p, re.I)]
                        candidates = set(found) & set(formula['symbols'])
                        if len(candidates) != 1:
                            raise ValueError(f'no unique source definition for {port}')
                        symbol_bindings[candidates.pop()] = port
                    if len(symbol_bindings) != len(inputs):
                        raise ValueError('source definitions alias distinct input quantities')
                    for symbol in set(formula['symbols']) - symbol_bindings.keys():
                        symbol_bindings[symbol] = source_constant(symbol, paragraphs)
                    # Confirm the rate's sign from the source narrative and
                    # from the candidate's explicitly declared orientation.
                    if outputs[0].get('output_orientation') != 'net_gain_of_body' or not re.search(
                            rf'quantity\s+{re.escape(formula["subject"])}\s+is positive', after):
                        raise ValueError('net rate orientation is not supported by source and process declarations')
                    contexts.append({'status':'mapped_unvalidated', 'formula_id': equation.attrib['id'],
                        'source_subject': formula['subject'], 'symbol_bindings': symbol_bindings,
                        'expression': bind_symbols(formula['expression'],symbol_bindings),
                        'source_model_contract': {
                            'assumptions': [CONDITION,'gray_surface','nonparticipating_medium'],
                            'required_conditions': required, 'applicability': applicability,
                            'description': 'Declared absolute-temperature intervals, positive area and fractional emissivity in a uniform enclosing environment.',
                            'supporting_passages': [quantity, 'environment with uniform temperature',
                                'surface area of the object', 'emissivity of the object', 'net heat transfer is from hot to cold']}})
    if len(contexts) != 1:
        return {'status':'unmapped', 'reason':f'expected one passage with equation, definitions and sign; found {len(contexts)}'}
    return contexts[0]

