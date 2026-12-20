"""Preserve search failures as evidence; never infer missing physics.

The full candidate is linked and hashed rather than rewritten.  The extracted
processes are potential matches, not a claim that their inputs are sufficient.
"""
import hashlib
import json
import re
import tomllib
from pathlib import Path


def closure_category(process):
    return process.get('model_card_category') or process.get('required_closure_category')


def compiled_process_ports(result_path, raw, processes):
    if not result_path or not Path(result_path).is_file():
        return {}
    result = tomllib.loads(Path(result_path).read_text(encoding='utf-8'))
    if result.get('input_declaration_snapshot') != raw:
        return {}
    compilation = result.get('semantic_compilation') or {}
    operators = result.get('candidate_graph', {}).get('hypergraph', {}).get('operators', {})
    contracts = {}
    for process in processes:
        ident = process['id']
        computed = compilation.get('computed_processes', {}).get(ident, {})
        conserved = compilation.get('processes', {}).get(ident, {})
        operator = operators.get(computed.get('operator') or conserved.get('model_operator'), {})
        inputs, outputs = operator.get('inputs', {}), operator.get('outputs', {})
        if inputs.keys() == process.get('inputs', {}).keys() and len(outputs) == 1:
            contracts[ident] = {'inputs': inputs, 'output': next(iter(outputs.values()))}
    return contracts


def make_gap(row, parent, solver_contract):
    path = Path(row['input_path'])
    content = path.read_bytes()
    raw = tomllib.loads(content.decode('utf-8'))
    sem = raw.get('semantic', {})
    details = row.get('details') or {}
    reason = str(details.get('reason', ''))
    match = re.search(r"category ['\"]?([A-Za-z0-9_]+)", reason)
    category = details.get('required_closure_category') or (match.group(1) if match else None)
    error_process_id = details.get('error_process_id')
    all_processes = sem.get('computed_processes', []) + sem.get('conserved_processes', [])
    if category is None and error_process_id:
        matching = [p for p in all_processes if p.get('id') == error_process_id]
        if len(matching) == 1:
            category = closure_category(matching[0])
    processes = [p for p in all_processes
                 if category is not None and closure_category(p) == category]
    if details.get('from') and details.get('to'):
        proposals = [p for p in processes if p.get('inputs', {}).get('temperature_from') == 'temperature:' + details['from']
                     and p.get('inputs', {}).get('temperature_to') == 'temperature:' + details['to']]
        if len(proposals) == 1:
            processes = proposals
    declared = {('parameter', x.get('id')): x for x in sem.get('parameters', [])}
    declared.update({('store', x.get('id')): x for x in sem.get('stores', [])})
    port_declarations = []
    for proc in processes:
        ports = {}
        for port, ref in proc.get('inputs', {}).items():
            kind, _, ident = str(ref).partition(':')
            source = declared.get(('store' if kind in ('temperature', 'rate') else kind, ident))
            ports[port] = {'reference': ref, 'declaration': source}
        port_declarations.append({'process': proc.get('id'), 'ports': ports})
    code = details.get('code', row.get('status'))
    classification = {'missing_closure': 'model_missing',
                      'closure_domain_uncovered': 'outside_known_model_domain',
                      'applicability_unknown': 'necessary_information_unknown',
                      'closure_domain_exit': 'outside_known_model_domain'}.get(code, 'unclassified')
    record = {
        'schema': 'semantic_model_gap_v1', 'classification': classification,
        'code': code, 'reason': reason, 'process_category': category,
        'matching_processes': processes,
        'port_declarations': port_declarations,
        'process_identification': 'category_from_diagnostic' if category else 'unknown',
        'candidate': {'path': str(path.resolve()), 'sha256': hashlib.sha256(content).hexdigest()},
        'lineage': {'record_id': row.get('id'), 'parent_id': row.get('parent'),
                    'parent_input': parent.get('input'), 'parent_result': parent.get('result_path'),
                    'group': row.get('group'), 'generation': row.get('generation'),
                    'operation': row.get('decision', row.get('operation'))},
        'physical_task': sem.get('physical_task'), 'solver_contract': solver_contract,
        'declared_conditions': sem.get('mechanism_conditions', []),
        'selection_diagnostics': details.get('selection_diagnostics'),
        'failure_details': details, 'result_path': row.get('result_path'),
        'continuation': 'requires reference and validated model; candidate has not been scored',
        'information_policy': 'candidate input is authoritative; undeclared quantities remain unknown',
    }
    inline_slots = [p for p in processes if p.get('model_card_category')]
    typed_ports = compiled_process_ports(row.get('result_path'), raw, inline_slots)
    if typed_ports:
        record['compiled_process_ports'] = typed_ports
    return record


def save_gap(path, record):
    """Create once, and detect any divergent attempt to replace evidence."""
    path = Path(path)
    payload = json.dumps(record, ensure_ascii=False, indent=2, allow_nan=False) + '\n'
    try:
        with path.open('x', encoding='utf-8', newline='\n') as stream:
            stream.write(payload)
    except FileExistsError:
        if json.loads(path.read_text(encoding='utf-8')) != record:
            raise RuntimeError(f'existing gap evidence differs: {path}')
