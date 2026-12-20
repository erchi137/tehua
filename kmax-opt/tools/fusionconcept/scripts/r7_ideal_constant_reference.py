"""Exact reference for a narrowly declared, ideal constant-power network.

The verifier accepts only a small typed subset and derives each inventory,
boundary account and constraint from the candidate declaration using rational
arithmetic. It does not establish material or hardware accuracy.
"""
from fractions import Fraction
import math


def q(value):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError('expected a finite scalar')
    return Fraction(str(value))


def verify(candidate):
    try:
        return _verify(candidate)
    except (KeyError, ValueError, TypeError, ZeroDivisionError) as exc:
        return {'status': 'unsupported', 'reason': str(exc)}


def _verify(candidate):
    source = candidate['input_declaration']
    s = source['semantic']
    task = s['physical_task']
    supported = {'version', 'model_id', 'conserved_processes', 'parameters', 'constraints',
                 'physical_task', 'stores', 'boundaries', 'regions'}
    if set(s) - supported:
        raise ValueError('unsupported semantic declarations: ' + ', '.join(sorted(set(s) - supported)))
    declaration = task.get('comparison_reference', {})
    if declaration != {'kind': 'ideal_constant_power_network', 'scope': 'declared_ideal_equations_only'}:
        raise ValueError('the task does not declare the ideal constant-power reference scope')
    if candidate['status'] != 'complete' or candidate['input_snapshot_status'] != 'saved_full_declaration':
        raise ValueError('a complete full-snapshot result is required')
    for section in ('processes', 'computed_processes', 'algebraic_relations', 'residual_relations',
                    'derived_relations', 'closures', 'spatial_domains'):
        if s.get(section):
            raise ValueError('unsupported extra equation or closure: ' + section)
    stores = {x['id']: x for x in s['stores']}
    params = {x['id']: x for x in s['parameters']}
    boundaries = {x['id']: x for x in s['boundaries']}
    if not stores or not boundaries or len(stores) != len(s['stores']) or len(params) != len(s['parameters']):
        raise ValueError('stores, parameters or boundary declarations are not unique')
    if any(x.get('unit') != 'J' or x.get('quantity') != 'energy' or x.get('shape') != 'scalar'
           or x.get('initial_role') != 'independent' or x.get('energy_role') != 'inventory'
           for x in stores.values()):
        raise ValueError('only independent scalar energy stores are supported')
    contract = task['system_energy_contract']
    if (contract.get('complete_boundary') is not True or contract.get('release_processes') or
            set(contract.get('inventory_owners', {})) != set(stores)):
        raise ValueError('complete boundary and independent inventory ownership are required')
    uses = task['boundary_uses']
    if set(uses) != set(boundaries) or any(v not in ('input', 'useful_output') for v in uses.values()):
        raise ValueError('only explicitly accounted input and useful-output boundaries are supported')
    rates = {key: Fraction(0) for key in stores}
    process_values = {}
    input_power = output_power = Fraction(0)
    contributions = set()
    for process in s['conserved_processes']:
        pid = process['id']
        if pid in process_values:
            raise ValueError('repeated process')
        expr, inputs = process['expression'], process['inputs']
        nodes = expr['nodes']
        root = expr['root']
        if set(nodes) != {root} or set(inputs) != {'p'}:
            raise ValueError('process must have one scalar parameter expression')
        node = nodes[root]
        if (node.get('op') != 'scale' or node.get('args') != ['$p'] or
                node.get('unit') != 'W' or node.get('shape') != 'scalar' or
                q(node.get('factor', 1)) != 1 or set(node) - {'op', 'args', 'unit', 'shape', 'factor'}):
            raise ValueError('unsupported process expression')
        ref = inputs['p']
        if not ref.startswith('parameter:'):
            raise ValueError('process input is not a parameter')
        p = params[ref[len('parameter:'):]]
        if p.get('unit') != 'W' or p.get('shape') != 'scalar':
            raise ValueError('process input must be scalar watts')
        power = q(p['value'])
        if power < 0:
            raise ValueError('negative prescribed powers are unsupported')
        process_values[pid] = power
        entries = process['contributions']
        if not entries:
            raise ValueError('process has no energy contributions')
        coeff_sum = Fraction(0)
        for row in entries:
            sid = row['store']
            if sid not in stores or row.get('unit') != '1' or (pid, sid) in contributions:
                raise ValueError('invalid or repeated energy contribution')
            coefficient = q(row['coefficient'])
            contributions.add((pid, sid)); rates[sid] += coefficient * power; coeff_sum += coefficient
        kind = process.get('balance_kind')
        if kind == 'internal_exchange':
            if coeff_sum != 0 or process.get('boundary_id'):
                raise ValueError('internal contribution does not balance')
        elif kind == 'external_boundary':
            bid = process['boundary_id']
            boundary = boundaries[bid]
            if boundary.get('exchange_type') != 'power' or q(boundary.get('sign', 1)) != 1:
                raise ValueError('unsupported boundary convention')
            if uses[bid] == 'input' and coeff_sum == 1:
                input_power += power
            elif uses[bid] == 'useful_output' and coeff_sum == -1:
                output_power += power
            else:
                raise ValueError('boundary use and inventory contributions disagree')
        else:
            raise ValueError('unsupported conservation role')
    if set(contract['required_contributions']) != {pid + ':' + sid for pid, sid in contributions}:
        raise ValueError('contribution contract does not cover the complete graph')
    solver = candidate['solver']
    duration = q(solver['dt_s']) * q(solver['requested_steps'])
    if duration <= 0:
        raise ValueError('invalid time window')
    final = {sid: q(row['initial_value']) + duration * rates[sid] for sid, row in stores.items()}
    if any(value <= 0 for value in final.values()):
        raise ValueError('the ideal reference only covers positive inventory throughout the linear window')
    depletion = sum((max(Fraction(0), -duration * rate) for rate in rates.values()), Fraction(0))
    expected_net = duration * (output_power - input_power) - depletion
    if not math.isclose(candidate['metrics']['inventory_adjusted_useful_net_J'], float(expected_net),
                        rel_tol=1e-8, abs_tol=1e-8):
        raise ValueError('saved net differs from the independent exact balance')
    margins = {}
    declarations = {x['id']: x for x in s['constraints'] if x.get('required', True)}
    if set(declarations) != set(candidate['constraints']):
        raise ValueError('required constraint sets differ')
    for name, c in declarations.items():
        if c.get('diagnostic') != 'value' or c.get('comparison') not in ('<=', '>='):
            raise ValueError('unsupported constraint')
        target = c['process_id']
        if target in stores and c.get('unit') == 'J':
            values = (q(stores[target]['initial_value']), final[target])
            worst = max(values) if c['comparison'] == '<=' else min(values)
        elif target in process_values and c.get('unit') == 'W':
            worst = process_values[target]
        else:
            raise ValueError('constraint does not refer to an independently checked quantity')
        threshold = q(c['threshold'])
        margin = threshold-worst if c['comparison'] == '<=' else worst-threshold
        observed = candidate['constraints'][name]
        if not math.isclose(observed['value'], float(worst), rel_tol=1e-8, abs_tol=1e-8) or not math.isclose(
                observed['margin'], float(margin), rel_tol=1e-8, abs_tol=1e-8):
            raise ValueError('saved constraint differs from the independent exact result')
        margins[name] = float(margin)
    return {'status': 'verified', 'scope': declaration['scope'],
            'method': 'exact rational constant-rate inventory and boundary balance with independent constraint extrema',
            'exact_net_J': float(expected_net), 'exact_constraint_margins': margins,
            'saved_net_deviation_J': candidate['metrics']['inventory_adjusted_useful_net_J'] - float(expected_net),
            'limitations': 'Only the explicitly declared constant-power ideal equations; no material, model discrepancy or hardware claim.'}
