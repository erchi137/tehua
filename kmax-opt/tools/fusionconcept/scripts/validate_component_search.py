"""Run and verify the bounded ordinary search on an unassembled thermal bench."""
import argparse
from copy import deepcopy
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tomllib

import toml

from semantic_julia_command import julia_command


ROOT = Path(__file__).resolve().parents[1]
SEED = ROOT / 'models/baseline/lumped_component_search.toml'


def read(path):
    with path.open('rb') as stream:
        return tomllib.load(stream)


def run_command(command, log, *, check=True):
    with log.open('a', encoding='utf-8') as stream:
        return subprocess.run(command, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT, check=check)


def search(run):
    """The seed, ports, solver window, random seed and short budget are fixed before a draw."""
    frozen = run / 'seed-input.toml'
    if not frozen.exists():
        with frozen.open('xb') as stream:
            stream.write(SEED.read_bytes())
    seed_result = run / 'seed/result.toml'
    if not seed_result.exists():
        run_command([*julia_command(), 'scripts/run.jl', '--semantic-input', str(frozen),
                     '--run-dir', str(seed_result.parent), '--solve', 'implicit',
                     '--dt', '0.1', '--steps', '4', '--tol', '1e-8', '--trajectory-tol', '1e-8'],
                    run / 'seed.log')
    if read(seed_result)['input_declaration_snapshot'] != read(frozen):
        raise ValueError('The saved seed result does not match the current bench input.')
    settings = {'search': {
        'seed': 41672, 'seed_group': 'calorimeter', 'seed_input': str(frozen), 'seed_result': str(seed_result),
        'children_per_generation': 1, 'generations': 4, 'max_proposals': 12,
        'numeric_limit_s': 1400.0, 'wall_limit_s': 1800.0, 'task_limit_s': 300.0,
        'record_gaps_only': True,
    }}
    config = run / 'search.toml'
    if config.exists():
        if read(config) != settings:
            raise ValueError('Search configuration differs from the frozen settings.')
    else:
        with config.open('x', encoding='utf-8') as stream:
            toml.dump(settings, stream)
    checkpoint = run / 'search/checkpoint.json'
    args = ['--resume'] if checkpoint.exists() else ['--config', str(config)]
    run_command([sys.executable, 'scripts/law_semantic_search.py', '--run-dir', str(checkpoint.parent), *args],
                run / 'coordinator.log')


def negative_probe(run, name, raw, expected_code):
    """Only catalogue metadata changes. The reference trajectory is the evaluated seed."""
    raw_file = run / (name + '.input.toml')
    output = run / (name + '.toml')
    decision = run / (name + '.decision.toml')
    selection = run / (name + '.selection.toml')
    if not raw_file.exists():
        with raw_file.open('x', encoding='utf-8') as stream:
            toml.dump(raw, stream)
    if read(raw_file) != raw:
        raise ValueError('Negative probe input changed.')
    if not decision.exists():
        run_command([*julia_command(), 'scripts/law_semantic_search_edit.jl', str(raw_file),
                     str(run / 'seed/result.toml'), str(output), str(decision), '41672', '0', '0', '0', ''],
                    run / (name + '.log'), check=False)
    if selection.exists():
        receipt = read(selection)
        assert not any(a['port'] == 'install_thermal_component' for a in receipt['opportunities'])
        rejected = receipt.get('excluded', [])
    else:
        receipt = read(decision)
        assert receipt.get('port') != 'install_thermal_component'
        rejected = receipt.get('rejected_edits', [])
    if not any(r.get('code') == expected_code for r in rejected):
        raise AssertionError(f'{name} did not record the expected catalogue rejection: {rejected}')
    return rejected


def close(a, b):
    return math.isclose(a, b, rel_tol=1e-7, abs_tol=1e-8)


def verify_window(path, reference, input_path):
    data = read(path)
    assert data['input_declaration_snapshot'] == read(input_path)
    steps = data['implicit_trajectory']
    assert len(steps) == data['solver']['completed_steps'] == 4 and close(steps[-1]['time_s'], 0.4)
    ref = data['semantic_reference']
    assert ref['capabilities']['full_evaluation']['status'] == 'computed_for_declared_task'
    sem = data['input_declaration_snapshot']['semantic']
    stores = {s['id']: s for s in sem['stores']}
    assert close(sum(s['initial_value'] for s in stores.values()), reference[0])
    assert close(sum(s['heat_capacity'] for s in stores.values()), reference[1])
    comp = data['semantic_compilation']
    stock = stores['coupon_stock']
    instances_raw = sem.get('component_instances', [])
    assert len(instances_raw) <= 2
    assert close(stock['heat_capacity'], 2.0 - 0.25 * len(instances_raw))
    assert close(stock['initial_value'], 700.0 - 87.5 * len(instances_raw))
    processes = {p['id']: p for p in sem['conserved_processes']}
    parameters = {p['id']: p['value'] for p in sem['parameters']}
    def state_index(store):
        operator = comp['stores'][store]['state_operator']
        return data['states'][operator]['indices'][0] - 1

    store_indices = [state_index(s) for s in stores]
    boundary_power = parameters['heater_power'] - parameters['takeoff_power']
    for step in steps:
        assert close(sum(step['y'][i] for i in store_indices) - reference[0], boundary_power * step['time_s'])

    instances = {}
    for item in instances_raw:
        endpoints = list(item['endpoints'])
        assert len(endpoints) == len(item['processes']) and len(set(endpoints)) == len(endpoints)
        contacts = {}
        body = item['instance_id']
        assert item['stock_store'] == 'coupon_stock' and item['catalog_id'] == 'unmounted_coupon'
        assert close(stores[body]['heat_capacity'], 0.25) and close(stores[body]['initial_value'], 87.5)
        body_index = state_index(body)
        for process, site in zip(item['processes'], endpoints, strict=True):
            terms = processes[process]['contributions']
            assert {c['store'] for c in terms} == {site, body}
            operators = [comp['contributions'][process + ':' + x]['operator'] for x in (body, site)]
            site_index = state_index(site)
            conductance = parameters[processes[process]['inputs']['conductance'].removeprefix('parameter:')]
            last_t = integrated = 0.0
            for step in steps:
                traces = step['operator_traces']
                power, opposite = (traces[x]['root'] for x in operators)
                assert close(power, -opposite)
                body_temperature = step['y'][body_index] / stores[body]['heat_capacity']
                site_temperature = step['y'][site_index] / stores[site]['heat_capacity']
                assert close(power, conductance * (site_temperature - body_temperature))
                dt = step['time_s'] - last_t
                integrated += power * dt
                last_t = step['time_s']
            contacts[site] = integrated
        assert close(sum(contacts.values()), steps[-1]['y'][body_index] - stores[body]['initial_value'])
        instances[body] = contacts
    return {'file': str(path), 'instances': instances, 'stores': sorted(stores),
            'stock_initial_J': stock['initial_value'], 'stock_capacity_J_per_K': stock['heat_capacity'],
            'inventory_adjusted_net_J': ref['system_energy']['inventory_adjusted_useful_net_J']}


def verify(run):
    frozen = run / 'seed-input.toml'
    assert frozen.read_bytes() == SEED.read_bytes(), 'Frozen input differs from the checked-in example.'
    root = read(frozen)
    seed = root['semantic']
    assert not seed.get('component_instances')
    catalog = seed['component_catalog'][0]
    assert set(catalog['attachment_stores']) == {'hot_plate', 'cold_plate'}
    initial = (sum(s['initial_value'] for s in seed['stores']), sum(s['heat_capacity'] for s in seed['stores']))
    state = json.loads((run / 'search/checkpoint.json').read_text(encoding='utf-8'))
    assert state['status'] in {'configured_window_complete', 'proposal_limit', 'budget_exhausted'}
    assert state['pending'] is None
    population = {r['id']: r for r in state['population']}
    windows = {name: verify_window(Path(r['result_path']), initial, Path(r['input']))
               for name, r in population.items()}
    assert not windows['seed']['instances']
    observed = []
    inherited = []
    origins = {'seed': {}}
    for row in state['records']:
        member = row.get('new_group_seed', row['id'])
        if member not in windows:
            continue
        proposal, parent = row['id'], row['parent']
        receipt = read(run / 'search' / (proposal + '.selection.toml'))
        parent_bodies = windows[parent]['instances']
        child_bodies = windows[member]['instances']
        origins[member] = {}
        for body, child_contacts in child_bodies.items():
            if body not in parent_bodies:
                edit = row['decision']['component']
                assert edit['action'] == 'install_thermal_component' and edit['instance_id'] == body
                origins[member][body] = proposal
                continue
            origin = origins[parent][body]
            origins[member][body] = origin
            parent_contacts = parent_bodies[body]
            nonzero = {site: [parent_contacts[site], child_contacts[site]]
                       for site in parent_contacts.keys() & child_contacts.keys()
                       if abs(parent_contacts[site]) > 1e-7 and abs(child_contacts[site]) > 1e-7}
            rewire = row.get('decision', {}).get('component', {})
            confirmed_rewire = (
                rewire.get('action') == 'rewire_thermal_component' and rewire.get('instance_id') == body
                and set(rewire['previous_endpoints']) == set(parent_contacts)
                and set(rewire['endpoints']) == set(child_contacts) and set(parent_contacts) != set(child_contacts)
                and not rewire['redistributed_initial_resources']
                and close(windows[parent]['stock_initial_J'], windows[member]['stock_initial_J'])
                and close(windows[parent]['stock_capacity_J_per_K'], windows[member]['stock_capacity_J_per_K'])
                and any(abs(q) > 1e-7 for q in parent_contacts.values())
                and any(abs(q) > 1e-7 for q in child_contacts.values()))
            if nonzero or confirmed_rewire:
                inherited.append({'install_proposal': origin, 'parent': parent, 'child': member,
                                  'proposal': proposal, 'body': body, 'confirmed_rewire': confirmed_rewire,
                                  'parent_contact_energy_J': parent_contacts, 'child_contact_energy_J': child_contacts,
                                  'retained_contact_energy_J': nonzero})
        if 'component' not in row.get('decision', {}):
            continue
        edit = row['decision']['component']
        assert receipt['selected']['port'] == edit['action']
        assert receipt['selected']['physical_choice'] == row['decision']['physical_choice']
        assert receipt['selected']['physical_choice'] in {item['physical_choice'] for item in receipt['draw_pool']}
        pool = [{k: v for k, v in item.items() if k in ('process', 'port', 'new_source')}
                for item in receipt.get('draw_pool', [])]
        observed.append({'parent': parent, 'child': member, 'proposal': proposal, 'action': edit['action'],
                         'sites': edit['endpoints'], 'draw_pool': pool})
    first = next(x for x in observed if x['parent'] == 'seed' and x['action'] == 'install_thermal_component')
    sites = {frozenset(x['new_source'].split('|')[1:]) for x in first['draw_pool']
             if x['port'] == 'install_thermal_component'}
    assert sites == {frozenset({'cold_plate'}), frozenset({'hot_plate'}), frozenset({'hot_plate', 'cold_plate'})}
    assert any(abs(j) > 1e-7 for q in windows[first['child']]['instances'].values() for j in q.values())
    assert inherited, 'no evaluated descendant retained a functioning installed component'
    disabled = deepcopy(root)
    disabled['semantic']['component_catalog'][0]['required_conditions'].append('missing_mount_qualification')
    no_stock = deepcopy(root)
    no_stock['semantic']['component_catalog'][0]['unit_capacity_J_per_K'] = 3.0
    wrong_port = deepcopy(root)
    wrong_port['semantic']['component_catalog'][0]['attachment_stores'] = ['hot_plate', 'heat_output']
    results = {'seed_sha256': hashlib.sha256(frozen.read_bytes()).hexdigest(),
               'search_status': state['status'], 'records': {row['id']: row['status'] for row in state['records']},
               'actions': observed,
               'windows': windows, 'inherited': inherited,
               'missing_condition': negative_probe(run, 'missing-condition', disabled, 'incompatible_component'),
               'insufficient_stock': negative_probe(run, 'insufficient-stock', no_stock,
                                                     'insufficient_component_stock'),
               'boundary_is_not_a_thermal_body': negative_probe(run, 'boundary-as-body', wrong_port,
                                                                'incompatible_component')}
    (run / 'component-evidence.json').write_text(json.dumps(results, indent=2) + '\n', encoding='utf-8')
    print(json.dumps({'accepted_descendants': len(windows)-1, 'effective_inheritance': inherited,
                      'evidence': str(run / 'component-evidence.json')}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-dir', type=Path, required=True)
    parser.add_argument('--verify-only', action='store_true')
    args = parser.parse_args()
    directory = args.run_dir.resolve()
    directory.mkdir(parents=True, exist_ok=True)
    if not args.verify_only:
        search(directory)
    verify(directory)
