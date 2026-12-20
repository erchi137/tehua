"""Derive a portable problem contract from a persisted semantic search gap.

This projection never changes the historical record or fills missing physics.
Names of candidate stores and parameter IDs remain provenance, not model keys.
"""


def problem_contract(gap):
    processes = gap.get('matching_processes') or []
    declarations = gap.get('port_declarations') or []
    operation = (gap.get('lineage') or {}).get('operation') or {}
    if operation.get('rule') == 'scale_declared_geometry_parameter':
        port, ident = operation.get('port'), operation.get('process')
        affected = [p for p in processes if p.get('inputs', {}).get(port) == 'parameter:' + str(ident)]
        if affected:
            processes = affected
            process_ids = {p.get('id') for p in affected}
            declarations = [row for row in declarations if row.get('process') in process_ids]
    inputs, states, boundaries, outputs = [], [], [], []
    compiled = gap.get('compiled_process_ports') or {}
    bound_stores = {}
    for row in declarations:
        for name, port in (row.get('ports') or {}).items():
            ref = str(port.get('reference') or '')
            decl = port.get('declaration') or {}
            kind = ref.partition(':')[0]
            if kind in ('store', 'temperature') and decl:
                bound_stores[ref.partition(':')[2]] = decl
            if ref == 'time':
                unit, shape = 's', 'scalar'
            elif kind == 'temperature':
                legacy_thermal = decl.get('quantity') == 'energy' and 'shape' not in decl
                thermal = decl.get('thermal', legacy_thermal)
                unit, shape = ('K', decl.get('shape', 'scalar')) if thermal else (None, None)
            elif kind == 'rate' and decl.get('unit'):
                unit, shape = f"({decl['unit']})/s", decl.get('shape')
            else:
                unit, shape = decl.get('unit'), decl.get('shape')
            typed_port = compiled.get(row['process'], {}).get('inputs', {}).get(name, {})
            item = {'port': name, 'unit': unit, 'shape': shape,
                    'component_extents': decl.get('component_extents'),
                    'spatial_extents': decl.get('spatial_extents'),
                    'declared': bool(decl) or ref == 'time', 'binding_kind': kind or None,
                    'reference_symbols': decl.get('reference_symbols', [])}
            if typed_port:
                item.update({k: typed_port[k] for k in ('unit', 'shape', 'space', 'location',
                             'spatial_extents', 'component_extents') if k in typed_port})
                item['declared'] = True
            inputs.append(item)
            if kind in ('store', 'temperature'):
                states.append({'port': name, 'unit': unit, 'quantity': decl.get('quantity'),
                               'domain': decl.get('physical_domain'),
                               'temperature_domain_K': decl.get('temperature_domain_K'),
                               'initial_value_declared': 'initial_value' in decl})
            if 'boundary' in name.lower():
                boundaries.append({'port': name, 'unit': unit,
                                   'declaration_present': bool(decl),
                                   'value_declared': 'value' in decl})
    for proc in processes:
        # A conserved process contributes coefficient × flow to each store's
        # time derivative. Derive the flow unit only when every contribution
        # is bound to an explicitly typed scalar store and all yield the same
        # declared unit expression; otherwise retain unknown.
        inferred = []
        for contribution in proc.get('contributions', []):
            store = bound_stores.get(contribution.get('store')) or {}
            unit, coefficient_unit = store.get('unit'), contribution.get('unit')
            if not unit or not coefficient_unit or store.get('shape') != 'scalar':
                inferred = []
                break
            inferred.append(f'({unit})/(s*({coefficient_unit}))')
        typed_output = compiled.get(proc['id'], {}).get('output', {})
        output_unit = proc.get('output_unit') or typed_output.get('unit')
        unit_status = 'declared' if output_unit else 'unknown'
        if not output_unit and inferred and len(set(inferred)) == 1:
            output_unit = inferred[0]
            unit_status = 'derived_from_declared_store_rates_and_coefficients'
        row = {'balance_kind': proc.get('balance_kind'),
                        'account_role': proc.get('account_role'),
                        'contributions': [{'coefficient': c.get('coefficient'),
                                           'coefficient_unit': c.get('unit')}
                                          for c in proc.get('contributions', [])],
                        'output_name': proc.get('output_name'),
                        'output_symbol': proc.get('output_symbol'),
                        'output_orientation': proc.get('output_orientation'),
                        'output_unit': output_unit, 'output_unit_status': unit_status}
        if typed_output:
            row['output_type'] = {k: typed_output[k] for k in ('unit', 'shape', 'space', 'location',
                                  'spatial_extents', 'component_extents') if k in typed_output}
            if proc.get('model_card_category') and not row['output_name']:
                row['output_name'] = proc['id']
        outputs.append(row)
    task = gap.get('physical_task') or {}
    return {'schema': 'semantic_problem_contract_v1',
            'required_process': gap.get('process_category'),
            'missing_capability': {'classification': gap.get('classification'),
                                   'code': gap.get('code'), 'reason': gap.get('reason')},
            'inputs': inputs, 'outputs': outputs, 'states': states, 'boundaries': boundaries,
            'declared_physical_task': task, 'solver_contract': gap.get('solver_contract'),
            'declared_conditions': gap.get('declared_conditions', []),
            'known_model_diagnostics': gap.get('selection_diagnostics'),
            'unknowns': [x for x, absent in (
                ('process identification', not processes),
                ('output unit', not outputs or any(o['output_unit'] is None for o in outputs)),
                ('boundary conditions', not boundaries),
                ('applicability conditions beyond candidate declarations', True)) if absent],
            'interpretation': 'Candidate declarations are evidence, not inferred surface conditions or a validated model.'}
