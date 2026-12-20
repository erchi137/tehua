"""Contract-based discovery of executable, independently implemented references.

Adapters must return explicit missing/outside reasons.  A match does not mean
that a reference run, model validation or physical-device validation passed.
"""
from dataclasses import dataclass
from pathlib import Path
import math
import tomllib

import numpy as np
import semantic_reference_rigid_adapter as rigid_adapter
from semantic_gap_contract import problem_contract

ROOT = Path(__file__).resolve().parent.parent


@dataclass(frozen=True)
class ReferenceCapability:
    key: str
    categories: tuple
    entry: str
    input_contract: dict
    output_contract: dict
    domain: str
    checks: str
    source: str
    assumptions: tuple
    uncertainty: str
    matcher: object
    adapter: object = None
    model_pipeline: object = None


def _rigid_match(raw, solver, *, cellwise_carrier=False):
    missing, outside = [], []
    sem = raw.get('semantic', {})
    task = sem.get('physical_task', {})
    motion = task.get('mesh_motion')
    if not isinstance(motion, dict):
        return ['physical_task.mesh_motion'], outside
    if motion.get('mode') != 'rigid_translation':
        outside.append('mesh motion is not rigid translation')
    if motion.get('time_law') != 'x(t)=x_initial+mesh_velocity*(t-t_initial)':
        outside.append('rigid translation time law is absent or unsupported')
    if not (motion.get('boundary_frame') == 'comoving' or motion.get('boundary_traces') ==
            'declared uniform traces move with the control-volume faces'):
        missing.append('co-moving boundary declaration')
    dt = solver.get('dt_s')
    steps = solver.get('steps', solver.get('requested_steps'))
    initial_time = solver.get('initial_time_s', solver.get('trajectory_initial_time_s'))
    if dt is None or steps is None or initial_time is None:
        missing.append('declared dt, step count and initial time')
    elif (not isinstance(dt, (int, float)) or not math.isfinite(dt) or dt <= 0 or
          not isinstance(steps, int) or isinstance(steps, bool) or steps <= 0 or initial_time != 0):
        outside.append('reference requires positive finite dt, positive integral steps and zero initial time')
    params = {p.get('id'): p for p in sem.get('parameters', [])}
    stores = {p.get('id'): p for p in sem.get('stores', [])}
    categories = {'r02_fv_face_flux_energy': 'J/m^3', 'r02_fv_face_flux_species': '1/m^3'}
    fluxes = [p for p in sem.get('computed_processes', []) if p.get('required_closure_category') in categories]
    if len(fluxes) < 2:
        missing.append('at least two declared thermal/species transport processes')
        return missing, outside
    required = {'coordinates': 'm', 'connectivity': '1', 'velocity': 'm/s', 'mesh_velocity': 'm/s',
                'diffusivity': 'm^2/s', 'boundary_vertices': '1', 'boundary_kinds': '1',
                'periodic_pair_vertices': '1', 'region_ids': '1'}
    base = fluxes[0].get('inputs', {})
    common = ('coordinates', 'connectivity', 'velocity', 'mesh_velocity', 'boundary_vertices',
              'boundary_kinds', 'periodic_pair_vertices', 'region_ids')
    arrays = []
    def declared_shape_matches(obj, value):
        shape = obj.get('shape')
        components = obj.get('component_extents', [])
        spatial = obj.get('spatial_extents', [])
        if not isinstance(components, list) or not isinstance(spatial, list):
            return False
        expected = components if shape in ('tensor', 'vector') else components + spatial
        return bool(expected) and list(value.shape) == expected
    for proc in fluxes:
        inp = proc.get('inputs', {})
        if any(inp.get(k) != base.get(k) for k in common):
            outside.append('transport channels do not share geometry, velocity and face topology')
        if motion.get('mesh_velocity') != inp.get('mesh_velocity') or motion.get('coordinates_at_initial_time') != inp.get('coordinates'):
            outside.append('motion declaration does not refer to process coordinates and mesh velocity')
        units = dict(required, boundary=categories[proc['required_closure_category']])
        shapes = {'coordinates': 'tensor', 'connectivity': 'tensor', 'velocity': 'cells',
                  'mesh_velocity': 'tensor', 'diffusivity': 'cells', 'boundary_vertices': 'tensor',
                  'boundary_kinds': 'vector', 'periodic_pair_vertices': 'tensor', 'region_ids': 'vector',
                  'boundary': 'faces'}
        values = {}
        objects = {}
        for key, unit in units.items():
            ref = inp.get(key)
            if not isinstance(ref, str) or not ref.startswith('parameter:') or ref[10:] not in params:
                missing.append(f'{proc.get("id")}.{key}: declared parameter')
                continue
            obj = params[ref[10:]]
            objects[key] = obj
            if obj.get('unit') != unit:
                outside.append(f'{proc.get("id")}.{key}: unit must be {unit}')
                continue
            if obj.get('shape') != shapes[key]:
                outside.append(f'{proc.get("id")}.{key}: declared shape must be {shapes[key]}')
                continue
            try:
                v = np.asarray(obj['value'], dtype=float)
                if v.size == 0 or not np.isfinite(v).all():
                    raise ValueError('empty or non-finite')
                if not declared_shape_matches(obj, v):
                    outside.append(f'{proc.get("id")}.{key}: value does not match declared extents')
                values[key] = v
            except (KeyError, TypeError, ValueError):
                missing.append(f'{proc.get("id")}.{key}: finite numeric value')
        ref = inp.get('field')
        store = stores.get(ref[6:]) if isinstance(ref, str) and ref.startswith('store:') else None
        if not store or 'initial_value' not in store:
            missing.append(f'{proc.get("id")}.field: declared initial store')
        elif store.get('unit') != categories[proc['required_closure_category']] or store.get('shape') != 'cells':
            outside.append(f'{proc.get("id")}.field: wrong unit or shape')
        else:
            field_space = store.get('space')
            if not isinstance(field_space, str) or not field_space:
                missing.append(f'{proc.get("id")}.field: spatial domain')
            for key in ('velocity', 'diffusivity', 'boundary'):
                obj = objects.get(key)
                if obj is not None and obj.get('space') != field_space:
                    outside.append(f'{proc.get("id")}.{key}: spatial domain differs from field')
            try:
                values['field'] = np.asarray(store['initial_value'], dtype=float)
                if not np.isfinite(values['field']).all():
                    raise ValueError('non-finite initial value')
                if not declared_shape_matches(store, values['field']):
                    outside.append(f'{proc.get("id")}.field: initial values do not match declared extents')
            except (TypeError, ValueError):
                missing.append(f'{proc.get("id")}.field: finite initial values')
        arrays.append(values)
    for v in arrays:
        if len(v) != len(required) + 2:
            continue
        x, c, w, u = (v[k] for k in ('coordinates', 'connectivity', 'mesh_velocity', 'velocity'))
        if x.ndim != 2 or x.shape[0] != 3 or c.ndim != 2 or c.shape[0] != 4:
            outside.append('reference requires three-dimensional tetrahedral coordinates/connectivity')
            continue
        nc, nv = c.shape[1], x.shape[1]
        bv, bk, pair = (v[k] for k in ('boundary_vertices', 'boundary_kinds', 'periodic_pair_vertices'))
        if (w.shape != (3, nv) or u.shape != (3, nc) or v['field'].shape != (nc,) or
            v['diffusivity'].shape != (nc,) or v['region_ids'].shape != (nc,) or
            bv.ndim != 2 or bv.shape[0] != 3 or bk.shape != (bv.shape[1],) or pair.shape != (3, 2) or
            v['boundary'].ndim != 1):
            outside.append('parameter shapes do not match tetrahedral cells, vertices or boundary faces')
            continue
        if any(not np.equal(a, np.floor(a)).all() for a in (c, bv, bk, pair, v['region_ids'])):
            outside.append('mesh indices and boundary codes must be integral')
        if any(np.any(a < 1) or np.any(a > nv) for a in (c, bv, pair)):
            outside.append('mesh vertex indices outside coordinates')
        if not set(bk.tolist()).issubset({1., 2., 3.}) or list(bk).count(3.) != 2:
            outside.append('reference requires known boundary codes and exactly one periodic face pair')
        if not np.any(w) or not np.all(w == w[:, :1]):
            outside.append('mesh translation must be nonzero and uniform')
        if cellwise_carrier and np.all(u == u[:, :1]):
            outside.append('cellwise-carrier reference is selected only when carrier velocity varies by cell')
        if not cellwise_carrier and not np.all(u == u[:, :1]):
            outside.append('carrier velocity must be uniform')
        if np.any(v['diffusivity'] < 0) or not np.all(v['boundary'] == v['boundary'][0]):
            outside.append('diffusivity must be nonnegative and boundary trace uniform')
        if outside:
            continue
        # Preflight the precise finite-volume geometry used by this reference;
        # its own implementation repeats the checks when actually executed.
        xyz, cells = x.T, c.T.astype(int)-1
        faces = {}
        centers = np.mean(xyz[cells], axis=1)
        for i, cell in enumerate(cells):
            a, b, c0, d = xyz[cell]
            if len(set(cell)) != 4 or abs(np.linalg.det(np.stack((b-a,c0-a,d-a),axis=1))) == 0:
                outside.append('degenerate tetrahedron')
                break
            for omit in range(4):
                face = tuple(sorted(np.delete(cell, omit).tolist()))
                faces.setdefault(face, []).append(i)
        if outside:
            continue
        bfaces = [tuple(sorted(col.astype(int)-1)) for col in bv.T]
        if (len(set(bfaces)) != len(bfaces) or any(len(owners) not in (1,2) for owners in faces.values()) or
            set(bfaces) != {f for f,owners in faces.items() if len(owners)==1} or
            len(v['boundary']) != len(faces)):
            outside.append('boundary faces or field size do not match tetrahedral topology')
            continue
        kinds = dict(zip(bfaces, bk.astype(int)))
        fa, fb = [tuple(sorted(col.astype(int)-1)) for col in pair.T]
        if fa == fb or kinds.get(fa) != 3 or kinds.get(fb) != 3:
            outside.append('periodic pair must identify the two periodic boundary faces')
            continue
        def geometry(face, owner):
            points = xyz[list(face)]
            center = points.mean(axis=0)
            area = np.cross(points[1]-points[0], points[2]-points[0])/2
            if np.dot(area, center-centers[owner]) < 0:
                area = -area
            return center, area
        ca, aa = geometry(fa, faces[fa][0]); cb, ab = geometry(fb, faces[fb][0])
        if np.linalg.norm(aa+ab) >= 1e-12 or np.linalg.norm(aa) == 0:
            outside.append('periodic face vectors are not paired')
            continue
        for face, owners in faces.items():
            center, area = geometry(face, owners[0]); norm = np.linalg.norm(area)
            if norm == 0:
                outside.append('degenerate face')
                break
            if len(owners)==2:
                distance = np.dot(centers[owners[1]]-centers[owners[0]], area/norm)
            elif kinds[face]==2:
                distance = np.dot(center-centers[owners[0]], area/norm)
            elif face==fa:
                distance = np.dot(centers[faces[fb][0]]+ca-cb-centers[owners[0]], aa/norm)
            else:
                continue
            if distance <= 0:
                outside.append('face-normal distance must be positive')
                break
    return list(dict.fromkeys(missing)), list(dict.fromkeys(outside))


def _transient_wall_match(raw, solver):
    # The reference requires prescribed surface temperatures and a wall
    # initial profile. A temperature:store binding is a lumped state, not a
    # declaration of either surface condition. No general adapter from the
    # present coupled process contract to this prescribed-boundary problem is
    # implemented, so this reference must remain ineligible.
    return (['explicit prescribed inner and outer surface temperature histories with units not established',
             'explicit wall initial temperature profile and storage ownership not established',
             'validated mapping from those declarations to the transient reference task not implemented'], [])


CAPABILITIES = (ReferenceCapability(
    key='tetrahedral_rigid_advection_diffusion_matrix_exponential_v1',
    categories=('r02_fv_face_flux_energy', 'r02_fv_face_flux_species'),
    entry='scripts/r08_rigid_translation_reference.py',
    input_contract={'field': 'cell scalar J/m^3 or 1/m^3 with declared initial values',
                    'geometry': '3D tetrahedra; m coordinates; integral connectivity and face topology',
                    'velocity': 'm/s; uniform carrier and uniform nonzero mesh translation',
                    'diffusivity': 'cell scalar m^2/s', 'boundary': 'uniform field-unit trace on co-moving faces',
                    'time': 'positive dt and steps; initial time zero'},
    output_contract={'cell_values': 'per-channel cell densities at each declared time',
                     'integrated_outward_flux': 'J or particle count; inventory balance defect'},
    domain='fixed-shape 3D tetrahedra; one periodic face pair; wall/open faces; two or more transport channels',
    checks='independent geometry, rigid geometric conservation, paired faces and per-channel integrated balance',
    source='scripts/r08_rigid_translation_reference.py: independently assembled affine face matrix and scipy.linalg.expm',
    assumptions=('constant diffusivity in time', 'prescribed uniform velocities and co-moving uniform traces',
                 'isolated transport contribution; mechanical drive and pressure work excluded'),
    uncertainty='same spatial mesh; continuum, material, boundary and device errors unknown', matcher=_rigid_match,
    adapter=rigid_adapter),
    ReferenceCapability(
        key='tetrahedral_cellwise_carrier_matrix_exponential_v1',
        categories=('r02_fv_face_flux_energy', 'r02_fv_face_flux_species'),
        entry='scripts/semantic_reference_cellwise_transport.py',
        input_contract={'field': 'cell scalar J/m^3 or 1/m^3 with declared initial values',
                        'geometry': '3D tetrahedra; m coordinates; integral connectivity and face topology',
                        'velocity': 'm/s; cellwise prescribed carrier and uniform nonzero mesh translation',
                        'diffusivity': 'cell scalar m^2/s', 'boundary': 'uniform field-unit trace on co-moving faces',
                        'time': 'positive dt and steps; initial time zero'},
        output_contract={'cell_values': 'per-channel cell densities at each declared time',
                         'face_operator': 'affine face flux operator by vertices and owner',
                         'integrated_outward_flux': 'J or particle count; inventory balance defect'},
        domain='fixed-shape 3D tetrahedra; one periodic face pair; wall/open faces; time-independent cellwise carrier',
        checks='independent face matrix and geometry, rigid geometric conservation, paired faces and per-channel balance',
        source='scripts/semantic_reference_cellwise_transport.py: independent finite-volume matrix and scipy.linalg.expm',
        assumptions=('time-independent diffusivity and cellwise velocities', 'co-moving uniform traces',
                     'carrier continuity, pressure work and mechanical drive excluded'),
        uncertainty='same spatial mesh; continuum, prescribed-flow, material and device errors unknown',
        matcher=lambda raw, solver: _rigid_match(raw, solver, cellwise_carrier=True), adapter=rigid_adapter,
        model_pipeline={'revision':'production_holdout_v4','stage':'scripts/semantic_model_stage.py',
                        'validate':'scripts/semantic_model_validate.py','publish':'scripts/semantic_model_publish.py'}),
    ReferenceCapability(
        key='ideal_transient_cylindrical_wall_fv_v1', categories=('cylindrical_wall_heat_transfer',),
        entry='scripts/r05_transient_cylinder_reference.py',
        input_contract={'geometry': 'inner and outer radius and length in m',
                        'material': 'conductivity W/(m K), diffusivity m^2/s',
                        'boundary': 'explicit constant inner and outer surface temperatures in K',
                        'initial': 'explicit uniform or steady logarithmic wall profile in K',
                        'time': 'duration and two refining time/space discretizations'},
        output_contract={'boundary_flows': 'inner and outer power W and integrated energy J',
                         'storage': 'wall energy change and balance defect J'},
        domain='ideal homogeneous cylindrical wall with prescribed constant surface temperatures',
        checks='wall energy balance, maximum principle and successive space/time refinement',
        source='scripts/r05_transient_cylinder_reference.py: radial finite volume and backward Euler',
        assumptions=('constant material coefficients', 'prescribed surface temperatures',
                     'explicit initial wall thermal inventory'),
        uncertainty='material, surface coupling and physical error unknown; refinement difference is not an error bound',
        matcher=_transient_wall_match))


def discover(gap):
    """Return all relevant capabilities and select only a uniquely applicable one."""
    path = Path(gap['candidate']['path'])
    import hashlib
    content = path.read_bytes()
    if hashlib.sha256(content).hexdigest() != gap['candidate']['sha256']:
        raise ValueError('candidate changed since gap was recorded')
    raw = tomllib.loads(content.decode('utf8'))
    contract = problem_contract(gap)
    category = contract['required_process']
    options = []
    semantic = raw.get('semantic', {})
    processes = semantic.get('computed_processes', []) + semantic.get('conserved_processes', [])
    if not any(p.get('required_closure_category') == category for p in processes):
        return {'status': 'gap_process_unidentified', 'selected': None, 'category': category, 'problem_contract': contract,
                'capabilities': [], 'note': 'diagnostic category is not present in the recorded candidate'}
    for cap in CAPABILITIES:
        if category not in cap.categories:
            continue
        missing, outside = cap.matcher(raw, gap.get('solver_contract') or {})
        if cap.adapter is None:
            missing.append('executable task adapter not implemented')
        options.append({'key': cap.key, 'entry': cap.entry, 'input_contract': cap.input_contract,
                        'output_contract': cap.output_contract, 'domain': cap.domain,
                        'checks': cap.checks, 'source': cap.source, 'assumptions': list(cap.assumptions),
                        'uncertainty': cap.uncertainty, 'missing': missing, 'outside_domain': outside,
                        'model_pipeline': cap.model_pipeline,
                        'status': 'applicable' if not missing and not outside else 'not_applicable'})
    applicable = [x for x in options if x['status'] == 'applicable']
    operation = (gap.get('lineage') or {}).get('operation') or {}
    task = semantic.get('physical_task', {})
    if (not applicable and category == 'cylindrical_wall_heat_transfer' and
            operation.get('rule') in ('insert_typed_thermal_transfer', 'replace_optional_thermal_transfer') and
            all(str(operation.get(key, '')) for key in ('from', 'to')) and
            not task.get('reference_documents')):
        # Rebinding a lumped thermal inventory neither supplies the new wall
        # surface history nor carries over the old interface assumptions.
        # An explicit radial wall declaration can be reviewed on its own terms.
        matching = gap.get('matching_processes', [])
        bound = [p for p in matching if all(
            p.get('inputs', {}).get('temperature_' + key) == 'temperature:' + operation[key]
            for key in ('from', 'to'))]
        expansions = {x.get('process_id') for x in semantic.get('radial_wall_expansions', [])}
        if bound and len(bound) == len(matching) and all(p['id'] not in expansions for p in bound):
            return {'status': 'insufficient_physical_inputs', 'selected': None, 'category': category,
                    'problem_contract': contract, 'capabilities': options,
                    'blocked_processes': [p['id'] for p in bound],
                    'retry_requires': [
                        'For each new surface, a declared inner or outer temperature history or a wall-side coupling law '
                        'with its independent boundary inputs.',
                        'An explicit initial wall temperature profile and ownership of wall thermal storage for a transient reference.',
                        'A reference adapter mapped to those declarations and its executable validity conditions.',
                    ],
                    'note': 'Rebound thermal inventories do not establish inner and outer wall surface conditions, '
                            'a wall initial temperature profile, or an interface coupling law for the new link.'}
    status = ('no_known_reference' if not options else 'related_but_not_applicable' if not applicable else
              'applicable' if len(applicable) == 1 else 'ambiguous_applicable_references')
    return {'status': status, 'selected': applicable[0]['key'] if len(applicable) == 1 else None,
            'category': category, 'problem_contract': contract, 'capabilities': options,
            'note': 'selection is a contract preflight; execution and numerical checks remain necessary'}
