"""Executable adapter for the independent tetrahedral rigid-motion reference."""
import math
import sys
import tomllib
from pathlib import Path
import numpy as np
from scipy.linalg import expm


def command(capability, root, gap, output):
    solver = gap['solver_contract']
    return [sys.executable, str(root / capability.entry), gap['candidate']['path'], str(output),
            '--dt', str(solver['dt_s']), '--steps', str(solver.get('steps', solver.get('requested_steps')))]


def _finite(value):
    if isinstance(value, dict):
        return all(_finite(x) for x in value.values())
    if isinstance(value, list):
        return all(_finite(x) for x in value)
    return not isinstance(value, float) or math.isfinite(value)


def validate(gap, report):
    source = Path(gap['candidate']['path'])
    solver = gap['solver_contract']
    channels = report['channels']
    with source.open('rb') as f:
        candidate = tomllib.load(f)
    expected = {(p['id'], p['inputs']['field'].split(':', 1)[1])
                for p in candidate['semantic']['computed_processes']
                if p.get('required_closure_category') in
                ('r02_fv_face_flux_energy', 'r02_fv_face_flux_species')}
    steps, dt = solver.get('steps', solver.get('requested_steps')), solver['dt_s']
    if (report.get('status') != 'computed' or Path(report['input']).resolve() != source.resolve() or
        report.get('geometric_conservation') != 'verified rigid translation and zero per-cell swept volume rate' or
        len(channels) != len(expected) or {(x['process'], x['field']) for x in channels} != expected or not _finite(report)):
        raise ValueError('reference report, input or geometric checks are incomplete')
    for channel in channels:
        if (len(channel['times_s']) != steps+1 or len(channel['cell_values']) != steps+1 or
            any(abs(t-i*dt) > 1e-12*max(abs(t), abs(i*dt), abs(dt)) for i,t in enumerate(channel['times_s']))):
            raise ValueError('reference time series differs from requested window')
        scale = max(abs(channel['initial_inventory']), abs(channel['final_inventory']),
                    abs(channel['integrated_outward_flux']), 1.)
        reconstructed = (channel['final_inventory'] - channel['initial_inventory'] +
                         channel['integrated_outward_flux'])
        if (abs(channel['balance_defect']) > 1e-11*scale or abs(reconstructed) > 1e-11*scale or
            abs(reconstructed-channel['balance_defect']) > 1e-11*scale):
            raise ValueError('channel inventory conservation check failed')
        if 'fluid_velocity_by_cell_m_s' in report:
            op = channel['face_operator']
            matrix = np.asarray(op['matrix'], dtype=float);offset = np.asarray(op['offset'], dtype=float)
            volumes = np.asarray(report['cell_volumes_m3'], dtype=float)
            owners = np.asarray(op['owner_1based'], dtype=int)-1
            neighbors = np.asarray(op['neighbor_1based'], dtype=int)-1
            vertices = [tuple(row) for row in op['vertices_1based']]
            nc = len(volumes); nf = len(vertices)
            if (matrix.shape != (nf,nc) or offset.shape != (nf,) or len(owners)!=nf or len(neighbors)!=nf or
                len(set(vertices))!=nf or np.any(volumes<=0) or np.any(owners<0) or np.any(owners>=nc) or
                np.any(neighbors < -1) or np.any(neighbors >= nc)):
                raise ValueError('invalid face-operator dimensions or ownership')
            adv=np.asarray(op['advective_matrix'],dtype=float);diff=np.asarray(op['diffusive_matrix'],dtype=float)
            adv_gain=np.asarray(op['advective_boundary_gain'],dtype=float)
            diff_gain=np.asarray(op['diffusive_boundary_gain'],dtype=float)
            if (adv.shape!=matrix.shape or diff.shape!=matrix.shape or adv_gain.shape!=(nf,) or diff_gain.shape!=(nf,) or
                not np.allclose(adv+diff,matrix,rtol=1e-12,atol=1e-14) or
                not np.allclose((adv_gain+diff_gain)*channel['boundary_value'],offset,rtol=1e-12,atol=1e-14)):
                raise ValueError('advective/diffusive face components do not reconstruct total flux')
            process = next(p for p in candidate['semantic']['computed_processes'] if p['id']==channel['process'])
            params = {p['id']:p for p in candidate['semantic']['parameters']}
            cells = np.asarray(params[process['inputs']['connectivity'].split(':',1)[1]]['value'],dtype=int).T
            xyz = np.asarray(params[process['inputs']['coordinates'].split(':',1)[1]]['value'],dtype=float).T
            expected_faces={}
            for i,cell in enumerate(cells):
                a,b,c,d=xyz[cell-1]
                volume=abs(np.linalg.det(np.stack((b-a,c-a,d-a),axis=1)))/6
                if not np.isclose(volume,volumes[i],rtol=1e-12,atol=0):
                    raise ValueError('face operator has inconsistent cell volumes')
                for omit in range(4):
                    key=tuple(sorted(np.delete(cell,omit).tolist()))
                    expected_faces.setdefault(key,[]).append(i)
            if len(expected_faces)!=nf:
                raise ValueError('face operator does not cover the declared mesh')
            for i,face in enumerate(vertices):
                actual=expected_faces.get(tuple(sorted(face)),[])
                if not actual or actual[0]!=owners[i] or (actual[1] if len(actual)==2 else -1)!=neighbors[i]:
                    raise ValueError('face operator topology does not match candidate')
            incidence=np.zeros((nc,nf))
            for i in range(nf):
                incidence[owners[i],i]=1
                if neighbors[i]>=0:incidence[neighbors[i],i]=-1
            A=-(incidence@matrix)/volumes[:,None];b=-(incidence@offset)/volumes
            M=np.zeros((nc+1,nc+1));M[:nc,:nc]=A;M[:nc,nc]=b
            stores={p['id']:p for p in candidate['semantic']['stores']}
            q0=np.asarray(stores[channel['field']]['initial_value'],dtype=float)
            for t,q in zip(channel['times_s'],channel['cell_values']):
                predicted=(expm(M*t)@np.r_[q0,1.])[:nc]
                if not np.allclose(predicted,q,rtol=1e-11,atol=1e-13*max(float(np.max(np.abs(q0))),1e-300)):
                    raise ValueError('face operator does not reproduce reference trajectory')
    checks={'geometric_conservation': 'passed', 'finite_values': 'passed',
            'time_window': 'passed', 'channel_inventory_balance': 'passed'}
    if 'fluid_velocity_by_cell_m_s' in report:
        checks['face_operator_trajectory_and_topology']='passed'
    return checks
