"""Check a source's two-point FV orthogonality condition on declared tetrahedra.

This is source applicability evidence, not a general verdict on FV methods.
No spatial error bound or physical correctness is inferred from this check.
"""
import json
import math
import tomllib
from pathlib import Path

import numpy as np


def inspect(gap, content):
    result={'adapter':'tetrahedral_two_point_orthogonality_v1','status':'unidentified','reasons':[]}
    try:
        pages=json.loads(Path(content['pages_path']).read_text(encoding='utf8'))['pages']
        relevant=[p for p in pages if 'orthogonality condition' in p['text'].lower()
                  and ('tpfa' in p['text'].lower() or 'two-point' in p['text'].lower())]
        if not relevant:
            result['reasons'].append('source does not state a recognizable two-point orthogonality condition')
            return result
        result.update(source_url=content['source_url'],source_sha256=content['content_sha256'],
                      source_pages=[p['page_index'] for p in relevant],
                      source_condition='interior center-to-center direction perpendicular to the shared face')
        processes=gap.get('matching_processes') or []
        refs=[]
        for process in processes:
            inputs=process.get('inputs') or {}
            if 'coordinates' in inputs and 'connectivity' in inputs:
                refs.append((inputs['coordinates'],inputs['connectivity']))
        if not refs or len(set(refs))!=1:raise ValueError('one unambiguous mesh binding is required')
        raw=tomllib.loads(Path(gap['candidate']['path']).read_text(encoding='utf8'))
        params={x['id']:x for x in raw.get('semantic',{}).get('parameters',[])}
        def data(ref,unit):
            kind,_,name=ref.partition(':')
            if kind!='parameter' or name not in params:raise ValueError('mesh must be explicitly parameter-bound')
            p=params[name]
            if p.get('unit')!=unit:raise ValueError('mesh unit is absent or unsupported')
            return np.asarray(p['value'],dtype=float)
        coordinates=data(refs[0][0],'m').T;cells=data(refs[0][1],'1').T
        if (coordinates.ndim!=2 or coordinates.shape[1]!=3 or cells.ndim!=2 or cells.shape[1]!=4 or
            not np.isfinite(coordinates).all() or not np.isfinite(cells).all() or not np.equal(cells,np.floor(cells)).all()):
            raise ValueError('reference check requires finite three-dimensional tetrahedral mesh data')
        cells=cells.astype(int)-1
        if np.any(cells<0) or np.any(cells>=len(coordinates)):raise ValueError('mesh connectivity is out of range')
        centers=coordinates[cells].mean(axis=1);faces={}
        for owner,cell in enumerate(cells):
            if len(set(cell.tolist()))!=4:raise ValueError('degenerate tetrahedron connectivity')
            for omitted in range(4):
                key=tuple(sorted(np.delete(cell,omitted).tolist()))
                faces.setdefault(key,[]).append(owner)
        rows=[]
        for face,owners in faces.items():
            if len(owners)>2:raise ValueError('nonmanifold face')
            if len(owners)!=2:continue
            points=coordinates[list(face)];normal=np.cross(points[1]-points[0],points[2]-points[0])
            delta=centers[owners[1]]-centers[owners[0]];den=np.linalg.norm(normal)*np.linalg.norm(delta)
            if not math.isfinite(float(den)) or den<=0:raise ValueError('degenerate center-to-face geometry')
            cosine=min(1.,abs(float(np.dot(delta,normal)))/float(den))
            rows.append({'vertices_1based':[int(x)+1 for x in face],
                         'cells_1based':[int(x)+1 for x in owners],
                         'normal_alignment_cosine':cosine,
                         'relative_tangential_offset':math.sqrt(max(0.,1.-cosine*cosine))})
        if not rows:raise ValueError('no interior tetrahedral faces available for this check')
        tolerance=1e-8
        failed=[row for row in rows if row['relative_tangential_offset']>tolerance]
        result.update(interior_faces=rows,roundoff_tolerance=tolerance,
                      boundary_and_periodic_face_conditions='not checked',
                      status='outside_reference_assumptions' if failed else 'interior_condition_met_boundary_unchecked')
        if failed:result['reasons'].append('at least one interior center-to-center direction is not face-normal')
    except (OSError,ValueError,TypeError,KeyError,IndexError) as exc:
        result.update(status='condition_unknown');result['reasons'].append(str(exc))
    return result
