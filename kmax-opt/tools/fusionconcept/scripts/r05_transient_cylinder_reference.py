"""Independent transient radial heat equation reference for an ideal wall.

Cell-centred finite volumes, backward Euler in time; this includes wall heat
storage that the registered quasi-steady models omit. This does not validate
material properties, hardware or an arbitrary initial temperature profile.
"""
import json
from pathlib import Path
import sys
import time
import tomllib

import numpy as np
from scipy.linalg import solve_banded


def calculate(spec, n, dt, duration):
    ri, ro, length, k, alpha = (float(spec[key]) for key in
        ('inner_radius_m','outer_radius_m','axial_length_m','conductivity_W_mK','diffusivity_m2_s'))
    hot, cold, initial = (float(spec[key]) for key in ('inner_temperature_K','outer_temperature_K','initial_temperature_K'))
    rho_c = k / alpha
    faces = np.linspace(ri, ro, n + 1)
    centers = (faces[:-1] + faces[1:]) / 2
    volumes = np.pi * (faces[1:]**2 - faces[:-1]**2) * length
    capacity = rho_c * volumes
    # Conductance is calculated from face area and center separation.
    conductance = 2*np.pi*faces*length*k / ((ro-ri)/n)
    conductance[0] *= 2
    conductance[-1] *= 2
    diagonal = capacity/dt + conductance[:-1] + conductance[1:]
    band = np.zeros((3, n))
    band[1] = diagonal
    band[0, 1:] = -conductance[1:-1]
    band[2, :-1] = -conductance[1:-1]
    mode=spec.get('initial_profile','uniform')
    if mode=='uniform':
        temperature = np.full(n, initial)
    elif mode=='steady_logarithmic':
        temperature = hot+(cold-hot)*np.log(centers/ri)/np.log(ro/ri)
    else:
        raise ValueError('initial_profile must be uniform or steady_logarithmic')
    initial_temperature=temperature.copy()
    incoming = outgoing = 0.
    steps = round(duration/dt)
    assert abs(steps*dt-duration) < 1e-9
    for _ in range(steps):
        rhs = capacity/dt * temperature
        rhs[0] += conductance[0]*hot
        rhs[-1] += conductance[-1]*cold
        temperature = solve_banded((1, 1), band, rhs, check_finite=False)
        qin = conductance[0]*(hot-temperature[0])
        qout = conductance[-1]*(temperature[-1]-cold)
        incoming += dt*qin
        outgoing += dt*qout
    stored = float(np.dot(capacity, temperature-initial_temperature))
    defect = stored-(incoming-outgoing)
    return {'cells': n, 'dt_s': dt, 'duration_s': duration,
            'inner_power_W': float(qin), 'outer_power_W': float(qout),
            'input_J': float(incoming), 'output_J': float(outgoing),
            'wall_storage_change_J': stored, 'balance_defect_J': float(defect),
            'balance_relative': abs(defect)/max(abs(incoming), abs(outgoing), abs(stored), 1e-300),
            'minimum_K': float(temperature.min()), 'maximum_K': float(temperature.max())}


def main():
    if len(sys.argv)!=3:
        raise SystemExit('usage: INPUT_TOML OUTPUT_JSON')
    with open(sys.argv[1],'rb') as f:
        spec=tomllib.load(f)['reference']
    out=Path(sys.argv[2])
    if out.exists():
        raise RuntimeError('output exists')
    required=('inner_radius_m','outer_radius_m','axial_length_m','conductivity_W_mK','diffusivity_m2_s',
              'inner_temperature_K','outer_temperature_K','initial_temperature_K','duration_s')
    if any(not np.isfinite(float(spec[key])) or float(spec[key])<=0 for key in required):
        raise ValueError('positive finite geometry, material, temperatures and duration are required')
    if float(spec['outer_radius_m'])<=float(spec['inner_radius_m']):
        raise ValueError('outer radius must exceed inner radius')
    levels=spec['discretizations']
    if len(levels)<2:
        raise ValueError('at least two numerical levels are required')
    if any(not isinstance(level.get('cells'),int) or level['cells']<2 or
           not np.isfinite(float(level['dt_s'])) or float(level['dt_s'])<=0 for level in levels):
        raise ValueError('each level needs at least two cells and a positive finite timestep')
    if any(b['cells']<=a['cells'] or float(b['dt_s'])>=float(a['dt_s']) for a,b in zip(levels,levels[1:])):
        raise ValueError('reference levels must refine both space and time')
    start=time.monotonic()
    rows=[calculate(spec,int(level['cells']),float(level['dt_s']),float(spec['duration_s'])) for level in levels]
    for row in rows:
        assert row['balance_relative'] < 1e-5
        lower=min(float(spec[k]) for k in ('inner_temperature_K','outer_temperature_K','initial_temperature_K'))
        upper=max(float(spec[k]) for k in ('inner_temperature_K','outer_temperature_K','initial_temperature_K'))
        assert lower <= row['minimum_K'] <= row['maximum_K'] <= upper
    differences={key: abs(rows[-1][key]-rows[-2][key])/max(abs(rows[-1][key]),1e-300)
                 for key in ('inner_power_W','outer_power_W')}
    differences['wall_storage_change_J']=abs(rows[-1]['wall_storage_change_J']-rows[-2]['wall_storage_change_J']) / max(
        abs(rows[-1]['input_J']),abs(rows[-1]['output_J']),abs(rows[-1]['wall_storage_change_J']),1e-300)
    assert max(differences.values()) < 0.01
    report={'status':'transient_reference_computed', 'cases':rows,
            'input':spec,
            'last_refinement_relative_differences':differences,
            'scope':'ideal homogeneous radial wall, prescribed constant surface temperatures and explicitly declared initial profile; not empirical validation',
            'new_information':'wall heat storage and unequal transient inner and outer heat flows',
            'elapsed_s':time.monotonic()-start}
    out.write_text(json.dumps(report,indent=2),encoding='utf8')
    print(json.dumps(report))


if __name__ == '__main__':
    main()
