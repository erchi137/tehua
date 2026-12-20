"""Independent references selected by the physical input/output contract."""
import math
import json
from pathlib import Path

import toml
from scipy.constants import Boltzmann, Planck, speed_of_light
from scipy.integrate import quad

from semantic_reference_textbook import digest


def radiative_exchange(values):
    """Integrate separate hemispherical Planck spectra over frequency."""
    def exitance(temperature):
        scale = Boltzmann * temperature / Planck
        def spectral(frequency):
            return (2 * math.pi * Planck * frequency**3 / speed_of_light**2
                    / math.expm1(frequency / scale))
        result, _ = quad(lambda x: spectral(x * scale) * scale, 0, 64,
                         epsabs=1e-12, epsrel=1e-11)
        return result
    return (exitance(values['surroundings_temperature']) - exitance(values['body_temperature'])) * (
        values['surface_area'] * values['emissivity'])


def initial_inputs(gap):
    rows = gap['port_declarations']
    if len(rows) != 1:
        raise ValueError('independent samples require one unambiguous process')
    values = {}
    for name, item in rows[0]['ports'].items():
        declaration = item['declaration']
        kind = item['reference'].partition(':')[0]
        if kind == 'temperature' and declaration.get('heat_capacity_unit', 'J/K') == 'J/K' and declaration['unit'] == 'J':
            values[name] = declaration['initial_value'] / declaration['heat_capacity']
        elif kind == 'parameter':
            values[name] = declaration['value']
        else:
            raise ValueError(f'independent reference cannot recover initial value of {name}')
    if not all(isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) for v in values.values()):
        raise ValueError('reference sample inputs must be finite scalars')
    return values


def independent_samples(gap, contract, mapping, directory):
    ports = {x['port']:x['unit'] for x in contract['inputs']}
    # Independent algorithms are capabilities keyed by a physical problem,
    # without access to the generated AST, its coefficients or its equation.
    if (len(contract['outputs']) != 1 or contract['outputs'][0]['output_orientation'] != 'net_gain_of_body'
            or ports != {'body_temperature':'K', 'surroundings_temperature':'K', 'surface_area':'m^2','emissivity':'1'}
            or 'uniform_temperature_enclosure' not in mapping['source_model_contract']['required_conditions']):
        raise ValueError('no independent reference covers this physical problem')
    base = initial_inputs(gap)
    if not all(base[x] > 0 for x in ('body_temperature','surroundings_temperature','surface_area')) or not 0 <= base['emissivity'] <= 1:
        raise ValueError('initial input lies outside the independent reference domain')
    positive = dict(base, body_temperature=base['surroundings_temperature'],
                    surroundings_temperature=base['body_temperature'], surface_area=1.5*base['surface_area'],
                    emissivity=0.5)
    equal = dict(base, body_temperature=base['surroundings_temperature'])
    altered = dict(base, body_temperature=1.1*base['body_temperature'], emissivity=1.)
    def inputs(values):
        return {name:{'unit':unit,'value':values[name]} for name,unit in ports.items()}
    samples = [{'label':label,'inputs':inputs(values),
                'expected':{'unit':'W','value':radiative_exchange(values)}}
               for label,values in (('candidate_initial',base),('exchange_reversal',positive),
                                     ('thermal_equilibrium',equal),('varied_temperature_and_emissivity',altered))]
    path = Path(directory) / 'spectral_holdout.toml'
    path.parent.mkdir(parents=True, exist_ok=True)
    kernel = Path(__file__).resolve()
    artifact = path.with_name('spectral_calculation.json')
    with artifact.open('x', encoding='utf8') as stream:
        json.dump({'kernel':str(kernel),'kernel_sha256':digest(kernel),
                   'frequency_integration_limit_kT_over_h':64,'samples':samples},
                  stream,indent=2,allow_nan=False)
    payload = {'schema':'independent_expression_samples_v1',
               'source':'https://www.trmc.osd.mil/wiki/download/attachments/113019989/809-10%20Standards%20and%20Procedures%20for%20Application%20of%20Radiometric%20Sensors.pdf',
               'method':'Planck spectral exitance, RCC 809-10 appendix B; independently integrate each hemisphere over frequency with SI constants.',
               'source_artifact':str(artifact.resolve()),'source_artifact_sha256':digest(artifact),
               'relative_tolerance':1e-4, 'absolute_tolerance':1e-10,'absolute_tolerance_unit':'W',
               'samples':samples, 'outside_domain':{'inputs':inputs(dict(base,emissivity=1.01))}}
    with path.open('x', encoding='utf8') as stream:
        toml.dump(payload, stream)
    return {'samples_path':str(path.resolve()),'samples_sha256':digest(path),'method':payload['method']}

