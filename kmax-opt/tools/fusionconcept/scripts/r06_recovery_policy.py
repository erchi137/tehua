"""Discover typed recovery opportunities and annotate their feedback relevance."""
import tomllib
from pathlib import Path

def eligible_recovery(input_path,feedback):
    with Path(input_path).open('rb') as f:raw=tomllib.load(f)
    sem=raw['semantic'];stores=sem['stores']
    contract = sem.get('physical_task', {}).get('system_energy_contract', {})
    if ('required_contributions' not in contract or
            any(p.get('account_role')=='ideal_recovery' for p in sem.get('conserved_processes', []))):
        return None
    thermal=[x for x in stores if x.get('thermal') is True and x.get('energy_role')=='inventory'
             and x.get('heat_capacity',0)>0 and x.get('initial_value',0)>0]
    electrical=[x for x in stores if x.get('account_class')=='electrical_resource_inventory'
                and x.get('energy_role')=='inventory']
    if len(thermal)<2 or not electrical:return None
    thermal.sort(key=lambda x:-x['initial_value']/x['heat_capacity'])
    hot,cold=thermal[0],thermal[-1]
    if hot['initial_value']/hot['heat_capacity'] <= cold['initial_value']/cold['heat_capacity']:return None
    affected=set();cause_types=[]
    for cause in feedback.get('causes',[]):
        affected.update(cause.get('editable_inventories',{}))
        if cause.get('editable_source'):affected.add(cause['editable_source'])
        if cause.get('kind'):cause_types.append(cause['kind'])
    relevant = hot['id'] in affected and any(x in cause_types for x in (
        'finite_window_net_objective_not_met', 'driver_cost_too_high'))
    params={x['id']:x for x in sem.get('parameters',[])};scales=[]
    for process in sem.get('conserved_processes',[]):
        if process.get('balance_kind')!='external_boundary':continue
        for ref in process.get('inputs',{}).values():
            if not isinstance(ref,str) or not ref.startswith('parameter:'):continue
            p=params.get(ref.split(':',1)[1],{})
            if p.get('unit')=='W' and isinstance(p.get('value'),(int,float)) and p['value']>0:scales.append(p['id'])
    if not scales:return None
    return {'hot_store':hot['id'],'cold_store':cold['id'],'electric_store':sorted(x['id'] for x in electrical)[0],
            'source_power_scale':sorted(set(scales))[0], 'related_feedback':sorted(set(cause_types)),
            'feedback_relevant':relevant}
