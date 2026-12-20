"""Check declared thermal variation time against actual saved reservoir rates.

The test covers scalar wall-transfer processes with directly bound thermal
inventories. It does not establish decay of an unknown wall initial transient.
"""
import json, math, sys, tomllib
from pathlib import Path

def assess(raw,result):
    raw=raw['semantic']
    stores={x['id']:x for x in raw['stores']}; params={x['id']:x['value'] for x in raw['parameters']}
    samples=[{'y':result['solver']['trajectory_initial_state'],'ydot':result['solver']['trajectory_initial_rate']}]+result['implicit_trajectory']
    rows=[]
    for p in raw['conserved_processes']:
        if p.get('required_closure_category')!='cylindrical_wall_heat_transfer': continue
        inp=p['inputs']; refs=[inp.get('temperature_from',''),inp.get('temperature_to','')]
        if not all(x.startswith('temperature:') for x in refs):raise RuntimeError('wall temperature binding unavailable')
        ids=[x.split(':',1)[1] for x in refs]
        blocks=[result['states']['semantic_state_'+x] for x in ids]
        capacities=[stores[x]['heat_capacity'] for x in ids]
        declared=float(params[inp['variation_time'].split(':',1)[1]])
        measured=[]
        for sample in samples:
            t=[sample['y'][b['indices'][0]-1]/c for b,c in zip(blocks,capacities)]
            rate=[sample['ydot'][b['rate_indices'][0]-1]/c for b,c in zip(blocks,capacities)]
            delta=abs(t[0]-t[1]);dr=abs(rate[0]-rate[1])
            if delta<=1e-12:raise RuntimeError('zero temperature contrast makes the relative variation time undefined')
            times=[abs(ti/ri) for ti,ri in zip(t,rate) if ri!=0]
            if dr!=0:times.append(delta/dr)
            measured.append(min(times,default=math.inf))
        minimum=min(measured)
        rows.append({'process':p['id'],'stores':ids,'declared_variation_time_s':declared,
                     'minimum_sampled_variation_time_s':minimum if math.isfinite(minimum) else 'unbounded_at_samples','status':'met' if minimum>=declared else 'not_met'})
    return {'status':('met' if all(x['status']=='met' for x in rows) else 'not_met') if rows else 'not_applicable','processes':rows,
            'scope':'instantaneous reservoir temperature and temperature-difference timescales at saved samples; initial wall transient remains unverified'}

def main():
    if len(sys.argv)!=4:
        raise SystemExit('usage: INPUT RESULT OUTPUT')
    input_path,result_path,out=map(Path,sys.argv[1:])
    if out.exists(): raise RuntimeError('output exists')
    data=tomllib.loads(result_path.read_text(encoding='utf8'))
    if Path(data.get('run',{}).get('config_path','')).resolve()!=input_path.resolve():
        raise RuntimeError('saved result belongs to a different input')
    report=assess(tomllib.loads(input_path.read_text(encoding='utf8')),data)
    report.update(input=str(input_path),result=str(result_path))
    out.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf8')
    print(json.dumps(report))
    if report['status']=='not_met':raise RuntimeError('declared variation-time assumption fails on the saved trajectory')

if __name__=='__main__':main()
