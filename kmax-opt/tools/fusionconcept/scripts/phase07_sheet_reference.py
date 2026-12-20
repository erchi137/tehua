"""Narrow adaptive finite-core continuous-sheet integrals for Phase 07.
Called by scripts/run.jl. Outputs normalized edge integrals, reciprocal coil/cell
kernels and self energy plus cubature error estimates and subdivision records.
"""
import argparse, json, math, time, tomllib
from pathlib import Path
import numpy as np
from scipy.integrate import cubature

P = argparse.ArgumentParser()
P.add_argument('--input', required=True)
P.add_argument('--output', required=True)
P.add_argument('--tol', type=float, required=True)
P.add_argument('--energy-order', type=int, required=True)
P.add_argument('--max-subdivisions', type=int, default=12000)
P.add_argument('--audit-oracle')
a = P.parse_args()
with open(a.input, 'rb') as f: inp = tomllib.load(f)
X = np.asarray(inp['coordinates'], dtype=float)
edge = np.asarray(inp['edge_vertices'], dtype=int) - 1
centers = np.asarray(inp['cell_centers'], dtype=float)
vol = np.asarray(inp['cell_volumes'], dtype=float)
ids = np.asarray(inp['cross_section_vertex_ids'], dtype=int)-1
axis=int(inp['axis'])-1
L=float(inp['period_m']); core=float(inp['wire_radius_m']); pc=float(inp['plasma_core_m'])
assert X.shape[0] == 3 and len(ids)==3 and axis==2 and abs(L-1.) < 1e-12 and abs(core-.025)<1e-12
v = X[:, ids].T
p0 = v
p1 = np.roll(v,-1,axis=0)
dv = p1-p0
assert np.max(np.abs(dv[:,axis]))<1e-12
edge0=X[:,edge[0]].T
edged=X[:,edge[1]].T-edge0
mu=4e-7*np.pi
kfac=mu/(16*np.pi**2)
theta=np.arange(1,a.energy_order+1)*np.pi/(a.energy_order+1)
u=(1+np.cos(theta))/2
t=u*(1-u)
w=np.pi/(4*(a.energy_order+1))*np.sin(theta)**2

def kval(d, x, ai, aj):
    # d=(n,3), x=(3,), evaluate the exact form used by _em_field_energy_kernel,
    # with the preregistered angular quadrature order.
    r2=np.sum(d*d,axis=1)
    m2=(u*ai*ai+(1-u)*aj*aj)[None,:]+r2[:,None]*t[None,:]
    inv=1/np.sqrt(m2)
    A=2*np.pi*np.sum(w[None,:]*inv,axis=1)
    B=2*np.pi*np.sum((w*t)[None,:]*inv**3,axis=1)
    return kfac*((2*A-B*r2)[:,None]*x[None,:]+(B*np.sum(d*x,axis=1))[:,None]*d)

def edge_fun(q):
    z=q[:,0]*L
    points=edge0[None,:,:]+q[:,1,None,None]*edged[None,:,:]
    potential=np.zeros_like(points)
    for start,delta in zip(p0,dv):
        length=np.linalg.norm(delta); direction=delta/length
        rr=points-start[None,None,:]
        rr[:,:,axis]-=z[:,None]
        proj=rr@direction
        rho=np.sqrt(np.maximum(0.,np.sum(rr*rr,axis=2)-proj**2)+core**2)
        s=np.arcsinh(proj/rho)-np.arcsinh((proj-length)/rho)
        potential+=s[:,:,None]*direction
    density=np.pi*np.sin(2*np.pi*z/L) # q(z)*dz mapped to unit interval
    return density[:,None]*np.einsum('nej,ej->ne',potential,edged)

def mutual_fun(q):
    z=q[:,0]*L; s=q[:,1]
    density=np.pi*np.sin(2*np.pi*z/L)
    out=np.zeros((len(q),len(vol),3))
    for start,delta in zip(p0,dv):
        src=start[None,:]+s[:,None]*delta[None,:]
        src[:,axis]+=z
        for j,c in enumerate(centers.T):
            out[:,j,:]+=kval(c[None,:]-src,delta,pc,core)*vol[j]
    # I0=J0=100, W0=1e-3 J
    return (1e7*density[:,None,None]*out).reshape(len(q),-1)

def self_fun(q):
    # Integrate z,z' analytically using source autocorrelation; normalized t=|z-z'|/L.
    t0=q[:,0]; s=q[:,1]; sp=q[:,2]
    corr=np.pi**2*((1-t0)*np.cos(2*np.pi*t0)+np.sin(2*np.pi*t0)/(2*np.pi))
    total=np.zeros(len(q))
    for x,dx in zip(p0,dv):
        for y,dy in zip(p0,dv):
            d=x[None,:]+s[:,None]*dx-y[None,:]-sp[:,None]*dy
            d[:,axis]-=t0*L
            total+=np.einsum('ni,i->n',kval(d,dy,core,core),dx)
    # q-q autocorrelation * 2 * dt, and 0.5 I0^2/W0.
    return (5e6*corr*total)[:,None]

def run(name,fn,dim):
    start=time.monotonic()
    r=cubature(fn,np.zeros(dim),np.ones(dim),rule='genz-malik',rtol=0.,atol=a.tol,
               max_subdivisions=a.max_subdivisions,workers=1)
    duration=time.monotonic()-start
    print(f'{name}: {r.status}, subdivisions={r.subdivisions}, elapsed_s={duration:.3f}, max_error={np.max(r.error):.6g}',flush=True)
    return r,duration

out=Path(a.output); out.mkdir(parents=True,exist_ok=True)
if a.audit_oracle:
    from scipy.integrate import quad
    with open(a.audit_oracle, 'rb') as f: oracle=tomllib.load(f)
    errors=[]; reciprocity=[]
    for case in oracle['cases']:
        d=np.asarray(case['d'],dtype=float); x=np.asarray(case['x'],dtype=float)
        expected=np.asarray(case['expected'],dtype=float)
        py=kval(d[None,:],x,float(case['ai']),float(case['aj']))[0]
        reverse=kval((-d)[None,:],x,float(case['aj']),float(case['ai']))[0]
        scale=max(np.linalg.norm(expected),1e-20)
        errors.append(float(np.linalg.norm(py-expected)/scale))
        reciprocity.append(float(np.linalg.norm(py-reverse)/scale))
    qfun=lambda z: (np.pi/L)*np.sin(2*np.pi*z/L)
    plus=quad(qfun,0,L/2,epsabs=1e-12)[0]; minus=quad(qfun,L/2,L,epsabs=1e-12)[0]
    ce=[]
    for u0 in [0.,.13,.4,.7,.95]:
        integ=quad(lambda z:qfun(z)*qfun(z+u0*L),0,L*(1-u0),epsabs=1e-12)[0]
        formula=np.pi**2/(2*L)*((1-u0)*np.cos(2*np.pi*u0)+np.sin(2*np.pi*u0)/(2*np.pi))
        ce.append(abs(integ-formula))
    result={'kernel_relative_errors':errors,'reciprocity_relative_errors':reciprocity,
            'first_half_integral':plus,'second_half_integral':minus,'autocorrelation_absolute_errors':ce}
    result['passed']=bool(max(errors+reciprocity)<1e-10 and abs(plus-1)<1e-12 and abs(minus+1)<1e-12 and max(ce)<1e-11)
    (out/'audit.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result,indent=2),flush=True)
    raise SystemExit(0 if result['passed'] else 1)
records={}
for name,fn,dim in [('edge',edge_fun,2),('mutual',mutual_fun,2),('self',self_fun,3)]:
    r,dur=run(name,fn,dim)
    records[name]={'status':r.status,'estimate':np.asarray(r.estimate).ravel().tolist(),
                   'error':np.asarray(r.error).ravel().tolist(),'subdivisions':r.subdivisions,
                   'elapsed_s':dur,'regions':len(r.regions)}
    with open(out/(name+'_regions.json'),'w',encoding='utf-8') as f:
        json.dump([{'a':np.asarray(g.a).tolist(),'b':np.asarray(g.b).tolist(),
                    'estimate':np.asarray(g.estimate).ravel().tolist(),
                    'error':np.asarray(g.error).ravel().tolist()} for g in r.regions],f,
                  allow_nan=False)
    with open(out/(name+'.json'),'w',encoding='utf-8') as f: json.dump(records[name],f,indent=2,allow_nan=False)
    with open(out/(name+'.toml'),'w',encoding='utf-8') as f:
        for key,value in records[name].items(): f.write(key+' = '+json.dumps(value,allow_nan=False)+'\n')
    if r.status!='converged': raise SystemExit('reference '+name+' not converged; partial evidence saved')
print('reference_integrals_complete',flush=True)
