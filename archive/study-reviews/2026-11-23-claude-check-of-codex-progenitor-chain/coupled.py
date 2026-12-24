"""Rechallenge with donor tissue and receiver integrated together (no ligand interpolation), N-loss arm, all 23 tags. Post hoc."""
import numpy as np, json, glob
from concurrent.futures import ProcessPoolExecutor
from scipy.integrate import solve_ivp
from benchmarks.stage_response import high_both_progenitor as H
from benchmarks.stage_response.progenitor_repair import ligand as LIG
from embryo.noise_formation import cell_terms, ligand_production
p,l=H.params(),LIG(); B='/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/'
def rhs(t,y,g,nd):
    x=y[:-1].reshape(-1,4); F=y[-1]; G,N,R,E=x.T; a=cell_terms(p,G,N,R,E,F)
    dE=g*p['va']*R*F/(F+p['Kd'])*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)
    return np.r_[np.column_stack([a[0]-a[1],a[2]-a[3],a[4]-a[5],dE]).ravel(),ligand_production(l,N[:nd]).mean()-l['kdf']*F]
def lab(y):
    g,n=y[0]/2.202,y[1]/1.856
    return 'N' if n>=.8 and g<=.1 else 'G' if g>=.8 and n<=.1 else 'C' if g>=.25 and n>=.25 else 'O'
def job(f):
    z=np.load(f); j=json.load(open(f.replace('.npz','.json'))); q=np.load(f.replace('restored-state-rechallenge','peer-ligand-replay')); s,h=j['spread'],j['history']
    gains=np.load(f'{B}progenitor-matched-erk-v1/adapted-{s}-{h}-BDF.npz')['gains']; out=[]; err=0
    for op in ('sham','G','N'):
        ids=q[op+'_ids']%16; X0=q[f'remove_all_{op}_receiver'][0]; F0=q[f'remove_all_{op}_ligand'][0]; nd=len(ids)
        st=z['start_BDF']; g=np.r_[gains[ids],np.full(len(st),float(z['gain']))]
        r=solve_ivp(rhs,(0,2600),np.r_[X0.ravel(),st.ravel(),F0],method='LSODA',rtol=1e-11,atol=1e-13,args=(g,nd),max_step=10,t_eval=z['times'])
        err=max(err,abs(r.y[-1]-z['ligand_'+op]).max()); out.append([lab(v) for v in r.y[4*nd:-1,-1].reshape(-1,4)])
    return [(h,int(q['focal'])%16,str(n),''.join(o[i] for o in out),j['calls'][str(n)]['triple']) for i,n in enumerate(z['names'])],err
if __name__=='__main__':
    with ProcessPoolExecutor(6) as ex: R=list(ex.map(job,sorted(glob.glob(B+'progenitor-restored-state-rechallenge-v1/*.npz'))))
    rows=[x for q in R for x in q[0]]; print('coupled agree',sum(a[3]==a[4] for a in rows),'/',len(rows),'max ligand diff',max(q[1] for q in R),[a for a in rows if a[3]!=a[4]])
