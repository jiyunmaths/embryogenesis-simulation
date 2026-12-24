"""My own LSODA integration of rechallenge (2 studies) and maturation from saved start states, gain and donor ligand. Post hoc."""
import numpy as np, json, glob, collections
from concurrent.futures import ProcessPoolExecutor
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from benchmarks.stage_response import high_both_progenitor as H
from embryo.noise_formation import cell_terms
p=H.params(); B='/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/'
def rhs(t,y,g,Lt,L,off):
    G,N,R,E=y; a=cell_terms(p,G,N,R,E,0.); F=float(L(t)); gg=0. if t<off else g
    return [a[0]-a[1],a[2]-a[3],a[4]-a[5],gg*p['va']*R*F/(F+p['Kd'])*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)]
def lab(y):
    g,n=y[0]/2.202,y[1]/1.856
    return 'N' if n>=.8 and g<=.1 else 'G' if g>=.8 and n<=.1 else 'C' if g>=.25 and n>=.25 else 'O'
def go(y,g,t,L,off=-1.):
    L=CubicSpline(t,L)
    for lo,hi in ((t[0],min(max(off,t[0]),t[-1])),(max(off,t[0]),t[-1])):
        if hi>lo: y=solve_ivp(rhs,(lo,hi),y,method='LSODA',rtol=1e-9,atol=1e-11,args=(g,t,L,off),max_step=5.).y[:,-1]
    return lab(y)
def job(f):
    z=np.load(f); j=json.load(open(f.replace('.npz','.json'))); g=float(z['gain']); out=[]
    if 'rechallenge' in f:
        st=z['starts'] if 'starts' in z else z['start_BDF']
        for i,nm in enumerate(z['names']):
            got=''.join(go(st[i],g,z['times'],z['ligand_'+o]) for o in ('sham','G','N')); out.append((str(nm),got,j['calls'][str(nm)]['triple']))
    else:
        for c in j['cases']:
            i=c['archive_index']; t=z[f't{i}']; out.append((f"{c['stage']}-{c['duration']}-{c['clock']}",go(z[f'x{i}'][0],g,t,z[f'f{i}'],t[0]+c['duration']),c['endpoint']))
    return out
if __name__=='__main__':
    with ProcessPoolExecutor(5) as ex:
        for s in ('double-positive-rechallenge','restored-state-rechallenge'):
            R=[r for q in ex.map(job,sorted(glob.glob(B+f'progenitor-{s}-v1/*.npz'))) for r in q]
            print(s,'agree',sum(a==b for _,a,b in R),'/',len(R)); c=collections.Counter((n,b) for n,a,b in R); print('  ',dict(c)); print('  mism',[r for r in R if r[1]!=r[2]][:5])
