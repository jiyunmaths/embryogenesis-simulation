"""Shared loaders for the feedback-interaction checks.

Exploratory and post hoc; not a registered analysis. Reads saved data only.
"""
import json,functools
from pathlib import Path
import numpy as np
S=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies')
def roots(h):
    if h==1203:
        on=S/'whole-generation-formation-h1203-memory-recovery'
        base=Path(json.load(open(on/'protocol.json'))['baseline'])
        off=S/'whole-generation-feedback-h1203-optimized-resume'
        return {'on_no_division':base,'on_division':on/'division','off_no_division':off/'no_division','off_division':off/'division'}
    on=S/'whole-generation-formation-h1202'
    off=S/'whole-generation-feedback-h1202'
    base=Path(json.load(open(on/'protocol.json'))['baseline'])
    return {'on_no_division':base,'on_division':on/'division','off_no_division':off/'no_division','off_division':off/'division'}
@functools.lru_cache(maxsize=None)
def hist(h,arm,clock='fine'):
    br='division' if arm.endswith('_division') and not arm.endswith('no_division') else 'no_division'
    p=roots(h)[arm]/f'h{h}_{br}_{clock}'/'history.json'
    return json.load(open(p))
def entry_row(h,clock='fine'):
    # common entry = first record of a no-division history at t=16.2
    H=hist(h,'on_no_division',clock)
    return min(H,key=lambda r:abs(r['time']-16.2))
ARMS=['on_no_division','on_division','off_no_division','off_division']
def fam(row,entry):
    fams=sorted(entry['addresses'])
    T=np.zeros((len(row['addresses']),32))
    for i,a in enumerate(row['addresses']):
        T[i,fams.index(a[:5])]=1
    vol=np.array(row['volumes']);n=np.array(row['paths']['2']['concentrations'])[0,0]
    fn=(T.T@(vol*n))/(T.T@vol)
    g=T.T@np.array(row['conductance'])@T; np.fill_diagonal(g,0)
    par=np.array([entry['parents'][entry['addresses'].index(a)] for a in fams])
    mask=par[:,None]!=par[None,:]
    return dict(fams=fams,N=fn,g=g,mask=mask,T=T,n=n,vol=vol)
def moran(g,x):
    z=np.log(x)-np.log(x).mean(); return len(z)*(z@g@z)/(g.sum()*(z@z))
def J(v): return (v['on_division']-v['on_no_division'])-(v['off_division']-v['off_no_division'])
