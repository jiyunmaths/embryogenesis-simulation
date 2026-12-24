"""Independent high-precision local energy verification; additive audit only."""
import hashlib
import json
import sys
import time
from datetime import datetime, timezone
from itertools import combinations
from pathlib import Path
import numpy as np
import mpmath

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
sys.path.insert(0,str(REPO))
from embryo import moving_junction as junction
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/junction-ternary-20261108')


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def read(path):return json.loads(Path(path).read_text())
def write(path,data):Path(path).write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
def verify(pins):
    for path,digest in pins.items():
        if sha(path)!=digest:raise ValueError('Pinned file changed: '+path)


def local_energy(u, index, sigma, dx, delta, strength):
    """Return private MP context and function of one positive insertion amplitude."""
    if u.ndim!=3 or len(u)!=4 or u[3,index[0],index[1]]!=0:
        raise ValueError('Unseeded center in a four-phase 2D field required')
    mp=mpmath.mp.clone();mp.dps=70
    cast=lambda value:mp.mpf(float(value))
    center=[cast(value) for value in u[:,index[0],index[1]]]
    neighbors=[]
    for axis in range(2):
        for offset in [-1,1]:
            adjacent=list(index);adjacent[axis]+=offset
            if 0<=adjacent[axis]<u.shape[axis+1]:
                neighbors.append([cast(value) for value in u[:,adjacent[0],adjacent[1]]])
    s=[[cast(value) for value in row] for row in sigma]
    spacing=cast(dx);width=cast(delta);alpha=cast(strength)
    mean=sum(s[i][j] for i,j in combinations(range(4),2))/6
    def coefficient(v):
        den=sum((v[i]*v[j])**2 for i,j in combinations(range(4),2))
        return sum(s[i][j]*(v[i]*v[j])**2 for i,j in combinations(range(4),2))/den if den else mean
    def energy(eta):
        v=[(1-eta)*a for a in center[:3]]+[eta]
        sum2=sum(a*a for a in v)
        potential=mp.mpf(1)/12+sum2**2/4-sum(a**3 for a in v)/3
        total=3/width*coefficient(v)*potential
        total+=3*alpha*mean/width*sum(v[i]*v[j]*v[k] for i,j,k in combinations(range(4),3))
        for adjacent in neighbors:
            midpoint=[(a+b)/2 for a,b in zip(v,adjacent)]
            total+=mp.mpf('1.5')*width*coefficient(midpoint)*sum((a-b)**2 for a,b in zip(v,adjacent))/spacing**2
        return total*spacing**2
    return mp,energy


def analyze():
    source=read(ROOT/'protocol.json')['source']
    report=read(ROOT/'report.json')
    selected=report['moving_registration_candidate']
    if selected!=1:raise ValueError('This audit is registered for the selected alpha=1 case')
    cases=next(row for row in report['reports'] if row['strength']==selected)['local']
    rows=[]
    for case in cases:
        job=case['job'];index=tuple(case['index'])
        with np.load(Path(source)/'cases'/job['key']/'fields.npz',allow_pickle=False) as fields:
            u=fields[f'p{round(case["time"]/.25):04d}']
        mp,energy=local_energy(u,index,junction.tensions(),job['dx'],.03,selected)
        expected=mp.mpf(case['probe']['slope']);e0=energy(mp.mpf(0));previous=None;probes=[]
        derivative=mp.diff(energy,mp.mpf(0))
        derivative_error=abs(derivative-expected)/abs(expected)
        for exponent in range(5,12):
            eta=mp.mpf(10)**(-exponent);e1=energy(eta);e2=energy(2*eta)
            numeric=(-3*e0+4*e1-e2)/(2*eta)
            relative=abs(numeric-expected)/abs(expected)
            change=None if previous is None else abs(numeric-previous)/abs(expected)
            probes.append(dict(amplitude=float(eta),energy_change=float(e1-e0),
                               derivative=float(numeric),relative_error=float(relative),
                               consecutive_relative_change=None if change is None else float(change)))
            previous=numeric
        passed=(all(p['derivative']>0 and p['energy_change']>0 and p['relative_error']<=1e-4 for p in probes[-2:])
                and probes[-1]['consecutive_relative_change']<=1e-4 and derivative_error<=1e-8)
        rows.append(dict(job=job,time=case['time'],index=case['index'],expected_slope=float(expected),
                         mp_derivative=float(derivative),mp_derivative_relative_error=float(derivative_error),
                         probes=probes,passed=bool(passed)))
    return dict(complete=True,selected_strength=selected,cases=rows,
                all_passed=bool(len(rows)==12 and all(row['passed'] for row in rows)),
                main_report_unchanged=True,new_developmental_histories=0)


def run():
    pins=read(ROOT/'protocol.json')['pins'].copy();verify(pins)
    for name,digest in read(ROOT/'artifacts.json').items():
        if sha(ROOT/name)!=digest:raise ValueError('Main artifact changed')
    for p in [ROOT/'protocol.json',ROOT/'report.json',ROOT/'artifacts.json',ROOT/'status.json',
              Path(__file__).resolve(),REPO/'docs/junction_ternary_precision.md',
              REPO/'tests/test_junction_ternary_precision.py']:
        pins[str(p)]=sha(p)
    output=ROOT/'local-precision';output.mkdir(exist_ok=False)
    write(output/'protocol.json',dict(pins=pins,created_utc=datetime.now(timezone.utc).isoformat(),digits=70,exponents=list(range(5,12))))
    start=time.monotonic();report=analyze();verify(pins)
    write(output/'report.json',report)
    write(output/'artifacts.json',{name:sha(output/name) for name in ['protocol.json','report.json']})
    write(output/'status.json',dict(state='complete',all_passed=report['all_passed'],seconds=time.monotonic()-start,updated_utc=datetime.now(timezone.utc).isoformat()))
    print(json.dumps(read(output/'status.json'),indent=2))


if __name__=='__main__':run()
