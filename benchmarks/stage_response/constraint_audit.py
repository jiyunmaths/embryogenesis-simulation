"""Audit prepared early measurements, with no fitting or late outcomes."""
from pathlib import Path
from datetime import datetime,timezone
from collections import defaultdict
import hashlib,json,math
import numpy as np
from scipy.stats import spearmanr
HERE=Path(__file__).resolve().parent
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
ROOT=BASE/'constraint-audit-v1'

def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,data):
    with p.open('x') as f:json.dump(data,f,indent=2,allow_nan=False);f.write('\n')

def relaxation(clock,tau):
    if clock<=0 or tau<=0:raise ValueError('Positive clock and response time required')
    return dict(efold_hours=tau/clock,homogeneous_half_hours=math.log(2)*tau/clock)

def rho(pair):
    if len(pair)<5 or np.any(np.ptp(pair,axis=0)==0):return None
    return float(spearmanr(pair[:,0],pair[:,1]).statistic)

def run():
    prep=BASE/'prepared';files=[Path(__file__),HERE/'CONSTRAINT_AUDIT.md',HERE.parents[1]/'tests/test_constraint_audit.py',
        prep/'preparation.json',prep/'calibration_cells.json',prep/'calibration_embryos.json',prep/'split.json',
        BASE/'source/README.md',BASE/'transient-feasibility-v1-completion/result.json',
        BASE/'transient-feasibility-v1-completion/registration.json']
    pins={str(p):sha(p) for p in files}
    old=read(BASE/'transient-feasibility-v1-completion/registration.json')
    assert all(sha(p)==h for p,h in old['source_hashes'].items())
    prepared=read(prep/'preparation.json')
    for name in ['calibration_cells.json','calibration_embryos.json','split.json']:assert prepared['artifacts'][name]==sha(prep/name)
    records=[r for r in read(prep/'split.json')['records'] if r['split']=='calibration']
    experiments={r['Experiment'] for r in records};cells=read(prep/'calibration_cells.json')
    assert len(experiments)==4 and all(c['Experiment'] in experiments and c['Regime'] in ['R3','R5'] for c in cells)
    ROOT.mkdir(exist_ok=False);write(ROOT/'registration.json',dict(registered_utc=datetime.now(timezone.utc).isoformat(),source_hashes=pins,late_evaluation_allowed=False))
    grouped=defaultdict(list)
    for c in cells:
        if c['TE_ICM']=='ICM':grouped[c['Embryo_ID']].append(c)
    rows=[]
    for embryo,rr in sorted(grouped.items()):
        raw=np.array([[float(c['CH5.Avg']),float(c['CH4.Avg'])] for c in rr])
        cor=np.array([[float(c['CH5.ebLogCor']),float(c['CH4.ebLogCor'])] for c in rr])
        assert np.all(raw>0) and np.isfinite(cor).all()
        a,b=rho(raw),rho(cor);delta=None if a is None or b is None else b-a
        rows.append(dict(embryo=embryo,experiment=rr[0]['Experiment'],point=rr[0]['Xpoint'],arm=rr[0]['Treatment'],cells=len(rr),
            raw_rho=a,corrected_rho=b,change=delta,flag_over_005=delta is not None and abs(delta)>.05,
            correction_span_N=float(np.ptp(cor[:,0]-np.log(raw[:,0]))),correction_span_G=float(np.ptp(cor[:,1]-np.log(raw[:,1]))),
            fractional_ids=sum(not float(c['Cell_ID']).is_integer() for c in rr)))
    groups=defaultdict(list)
    for row in rows:groups[row['experiment'],row['point'],row['arm']].append(row)
    litter=[]
    for (e,p,a),rr in sorted(groups.items()):
        qualified=all(x['change'] is not None for x in rr)
        litter.append(dict(experiment=e,point=p,arm=a,embryos=len(rr),
            raw_mean=float(np.mean([x['raw_rho'] for x in rr])) if qualified else None,
            corrected_mean=float(np.mean([x['corrected_rho'] for x in rr])) if qualified else None,
            mean_change=float(np.mean([x['change'] for x in rr])) if qualified else None))
    fit=read(BASE/'transient-feasibility-v1-completion/result.json')['fits'][0]
    clock=fit['selected']['parameters'][0]
    endpoint=[x for x in rows if x['point']=='ep'];starts=[x for x in rows if x['point']=='sp']
    result=dict(status='complete',rows=rows,litters=litter,
        counts=dict(start_embryos=len(starts),endpoint_embryos=len(endpoint),start_icm_rows=sum(x['cells'] for x in starts),
            endpoint_icm_rows=sum(x['cells'] for x in endpoint),endpoint_flags=sum(x['flag_over_005'] for x in endpoint),
            start_flags=sum(x['flag_over_005'] for x in starts),fractional_ids=sum(x['fractional_ids'] for x in rows)),
        clock=clock,implied_relaxation=dict(N=relaxation(clock,1.),G_baseline=relaxation(clock,.1),F=relaxation(clock,.1),G_slow=relaxation(clock,1.)),
        measurement_fields=sorted(cells[0]),technical_noise_identified=False,absolute_concentration_map_identified=False,
        late_outcomes_opened=False,new_simulations=0)
    assert all(sha(p)==h for p,h in pins.items());write(ROOT/'result.json',result)
    print(json.dumps({k:v for k,v in result.items() if k not in ['rows','litters','measurement_fields']},indent=2))
    print(json.dumps(litter,indent=2))

if __name__=='__main__':run()
