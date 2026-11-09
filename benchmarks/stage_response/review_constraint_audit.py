"""Independent rank/time reconstruction from the prepared early export."""
from pathlib import Path
from collections import defaultdict
import json,hashlib,math
import numpy as np
from scipy.stats import rankdata
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
ROOT=BASE/'constraint-audit-v1'
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    r=read(ROOT/'result.json');reg=read(ROOT/'registration.json')
    assert all(sha(p)==h for p,h in reg['source_hashes'].items())
    by=defaultdict(list)
    for c in read(BASE/'prepared/calibration_cells.json'):
        if c['TE_ICM']=='ICM':by[c['Embryo_ID']].append(c)
    assert len(by)==35
    for row in r['rows']:
        cells=by[row['embryo']]
        for prefix,cols in [('raw',['CH5.Avg','CH4.Avg']),('corrected',['CH5.ebLogCor','CH4.ebLogCor'])]:
            ranked=[rankdata([float(c[k]) for c in cells]) for k in cols]
            value=float(np.corrcoef(ranked)[0,1])
            assert abs(value-row[prefix+'_rho'])<1e-12
        assert row['flag_over_005']==(abs(row['corrected_rho']-row['raw_rho'])>.05)
    old=read(BASE/'joint-marker-v1/result.json')
    for row in r['litters']:
        if row['point']=='ep':
            target=next(x['observed_mean'] for x in old['comparisons'] if x['experiment']==row['experiment'] and x['arm']==row['arm'])
            assert abs(target-row['corrected_mean'])<1e-12
    clock=read(BASE/'transient-feasibility-v1-completion/result.json')['fits'][0]['selected']['parameters'][0]
    for label,tau in [('N',1),('G_baseline',.1),('F',.1),('G_slow',1)]:
        assert math.isclose(r['implied_relaxation'][label]['homogeneous_half_hours'],math.log(2)/(clock/tau),rel_tol=1e-14)
    report=dict(status='passed',result_sha256=sha(ROOT/'result.json'),reviewer_sha256=sha(Path(__file__)),
        pins_verified=len(reg['source_hashes']),embryo_correlations_reconstructed=70,corrected_endpoint_targets_reproduced=8,
        late_outcomes_opened=False)
    with (ROOT/'review.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
