"""Verify full nominal clocks and actual absence of opening in the pilot."""
import hashlib,json
from pathlib import Path
import numpy as np

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-shared-gap-moving-v1')
OLD=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-consistent-metric-matched-clock-v1')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    result=json.loads((ROOT/'result.json').read_text());cases={}
    for n in (16,32):
        original=np.load(OLD/f'control_n{n}_dt16384.npz')['states'][0]
        for den in (8192,16384):
            for enabled in (0,1):
                label=f'load{enabled}_n{n}_dt{den}';p=ROOT/(label+'.npz');z=np.load(p)
                valid=(sha(p)==result['cases'][label]['sha256'] and np.array_equal(z['x'][0],original) and
                    np.array_equal(z['time'],np.arange(den//128+1)/den) and np.all(z['phase']==0) and
                    np.all(z['gap']==0) and np.array_equal(z['reaction'],z['multipliers'][:,2]) and
                    np.min(z['reaction'])>0 and len(z['event_times'])==0)
                cases[label]={'checks_passed':bool(valid),'min_reaction':float(np.min(z['reaction'])),
                    'max_gap':float(np.max(z['gap'])),'clock_frames':len(z['time']),
                    'array_sha256':sha(p),'producer_event_gate':result['cases'][label]['gates']['events'],
                    'producer_budget_gate':result['cases'][label]['gates']['budget']}
    summary={'pass_null_reconstruction':all(c['checks_passed'] for c in cases.values()),'cases':cases,
             'scope':'confirms absence of opening; no open-phase chemistry or event integration exercised',
             'producer_sha256':sha(ROOT/'result.json'),'auditor_sha256':sha(__file__)}
    Path(__file__).with_name('null-trajectory-audit.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
