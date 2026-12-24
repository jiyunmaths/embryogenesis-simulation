"""Run the pinned independent auditor once per completed producer case."""
import json
import time
from pathlib import Path
import independent_audit as audit

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-gap-midpoint-v1')
HERE=Path(__file__).resolve().parent
initial= audit.sha(audit.__file__)
start=time.monotonic();done=set()
while time.monotonic()-start < 900:
    if audit.sha(audit.__file__)!=initial:raise RuntimeError('independent auditor changed')
    progress=ROOT/'progress.json'
    if progress.exists():
        cases=json.loads(progress.read_text())['cases']
        for label,row in cases.items():
            if label in done:continue
            data=audit.run_case(label,row,ROOT)
            for key in ('initial','end','rim','b'):data.pop(key)
            data['auditor_sha256']=initial
            (HERE/('case-'+label+'.json')).write_text(json.dumps(data,indent=2)+'\n')
            done.add(label)
            print('independently audited',label,'passed=',data['passed'],flush=True)
    if (ROOT/'result.json').exists() and len(done)==len(json.loads((ROOT/'result.json').read_text())['cases']):break
    time.sleep(2)
print('incremental completed',len(done),'elapsed_seconds',time.monotonic()-start,flush=True)
