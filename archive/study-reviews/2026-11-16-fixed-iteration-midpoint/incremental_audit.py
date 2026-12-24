"""Audit completed panel paths while the producer continues to run."""
import importlib.util
import argparse
import json
from pathlib import Path
import time

HERE=Path(__file__).resolve().parent
PANEL=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fixed-iteration-midpoint-panel-v1')
spec=importlib.util.spec_from_file_location('moving_audit',HERE/'independent_audit.py')
audit=importlib.util.module_from_spec(spec);spec.loader.exec_module(audit)
parser=argparse.ArgumentParser();parser.add_argument('--worker',type=int,default=0);parser.add_argument('--workers',type=int,default=1);args=parser.parse_args()
if args.workers<1 or not 0<=args.worker<args.workers:raise ValueError('invalid worker partition')
labels=sorted(f'load{load}_n{n}_dt{den}' for load in (0,1) for n in (16,32) for den in (8192,16384,32768))
owned=set(labels[args.worker::args.workers])
start=time.monotonic()
while time.monotonic()-start<1800:
    file=PANEL/'panel-progress.json'
    if file.exists():
        try:progress=json.loads(file.read_text())
        except json.JSONDecodeError:time.sleep(1);continue
        for name,row in sorted(progress['cases'].items()):
            if name not in owned:continue
            path=HERE/('case-'+name+'.json')
            if path.exists() or not row['gates']['complete']:continue
            try:
                report=audit.old.run_case(name,row,PANEL)
                clean={k:v for k,v in report.items() if k not in ('initial','end','rim','b')}
                clean['audit_signature']={'audit':audit.old.sha(HERE/'independent_audit.py'),
                    'prior':audit.old.sha(audit.OLD_AUDIT),'replay':audit.old.sha(audit.REPLAY_AUDIT),
                    'array':audit.old.sha(PANEL/(name+'.npz'))}
                tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(clean,indent=2)+'\n');tmp.replace(path)
                print(name,clean['passed'],clean['errors'],flush=True)
            except Exception as ex:
                print(name,'ERROR',repr(ex),flush=True)
                raise
    if (PANEL/'result.json').exists() and all((HERE/('case-'+name+'.json')).exists() for name in owned):break
    time.sleep(2)
