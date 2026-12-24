"""Copy finished cases to the data drive without replacing existing evidence."""
import argparse
import hashlib
from pathlib import Path
import shutil

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def persist(src,dst,final=False):
    here=Path(__file__).resolve().parent
    entries={p.relative_to(src):p for p in src.glob('h*.npz')}
    for key in ['registration.json','reduction_gate.json']:
        entries[Path(key)]=src/key
    for p in sorted((src/'cases').glob('*.json')):
        for item in (p,p.with_suffix('.npz')):
            entries[item.relative_to(src)]=item
    if final:
        assert sum(k.suffix=='.json' and k.parent.name=='cases' for k in entries)==504
        for name in ('summary.json','forecasts.json','verification.json','lsoda.json','readouts.csv','tables.md','inflow_selection.png'):
            entries[Path(name)]=src/name
        entries[Path('assessment.md')]=here/'assessment.md'
        entries[Path('protocol.md')]=here.parents[2]/'docs/blastocyst_inflow_selection_protocol.md'
        for p in sorted(here.glob('*.py')):entries[Path('scripts')/p.name]=p
        entries[Path('scripts/method.md')]=here/'method.md'
        for name in ('inflow_selection','contact_opening_shell','power_network','resolved_conductance_noise'):
            rel=Path('benchmarks')/f'blastocyst_{name}.py'
            entries[Path('source')/rel]=here.parents[2]/rel
    lines=[]
    for rel,source in entries.items():
        target=dst/rel; target.parent.mkdir(parents=True,exist_ok=True)
        if not target.exists():
            with source.open('rb') as a,target.open('xb') as b:shutil.copyfileobj(a,b)
        a=digest(source)
        if a!=digest(target):raise ValueError(f'Archive mismatch for {rel}')
        lines.append(f'{a}  {rel}\n')
    if final:
        target=dst/'SHA256SUMS';contents=''.join(sorted(lines,key=lambda v:v[66:]))
        if not target.exists():
            with target.open('x') as f:f.write(contents)
        assert target.read_text()==contents
    print(f'{len(entries)} files verified on archive drive',flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('src',type=Path);parser.add_argument('dst',type=Path);parser.add_argument('--final',action='store_true')
    args=parser.parse_args();persist(args.src,args.dst,args.final)
