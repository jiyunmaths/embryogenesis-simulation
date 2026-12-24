"""Run one sensitivity solve at a time, with bounded RAM and out-of-core factors."""
from pathlib import Path
import sys
from make import HERE
sys.path.insert(0,str(HERE.parent/'2026-12-04-transverse-lip'))
from study import solve,read,write
from score import evaluate,run
if __name__=='__main__':
    S,scratch=map(Path,sys.argv[1:3]);r=int(sys.argv[3])
    if (S/f'r{r}_flow.json').exists():raise FileExistsError('Use a fresh directory or score existing fields. No run replaced.')
    count=read(S/f'r{r}_construction.json')['tetra']
    avail=int(next(l.split()[1] for l in open('/proc/meminfo') if l.startswith('MemAvailable:')))/2**20
    if S.name=='wide2' and r==0 and count<150000 and avail>46:
        import subprocess
        subprocess.run([sys.executable,str(HERE/'solve.py'),str(S),'r0'],check=True)
        cost=dict(storage='in-core small control',available_GiB=avail)
    else:cost=solve(S,r,count,scratch)
    write(S/f'r{r}_resources.json',cost)
    if cost.get('skipped'):raise RuntimeError(cost)
    obj=evaluate(S,r);print(obj['Q'],[a['reaction_pN']*1e6 for a in obj['patches']],flush=True)
    if (S/'r0_verification.json').exists() and (S/'r1_verification.json').exists():run(S)
