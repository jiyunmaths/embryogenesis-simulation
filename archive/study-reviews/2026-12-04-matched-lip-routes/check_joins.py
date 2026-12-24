"""Run quality controls first and avoid spending a large solve on an unusable join."""
import sys,time
from pathlib import Path
from subprocess import run
from make import HERE,PRE,WALL
from study import read,write
def main(S,scratch):
    for j in range(1800):
        if (S/'comparison.json').is_file():break
        time.sleep(5)
    else:raise RuntimeError('Primary not ready')
    b=read(WALL/'n10_flow.json')['results'][0]['Q'];a=read(PRE/'r2_flow.json')['results'][0]['Q']
    rb=[r for r in read(WALL/'n10_wall.json') if r['name'].endswith('outer-edge')]
    results={}
    for case in ['wide','fine_join','wide2']:
        w=S/case
        if case=='wide2' and any(i.get('flow_safe_pair') for i in results.values()):break
        if not (w/'r1_construction.json').exists():raise FileNotFoundError(w)
        def solve(k):
            if not (w/f'r{k}_verification.json').exists():
                run([sys.executable,str(HERE/'sensitivity.py'),str(w),str(scratch),str(k)],check=True)
            return read(w/f'r{k}_verification.json')
        r=solve(0);g=r['Q']/b-1;f=max(abs(y['reaction_pN']/x['reaction_pN']-1) for x,y in zip(rb,r['patches']))
        results[case]=dict(control_flow_change=g,control_force_worst=f,control_numerics=r['valid'])
        write(S/'join_checks.json',results)
        if abs(g)<.05 and f<.05 and r['valid']:
            h=solve(1);m=h['Q']/a-1
            results[case].update(matched_flow_change=m,flow_safe_pair=bool(abs(m)<.05 and h['valid']),passed_force=read(w/'comparison.json')['qualify_all_reaction'])
            write(S/'join_checks.json',results)
        print(case,results[case],flush=True)
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
