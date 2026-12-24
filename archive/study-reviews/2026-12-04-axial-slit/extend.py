"""Run an explicitly registered extension only if the original budget is exhausted."""
from pathlib import Path
import json,os,sys,subprocess,resource,shutil
from adapt import analyze
from ladder import evaluate,HERE
import numpy as np
def run(S):
    f=S/'ladder.json'; prior=S/'primary_ladder.json'
    current=json.loads(f.read_text())['status']
    if current=='running':raise RuntimeError('Wait for the primary ladder to finish')
    if not prior.exists() or json.loads(prior.read_text())['status']=='running':
        shutil.copyfile(f,prior)
    panel=json.loads(prior.read_text()); rows=panel['levels']; status=panel['status']
    if status!='tetrahedron ceiling':return
    base=json.loads((S/'level0_flow.json').read_text())['results'][0]
    first=len(rows)-1; last=rows[-1]
    env=dict(os.environ,UCX_TLS='self',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    for k in range(first+1,first+4):
        broad=last['streak']>=2
        diag=analyze(S,k-1,.85 if broad else .65,True,cap=320000)
        n=diag['next_tetra']
        avail=int(next(line.split()[1] for line in open('/proc/meminfo') if line.startswith('MemAvailable:')))/1024
        # Upper estimate from recent observed bytes per tetrahedron with 20% reserve.
        pred=1.20*max(r['peak_MB']/r['tetra'] for r in rows[-2:])*n
        if n>320000 or pred>min(34*1024,.65*avail):
            status=f'extension resource ceiling before level {k} ({n} tetrahedra, forecast {pred/1024:.2f} GiB)';break
        name=f'level{k}';file=S/(name+'_flow.json')
        if not file.exists():
            def limit():resource.setrlimit(resource.RLIMIT_AS,(40*2**30,40*2**30))
            with open(S/(name+'.log'),'w') as log:
                subprocess.run([sys.executable,str(HERE/'flow.py'),str(S),name],env=env,stdout=log,stderr=subprocess.STDOUT,preexec_fn=limit,check=True)
        data=json.loads(file.read_text());r=data['results'][0];checks=evaluate(r,base)
        change=r['Q']/last['Q']-1;streak=last['streak']+1 if all(checks.values()) and abs(change)<.05 else 0
        last=dict(level=k,tetra=data['tetra'],dofs=data['dofs'],Q=r['Q'],relative_change=change,checks=checks,streak=streak,broad_check=broad,cut_relative=r['max_relative_error'],area=r['area'],volume=r['volume'],viscous_to_port=r['viscous_work']/r['port_work'],runtime_s=data['wall_seconds'],peak_MB=data['peak_rss_MB'])
        print(last,flush=True);rows.append(last)
        analyze(S,k,.65,False)
        if not all(checks.values()):status='extension failed numerical check';break
        if broad:status='broader check completed in extension';break
        status='extension maximum of three solves'
        f.write_text(json.dumps(dict(levels=rows,status='extension running'),indent=2)+'\n')
    f.write_text(json.dumps(dict(levels=rows,status=status),indent=2)+'\n')
if __name__=='__main__':run(Path(sys.argv[1]))
