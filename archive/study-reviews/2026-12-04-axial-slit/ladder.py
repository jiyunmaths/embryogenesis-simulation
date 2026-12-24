"""Run one sparse-direct solve at a time. Resume from completed levels in a study directory."""
from pathlib import Path
import os,sys,subprocess,json,hashlib
import numpy as np
from adapt import analyze
HERE=Path(__file__).resolve().parent
def evaluate(r,base):
    return dict(geometry=bool(np.allclose(r['area'],base['area'],rtol=1e-8,atol=0) and abs(r['volume']/base['volume']-1)<1e-8),
                cuts=bool(max(np.max(abs(np.array(r['ports'])-r['Q'])),r['max_abs_error']) < .01*abs(r['Q'])),
                power=bool(r['Q']>0 and abs(r['viscous_work']/r['port_work']-1)<.01 and r['power_error']/r['port_work']<.01))
def ladder(S):
    assert hashlib.sha256((S/"level0_mesh.npz").read_bytes()).hexdigest()=="a2b6d284b34ac029a20f394d9621a58976f07b460635acf8d2507bd2c9f8f591"
    env=dict(os.environ,UCX_TLS='self',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    audit=[]; streak=0; confirm=False; status='maximum number of refinements'
    for k in range(11):
        name=f'level{k}'; f=S/(name+'_flow.json')
        if not f.exists():
            with open(S/(name+'.log'),'w') as log:
                subprocess.run([sys.executable,str(HERE/'flow.py'),str(S),name],stdout=log,stderr=subprocess.STDOUT,env=env,check=True)
        data=json.loads(f.read_text());r=data['results'][0];base=r if k==0 else base;checks=evaluate(r,base)
        if k==0: assert abs(r['Q']/1.00798267e-12-1)<1e-5
        delta=(r['Q']/audit[-1]['Q']-1) if k else None
        streak=streak+1 if k and abs(delta)<.05 and all(checks.values()) else 0
        audit.append(dict(level=k,tetra=data['tetra'],dofs=data['dofs'],Q=r['Q'],relative_change=delta,checks=checks,streak=streak,broad_check=confirm,cut_relative=r['max_relative_error'],area=r['area'],volume=r['volume'],viscous_to_port=r['viscous_work']/r['port_work'],runtime_s=data['wall_seconds'],peak_MB=data['peak_rss_MB']))
        print(audit[-1],flush=True)
        stop=not all(checks.values()) or confirm or k==10
        if not all(checks.values()):status='failed numerical check'
        elif confirm:status='broader check completed'
        elif streak>=2:confirm=True
        diag=analyze(S,k,.85 if confirm and not stop else .65,not stop)
        if not stop and diag['next_tetra']>130000:status='tetrahedron ceiling';stop=True
        (S/'ladder.json').write_text(json.dumps(dict(levels=audit,status=status if stop else 'running'),indent=2)+'\n')
        if stop: break
if __name__=='__main__':ladder(Path(sys.argv[1]))
