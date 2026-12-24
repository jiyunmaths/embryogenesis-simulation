"""Identical-operator, out-of-core MUMPS audit with a measured resource screen."""
from pathlib import Path
import sys,os,json,time,subprocess,shutil,resource,hashlib
from ladder import evaluate,HERE
from adapt import analyze
def measured(S,C,level,scratch=None):
    src=S/f'level{level}_mesh.npz'; dst=C/src.name
    if not dst.exists(): shutil.copyfile(src,dst)
    assert hashlib.sha256(src.read_bytes()).digest()==hashlib.sha256(dst.read_bytes()).digest()
    scratch=C/'factors' if scratch is None else scratch; scratch.mkdir(exist_ok=True)
    assert not list(scratch.iterdir())
    env=dict(os.environ,UCX_TLS='self',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
             PETSC_OPTIONS=f'-mat_mumps_icntl_22 1 -mat_mumps_ooc_tmpdir {scratch}')
    def limit():resource.setrlimit(resource.RLIMIT_AS,(40*2**30,40*2**30))
    peak=0
    with open(C/f'level{level}.log','w') as log:
        proc=subprocess.Popen([sys.executable,str(HERE/'flow.py'),str(C),f'level{level}'],stdout=log,stderr=subprocess.STDOUT,env=env,preexec_fn=limit)
        while proc.poll() is None:
            sizes=[]
            for f in scratch.iterdir():
                try:sizes.append(f.stat().st_size)
                except FileNotFoundError: pass
            peak=max(peak,sum(sizes));time.sleep(.25)
    if proc.returncode:raise RuntimeError(f'out-of-core level {level} exited {proc.returncode}')
    out=json.loads((C/f'level{level}_flow.json').read_text())
    assert peak>0,'out-of-core files were not observed'
    return out,peak
def run(S,scratch=None):
    C=S/'ooc_control';C.mkdir(exist_ok=True)
    # Reuse the recorded matched storage control only when relocating the factors.
    if scratch is not None and (S/'storage.json').exists():
        old=json.loads((S/'storage.json').read_text())
        assert old['status']=='resource ceiling'
        data=json.loads((C/'level3_flow.json').read_text());disk=old['control_factor_GiB']*2**30
        if not (S/'local_disk_screen.json').exists():shutil.copyfile(S/'storage.json',S/'local_disk_screen.json')
    else:data,disk=measured(S,C,3)
    ref=json.loads((S/'level3_flow.json').read_text());g=ref['results'][0];r=data['results'][0]
    delta=abs(r['Q']/g['Q']-1);assert delta<1e-5 and all(evaluate(r,g).values())
    big=json.loads((S/'level4_adapt.json').read_text())['next_tetra']
    scale=1.2*big/data['tetra']; mem=scale*data['peak_rss_MB']/1024; storage=disk*scale/(2**30)
    avail=int(next(l.split()[1] for l in open('/proc/meminfo') if l.startswith('MemAvailable:')))/(1024**2)
    free=shutil.disk_usage(C if scratch is None else scratch.parent).free/(2**30)
    audit=dict(reference_relative_delta=delta,reference_Q=r['Q'],control_RSS_GiB=data['peak_rss_MB']/1024,control_factor_GiB=disk/2**30,
               forecast_GiB=mem,forecast_factor_GiB=storage,available_GiB=avail,free_disk_GiB=free,broad_mesh_tetra=big)
    save=lambda:(S/'storage.json').write_text(json.dumps(audit,indent=2)+'\n')
    audit['status']='ready' if mem<min(34,.65*avail) and storage<free-8 and big<=320000 else 'resource ceiling';save()
    print(audit,flush=True)
    if audit['status']!='ready':return
    data,disk=measured(S,C,5,scratch);r=data['results'][0]
    for suffix in ['fields.npz','flow.json']:
        shutil.copyfile(C/('level5_'+suffix),S/('level5_'+suffix))
    analyze(S,5,.65,False)
    panel=json.loads((S/'ladder.json').read_text()); rows=panel['levels'];last=rows[4]; rows=rows[:5]
    base=json.loads((S/'level0_flow.json').read_text())['results'][0]
    checks=evaluate(r,base);change=r['Q']/last['Q']-1
    rows.append(dict(level=5,tetra=data['tetra'],dofs=data['dofs'],Q=r['Q'],relative_change=change,checks=checks,streak=last['streak']+1 if all(checks.values()) and abs(change)<.05 else 0,broad_check=True,cut_relative=r['max_relative_error'],area=r['area'],volume=r['volume'],viscous_to_port=r['viscous_work']/r['port_work'],runtime_s=data['wall_seconds'],peak_MB=data['peak_rss_MB']))
    audit.update(status='completed',actual_factor_GiB=disk/(2**30),actual_RSS_GiB=data['peak_rss_MB']/1024,relative_change=change,checks=checks);save()
    (S/'in_core_ladder.json').write_text(json.dumps(panel,indent=2)+'\n')
    (S/'ladder.json').write_text(json.dumps(dict(levels=rows,status='broader check completed with factors on disk'),indent=2)+'\n')
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else None)
