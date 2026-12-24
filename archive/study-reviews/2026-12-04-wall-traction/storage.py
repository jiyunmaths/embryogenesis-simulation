import sys,json,os,subprocess,shutil,resource,time
from pathlib import Path
import numpy as np
from patches import post
HERE=Path(__file__).resolve().parent
def trial(S,name,scratch):
    R=S/'disk';R.mkdir(exist_ok=True);scratch.mkdir(exist_ok=True)
    assert not list(scratch.iterdir())
    shutil.copyfile(S/(name+'_mesh.npz'),R/(name+'_mesh.npz'));shutil.copyfile(S/'patches.json',R/'patches.json')
    env=dict(os.environ,UCX_TLS='self',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
             PETSC_OPTIONS=f'-mat_mumps_icntl_22 1 -mat_mumps_ooc_tmpdir {scratch}')
    def limit():resource.setrlimit(resource.RLIMIT_AS,(40*2**30,40*2**30))
    with open(R/(name+'.log'),'w') as f:
        proc=subprocess.Popen([sys.executable,str(HERE/'flow.py'),str(R),name],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limit)
        disk=0
        while proc.poll() is None:
            total=0
            for a in scratch.iterdir():
                try:total+=a.stat().st_size
                except FileNotFoundError:pass
            disk=max(disk,total);time.sleep(.25)
    if proc.returncode:raise RuntimeError(f'{name} disk-backed solve exited {proc.returncode}')
    assert disk>0
    forces=post(R,name);data=json.loads((R/(name+'_flow.json')).read_text())
    return forces,data,disk/2**30
def main(S,kind,scratch):
    if kind=='control':
        out,sol,gib=trial(S,'n4',scratch)
        ref=json.loads((S/'n4_wall.json').read_text());get=lambda y:np.array([p['reaction_pN'] for p in y])
        err=max(abs(get(out)/get(ref)-1));assert err<1e-6
        f=dict(max_force_relative=err,peak_GiB=sol['peak_rss_MB']/1024,scratch_GiB=gib,tetra=sol['tetra'])
        (S/'storage_control.json').write_text(json.dumps(f,indent=2)+'\n');print(f);return
    assert kind=='n10'
    prior=json.loads((S/'summary.json').read_text()); assert 'resource ceiling' in prior['status'] and prior['levels'][-1]['factor']==8
    ctrl=json.loads((S/'storage_control.json').read_text());N=json.loads((S/'n10_grid.json').read_text())['tetra'];ratio=N/ctrl['tetra']
    avail=int(next(line.split()[1] for line in open('/proc/meminfo') if line.startswith('MemAvailable:')))/2**20
    mem=1.2*ctrl['peak_GiB']*ratio**1.3;disk=1.2*ctrl['scratch_GiB']*ratio**1.30
    assert mem<min(32,.65*avail) and disk<shutil.disk_usage(scratch.parent).free/(2**30)-8
    shutil.copyfile(S/'summary.json',S/'in_memory_stop.json')
    out,sol,gib=trial(S,'n10',scratch)
    for suff in ['_flow.json','_fields.npz','_reaction.npz','.log']:
        shutil.copyfile(S/'disk'/('n10'+suff),S/('n10'+suff))
    (S/'storage_n10.json').write_text(json.dumps(dict(forecast_memory_GiB=mem,forecast_disk_GiB=disk,peak_GiB=sol['peak_rss_MB']/1024,scratch_GiB=gib),indent=2)+'\n')
if __name__=='__main__':main(Path(sys.argv[1]),sys.argv[2],Path(sys.argv[3]))
