"""Resume the two largest registered meshes after the interrupted in-memory run."""
import sys,json,shutil,time
from pathlib import Path
from storage import trial
from patches import post
from run import run
def existing_worker(S,name):
    for f in Path('/proc').glob('[0-9]*/cmdline'):
        try: cmd=f.read_bytes().decode(errors='replace').split('\0')
        except (FileNotFoundError,PermissionError,ProcessLookupError):continue
        if str(S) in cmd and name in cmd and any(y.endswith('/flow.py') for y in cmd):return True
    return False
def recover(S,scratch):
    ctrl=json.loads((S/'storage_control.json').read_text());assert ctrl['max_force_relative']<1e-6
    stats={}
    for n in [8,10]:
        name=f'n{n}';out=S/(name+'_flow.json')
        while existing_worker(S,name):time.sleep(5)
        if out.exists():
            post(S,name);stats[name]=dict(source='previous completed solve');continue
        N=json.loads((S/(name+'_grid.json')).read_text())['tetra'];ratio=N/ctrl['tetra']
        mem=1.2*ctrl['peak_GiB']*ratio**1.30;disk=1.2*ctrl['scratch_GiB']*ratio**1.3
        avail=int(next(l.split()[1] for l in open('/proc/meminfo') if l.startswith('MemAvailable:')))/2**20
        assert N<=210000 and mem<min(32,.65*avail) and disk<shutil.disk_usage(scratch.parent).free/2**30-8
        print('starting',n,'forecast GiB RAM/disk',mem,disk,flush=True)
        data,sol,gib=trial(S,name,scratch)
        assert sol['results'][0]['max_relative_error']<.01 and abs(sol['results'][0]['viscous_work']/sol['results'][0]['Q']-1)<.01
        if (S/(name+'.log')).exists():shutil.copyfile(S/(name+'.log'),S/(name+'_interrupted.log'))
        for suf in ['_flow.json','_reaction.npz','_fields.npz','.log','_wall.json']:
            shutil.copyfile(S/'disk'/(name+suf),S/(name+suf))
        stats[name]=dict(source='on disk',forecast_memory_GiB=mem,forecast_factor_GiB=disk,peak_GiB=sol['peak_rss_MB']/1024,factors_GiB=gib)
        (S/'recovery.json').write_text(json.dumps(stats,indent=1)+'\n');print('completed',n,stats[name],flush=True)
    run(S)
if __name__=='__main__':recover(Path(sys.argv[1]),Path(sys.argv[2]))
