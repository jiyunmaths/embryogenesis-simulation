"""Start only the registered finite-reservoir cue assay and its saved-array audit."""
import subprocess
import sys
from pathlib import Path
from run import read,write,sha,now,verify,CONFIG,HERE,REPO


def main():
    root=Path(read(CONFIG)['root'])
    if not root.exists():subprocess.run([sys.executable,str(HERE/'run.py'),'prepare'],cwd=REPO,check=True)
    p=read(root/'protocol.json');verify(p);assert read(root/'status.json')['state']=='prepared'
    unit='embryo-whole-generation-sustained-cue-h1203-20261105';log=HERE/'run.log'
    command=['systemd-run','--user','--unit='+unit,'--service-type=exec',
        '--property=WorkingDirectory='+str(REPO),'--property=StandardOutput=append:'+str(log),
        '--property=StandardError=inherit','--property=Restart=no','--property=MemoryAccounting=yes',
        '--property=MemoryMax=48G','--property=MemorySwapMax=0','--property=OOMPolicy=stop',
        '--property=KillMode=control-group','--setenv=OPENBLAS_NUM_THREADS=1','--setenv=OMP_NUM_THREADS=1',
        '--setenv=MKL_NUM_THREADS=1','--setenv=NUMEXPR_NUM_THREADS=1','--setenv=CUDA_VISIBLE_DEVICES=',
        sys.executable,'-u',str(HERE/'run.py'),'run']
    subprocess.run(command,cwd=REPO,check=True)
    output=subprocess.check_output(['systemctl','--user','show',unit+'.service','-p','MainPID','-p','ActiveState','-p','SubState','-p','MemoryMax'],text=True)
    service=dict(line.split('=',1) for line in output.splitlines() if '=' in line)
    assert service['ActiveState']=='active' and int(service['MainPID'])>0
    record=dict(started_utc=now(),unit=unit+'.service',pid=int(service['MainPID']),root=str(root),log=str(log),command=command,
        service=service,workers=p['config']['workers'],cpu_only=True,integrations=len(p['jobs']),paired_contexts=8,
        independent_histories=[1203],new_histories=0,protocol_sha256=sha(root/'protocol.json'),saved_array_audit_queued=True,next_history_queued=False)
    write(root/'launch.json',record);write(REPO/'docs/sustained_cue_launch.json',record);print(record,flush=True)


if __name__=='__main__':main()
