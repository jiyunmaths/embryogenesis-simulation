"""Run exact source preparation, gated formation paths and registered audits."""
import subprocess
import sys
from run import R,ROOT,HERE,REPO,write


def launch():
    if not ROOT.exists():subprocess.run([sys.executable,str(HERE/'run.py'),'prepare'],cwd=REPO,check=True)
    p=R.read(ROOT/'protocol.json');R.verify(p);assert R.read(ROOT/'status.json')['state']=='prepared'
    unit='embryo-formation-division-h1202-20261103';log=HERE/'run.log'
    command=['systemd-run','--user','--unit='+unit,'--service-type=exec',
        '--property=WorkingDirectory='+str(REPO),'--property=StandardOutput=append:'+str(log),
        '--property=StandardError=inherit','--property=Restart=no','--property=MemoryAccounting=yes',
        '--property=MemoryMax=48G','--property=MemorySwapMax=0','--property=OOMPolicy=stop',
        '--property=KillMode=control-group','--setenv=OPENBLAS_NUM_THREADS=1',
        '--setenv=OMP_NUM_THREADS=1','--setenv=MKL_NUM_THREADS=1','--setenv=NUMEXPR_NUM_THREADS=1',
        '--setenv=CUDA_VISIBLE_DEVICES='+p['config']['gpu_uuid'],sys.executable,'-u',str(HERE/'run.py'),'run']
    subprocess.run(command,cwd=REPO,check=True)
    output=subprocess.check_output(['systemctl','--user','show',unit+'.service',
        '-p','MainPID','-p','ActiveState','-p','SubState','-p','MemoryMax'],text=True)
    service=dict(line.split('=',1) for line in output.splitlines() if '=' in line)
    assert service['ActiveState']=='active' and int(service['MainPID'])>0
    record=dict(started_utc=R.now(),unit=unit+'.service',pid=int(service['MainPID']),root=str(ROOT),log=str(log),
        command=command,service=service,independent_histories=[1202],new_histories=0,
        source_preparations=2,new_gpu_paths=4,new_cpu_references=16,cpu_workers=2,concurrent_gpu_paths=1,
        protocol_sha256=R.sha(ROOT/'protocol.json'),queued_actual_source_validation=True,
        queued_saved_data_review=True,next_history_queued=False,
        division_due=p['config']['due'],baseline_primary_onset=p['config']['baseline_primary_onset'],
        source_cell_specific_claims_qualified=p['config']['source_cell_specific_claims_qualified'])
    write(ROOT/'launch.json',record);write(REPO/'docs/formation_division_history1202_launch.json',record);print(record,flush=True)


if __name__=='__main__':launch()
