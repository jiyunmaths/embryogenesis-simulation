"""Launch the authorized six-case recovery after execution equivalence passes."""
import json
from pathlib import Path
import shutil
import subprocess
import sys

from worker import HERE, REPO, R, T


def launch():
    validation=R.read(HERE/'validation.json')
    assert validation['passed'] and len(validation['cases'])==2
    assert all(c['all_native_arrays_bitwise_equal'] for c in validation['cases'])
    # Keep the larger validation arrays on the requested data drive. The local
    # symlink preserves the already recorded provenance paths and hashes.
    local=HERE/'validation';storage=T.ROOT/'memory-validation-20261030'
    if not local.is_symlink():
        assert local.is_dir() and not storage.exists()
        shutil.move(str(local),str(storage));local.symlink_to(storage,target_is_directory=True)
    assert local.resolve()==storage.resolve()
    recovery=T.ROOT/'memory-recovery-20261030'
    if not recovery.exists():
        subprocess.run([sys.executable,str(HERE/'run.py'),'prepare'],cwd=REPO,check=True)
    assert R.read(T.ROOT/'status.json')['state']=='prepared_recovery'
    R.verify(R.read(recovery/'protocol.json'))
    unit='embryo-regulatory-tiny-memory-20261030'
    log=HERE/'run.log'
    command=['systemd-run','--user','--unit='+unit,'--service-type=exec',
        '--property=WorkingDirectory='+str(REPO),'--property=StandardOutput=append:'+str(log),
        '--property=StandardError=inherit','--property=Restart=no','--property=MemoryAccounting=yes',
        '--property=MemoryMax=24G','--property=MemorySwapMax=0','--property=OOMPolicy=stop',
        '--property=KillMode=control-group','--setenv=OPENBLAS_NUM_THREADS=1',
        '--setenv=OMP_NUM_THREADS=1','--setenv=MKL_NUM_THREADS=1','--setenv=NUMEXPR_NUM_THREADS=1',
        '--setenv=CUDA_VISIBLE_DEVICES=',sys.executable,'-u',str(HERE/'run.py'),'run']
    subprocess.run(command,cwd=REPO,check=True)
    service=subprocess.check_output(['systemctl','--user','show',unit+'.service',
        '-p','MainPID','-p','ActiveState','-p','SubState','-p','MemoryMax','-p','MemorySwapMax'],text=True)
    state=dict(line.split('=',1) for line in service.splitlines() if '=' in line)
    assert state['ActiveState']=='active' and int(state['MainPID'])>0
    record=dict(started_utc=R.now(),unit=unit+'.service',pid=int(state['MainPID']),
        root=str(T.ROOT),recovery=str(recovery),log=str(log),command=command,service=state,
        workers=2,fresh_process_per_case=True,remaining_integrations=6,preserved_completed_integrations=4,
        reused_baseline_references=6,independent_histories=[1201],gpu_required=False,
        protocol_sha256=R.sha(recovery/'protocol.json'),scientific_protocol_sha256=R.sha(T.ROOT/'protocol.json'),
        validation_sha256=R.sha(HERE/'validation.json'),validation_storage=str(storage),
        queued_saved_data_review=True,next_scientific_job_queued=False)
    for file in (recovery/'launch.json',REPO/'docs/fresh_regulatory_tiny_input_recovery_launch.json'):
        R.write(file,record)
    print(json.dumps(record,indent=2),flush=True)


if __name__=='__main__':launch()
