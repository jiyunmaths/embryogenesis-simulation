"""Launch only the registered history-1201 matched mechanics stage."""
import subprocess
import sys
from run import R, ROOT, HERE, REPO


def launch():
    if not ROOT.exists():
        subprocess.run([sys.executable, str(HERE/'run.py'), 'prepare'], cwd=REPO, check=True)
    p = R.read(ROOT/'protocol.json'); R.verify(p)
    assert R.read(ROOT/'status.json')['state'] == 'prepared'
    uuid = p['config']['gpu_uuid']
    unit = 'embryo-fresh-regulatory-mechanics-restart-20261030'
    log = HERE/'run.log'
    command = ['systemd-run', '--user', '--unit='+unit, '--service-type=exec',
        '--property=WorkingDirectory='+str(REPO), '--property=StandardOutput=append:'+str(log),
        '--property=StandardError=inherit', '--property=Restart=no', '--property=MemoryAccounting=yes',
        '--property=MemoryMax=48G', '--property=MemorySwapMax=0', '--property=OOMPolicy=stop',
        '--property=KillMode=control-group', '--setenv=OPENBLAS_NUM_THREADS=1',
        '--setenv=OMP_NUM_THREADS=1', '--setenv=MKL_NUM_THREADS=1', '--setenv=NUMEXPR_NUM_THREADS=1',
        '--setenv=CUDA_VISIBLE_DEVICES='+uuid, sys.executable, '-u', str(HERE/'run.py'), 'run']
    subprocess.run(command, cwd=REPO, check=True)
    service = subprocess.check_output(['systemctl', '--user', 'show', unit+'.service',
        '-p', 'MainPID', '-p', 'ActiveState', '-p', 'SubState', '-p', 'MemoryMax'], text=True)
    state = dict(line.split('=', 1) for line in service.splitlines() if '=' in line)
    assert state['ActiveState'] == 'active' and int(state['MainPID']) > 0
    record = dict(started_utc=R.now(), unit=unit+'.service', pid=int(state['MainPID']),
        root=str(ROOT), log=str(log), command=command, service=state,
        independent_histories=[1201], new_gpu_paths=6, reused_baseline_paths=2,
        new_cpu_references=24, cpu_workers=2, concurrent_gpu_paths=1,
        protocol_sha256=R.sha(ROOT/'protocol.json'), queued_saved_data_review=True, next_history_queued=False)
    R.write(ROOT/'launch.json', record)
    R.write(REPO/'docs/fresh_regulatory_mechanics_restart_launch.json', record)
    print(record, flush=True)


if __name__ == '__main__': launch()
