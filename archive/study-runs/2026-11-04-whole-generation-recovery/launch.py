"""Launch the gated memory qualification and fixed scientific completion."""
import subprocess
import sys
from run import R, ROOT, HERE, REPO, write


def main():
    if not ROOT.exists():
        subprocess.run([sys.executable, str(HERE/'recover.py'), 'prepare'], cwd=REPO, check=True)
    p = R.read(ROOT/'protocol.json'); R.verify(p)
    assert R.read(ROOT/'status.json')['state'] == 'prepared'
    unit = 'embryo-whole-generation-memory-h1203-20261104'
    log = HERE/'run.log'
    command = ['systemd-run', '--user', '--unit='+unit, '--service-type=exec',
        '--property=WorkingDirectory='+str(REPO), '--property=StandardOutput=append:'+str(log),
        '--property=StandardError=inherit', '--property=Restart=no', '--property=MemoryAccounting=yes',
        '--property=MemoryMax=48G', '--property=MemorySwapMax=0', '--property=OOMPolicy=stop',
        '--property=KillMode=control-group', '--setenv=OPENBLAS_NUM_THREADS=1',
        '--setenv=OMP_NUM_THREADS=1', '--setenv=MKL_NUM_THREADS=1', '--setenv=NUMEXPR_NUM_THREADS=1',
        '--setenv=CUDA_VISIBLE_DEVICES='+p['config']['gpu_uuid'],
        sys.executable, '-u', str(HERE/'recover.py'), 'run']
    subprocess.run(command, cwd=REPO, check=True)
    output = subprocess.check_output(['systemctl','--user','show',unit+'.service',
        '-p','MainPID','-p','ActiveState','-p','SubState','-p','MemoryMax'], text=True)
    service = dict(line.split('=',1) for line in output.splitlines() if '=' in line)
    assert service['ActiveState'] == 'active' and int(service['MainPID']) > 0
    record = dict(started_utc=R.now(), unit=unit+'.service', pid=int(service['MainPID']), root=str(ROOT),
        log=str(log), command=command, service=service, independent_histories=[1203], new_histories=0,
        new_gpu_paths=2, reused_gpu_paths=2, new_cpu_references=8, reused_cpu_references=8,
        cpu_workers=2, concurrent_gpu_paths=1, qualification_required_before_science=True,
        protocol_sha256=R.sha(ROOT/'protocol.json'), next_history_queued=False,
        original_failed_attempt_preserved=str(p['recovery_of']))
    write(ROOT/'launch.json', record)
    write(REPO/'docs/whole_generation_memory_recovery_launch.json', record)
    print(record, flush=True)


if __name__ == '__main__':
    main()
