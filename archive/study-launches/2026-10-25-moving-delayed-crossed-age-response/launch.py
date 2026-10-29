"""Launch the registered study as a persistent, single-GPU process."""
import hashlib
import json
import os
import subprocess
from datetime import datetime, timedelta
from pathlib import Path
from zoneinfo import ZoneInfo

REPO = Path('/home/sji/Documents/Programming/Python/embryogenesis-simulation')
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-delayed-crossed-age-response')
PYTHON = '/home/sji/miniforge3/envs/deeplearning/bin/python'
status = json.loads((ROOT/'status.json').read_text())
protocol = ROOT/'protocol.json'
sha = hashlib.sha256(protocol.read_bytes()).hexdigest()
if status['state'] != 'prepared' or status['protocol_sha256'] != sha:
    raise RuntimeError('Not an eligible fresh launch')
record = REPO/'docs/moving_delayed_crossed_age_response_launch.json'
if record.exists():
    raise FileExistsError('Existing launch record; inspect before resuming')
env = os.environ.copy()
env.update(CUDA_VISIBLE_DEVICES='GPU-2991ab3d-dcbd-41f3-eac1-133be278f56e',
           OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1',
           PYTHONUNBUFFERED='1')
command = [PYTHON, '-m', 'embryo.moving_delayed_crossed_age_response', 'run']
now = datetime.now(ZoneInfo('America/New_York'))
with (ROOT/'run.log').open('ab', buffering=0) as log:
    process = subprocess.Popen(command, cwd=REPO, env=env, stdin=subprocess.DEVNULL,
                               stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
out = dict(launched_at=now.isoformat(), pid=process.pid, command=command, root=str(ROOT),
           protocol_sha256=sha, gpu_uuid=env['CUDA_VISIBLE_DEVICES'], tests_passed=57,
           new_paths=144, histories=[1101,1102,1103], wait=24.,challenge_duration=6.,
           reused_wait_prefix=6., initial_estimate_hours=[12,16],
           estimated_finish_range=[(now+timedelta(hours=x)).isoformat() for x in [12,16]],
           estimate_basis='Recent six-unit moving paths average 251 s; 24-unit same-age controls average 827 s. Interpolated 18-unit tails plus 120 six-unit challenges imply about 12.6 h before throughput variation.',
           scope='Moving crossed-age wait and challenge, selected high recipient, three existing histories; independent final review required.',
           launch_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
record.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
