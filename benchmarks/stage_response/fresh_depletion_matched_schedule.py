"""Queue fresh original-schedule geometries and evaluate the locked holdout."""
import argparse
import fcntl
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback

from . import fresh_depletion_saddle_holdout as holdout
from . import fresh_spatial_cue_inheritance as wave


E = wave.E
HISTORIES = (1304, 1305, 1306)
OUT = holdout.OUT.with_name('fresh-depletion-matched-schedule-v1')
PROTOCOL = E.REPO/'docs/fresh_depletion_matched_schedule_protocol.md'
MODULE = f'{__package__}.fresh_depletion_matched_schedule'


def inputs():
    source = E.STUDIES/'fresh-regulatory-pilot'/'protocol.json'
    return [PROTOCOL,Path(__file__),Path(wave.__file__),wave.PROTOCOL,source,
            Path(holdout.__file__),Path(holdout.depletion.__file__),Path(holdout.base.__file__),
            Path(holdout.formation.advance.__code__.co_filename),
            Path(holdout.equilibrium_branches.__code__.co_filename),
            *(wave.ROOT/f'h{h}'/'entry.json' for h in wave.HISTORIES)]


def hashes(paths):
    return {str(p):E.sha(p) for p in paths}


def register():
    reference = [E.R.read(wave.ROOT/f'h{h}'/'entry.json') for h in wave.HISTORIES]
    config = {k:v for k,v in reference[0]['config'].items() if k!='seed'}
    if any({k:v for k,v in row['config'].items() if k!='seed'}!=config
           or row['backend']!=wave.provenance() for row in reference):
        raise ValueError('Current mechanics differ from the original matched histories')
    schedule = wave.schedule([f'{j:05b}' for j in range(32)],first=24.15,spacing=.1,seed=1301064)
    record = dict(histories=list(HISTORIES), control_histories=list(wave.HISTORIES),
                  geometry_root=str(wave.ROOT), config=config, stage=wave.STAGE,end=wave.END,
                  division_due=schedule,chemistry_steps=list(holdout.formation.STEPS),
                  ligand_window=holdout.depletion.WINDOW, inputs=hashes(inputs()))
    path = OUT/'registration.json'
    if path.exists() and E.R.read(path)!=record:
        raise ValueError('Registered campaign inputs changed')
    E.write_json(path,record)
    return record


def replay(history,dt,*,ligand=False):
    return holdout.reference(history,dt,ligand=ligand,folder=wave.ROOT/f'h{history}',
                             stage=wave.STAGE,end=wave.END)


def evaluate(record):
    dirs = [wave.ROOT/f'h{h}' for h in HISTORIES]
    paths = []
    for h,folder in zip(HISTORIES,dirs,strict=True):
        entry = E.R.read(folder/'entry.json')
        done = E.R.read(folder/'complete.json')
        if (entry['config']!=dict(record['config'],seed=h) or done['births']!=63
                or done['cells']!=64 or abs(done['time']-wave.END)>1.e-10):
            raise ValueError(f'Fresh history {h} failed the cohort checks')
        paths.extend(folder/f for f in ('native-geometry.npz','events.json','mechanical-events.json',
                                       'entry.json','complete.json'))
    if hashes(map(Path,record['inputs']))!=record['inputs']:
        raise ValueError('Frozen campaign code or protocol changed')
    E.write_json(OUT/'replay-inputs.json',hashes(paths))
    holdout.evaluate(HISTORIES,OUT,replay)


def smi(*args):
    result = subprocess.run(['nvidia-smi',*args,'--format=csv,noheader,nounits'],check=True,
                            capture_output=True,text=True,timeout=15)
    return [line.strip() for line in result.stdout.splitlines() if line.strip()]


def coordinate(record):
    remaining = [h for h in HISTORIES if not (wave.ROOT/f'h{h}'/'complete.json').exists()]
    devices = dict(line.split(', ',1) for line in smi('--query-gpu=index,uuid'))
    active = {}

    def status(stage):
        complete = [h for h in HISTORIES if (wave.ROOT/f'h{h}'/'complete.json').exists()]
        E.write_json(OUT/'status.json',dict(stage=stage,pid=os.getpid(),complete=complete,pending=remaining,
            active={device:dict(history=h,pid=proc.pid) for device,(h,proc) in active.items()}))

    while remaining or active:
        for device,(h,proc) in list(active.items()):
            code = proc.poll()
            if code is None:
                continue
            if code or not (wave.ROOT/f'h{h}'/'complete.json').exists():
                raise RuntimeError(f'Geometry worker {h} failed with exit status {code}')
            del active[device]
        for device,uuid in devices.items():
            if not remaining or device in active or smi('-i',device,'--query-compute-apps=pid'):
                continue
            h = remaining.pop(0)
            env = dict(os.environ,CUDA_VISIBLE_DEVICES=uuid)
            with (OUT/f'h{h}.log').open('a') as log:
                proc = subprocess.Popen([sys.executable,'-m',MODULE,'--worker',str(h)],
                                        env=env,stdout=log,stderr=subprocess.STDOUT)
            active[device] = h,proc
        status('geometry' if active else 'waiting_for_idle_gpu' if remaining else 'scoring')
        if remaining or active:
            time.sleep(30)
    evaluate(record)
    status('complete')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--worker',type=int,choices=HISTORIES)
    args = parser.parse_args()
    if args.worker is not None:
        wave.torch.set_num_threads(1)
        wave.run(args.worker)
        return
    OUT.mkdir(exist_ok=True)
    with (OUT/'coordinator.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        try:
            coordinate(register())
        except Exception:
            E.write_json(OUT/'failure.json',dict(traceback=traceback.format_exc()))
            raise


if __name__=='__main__':
    main()
