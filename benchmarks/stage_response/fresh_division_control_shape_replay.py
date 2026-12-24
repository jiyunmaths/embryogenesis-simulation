"""Replay the three original feedback-off controls and compare matched shapes."""
import argparse
import fcntl
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback

import numpy as np
import torch

from embryo.model import occupancy
from embryo.shape import axial_angle, shape_tensor
from . import fresh_division_tension_feedback_shape as shape
from .fresh_depletion_matched_schedule import smi
from . import fresh_live_ablation_prefix as ablation


audit = shape.comparison
E, wave, original = audit.E, audit.early, audit.original
OUT = audit.OUT.with_name('fresh-division-control-shape-replay-v1')
PROTOCOL = E.REPO/'docs/fresh_division_control_shape_replay_protocol.md'
MODULE = f'{__package__}.fresh_division_control_shape_replay'
START = 21.


def input_folder(h):
    return wave.ROOT/f'h{h}'


def endpoint_metrics(sim, coordinates, include_cells=False):
    union = torch.zeros_like(sim.phase_carry[0])
    cells = []
    for i,(p,e) in enumerate(zip(sim.phi.split(4),sim.phase_carry.split(4),strict=True)):
        effective = p.double()+e
        weights = occupancy(effective)
        union.add_(weights.sum(0))
        if include_cells:
            axis = coordinates[0,:,0,0]
            for j,w in enumerate(weights.cpu().numpy()):
                eig = shape.covariance_eigenvalues(w,axis)
                if not np.isfinite(eig).all() or eig[0]<=0.:
                    raise FloatingPointError('Invalid cell shape tensor')
                cells.append(dict(address=sim.addresses[int(sim.ids[4*i+j])],
                                  axis_ratio=float(np.sqrt(eig[-1]/eig[0])),asphericity=shape.asphericity(eig)))
    tissue = shape_tensor(union.clamp_max_(1.).cpu().numpy(),coordinates)
    tissue['asphericity'] = shape.asphericity(tissue['eigenvalues'])
    return tissue,cells


def files(h):
    folder = input_folder(h)
    return [folder/k for k in ('latest.npz','native-geometry.npz','complete.json','entry.json')]


@torch.inference_mode()
def run(history):
    folder = input_folder(history)
    checkpoint,geometry,complete,entry = files(history)
    expected_gpu = E.R.read(entry)['device']
    if torch.cuda.get_device_name()!=expected_gpu:
        raise ValueError('Replay must use the same GPU model as the original control')
    done = E.R.read(complete)
    sim = wave.EarlyWave.restore(checkpoint)
    feedback = sim.feedback_spec
    if (sim.config.seed!=history or sim.time!=START or len(sim.ids)!=64 or len(sim.event_audits)!=63
            or sim.host.divisions or done['births']!=63 or abs(done['time']-wave.END)>1.e-10
            or any(feedback[k]!=0 for k in ('cg','ca','chi'))):
        raise ValueError('A complete, feedback-off 64-cell control entry is required')
    coordinates = sim.xyz.cpu().numpy()
    start,stop = (round(t/original.DT) for t in (START,wave.END))
    cadence = round(original.SAMPLE/original.DT)
    rows = []
    errors = dict(max_relative_volume=0.,max_conductance_abs=0.,max_chemistry_log=0.)
    with np.load(geometry,allow_pickle=False) as native:
        geom = E.R.REF.Geometry(native,63)
        for tick in range(start,stop+1):
            if tick>start:
                sim.step()
            if (tick-start)%cadence and tick!=stop:
                continue
            archived = E.R.read(folder/'observations'/f'{tick:06d}.json')
            addresses = [sim.addresses[int(k)] for k in sim.ids]
            if archived['time']!=sim.time or archived['ids']!=sim.ids.tolist() or archived['addresses']!=addresses:
                raise ValueError('Archived sampled state has different time or lineage order')
            volumes = sim.regulatory.v.cpu().numpy()
            g = sim.regulatory.g.cpu().numpy()
            y = sim.regulatory.concentrations(2).cpu().numpy()
            archived_y = np.asarray(archived['concentrations'])
            _,g0 = geom.sample(sim.time)
            np.testing.assert_allclose(volumes,archived['volumes'],rtol=1.e-8,atol=1.e-12)
            np.testing.assert_allclose(g,g0,rtol=1.e-8,atol=1.e-12)
            np.testing.assert_allclose(y,archived_y,rtol=1.e-8,atol=1.e-12)
            np.testing.assert_array_equal(audit.score.labels(y),audit.score.labels(archived_y))
            errors['max_relative_volume'] = max(errors['max_relative_volume'],float(abs(volumes/archived['volumes']-1).max()))
            errors['max_conductance_abs'] = max(errors['max_conductance_abs'],float(abs(g-g0).max()))
            errors['max_chemistry_log'] = max(errors['max_chemistry_log'],float(abs(np.log(y/archived_y)).max()))
            tissue,cells = endpoint_metrics(sim,coordinates,tick in (start,stop))
            rows.append(dict(time=sim.time,tissue=tissue,cells=cells,quality=sim.audit()))
            E.write_json(OUT/f'h{history}-progress.json',dict(history=history,time=sim.time,end=wave.END,
                         samples=len(rows),latest_tissue=tissue,archive_errors=errors))
            print(history,round(sim.time,6),tissue['tensor_axis_ratio'],flush=True)
    if abs(sim.time-wave.END)>1.e-10 or len(rows)!=39 or len(rows[-1]['cells'])!=64:
        raise ValueError('Control shape replay did not cover the scheduled observation window')
    E.write_json(OUT/f'h{history}.json',dict(history=history,checkpoint=str(checkpoint),device=expected_gpu,
                    archive_errors=errors,budget=sim.regulatory.max_budget_error,trajectory=rows))


def summarize():
    source = E.R.read(shape.OUT)
    controls = {h:E.R.read(OUT/f'h{h}.json') for h in original.HISTORIES}
    pairs = []
    for on in source['shape_records']:
        h,arm = on['history'],on['arm']
        if arm=='entry':
            continue
        off = controls[h]['trajectory'][-1]
        if on['time']!=off['time']:
            raise ValueError('Shape endpoints are not time-matched')
        before = {r['address']:r for r in off['cells']}
        after = {r['address']:r for r in on['cells']}
        path = audit.study.ROOT/f'h{h}'/arm/'observations'/'101760.json'
        observation = E.R.read(path)
        marks = dict(zip(observation['addresses'],map(int,audit.labels(observation,0)),strict=True))
        if before.keys()!=after.keys() or after.keys()!=marks.keys():
            raise ValueError('Control and feedback endpoints have different lineage addresses')
        names = {-1:'G_high',0:'intermediate',1:'N_high'}
        cells = [dict(address=a,profile=names[marks[a]],control=before[a],feedback=after[a],
                      axis_ratio_change=after[a]['axis_ratio']-before[a]['axis_ratio'],
                      asphericity_change=after[a]['asphericity']-before[a]['asphericity']) for a in after]
        summaries = {}
        for name in names.values():
            group = [r for r in cells if r['profile']==name]
            if group:
                summaries[name] = dict(cells=len(group),median_axis_ratio_change=np.median([r['axis_ratio_change'] for r in group]),
                                       median_asphericity_change=np.median([r['asphericity_change'] for r in group]))
        a,b = on['tissue'],off['tissue']
        pairs.append(dict(history=h,arm=arm,feedback=a,control=b,
                          tissue_axis_ratio_change=a['tensor_axis_ratio']-b['tensor_axis_ratio'],
                          tissue_asphericity_change=a['asphericity']-b['asphericity'],
                          long_axis_rotation_degrees=axial_angle(a['principal_axis'],b['principal_axis']),
                          cells=cells,profile_summaries=summaries))
    if len(pairs)!=9:
        raise ValueError('Missing one or more paired shape endpoints')
    E.write_json(OUT/'comparison.json',dict(pairs=pairs,
            controls={str(h):str(OUT/f'h{h}.json') for h in controls},feedback_shape_sha256=E.sha(shape.OUT)))


def live_work_released(device):
    # The existing live-ablation pipelines reserve their GPUs between branches.
    assigned = (1304,1306) if device=='0' else (1305,)
    if (ablation.OUT/'pilot-failure.json').exists():
        return True
    cases = [x for x in ablation.CASES if x[0] in assigned]
    return all((ablation.OUT/f'h{h}'/f'{cue}-l{bit}-{arm}'/'comparison.json').exists()
               for h,cue,bit,arm in cases)


def coordinate():
    devices = [line.split(', ',2) for line in smi('--query-gpu=index,uuid,name')]
    gpu_names = {h:E.R.read(input_folder(h)/'entry.json')['device'] for h in original.HISTORIES}
    if set(gpu_names.values())-{name for _,_,name in devices}:
        raise ValueError('An original GPU model is unavailable')
    expected = [PROTOCOL,Path(__file__),Path(wave.__file__),Path(shape.__file__),shape.OUT,
                *(f for h in original.HISTORIES for f in files(h))]
    registered = dict(histories=list(original.HISTORIES),entry=START,end=wave.END,
                      inputs={str(f):E.sha(f) for f in expected})
    path = OUT/'registration.json'
    if path.exists() and E.R.read(path)!=registered:
        raise ValueError('Registered control replay inputs changed')
    E.write_json(path,registered)
    pending = [h for h in original.HISTORIES if not (OUT/f'h{h}.json').exists()]
    active = {}
    while pending or active:
        for device,(h,proc) in list(active.items()):
            code = proc.poll()
            if code is None:
                continue
            if code or not (OUT/f'h{h}.json').exists():
                raise RuntimeError(f'Control replay failed in history {h}, exit {code}')
            del active[device]
        for device,uuid,name in devices:
            h = next((h for h in pending if gpu_names[h]==name),None)
            if h is None or device in active or not live_work_released(device) or smi('-i',device,'--query-compute-apps=pid'):
                continue
            env = dict(os.environ,CUDA_VISIBLE_DEVICES=uuid)
            with (OUT/f'h{h}.log').open('a') as log:
                proc = subprocess.Popen([sys.executable,'-m',MODULE,'--worker',str(h)],
                                        env=env,stdout=log,stderr=subprocess.STDOUT)
            pending.remove(h)
            active[device] = h,proc
        E.write_json(OUT/'status.json',dict(stage='replay' if active else 'waiting_for_live_removals' if pending else 'scoring',
            active={d:dict(history=h,pid=p.pid) for d,(h,p) in active.items()},pending=pending,
            complete=[h for h in original.HISTORIES if (OUT/f'h{h}.json').exists()]))
        if pending or active:
            time.sleep(30)
    summarize()
    E.write_json(OUT/'status.json',dict(stage='complete',active={},pending=[],complete=original.HISTORIES))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--worker',type=int,choices=original.HISTORIES)
    parser.add_argument('--summarize',action='store_true')
    args = parser.parse_args()
    torch.set_num_threads(1)
    if args.worker is not None:
        run(args.worker)
    elif args.summarize:
        summarize()
    else:
        OUT.mkdir(exist_ok=True)
        with (OUT/'coordinator.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            try:
                coordinate()
            except Exception:
                E.write_json(OUT/'failure.json',dict(traceback=traceback.format_exc()))
                raise


if __name__=='__main__':
    main()
