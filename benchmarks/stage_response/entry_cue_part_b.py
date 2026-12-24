"""Run Part B on the designated GPU; one evolving geometry per clock and frame."""
import fcntl
import gc
import hashlib
import json
import os
import time
import traceback
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import torch

from embryo.entry_cue_gpu import ARMS, BACKEND, EntryCueGpu
from embryo.fresh_regulatory_assays import event_gate, observe, save_native
from embryo.model import Config
from embryo.regulation import RegulatoryNetwork
from embryo.reporting import write_json
from . import entry_cue as A

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output')
OUT = ROOT/'benchmarks/entry-cue-part-b-v1'
BASE = ROOT/'studies/fresh-regulatory-pilot/protocol.json'
REPO = Path(__file__).resolve().parents[2]
REG = REPO/'docs/entry_cue_part_b_registration.json'
ANCHORS = ('last_cleavage', 't24')
CHEM_KEYS = ('alpha', 'K', 'tau_g', 'tau_f')


def read(path):
    return json.loads(path.read_text())


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def now():
    return datetime.now(timezone.utc).isoformat()


def score_anchor(timepoint, addresses, values, chemistry):
    values = np.asarray(values)
    if sorted(addresses) != [format(i, '05b') for i in range(32)] or values.shape != (len(ARMS), 3, 32):
        raise ValueError('Expected all matched descendants in each cue arm')
    model = RegulatoryNetwork(np.eye(32), **{k: chemistry[k] for k in CHEM_KEYS})
    order = np.argsort(addresses)
    labels = model.classify(values.reshape(len(ARMS), -1), A.PRIMARY)[:, order]
    maps = {}
    for i in range(1, len(ARMS), 2):
        plus, minus = labels[i:i+2]
        maps[str(ARMS[i][0])] = dict(
            direct_flips=int((plus*minus == -1).sum()),
            any_change=int((plus != minus).sum()),
            receiving_lineage_N=bool(np.all(plus[:16]==1) and np.all(minus[16:]==1)),
            donating_lineage_G=bool(np.all(minus[:16]==-1) and np.all(plus[16:]==-1)))
    return dict(time=timepoint, addresses=sorted(addresses), concentrations=values[:,:,order].tolist(),
                primary_labels=labels.tolist(), zero_log_range=np.ptp(np.log(values[0]),axis=1).tolist(),
                zero_counts={name:int((labels[0]==code).sum()) for name,code in [('N',1),('G',-1),('intermediate',0)]},
                reversal=maps)


def wave_records(sim):
    records = []
    for depth in range(5):
        events = [e for e in sim.event_audits if len(e['parent_address']) == depth]
        if not events:
            continue
        starts = set(sim.host.lineage[e['parent']]['division_start'] for e in events)
        ends = set(e['time'] for e in events)
        if len(starts)!=1 or len(ends)!=1 or len(events)!=2**depth:
            raise RuntimeError('Incomplete or asynchronous generation')
        if any(e['draws'] != [0., 0.] for e in events):
            raise RuntimeError('Nonzero cleavage noise')
        records.append(dict(generation=depth+1, start=starts.pop(), birth=ends.pop(), mothers=len(events)))
    return records


def case(folder, task, cfg, proto):
    folder.mkdir(exist_ok=True)
    checkpoint = folder/'latest.npz'
    sim = (EntryCueGpu.restore(checkpoint) if checkpoint.exists() else
           EntryCueGpu.start(Config(**cfg),proto['chemistry'],task['orientation']))
    if sim.fresh_spec['orientation']!=task['orientation'] or sim.config!=Config(**cfg):
        raise ValueError('Checkpoint case mismatch')
    every = sim.config.save_every
    steps = sim.config.steps
    trajectory = folder/'observations'
    trajectory.mkdir(exist_ok=True)
    peak_substep = sim.fresh_spec.get('peak_substep',0.)
    previous = len(sim.event_audits)
    start = time.monotonic()
    initial_step = sim.step_number
    last_update = 0.
    progress = dict(task=task, started_utc=now(), initial_step=initial_step, total_steps=steps)
    for k in range(initial_step, steps+1):
        if k != initial_step:
            sim.step()
        sim.audit()
        spread = sim.track_uniformity()
        is_wave = len(sim.event_audits) != previous
        if is_wave:
            for event in sim.event_audits[previous:]:
                event_gate(event)
            previous = len(sim.event_audits)
            write_json(folder/'waves.json', wave_records(sim))
            write_json(folder/'mechanical-events.json', sim.event_audits)
            write_json(folder/'regulatory-events.json', sim.regulatory.events)
        if k%every == 0 or is_wave or k==steps:
            row = observe(sim, proto['chemistry'])
            y = np.asarray(row['paths']['2']['concentrations'])
            d = float(np.max(np.abs(np.log(y / row['paths']['1']['concentrations']))))
            peak_substep = max(peak_substep, d)
            row.update(zero_log_range=spread.cpu().tolist(), peak_zero_log_range=sim.peak_zero_spread.cpu().tolist(),
                       substep_max_log=d)
            write_json(trajectory/f'step-{k:06d}.json', row)
            if len(sim.ids)==32 and (is_wave or k==steps):
                anchor = score_anchor(sim.time,row['addresses'],y,proto['chemistry'])
                write_json(folder/('last_cleavage.json' if is_wave else 't24.json'),anchor)
        if k and k != initial_step and k % round(6/sim.config.dt)==0 and k<steps:
            sim.fresh_spec['peak_substep']=peak_substep
            sim.checkpoint(checkpoint)
        if time.monotonic()-last_update>=20 or is_wave or k==steps:
            progress.update(step=k, time=sim.time, cells=len(sim.ids), rings=len(sim.host.divisions),
                            completed_transfers=previous, updated_utc=now(), wall_seconds=time.monotonic()-start,
                            peak_zero_log_range=sim.peak_zero_spread.cpu().tolist())
            write_json(folder/'progress.json',progress)
            last_update=time.monotonic()
    if len(sim.ids)!=32 or len(sim.event_audits)!=31 or len(wave_records(sim))!=5:
        raise RuntimeError('Did not complete five cleavage waves by t=24')
    save_native(folder,sim)
    end=sim.regulatory
    limits=proto['limits']
    errors=dict(budget=end.max_budget_error,event=end.max_event_error,birth=end.max_birth_log,
                volume=end.max_volume_adjustment,impulse=max(sim.fresh_spec['impulse_errors']))
    if any(errors[k] >= limits[k] for k in errors):
        raise FloatingPointError(f'Conservation gate failed: {errors}')
    return dict(task=task,waves=wave_records(sim),peak_zero_log_range=sim.peak_zero_spread.cpu().tolist(),
                substep_max_log=peak_substep,errors=errors,arms=len(ARMS),complete=True)


def native_check(folder, chemistry):
    """Independent RK4 on every saved native interval, including zero-duration intermediate epochs."""
    from .entry_cue_native_check import epoch
    initial = read(folder/'observations/step-000000.json')
    events = read(folder/'regulatory-events.json')
    mechanics = read(folder/'mechanical-events.json')
    q, u = np.array(initial['q']), np.array(initial['u'])
    y = np.array(initial['paths']['2']['amounts']).transpose(1,2,0).copy()
    params = np.array([chemistry[k] for k in ('eta','theta','alpha','K','tau_g','tau_f','length_squared')])
    errors, matching = {}, {}
    with np.load(folder/'native-geometry.npz') as z:
        for i in range(32):
            t, v, g, ids = [z[f'{name}_{i}'] for name in ('times','volumes','graphs','ids')]
            def compare(anchor, amount, j):
                ref=read(folder/(anchor+'.json'))
                if ref['time']!=t[j]:
                    raise RuntimeError('Reference anchor time differs')
                lineage={e['children'][b]:e['child_addresses'][b] for e in mechanics for b in (0,1)}
                vals=(amount/A.R.REF.scales(v[j], params[0]).reshape(3,-1,1)).transpose(2,0,1)
                checked=score_anchor(t[j],[lineage[int(x)] for x in ids],vals,chemistry)
                errors[anchor]=float(np.max(np.abs(np.log(np.array(checked['concentrations'])/ref['concentrations']))))
                matching[anchor]=checked['primary_labels']==ref['primary_labels']
            if i==31:
                compare('last_cleavage',y,0)
            y,_=epoch(np.ascontiguousarray(y),t,v,g,q,u,params,np.empty(0,dtype=np.int64))
            if i==31:
                compare('t24',y,-1)
                break
            e=events[i]
            if e['time']!=t[-1] or e['ids_before']!=ids.tolist():
                raise RuntimeError('Native birth schedule differs')
            T=np.asarray(e['transfer'])
            y=(y.transpose(0,2,1)@T.T).transpose(0,2,1).copy()
            q,u=T@q,T@u
            if i==0:
                for a,(eps,side) in enumerate(ARMS):
                    raw=np.r_[y[:,:,a].ravel(),np.zeros(3)]
                    after,_=A.apply_cue(raw,e['ids_after'],mechanics[0]['children'],eps,side)
                    y[:,:,a]=after[:-3].reshape(3,2)
    return dict(anchor_max_log=errors,primary_labels_agree=matching)


def assess(reg, complete):
    summaries={}; qualified=True
    for task in reg['tasks']:
        key=task['name'];case_result=complete[key]; folder=OUT/key
        anchors={a:read(folder/(a+'.json')) for a in ANCHORS}
        ref=case_result['independent']
        threshold=reg['limits']['uniform_log_range']
        summaries[key]=dict(peak_zero_log_range=case_result['peak_zero_log_range'],
                zero_within_tolerance=max(case_result['peak_zero_log_range'])<=threshold,
                anchors={a:dict(time=x['time'],zero_counts=x['zero_counts'],
                    zero_log_range=x['zero_log_range'],reversal=x['reversal']) for a,x in anchors.items()})
        qualified &= (all(ref['primary_labels_agree'].values()) and
                      max(ref['anchor_max_log'].values()) < reg['limits']['independent_log'] and
                      case_result['substep_max_log'] < reg['limits']['substep_log'])
    clocks={}
    for ori in ('aligned','oblique'):
        clocks[ori]={a:read(OUT/(ori+'_fine')/(a+'.json'))['primary_labels']==
                       read(OUT/(ori+'_refined')/(a+'.json'))['primary_labels'] for a in ANCHORS}
    return dict(completed_utc=now(),numerical_checks_passed=bool(qualified),cases=summaries,
                clock_all_primary_labels_agree=clocks,
                zero_uniform_on_every_path=all(s['zero_within_tolerance'] for s in summaries.values()),
                complete_reversal_at_point_one_both_anchors_all_paths=all(
                    x['reversal']['0.1']['direct_flips']==32 for s in summaries.values() for x in s['anchors'].values()))


def run():
    reg=read(REG)
    for path,expected in reg['sources'].items():
        if sha(REPO/path)!=expected:
            raise RuntimeError('Changed registered input: '+path)
    if os.environ.get('CUDA_VISIBLE_DEVICES')!=reg['gpu_uuid'] or not torch.cuda.is_available():
        raise RuntimeError('Registered GPU unavailable')
    OUT.mkdir(parents=True,exist_ok=True)
    lock=(OUT/'coordinator.lock').open('a')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    copy=OUT/'registration.json'
    if copy.exists() and sha(copy)!=sha(REG):
        raise RuntimeError('Output belongs to a different registration')
    if not copy.exists():
        copy.write_bytes(REG.read_bytes())
    completed={}
    for task in reg['tasks']:
        key=task['name'];folder=OUT/key;result_file=folder/'result.json'
        if result_file.exists():
            completed[key]=read(result_file)
            continue
        write_json(OUT/'status.json',dict(state='running',active=key,completed=list(completed),updated_utc=now()))
        cfg=dict(reg['baseline_config'],dt=reg['clocks'][task['clock']])
        cfg.update(steps=round(24/cfg['dt']), save_every=round(.15/cfg['dt']))
        try:
            result=case(folder,task,cfg,reg)
            gc.collect();torch.cuda.empty_cache()
            result['independent']=native_check(folder,reg['chemistry'])
            write_json(result_file,result)
            completed[key]=result
        except Exception:
            write_json(OUT/'failure.json',dict(task=key,updated_utc=now(),error=traceback.format_exc()))
            write_json(OUT/'status.json',dict(state='failed',active=key,completed=list(completed),updated_utc=now()))
            raise
    write_json(OUT/'result.json',assess(reg,completed))
    write_json(OUT/'status.json',dict(state='complete',completed=list(completed),updated_utc=now()))


if __name__=='__main__':
    run()
