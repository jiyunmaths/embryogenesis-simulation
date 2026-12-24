"""Run matched tension-only feedback branches during the early division wave."""
import argparse
from functools import lru_cache
from pathlib import Path
import time
import traceback
from types import FunctionType

import numpy as np
import torch

from embryo import proliferation_memory_gpu as memory
from embryo.fresh_regulatory_assays import event_gate, observe, save_native
from embryo.regulatory_checkpoint import PATH_ARRAYS
from embryo.reporting import write_json
from . import fresh_division_during_formation as early
from . import fresh_division_formation_score as score


E = early.E
original = early.original
ROOT = early.ROOT.with_name('fresh-division-tension-feedback-v1')
PROTOCOL = E.REPO/'docs/fresh_division_tension_feedback_protocol.md'
BACKEND = 'fresh-division-tension-feedback-v1'
GAIN, RAMP_DURATION = .25, .3


@lru_cache(maxsize=1)
def provenance():
    return dict(backend=BACKEND, parent=early.provenance(), code_sha256=E.sha(Path(__file__)),
                protocol_sha256=E.sha(PROTOCOL),
                scoring_sha256=E.sha(Path(score.__file__)),
                marker_classifier_sha256=E.sha(Path(score.scoring.__file__)))


class TensionWave(early.EarlyWave):
    numerical_backend = BACKEND

    def checkpoint(self, path):
        fn = memory.MemoryProliferationGpu.checkpoint
        FunctionType(fn.__code__, dict(fn.__globals__, BACKEND=BACKEND, provenance=provenance))(self, path)

    @classmethod
    def restore(cls, path):
        fn = memory.MemoryProliferationGpu.restore.__func__
        restore = FunctionType(fn.__code__, dict(fn.__globals__, BACKEND=BACKEND, provenance=provenance))
        return restore(cls, path, 'cuda:0')


def select_preparation(regulatory, arm_index):
    """Preserve the selected path's compensated amounts and ligand accounting."""
    selected = slice(arm_index, arm_index+1)
    regulatory.initial_ligand = regulatory.initial_ligand[selected].clone()
    for key in PATH_ARRAYS:
        paths = getattr(regulatory, key)
        for parts, array in paths.items():
            paths[parts] = array[selected].clone()
    for event in regulatory.events:
        for path in event['paths'].values():
            for key, values in path.items():
                path[key] = values[selected]
    regulatory.audit()


def prepare_entry(seed, folder):
    checkpoint = folder/'entry.npz'
    if checkpoint.exists():
        return checkpoint
    (folder/'observations').mkdir(exist_ok=True)
    sim = original.start(seed)
    sim.__class__ = early.EarlyWave
    checked = 0
    end = round(early.ENTRY/original.DT)
    last = 0.
    for _ in range(end):
        sim.step()
        for event in sim.event_audits[checked:]:
            event_gate(event)
        checked = len(sim.event_audits)
        if time.monotonic()-last>=30 or sim.step_number==end:
            write_json(folder/'prefix-progress.json', dict(time=sim.time, cells=len(sim.ids),
                       births=checked, step=sim.step_number, end=early.ENTRY))
            print(seed, 'prefix', round(sim.time, 6), len(sim.ids), flush=True)
            last = time.monotonic()
    original.save_labels(sim, folder)
    early.change_schedule(sim, folder)
    baseline_folder = early.ROOT/f'h{seed}'
    baseline = E.R.read(baseline_folder/'matched-entry.json')
    if E.R.read(folder/'matched-entry.json')['due'] != baseline['due']:
        raise ValueError('The feedback study changed the matched division schedule')
    observation = Path('observations')/f'{end:06d}.json'
    new = E.R.read(folder/observation)
    old = E.R.read(baseline_folder/observation)
    if new['addresses']!=old['addresses']:
        raise ValueError('Feedback entry has different lineage addresses')
    np.testing.assert_allclose(new['concentrations'], old['concentrations'], rtol=1e-5, atol=0)
    np.testing.assert_allclose(new['volumes'], old['volumes'], rtol=1e-8, atol=0)
    sim.checkpoint(checkpoint)
    return checkpoint


def save_observation(sim, folder):
    row = observe(sim, E.chemistry())
    quality = sim.audit()
    if quality['max_volume_error']>=.05 or quality['min_radius']<4:
        raise FloatingPointError(f'Mechanical quality failed at {sim.time}: {quality}')
    coarse, fine = [np.asarray(row['paths'][str(k)]['concentrations']) for k in (1, 2)]
    error = float(abs(np.log(coarse/fine)).max())
    if error>=.001:
        raise FloatingPointError(f'Online chemistry refinement failed at {sim.time}: {error}')
    tension, _, _, _ = sim.coefficients()
    write_json(folder/'observations'/f'{sim.step_number:06d}.json', dict(
        time=sim.time, addresses=row['addresses'], ids=row['ids'], volumes=row['volumes'],
        concentrations=fine, max_online_log=error, quality=quality,
        boundary=row['boundary_occupancy'], conductance=row['conductance'],
        transport_residual=row['transport_residual'], dividing_ids=row['dividing_ids'],
        tension=tension.cpu().numpy(), moran=row['moran'],
        moran_without_sisters=row['moran_without_sisters']))


def assess(sim, folder, arm):
    rows = [E.R.read(path) for path in sorted((folder/'observations').glob('*.json'))]
    arm_index = original.ARMS.index(arm)
    baseline_folder = early.ROOT/f'h{sim.config.seed}'
    baseline = E.R.read(baseline_folder/'assessment.json')
    end = rows[-1]
    labels = score.scoring.labels(np.asarray(end['concentrations']))[0]
    onset = score.coexistence(rows, 0)
    daughter_onset = score.coexistence(rows, 0, daughters_only=True)
    at_onset = next((row for row in rows if onset and row['time']==onset['first']), None)
    births = sim.event_audits[31:]
    in_next_unit = sum(at_onset['time'] < event['time'] <= at_onset['time']+1
                       for event in births) if at_onset else 0
    resolved = {key:dict(mothers=0, both_retained_at_saved_times=0) for key in ('N', 'G')}
    intermediate = dict(mothers=0, both_N=0, both_G=0, opposite=0, one_intermediate=0,
                        both_intermediate=0)
    for event, audit in zip(sim.regulatory.events[31:], births, strict=True):
        j = event['ids_before'].index(audit['parent'])
        y = np.asarray(event['paths']['2']['before'])[:, :, j:j+1]
        scale = np.array([1., 1., E.chemistry()['eta']])*event['volumes_before'][j]
        mother = score.scoring.labels(y/scale[None, :, None]).item()
        children = audit['child_addresses']
        pair = np.stack([score.scoring.labels(np.asarray(row['concentrations']))[0, [
                         row['addresses'].index(a) for a in children]]
                         for row in rows if row['time']>=event['time']])
        if mother:
            group = resolved['N' if mother==1 else 'G']
            group['mothers'] += 1
            group['both_retained_at_saved_times'] += int(np.all(pair==mother))
        else:
            a, b = pair[-1]
            kind = {2:'both_N', -2:'both_G', 0:'opposite', 1:'one_intermediate',
                    -1:'one_intermediate'}[a+b] if a or b else 'both_intermediate'
            intermediate['mothers'] += 1
            intermediate[kind] += 1
    baseline_end = E.R.read(baseline_folder/'observations'/f'{sim.step_number:06d}.json')
    old_labels = dict(zip(baseline_end['addresses'], score.scoring.labels(
                      np.asarray(baseline_end['concentrations']))[arm_index], strict=True))
    common = [(i, old_labels[a]) for i, a in enumerate(end['addresses']) if a in old_labels]
    matched_geometry = []
    with np.load(baseline_folder/'native-geometry.npz') as archive:
        epochs = [E.R.REF.Geometry(archive, i) for i in range(31, 64)]
    for row in rows:
        step = round(row['time']/original.DT)
        path = baseline_folder/'observations'/f'{step:06d}.json'
        if not path.exists():
            continue
        off = E.R.read(path)
        if set(off['addresses'])!=set(row['addresses']):
            continue
        epoch = epochs[len(off['addresses'])-32]
        off_v, off_g = epoch.sample(off['time'])
        ids = dict(zip(off['addresses'], off['ids'], strict=True))
        ix = [epoch.ids.index(ids[a]) for a in row['addresses']]
        off_g = off_g[np.ix_(ix, ix)]
        new_g = np.asarray(row['conductance'])
        matched_geometry.append(dict(time=row['time'], cells=len(ix),
            relative_conductance_change=float(np.linalg.norm(new_g-off_g)/np.linalg.norm(off_g)),
            total_conductance_ratio=float(new_g.sum()/off_g.sum()),
            max_relative_volume_change=float(abs(np.asarray(row['volumes'])/off_v[ix]-1).max())))
    return dict(history=sim.config.seed, arm=arm, onset=onset, daughter_onset=daughter_onset,
                baseline_formation=baseline['formation'][arm], cells=len(sim.ids),
                births_in_next_unit=in_next_unit, formed_during_division=bool(
                    at_onset and at_onset['dividing_ids'] and in_next_unit),
                births=len(births), last_birth=births[-1]['time'] if births else None,
                final=score.scoring.counts(labels), baseline_final=baseline['final_counts'][arm],
                same_address_agreement=sum(int(labels[i]==old) for i, old in common),
                same_address_count=len(common), resolved=resolved, intermediate=intermediate,
                matched_geometry=matched_geometry,
                max_online_log=max(row['max_online_log'] for row in rows),
                budget=sim.regulatory.max_budget_error)


def run_arm(seed, arm, source, folder):
    (folder/'observations').mkdir(parents=True, exist_ok=True)
    if (folder/'complete.json').exists():
        return
    checkpoint = folder/'latest.npz'
    if checkpoint.exists():
        sim = TensionWave.restore(checkpoint)
    else:
        sim = early.EarlyWave.restore(source)
        sim.__class__ = TensionWave
        select_preparation(sim.regulatory, original.ARMS.index(arm))
        n_star = sim.feedback_spec['n_star']
        del sim.feedback_spec
        sim.attach_feedback(dict(cg=GAIN, ca=0., chi=0., n_star=n_star,
                                 origin=early.ENTRY, ramp_duration=RAMP_DURATION))
        sim.post_spec['cue_arm'] = arm
        save_observation(sim, folder)
        write_json(folder/'entry.json', dict(seed=seed, arm=arm, time=sim.time,
                   feedback=sim.feedback_spec, backend=provenance(), device=torch.cuda.get_device_name()))
    if sim.config.seed!=seed or sim.post_spec['cue_arm']!=arm or sim.feedback_spec['cg']!=GAIN:
        raise ValueError('Feedback checkpoint belongs to a different branch')
    every = round(original.SAMPLE/original.DT)
    end = round(early.END/original.DT)
    checked = len(sim.event_audits)
    last = 0.
    for step in range(sim.step_number+1, end+1):
        sim.step()
        new = sim.event_audits[checked:]
        for event in new:
            event_gate(event)
        checked = len(sim.event_audits)
        if step%every==0 or new:
            save_observation(sim, folder)
        if step%round(3/original.DT)==0 or step==end:
            sim.checkpoint(checkpoint)
        if time.monotonic()-last>=30 or step==end:
            write_json(folder/'progress.json', dict(time=sim.time, cells=len(sim.ids),
                       births=checked, rings=len(sim.host.divisions), step=step, end=early.END))
            print(seed, arm, round(sim.time, 6), len(sim.ids), flush=True)
            last = time.monotonic()
    save_native(folder, sim)
    write_json(folder/'events.json', sim.regulatory.events)
    write_json(folder/'mechanical-events.json', sim.event_audits)
    write_json(folder/'lineage.json', sim.host.lineage)
    result = assess(sim, folder, arm)
    write_json(folder/'assessment.json', result)
    write_json(folder/'complete.json', dict(time=sim.time, cells=len(sim.ids), births=checked))


@torch.inference_mode()
def run(seed, arms):
    folder = ROOT/f'h{seed}'
    folder.mkdir(parents=True, exist_ok=True)
    source = prepare_entry(seed, folder)
    for arm in arms:
        branch = folder/arm
        try:
            run_arm(seed, arm, source, branch)
        except Exception:
            write_json(branch/'failure.json', dict(traceback=traceback.format_exc()))
            raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('histories', nargs='+', type=int, choices=original.HISTORIES)
    parser.add_argument('--arms', nargs='+', choices=original.ARMS, default=original.ARMS)
    args = parser.parse_args()
    torch.set_num_threads(1)
    if not torch.cuda.is_available():
        raise SystemExit('A CUDA device is required for the matched mechanical solver')
    for seed in args.histories:
        run(seed, args.arms)


if __name__=='__main__':
    main()
