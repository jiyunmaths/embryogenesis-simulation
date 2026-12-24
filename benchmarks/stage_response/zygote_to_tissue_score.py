"""Score the joint developmental readouts and replay the chemistry independently."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import time

import numpy as np

from embryo.shape import CRITERIA, axial_angle
from . import zygote_to_tissue as pilot
from . import fresh_spatial_cue_score as scoring
from .fresh_division_tension_feedback_compare import by_founder


E, ROOT = pilot.E, pilot.ROOT
STEPS = (.001875, .0009375)


def read_rows(folder):
    return [E.R.read(p) for p in sorted((folder/'observations').glob('*.json'))]


def suffix_onset(observations):
    onset = None
    for t, mark in reversed(observations):
        if not ((mark==1).any() and (mark==-1).any()):
            break
        onset = t
    return onset


def replay(folder, entry, rows, events, mechanics, families, cue_names, dt):
    """Reintegrate after the common first-cleavage transfer using saved volumes and contacts."""
    c = E.chemistry()
    factors = np.asarray([1., 1., c['eta']])[:, None, None]
    y = np.ascontiguousarray(np.asarray(entry['concentrations']).transpose(1, 2, 0)
                             * factors * np.asarray(entry['volumes'])[None, :, None])
    initial = y[2].sum(0)
    ledger = np.zeros(len(cue_names))
    residual = 0.
    departures = [set() for _ in cue_names]
    birth_differences, mother_differences = [], []
    marks = {}
    names = dict(zip(entry['ids'], entry['addresses'], strict=True))
    by_count = {n: {r['time']: r for r in rows if len(r['ids'])==n} for n in range(2, 65)}

    def classify(v):
        return scoring.labels((y/(factors*v[None, :, None])).transpose(2, 0, 1))

    with np.load(folder/'native-geometry.npz', allow_pickle=False) as archive:
        for epoch in range(1, 64):
            geo = E.R.REF.Geometry(archive, epoch)
            left = float(geo.t[0])
            v, g = geo.sample(left)
            q, u = (np.asarray(events[epoch-1][f'{key}_after']) for key in ('q', 'u'))
            addresses = [names[i] for i in geo.ids]
            slots = [i for i, a in enumerate(addresses) if a[:-1] in families]
            expected = (np.stack([families[addresses[i][:-1]]['mother'] for i in slots]).T
                        if slots else np.empty((len(cue_names), 0)))
            sampling = by_count[epoch+1]

            def track(state, vols, _):
                if slots:
                    actual = scoring.labels((state[:, slots]/(factors*vols[slots][None, :, None]))
                                            .transpose(2, 0, 1))
                    for j, row in enumerate((actual!=expected) & (expected!=0)):
                        departures[j].update(addresses[i] for i, bad in zip(slots, row, strict=True) if bad)

            track(y, v, left)
            if epoch>=32:
                m = mechanics[epoch-1]
                child = [addresses.index(a) for a in m['child_addresses']]
                a = m['parent_address']
                observed = classify(v)[:, child]
                birth_differences.extend((name, a) for i, name in enumerate(cue_names)
                    if not np.array_equal(observed[i], families[a]['daughters'][0, i]))
            if any(r['ids']!=geo.ids for r in sampling.values()):
                raise ValueError('Saved observations do not match the replay lineage order')
            if left in sampling:
                marks[left] = classify(v)
            knots = sorted(set(geo.t[1:]) | {t for t in sampling if t>left})
            for right in knots:
                vb, gb = geo.sample(right)
                ledger += scoring.advance(y, v, vb, g, gb, q, u, c, None, right-left, dt,
                                            dose_observer=track, start_time=left)
                residual = max(residual, float(abs(y[2].sum(0)-initial-ledger).max()))
                left, v, g = float(right), vb, gb
                if right in sampling:
                    marks[right] = classify(v)
            if epoch==63:
                break
            e, m = events[epoch], mechanics[epoch]
            if e['time']!=left or e['ids_before']!=geo.ids or e['ids_after']!=archive[f'ids_{epoch+1}'].tolist():
                raise ValueError('Saved division is out of sequence')
            a = m['parent_address']
            if a in families:
                observed = classify(v)[:, addresses.index(a)]
                mother_differences.extend((name, a) for name, unequal in zip(
                    cue_names, observed!=families[a]['mother'], strict=True) if unequal)
            transfer = np.asarray(e['transfer'])
            np.testing.assert_allclose(transfer.sum(0), 1., atol=1e-12, rtol=0.)
            for key, amount in [('q', q), ('u', u)]:
                np.testing.assert_allclose(transfer@amount, e[f'{key}_after'], atol=1e-12, rtol=0.)
            y = np.ascontiguousarray(transfer@y)
            names.update(zip(m['children'], m['child_addresses'], strict=True))

    if (set(marks)!={r['time'] for r in rows} or abs(left-pilot.END)>1e-10
            or residual>=1e-8 or not np.isfinite(y).all() or y.min()<=0):
        raise ValueError('Incomplete or nonconservative independent chemistry replay')
    terminal = scoring.labels(np.asarray(rows[-1]['concentrations']))
    return dict(step=dt, budget=residual, mother_differences=mother_differences,
                birth_differences=birth_differences, departures=[sorted(x) for x in departures],
                endpoint_differences=int(np.count_nonzero(terminal!=marks[left])),
                onset=[suffix_onset([(t, mark[i]) for t, mark in sorted(marks.items())])
                       for i in range(len(cue_names))])


def branch_report(branch):
    folder = ROOT/branch
    done = E.R.read(folder/'complete.json')
    entry = E.R.read(folder/'entry.json')
    rows = read_rows(folder)
    prefix = read_rows(ROOT/'prefix')[-1]
    columns = [pilot.original.ARMS.index(a) for a in entry['preparations']]
    prefix['concentrations'] = np.asarray(prefix['concentrations'])[columns]
    events, mechanics = [E.R.read(folder/name) for name in ('events.json', 'mechanical-events.json')]
    if done['births']!=63 or rows[-1]['time']!=pilot.END or len(events)!=63:
        raise ValueError('Incomplete developmental branch')
    families = scoring.online_families(rows, events, mechanics, E.chemistry())
    cues = entry['preparations']
    refs = [replay(folder, prefix, rows, events, mechanics, families, cues, dt) for dt in STEPS]
    audited = (all(not (r['mother_differences'] or r['birth_differences'] or r['endpoint_differences'])
                   for r in refs) and refs[0]['departures']==refs[1]['departures'])
    end = rows[-1]
    marks = scoring.labels(np.asarray(end['concentrations']))
    trajectory = [(r['time'], scoring.labels(np.asarray(r['concentrations']))) for r in rows]
    profiles = {}
    for j, cue in enumerate(cues):
        inheritance = {}
        for state, name in ((1, 'N'), (-1, 'G'), (0, 'intermediate')):
            group = {a: f for a, f in families.items() if f['mother'][j]==state}
            departures = set(refs[-1]['departures'][j])
            inheritance[name] = dict(mothers=len(group), retained=(
                sum(not {a+'0', a+'1'}.intersection(departures) for a in group) if state else None))
        onset = suffix_onset([(t, m[j]) for t, m in trajectory])
        onset_row = next((r for r in rows if r['time']==onset), None)
        profiles[cue] = dict(
            sustained_onset=onset,
            log_concentration_sd_at_onset=(onset_row['log_concentration_sd'][j] if onset_row else None),
            endpoint_log_concentration_sd=end['log_concentration_sd'][j],
            end_counts=scoring.counts(marks[j]), inheritance=inheritance,
            addresses=dict(zip(end['addresses'], marks[j], strict=True)),
            **by_founder(marks[j], end['addresses'], np.asarray(end['conductance'])))
    return dict(profiles=profiles, audited=audited, chemistry_audit=refs,
                families=families, last_cleavage=mechanics[-1]['time'],
                final_cells=end['cells'], final_tissue=end['tissue'],
                shape=[dict(time=r['time'], **r['tissue']) for r in rows if r['tissue'] is not None])


def compare_shape(on, off):
    def late(rows):
        return {r['time']: r for r in rows if r['time']>=pilot.LATE-1e-10}

    b, a = late(on), late(off)
    if b.keys()!=a.keys() or len(b)!=round((pilot.END-pilot.LATE)/pilot.original.SAMPLE)+1:
        raise ValueError('Shape scores require every paired late observation')
    times = sorted(b)
    axes = [b[t]['principal_axis'] for t in times]
    rotations = [axial_angle(axes[0], axis) for axis in axes]
    ratio = np.asarray([b[t]['tensor_axis_ratio'] for t in times])
    excess = [b[t]['tensor_axis_ratio']-a[t]['tensor_axis_ratio'] for t in times]
    max_rotation = max(rotations) if all(v is not None for v in rotations) else None
    spread = float(np.ptp(ratio)/ratio.mean())
    checks = dict(ratio=ratio.min()>=CRITERIA['axis_ratio_min'],
                  axis=max_rotation is not None,
                  rotation=max_rotation is not None and max_rotation<=CRITERIA['axis_rotation_max_degrees'],
                  late_range=spread<=CRITERIA['late_ratio_relative_range_max'],
                  excess=min(excess)>=CRITERIA['feedback_axis_ratio_excess_min'])
    return dict(checks={k: bool(v) for k, v in checks.items()}, passes=all(checks.values()),
                ratio_range=[float(ratio.min()), float(ratio.max())], relative_late_range=spread,
                excess_range=[min(excess), max(excess)], endpoint_excess=excess[-1],
                max_rotation_degrees=max_rotation)


def summarize(reports):
    control = reports['control']
    one, two = (reports[s]['profiles'][s]['addresses'] for s in ('plus', 'minus'))
    reversals = sorted(a for a in one if one[a]*two[a]==-1)
    audited_reversal = bool(reversals and reports['plus']['audited'] and reports['minus']['audited'])
    pairs = {}
    for cue in pilot.original.ARMS:
        branch = reports[cue]
        shape = compare_shape(branch['shape'], control['shape'])
        on, off = branch['profiles'][cue], control['profiles'][cue]
        outcome = (branch['audited'] and control['audited'] and on['sustained_onset'] is not None
                   and all(on['inheritance'][key]['retained']>0 for key in ('N', 'G')))
        a = {cell['address']: cell for cell in control['final_cells']}
        b = {cell['address']: cell for cell in branch['final_cells']}
        cell_deltas = {address: b[address]['axis_ratio']-a[address]['axis_ratio'] for address in b}
        median_delta = {}
        for state, key in ((1, 'N'), (-1, 'G'), (0, 'intermediate')):
            values = [value for address, value in cell_deltas.items() if on['addresses'][address]==state]
            median_delta[key] = float(np.median(values)) if values else None
        pairs[cue] = dict(shape=shape, retained_both_profiles=outcome,
            candidate_joint_result=bool(cue!='zero' and outcome and audited_reversal and shape['passes']),
            median_cell_axis_ratio_change=median_delta,
            changed_endpoint_profiles=sorted(a for a in on['addresses']
                if on['addresses'][a]!=off['addresses'][a]))
    return dict(history=pilot.SEED, cue_reversed_addresses=reversals, pairs=pairs, branches=reports)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--wait', action='store_true')
    args = parser.parse_args()
    E.write_json(ROOT/'scoring-registration.json', dict(code=E.sha(Path(__file__)),
                 protocol=E.sha(pilot.PROTOCOL), shape_criteria=CRITERIA, chemistry_steps=STEPS,
                 classification=E.sha(Path(scoring.__file__)),
                 amount_integrator=E.sha(Path(scoring.advance.__code__.co_filename))))
    pending, tasks = set(pilot.BRANCHES), {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        while pending:
            for branch in sorted(pending):
                if (ROOT/branch/'complete.json').is_file():
                    tasks[branch] = pool.submit(branch_report, branch)
            pending.difference_update(tasks)
            status = E.R.read(ROOT/'status.json')
            if pending:
                if not args.wait or status['stage']=='failed':
                    raise SystemExit(f'Incomplete pilot branches: {sorted(pending)}')
                time.sleep(30)
        reports = {branch: task.result() for branch, task in tasks.items()}
    E.write_json(ROOT/'comparison.json', summarize(reports))


if __name__=='__main__':
    main()
