"""Reciprocal single-mother pulses on event-aligned 3D mechanical histories."""
import argparse
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.linalg import lu_factor, lu_solve

from embryo.reporting import write_json
from . import entry_cue_part_b as B
from .zygote_profile_persistence import ARMS, categories, source, WITHDRAW, END
from .zygote_persistence_seed import CASES, ROOT


OUTPUT = ROOT.parent / 'zygote-single-cell-pulse-v1'
PROTOCOL = B.REPO / 'docs/zygote_single_cell_pulse_protocol.md'
VARIANTS = {'primary': (.00375, 1), 'half_step': (.001875, 1), 'thin_geometry': (.00375, 2)}


def address_slot(address):
    if len(address) not in (5, 6):
        raise ValueError(f'Unexpected lineage address {address}')
    return int(address, 2) + (32 if len(address) == 6 else 0)


def preparations(case):
    geometry, chemistry, initial, origins, levels = source(case)
    names = ['_'.join(arm) for arm in ARMS]
    states, clamps, targets = list(initial), list(levels), []
    for side, index in (('plus', 0), ('minus', 4)):
        for i, address in enumerate(geometry['addresses']):
            origin = int(origins[index, i])
            level = np.zeros(32)
            level[i] = 8 if origin == 1 else .25
            names.append(f'{side}_{address}')
            targets.append((len(states), side, address, origin, index))
            states.append(initial[index])
            clamps.append(level)
    return geometry, chemistry, np.array(states), np.array(clamps).T, names, targets


def marker_derivatives(y, v, sensed, c):
    n, g = y[:2] / v
    return np.stack((v * c['alpha'] / (1 + (sensed * g / c['K']**2)**2) - y[0],
                     (v * sensed / (1 + n*n) - y[1]) / c['tau_g']))


def perceived_ligand(f, levels, replay_indices, blocked=None):
    if blocked is not None:
        if levels is not None or replay_indices is not None:
            raise ValueError('Overlapping ligand interventions')
        sensed = f.copy()
        sensed[blocked] = 0.
        return sensed
    if levels is not None:
        if replay_indices is not None:
            raise ValueError('Pulse and post-withdrawal replay overlap')
        return np.where(levels > 0, levels, f)
    if replay_indices is None:
        return f
    cells, arms, shams = replay_indices[:3]
    sensed = f.copy()
    sensed[cells, arms] = f[cells, shams]
    if len(replay_indices) == 4:
        sensed[cells, arms] *= replay_indices[3]
    return sensed


def advance(y, va, vb, ga, gb, q, u, c, levels, duration, max_dt, *, replay_indices=None,
            blocked=None, dose_observer=None, start_time=None, ligand_replay=None,
            ligand_observer=None):
    """Explicit midpoint for markers, implicit midpoint for stiff ligand exchange."""
    steps = max(1, int(np.ceil(duration / max_dt - 1.e-10)))
    if ligand_replay is not None:
        cells, trajectory = ligand_replay
        if (levels is not None or replay_indices is not None or blocked is not None
                or trajectory.shape != (steps, 2, len(cells), y.shape[2])):
            raise ValueError('Incompatible prescribed ligand trajectory')
    dt = duration / steps
    eye = np.eye(len(va))
    dv = ((vb - va) / steps)[:, None]
    v = va[:, None].copy()
    g = ga + .5 * (gb - ga) / steps
    dg = (gb - ga) / steps
    budget = np.zeros(y.shape[2])
    if blocked is not None:
        # Zero reception makes G amount obey pure exponential decay for nine time units.
        g_survival = np.exp(-dt / c['tau_g'])
    for step in range(steps):
        vm = v + .5 * dv
        capacity = c['eta'] * vm
        f = y[2] / (c['eta'] * v)
        senses = perceived_ligand(f, levels, replay_indices, blocked)
        if ligand_replay is not None:
            senses = f.copy()
            senses[cells] = trajectory[step, 0]
        half_markers = y[:2] + .5 * dt * marker_derivatives(y, v, senses, c)
        production = q[:, None] * half_markers[0] / vm / c['tau_f']
        # Negative transport generator acting on ligand amounts, with column capacities.
        loss = -c['length_squared'] * g.copy()
        diag = np.diag_indices_from(loss)
        loss[diag] += c['length_squared'] * g.sum(1) + u
        loss /= capacity.T
        loss[diag] += c['theta']
        loss /= c['tau_f']
        midpoint = lu_solve(lu_factor(eye + .5 * dt * loss, check_finite=False),
                            y[2] + .5 * dt * production, check_finite=False)
        fm = midpoint / capacity
        senses = perceived_ligand(fm, levels, replay_indices, blocked)
        if ligand_replay is not None:
            senses = fm.copy()
            senses[cells] = trajectory[step, 1]
        if ligand_observer is not None:
            ligand_observer(f, fm)
        if blocked is not None:
            next_g = y[1][blocked] * g_survival
        y[:2] += dt * marker_derivatives(half_markers, vm, senses, c)
        if blocked is not None:
            y[1][blocked] = next_g
        y[2] += 2 * (midpoint - y[2])
        budget += dt * (production -
                        (c['theta'] * midpoint + u[:, None] * fm) / c['tau_f']).sum(0)
        v += dv
        g += dg
        if dose_observer is not None:
            dose_observer(y, v[:,0], start_time+(step+1)*dt)
    return budget


def maxlog(a, b):
    return float(np.max(abs(np.log(a / b))))


def replay(case, variant, folder, *, sham_replay=False, sensing_off=False, dose_study=None):
    src = ROOT / case
    geom, c, initial, levels, names, targets = preparations(case)
    if sum((sham_replay, sensing_off, dose_study is not None)) > 1:
        raise ValueError('Choose one intervention per experiment')
    if sham_replay or sensing_off:
        from . import zygote_sham_ligand_replay as matched
    if sham_replay:
        initial, levels, names, replay_targets = matched.add_arms(initial, levels, names, targets)
    if sensing_off:
        from . import zygote_ligand_sensing_off as off
        initial, levels, names, pulse_off, sham_off = off.add_arms(initial, levels, names, targets)
    saved_arms = len(names)
    if dose_study is not None:
        initial, levels, names = dose_study.prepare(initial, levels, names, targets, c)
    samples = [B.read(src/'samples'/f'sample-{i:03}.json') for i in range(161)]
    times = np.array([s['time'] for s in samples])
    np.testing.assert_allclose(times, np.linspace(24, END, 161), atol=1e-10, rtol=0)
    np.testing.assert_allclose(initial[:8], samples[0]['y2'], atol=1e-12, rtol=0)
    if geom['ids'] != samples[0]['ids'] or geom['addresses'] != samples[0]['addresses']:
        raise ValueError('Source lineage order changed')
    lookup = {}
    for s in samples:
        for key, addr in zip(s['ids'], s['addresses'], strict=True):
            if lookup.setdefault(key, addr) != addr:
                raise ValueError('Changed address for a cell')
    readouts = np.full((len(times), saved_arms, 3, 96), np.nan)
    born = {}
    max_dt, stride = VARIANTS[variant]
    scales = np.array([1, 1, c['eta']])[:, None, None]
    y = np.ascontiguousarray(initial.transpose(1, 2, 0) *
                             scales * np.array(geom['volumes'])[None, :, None])
    initial_ligand = y[2].sum(0)
    budget = np.zeros(len(names))
    errors = Counter()
    written = np.zeros(len(times), bool)

    def observe_error(values, reference, kind):
        if np.any(values <= 0) or not np.isfinite(values).all():
            raise FloatingPointError('Nonpositive or nonfinite concentrations')
        values = values[:8]
        errors[kind+'_max_log'] = max(errors[kind+'_max_log'], maxlog(values, reference))
        errors[kind+'_label_disagreements'] += int(np.sum(categories(values, c) != categories(reference, c)))

    with np.load(src/'moving-latest.npz') as z:
        events = B.json.loads(str(z['reg_metadata']))['events']
        if len(events) != 32 or int(z['native_epoch_count']) != 33:
            raise ValueError('Missing actual abscissions')
        for j in range(33):
            ids = z[f'native_ids_{j}'].tolist()
            nt, nv, ng = (z[f'native_{key}_{j}'] for key in ('times', 'v', 'g'))
            knots = {round(t, 12): (v, g) for t, v, g in zip(nt, nv, ng, strict=True)}
            rows = {round(s['time'], 12): i for i, s in enumerate(samples) if s['ids'] == ids}
            for t, i in rows.items():
                if i % stride == 0 or i in (40, 160):
                    s = samples[i]
                    knots.setdefault(t, (np.array(s['volumes']), np.array(s['conductance'])))
            tk = sorted(knots)
            vks, gks = zip(*(knots[t] for t in tk))
            breaks = sorted(set(tk) | set(rows))
            if breaks[0] != tk[0] or breaks[-1] != tk[-1]:
                raise ValueError('Unbracketed observation')
            q = np.array(events[j-1]['q_after'] if j else geom['q'])
            u = np.array(events[j-1]['u_after'] if j else geom['u'])
            slots = [address_slot(lookup[key]) for key in ids]
            donor_indices = (matched.donor_indices([lookup[key] for key in ids], replay_targets)
                             if sham_replay else None)
            if dose_study is not None:
                donor_indices = dose_study.route([lookup[key] for key in ids])
            blocked = (tuple(matched.donor_indices([lookup[key] for key in ids], pulse_off + sham_off)[:2])
                       if sensing_off else None)
            for k, t in enumerate(breaks):
                m = min(int(np.searchsorted(tk, t, side='right')) - 1, len(tk)-2)
                frac = (t - tk[m]) / (tk[m+1] - tk[m])
                v = (1-frac)*vks[m] + frac*vks[m+1]
                g = (1-frac)*gks[m] + frac*gks[m+1]
                if k:
                    budget += advance(y, last_v, v, last_g, g, q, u, c,
                                      levels if t <= WITHDRAW else None, t-breaks[k-1], max_dt,
                                      replay_indices=donor_indices if t > WITHDRAW else None,
                                      blocked=blocked if t > WITHDRAW else None,
                                      dose_observer=dose_study.observe if dose_study is not None and t > WITHDRAW else None,
                                      start_time=breaks[k-1])
                last_v, last_g = v, g
                if dose_study is not None and (t == WITHDRAW or (k == 0 and t > WITHDRAW)):
                    dose_study.observe(y, v, t)
                    if t == WITHDRAW:
                        dose_study.check_withdrawal(y)
                errors['ligand_budget'] = max(errors['ligand_budget'],
                                              float(abs(y[2].sum(0)-initial_ligand-budget).max()))
                if t in rows:
                    i = rows[t]
                    values = (y / (scales*v[None, :, None])).transpose(2, 0, 1)
                    readouts[i][:, :, slots] = values[:saved_arms]
                    written[i] = True
                    observe_error(values, np.array(samples[i]['y2']), 'sample')
            if j == 32:
                continue
            event = events[j]
            if ids != event['ids_before'] or abs(event['time'] - breaks[-1]) > 1e-10:
                raise ValueError('Misaligned division')
            after = event['ids_after']
            if after != z[f'native_ids_{j+1}'].tolist():
                raise ValueError('Wrong daughter order')
            transfer = np.array(event['transfer'])
            np.testing.assert_allclose(transfer.sum(0), 1., rtol=0, atol=1e-12)
            for key in ('q', 'u'):
                np.testing.assert_allclose(transfer @ event[key+'_before'], event[key+'_after'],
                                           rtol=1e-12, atol=1e-14)
            address = lookup[event['parent']]
            parent = ids.index(event['parent'])
            daughters = [after.index(next(key for key in after if lookup[key] == address+s)) for s in '01']
            values = (y / (scales*v[None, :, None])).transpose(2, 0, 1)
            pre = values[:, :, parent].copy()
            old = np.array(event['paths']['2']['before'])
            observe_error(values, old / (scales[:, :, 0]*v), 'prebirth')
            y = np.ascontiguousarray(transfer @ y)
            nv_after = np.array(event['volumes_after'])
            np.testing.assert_allclose(nv_after, z[f'native_v_{j+1}'][0], atol=1e-12, rtol=0)
            values = (y / (scales*nv_after[None, :, None])).transpose(2, 0, 1)
            old = np.array(event['paths']['2']['after'])
            observe_error(values, old / (scales[:, :, 0]*nv_after), 'birth')
            born[address] = (event['time'], pre, values[:, :, daughters].copy())
    if not written.all() or len(born) != 32:
        raise ValueError('Incomplete trajectories')
    families, totals = score(times, readouts, targets, born, c)
    report = dict(case=case, variant=variant, protocol_sha256=B.sha(PROTOCOL),
                  code_sha256=B.sha(Path(__file__)), source_run_sha256=B.sha(src/'moving.json'),
                  arms=names, audit=dict(errors), families=families, counts=totals)
    if dose_study is not None:
        return dose_study.finish(report, readouts)
    if sham_replay:
        matched.summarize(report, times, readouts, targets, replay_targets, born, c)
    if sensing_off:
        off.summarize(report, samples, readouts, targets, pulse_off, sham_off, born, c)
    folder.mkdir(parents=True, exist_ok=True)
    write_json(folder/f'{variant}.json', report)
    if variant == 'primary':
        np.savez_compressed(folder/'primary-trajectories.npz', times=times, arms=names,
                            addresses=[format(i,'05b') for i in range(32)]+[format(i,'06b') for i in range(64)],
                            concentrations=readouts)
    print(case, variant, report['counts'], dict(errors), flush=True)
    return report


def score(times, values, targets, born, c):
    labels = categories(values, c)
    families, totals = {}, {}
    for arm, side, addr, origin, sham in targets:
        t, pre, newborn = born[addr]
        mom = address_slot(addr)
        children = [address_slot(addr+s) for s in '01']
        marks = np.searchsorted(times, [t+1-1e-10, t+3-1e-10, END-1.e-10])
        if max(marks) >= len(times):
            raise ValueError('Incomplete daughter follow-up')
        w = int(labels[40, arm, mom])
        before = int(categories(pre[arm, :, None], c)[0])
        profiles = labels[marks, arm][:, children]
        sham_profiles = labels[marks, sham][:, children]
        downstream = values[marks, arm][:, :, children]
        other = [i for i in range(32, 96) if i not in children]
        row = dict(origin=origin, withdrawal=w, birth_time=t, before_division=before,
                   newborn=categories(newborn[arm], c), observation_times=times[marks],
                   daughters=profiles, daughter_NGF=downstream, sham_daughters=sham_profiles,
                   untreated_daughters_different_at_end=int(np.sum(labels[-1, arm, other] != labels[-1, sham, other])))
        families[f'{side}_{addr}'] = row
        key = f"{side}_{'N_to_G' if origin == 1 else 'G_to_N'}"
        counts = totals.setdefault(key, Counter())
        counts.update(families=1, switched=int(w == -origin), original_at_withdrawal=int(w == origin),
                      intermediate_at_withdrawal=int(w == 0), sham_both_original=int(np.all(sham_profiles == origin)),
                      maternal_return_before_birth=int(w == -origin and before == origin),
                      both_sustained_original=int(w == -origin and np.all(profiles == origin)),
                      both_sustained_switched=int(w == -origin and np.all(profiles == -origin)),
                      both_end_original=int(np.all(profiles[-1] == origin)),
                      both_end_switched=int(np.all(profiles[-1] == -origin)),
                      untreated_daughters_different_at_end=row['untreated_daughters_different_at_end'])
    return families, totals


def compare(a, b):
    discrepancies = Counter()
    max_log = 0.
    for key, f in a['families'].items():
        other = b['families'][key]
        for field in ('origin','withdrawal','before_division','newborn','daughters','sham_daughters',
                      'untreated_daughters_different_at_end'):
            discrepancies[field] += int(np.sum(np.asarray(f[field]) != np.asarray(other[field])))
        max_log = max(max_log, maxlog(np.asarray(f['daughter_NGF']), np.asarray(other['daughter_NGF'])))
    return dict(disagreements=discrepancies, max_daughter_log=max_log)


def assess(root):
    reports = {case:{variant:B.read(root/case/f'{variant}.json') for variant in VARIANTS} for case in CASES}
    checks = {f'{case}_{variant}':compare(group['primary'], group[variant]) for case, group in reports.items()
              for variant in ('half_step','thin_geometry')}
    checks['mechanical_clocks'] = compare(*(reports[case]['primary'] for case in CASES))
    audits = {case:{k:v['audit'] for k,v in group.items()} for case, group in reports.items()}
    agreement = all(not any(x['disagreements'].values()) and x['max_daughter_log'] < .01 for x in checks.values())
    controls = all(all(a[k] == 0 for k in a if k.endswith('disagreements')) and
                   all(a[k] < .01 for k in a if k.endswith('max_log')) and a['ligand_budget'] < 1e-8
                   for case in audits.values() for a in case.values())
    write_json(root/'comparison.json', dict(checks=checks, audits=audits, passed=agreement and controls,
               counts={case:group['primary']['counts'] for case, group in reports.items()}))
    print('Passed aggregate checks:', agreement and controls, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=[*CASES, 'assess'])
    parser.add_argument('--output', type=Path, default=OUTPUT)
    args = parser.parse_args()
    if args.case == 'assess':
        assess(args.output)
    else:
        for name in VARIANTS:
            replay(args.case, name, args.output/args.case)
