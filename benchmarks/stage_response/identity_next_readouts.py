"""Fixed observations for the crossed-history, later-birth and reverse-cue battery.

The input index contains computational paths. Rows and grouped counts preserve
chemical preparations as units; daughter cells, clocks and solvers are nested.
"""
from __future__ import annotations

from collections import defaultdict
import numpy as np

from embryo.noise_formation import activity_bands
from embryo.progenitor_formation import production_bounds


def bands(cfg, values):
    values = np.asarray(values)
    return activity_bands(values[..., 0], values[..., 1], production_bounds(cfg['parameters'])[:2])


def regeneration(case, wi, marker, origins, *, maximum_stock_origins=(), maximum_stock_at=150):
    """Counter-subtracted production relative to actual/allocated source stocks."""
    p = f'w{wi}_'; n = len(case[p+'capacities'])
    P = case[p+'state'][7*n:10*n].reshape(n, 3)[:, marker]
    result = {}
    for origin in origins:
        stock = np.asarray(case[p+f'marker_amount{origin}'])[:, marker].copy()
        if origin == maximum_stock_at:
            for extra in maximum_stock_origins:
                stock = np.maximum(stock, case[p+f'marker_amount{extra}'][:, marker])
        new = P-case[p+f'production_origin{origin}'][:, marker]
        result[str(origin)] = new/np.maximum(stock, 1e-300)
    return result


def target_observation(cfg, case, *, code, marker, windows, origins, maximum_stock_origins=()):
    codes, ratios, present = [], [], True
    minimum = np.inf
    for wi in windows:
        use = np.asarray(case[f'w{wi}_target'], bool)
        present = present and bool(use.any())
        codes.append(bands(cfg, case[f'w{wi}_GN'])[use].tolist())
        r = regeneration(case, wi, marker, origins, maximum_stock_origins=maximum_stock_origins)
        ratios.append({key: value[use].tolist() for key, value in r.items()})
        if use.any():
            minimum = min(minimum, *(float(np.min(value[use])) for value in r.values()))
    strict = present and all(all(value == code for value in row) for row in codes)
    regenerated = present and minimum >= cfg['limits']['new_production_ratio']
    return dict(present=present, strict=bool(strict), regenerated=bool(regenerated),
                retained_regenerated=bool(strict and regenerated), codes=codes,
                minimum_production_ratio=None if not np.isfinite(minimum) else minimum,
                production_ratios=ratios)


def _base(row):
    return {key: row[key] for key in ('context', 'source_clock', 'pi', 'solver')}


def replay_observation(cfg, task, G, N):
    g = target_observation(cfg, G, code=1, marker=0, windows=(0, 1), origins=(150,))
    n = target_observation(cfg, N, code=0, marker=1, windows=(0, 1), origins=(150,))
    B = production_bounds(cfg['parameters'])
    distances = []
    for wi in (0, 1):
        use = np.asarray(G[f'w{wi}_target'], bool)
        if not np.array_equal(use, N[f'w{wi}_target']):
            raise ValueError('Replay must compare the same inherited target descendants')
        delta = (G[f'w{wi}_GN']-N[f'w{wi}_GN'])/B[:2]
        distances.append(np.sqrt(np.mean(delta[use]**2, axis=-1)).tolist())
    return dict(_base(task), donor_origin=task['donor_origin'],
                conditional_memory=bool(g['retained_regenerated'] and n['retained_regenerated']),
                G_retention=g, N_retention=n, selected_GN_distances=distances,
                interpretation='Distinct initial intracellular states under identical spatially indexed evolving reception; receiver physical ligand has no reception edge.')


def inheritance_observation(cfg, task, case, no_birth):
    is_N = task['origin'] == 'pulse'; code, marker = (0, 1) if is_N else (1, 0)
    pre = target_observation(cfg, case, code=code, marker=marker, windows=(0,), origins=(200,))
    late = target_observation(cfg, case, code=code, marker=marker, windows=(1, 2), origins=(200, 225))
    scale = np.r_[production_bounds(cfg['parameters'])[:3], 1.]
    distances = []
    for wi in (1, 2):
        p = f'w{wi}_'; use = np.asarray(case[p+'target'], bool)
        if task['arm'] == 'native_no_birth':
            parent = np.arange(len(use))
        else:
            parent = np.asarray(case[p+'parent_index'], int)
        other = no_birth[p+'GNRE'][parent]
        d = np.sqrt(np.mean(((case[p+'GNRE']-other)/scale)**2, axis=-1))
        distances.append(d[use].tolist())
    fidelity = bool(late['retained_regenerated'] and all(all(v <= cfg['limits']['return_distance'] for v in a) for a in distances))
    return dict(_base(task), origin=task['origin'], arm=task['arm'],
                prebirth_established=pre['retained_regenerated'], prebirth=pre,
                late=late, established_inheritance=bool(pre['retained_regenerated'] and late['retained_regenerated']),
                no_birth_profile_fidelity=fidelity, selected_distances_to_no_birth=distances,
                interpretation='Conditional transmission through a conservative concentration-copy event, with active regeneration; not a calibrated biological division.')


def reverse_observation(cfg, task, sham, pulse):
    B = production_bounds(cfg['parameters']); scale = np.r_[B[:3], 1.]
    use = np.asarray(pulse['w0_target'], bool); eligible = bool(use.any())
    def alltarget(a): return bool(eligible and np.all(np.asarray(a)[use]))
    pc = np.stack([bands(cfg, pulse[f'w{wi}_GN']) for wi in range(3)])
    sc = np.stack([bands(cfg, sham[f'w{wi}_GN']) for wi in range(3)])
    delta = (pulse['w0_GN']-sham['w0_GN'])/B[:2]
    rms = np.sqrt(np.mean(delta**2, axis=-1)); floor = cfg['limits']['response_floor']
    effective = alltarget((pc[0] == 1) & (sc[0] == 0) & (delta[:, 0] >= floor) & (delta[:, 1] <= -floor) & (rms >= floor))
    late_sham = alltarget((sc[1:] == 0).all(0))
    g = target_observation(cfg, pulse, code=1, marker=0, windows=(1, 2), origins=(150, 125), maximum_stock_origins=(100,))
    n = target_observation(cfg, pulse, code=0, marker=1, windows=(1, 2), origins=(150, 125), maximum_stock_origins=(100,))
    distances = [np.sqrt(np.mean(((pulse[f'w{wi}_GNRE']-sham[f'w{wi}_GNRE'])/scale)**2, axis=-1))[use].tolist() for wi in (1, 2)]
    close = eligible and all(all(v <= cfg['limits']['return_distance'] for v in a) for a in distances)
    persistent = bool(effective and late_sham and g['retained_regenerated'])
    recovered = bool(effective and late_sham and n['retained_regenerated'] and close)
    category = ('no_target' if not eligible else 'ineffective_or_noncausal_instruction' if not effective else
                'persistent_regenerated_G' if persistent else 'regenerated_N_recovery' if recovered else 'mixed_or_unresolved')
    return dict(_base(task), target_parent=int(pulse['target_parent']), eligible=eligible,
                effective_instruction=effective, persistent_G=persistent, recovered_N=recovered,
                sham_N150=alltarget(sc[0] == 0), late_sham_N=late_sham,
                pulse_codes=pc[:, use].tolist(), sham_codes=sc[:, use].tolist(),
                directed_GN_delta150=delta[use].tolist(), distances_to_sham=distances,
                G_regeneration=g, N_regeneration=n, category=category)


def summarize(cfg, index, load_case):
    """Stream cases via ``load_case(index_row)``; never cache the full ensemble."""
    lookup = {}
    for row in index:
        common = (row['panel'], row['context'], row['source_clock'], row['pi'], row['solver'])
        extra = ((row['receiver_origin'], row['donor_origin']) if row['panel'] == 'replay' else
                 (row['origin'], row['arm']) if row['panel'] == 'inheritance' else (row['cue'],))
        key = common+extra
        if key in lookup: raise ValueError('Duplicate scientific/numerical path')
        lookup[key] = row
    replay_rows, inheritance_rows, reverse_rows = [], [], []
    for row in index:
        common = (row['panel'], row['context'], row['source_clock'], row['pi'], row['solver'])
        if row['panel'] == 'replay' and row['receiver_origin'] == 'sham':
            other = lookup[common+('pulse', row['donor_origin'])]
            replay_rows.append(replay_observation(cfg, row, load_case(row), load_case(other)))
        elif row['panel'] == 'inheritance':
            base = lookup[common+(row['origin'], 'native_no_birth')]
            inheritance_rows.append(inheritance_observation(cfg, row, load_case(row), load_case(base)))
        elif row['panel'] == 'reverse' and row['cue'] == 'sham':
            reverse_rows.append(reverse_observation(cfg, row, load_case(row), load_case(lookup[common+('pulse',)])))
    grouped = []
    for panel, rows, fields, outcomes in [
        ('replay', replay_rows, ('donor_origin',), ('conditional_memory',)),
        ('inheritance', inheritance_rows, ('origin', 'arm'), ('prebirth_established', 'established_inheritance', 'no_birth_profile_fidelity')),
        ('reverse', reverse_rows, (), ('eligible', 'effective_instruction', 'persistent_G', 'recovered_N'))]:
        groups = defaultdict(list)
        for row in rows:
            group = tuple(row[k] for k in ('context', 'source_clock', 'solver', *fields))
            groups[group].append(row)
        for key, use in sorted(groups.items()):
            out = dict(zip(('context', 'source_clock', 'solver', *fields), key))
            out.update(panel=panel, preparations=len(use))
            for outcome in outcomes:
                out[outcome+'_count'] = sum(bool(r[outcome]) for r in use)
                out[outcome+'_ids'] = [r['pi'] for r in use if r[outcome]]
            grouped.append(out)
    disagreements = []
    for panel, rows, fields, outcomes in [
        ('replay', replay_rows, ('donor_origin',), ('conditional_memory',)),
        ('inheritance', inheritance_rows, ('origin', 'arm'), ('prebirth_established', 'established_inheritance', 'no_birth_profile_fidelity')),
        ('reverse', reverse_rows, (), ('eligible', 'effective_instruction', 'persistent_G', 'recovered_N', 'category'))]:
        groups = defaultdict(list)
        for row in rows: groups[tuple(row[k] for k in ('context', 'pi', *fields))].append(row)
        for key, use in groups.items():
            mismatch = [name for name in outcomes if len({str(r[name]) for r in use}) > 1]
            if len(use) != 4 or mismatch:
                disagreements.append(dict(panel=panel, key=list(key), alternatives=len(use), fields=mismatch))
    return dict(replay_rows=replay_rows, inheritance_rows=inheritance_rows, reverse_rows=reverse_rows,
                grouped=grouped, selected_outcome_disagreements=disagreements,
                scope='Same24 source chemical preparations; inheritance first6 fixedIDs. No new zygotes, physical3D development or empirical identity validation.')
