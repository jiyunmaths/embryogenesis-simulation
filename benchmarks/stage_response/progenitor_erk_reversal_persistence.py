"""Follow the same GATA6-positive/NANOG-positive embryo pairs on five images."""
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response.progenitor_erk_rank_endpoint import FLAGS, REVIEW as ENDPOINT
from benchmarks.stage_response.progenitor_erk_reporter_precision import DATA, HASHES

ROOT = Path(__file__).resolve().parents[2]
REVIEW = ROOT / 'archive/study-reviews/2026-11-23-progenitor-erk-reversal-persistence'
TARGET = ROOT / 'archive/study-reviews/2026-11-23-progenitor-circuit-erk-order/unit_scores.json'
TIMES = (0, 5, 10, 15, 20)


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_inputs():
    table = DATA / 'Lineage_2hr.csv'
    roster = ENDPOINT / 'predictions.json'
    for path, expected in [(table, HASHES[table.name]), (roster, 'ab68fef46bca5008371dad48d232d32e608f83315f6c846cec6f24e8bfd480e7'),
                           (TARGET, '7ccd8c63d2ca7fe53fd2e58eddd28f492c282b11d753474da36cf5ccba113fd8')]:
        if checksum(path) != expected:
            raise ValueError(f'Changed input {path.name}')
    targets = json.loads(TARGET.read_text())['experiment']
    cells = json.loads(roster.read_text())['primary']['predictions']
    labels = defaultdict(lambda: defaultdict(list))
    series = {}
    for r in cells:
        if r['truth'] in ('EPI', 'PrE'):
            key = (r['embryo'], r['track'])
            if key in series:
                raise ValueError(f'Duplicate starting cell {key}')
            labels[key[0]][r['truth']].append(key[1])
            series[key] = np.full(len(TIMES), np.nan)
    seen = set()
    quality = defaultdict(Counter)
    with table.open(newline='') as f:
        for r in csv.DictReader(f):
            key = (r['Embryo.Id'], r['MtUniqueID'])
            t = int(r['TimeM'])
            if key not in series or t not in TIMES:
                continue
            if (key, t) in seen:
                raise ValueError(f'Duplicate observation {key} at {t}')
            seen.add((key, t))
            value = float(r['Value'])
            if r['TE.ICM'] != 'ICM':
                reason = 'outside ICM'
            elif FLAGS.intersection(r['Label'].split(';')):
                reason = 'quality flag'
            elif not np.isfinite(value) or value <= 0:
                reason = 'invalid ratio'
            else:
                reason = 'valid'
                series[key][TIMES.index(t)] = value
            quality[t][reason] += 1
    for t in TIMES:
        quality[t]['absent'] = sum((k, t) not in seen for k in series)
    if any(not np.isfinite(values[0]) for values in series.values()):
        raise ValueError('Missing a previously scored starting observation')
    return targets, labels, series, quality


def count(mask, eligible):
    return [int(np.count_nonzero(mask & eligible)), int(np.count_nonzero(eligible))]


def measures(signs):
    """Rows are fixed cell pairs. NaN is missing and zero is an observed tie."""
    known = np.isfinite(signs)
    reverse = signs < 0
    initial = reverse[:, 0]
    all_pairs = np.ones(len(signs), bool)
    rows = []
    for j in range(signs.shape[1]):
        prefix = slice(0, j + 1)
        complete = known[:, prefix].all(axis=1)
        persistent = reverse[:, prefix].all(axis=1)
        possible = (reverse[:, prefix] | ~known[:, prefix]).all(axis=1)
        rows.append(dict(
            at_time=count(reverse[:, j], initial & known[:, j]),
            uninterrupted=count(persistent, initial & complete),
            lower=count(persistent, initial), upper=count(possible, initial),
            all_lower=count(persistent, all_pairs), all_upper=count(possible, all_pairs),
            all_complete_persistent=count(persistent, complete),
            all_at_time=count(reverse[:, j], known[:, j]),
        ))
    eligible = initial & known.all(axis=1)
    positive_seen = (signs > 0).any(axis=1)
    returned = eligible & reverse[:, -1] & positive_seen
    tie_return = eligible & reverse[:, -1] & ~positive_seen & (signs == 0).any(axis=1)
    return rows, dict(always=int((eligible & reverse.all(axis=1)).sum()), returned=int(returned.sum()),
                      tie_then_reversed=int(tie_return.sum()), ended_positive=int((eligible & (signs[:, -1] > 0)).sum()),
                      ended_tied=int((eligible & (signs[:, -1] == 0)).sum()), complete=int(eligible.sum()),
                      incomplete=int((initial & ~eligible).sum()))


def aggregate(fractions):
    counts = np.array(fractions, dtype=int).reshape(-1, 2)
    valid = counts[counts[:, 1] > 0]
    values = valid[:, 0] / valid[:, 1]
    result = dict(yes=int(counts[:, 0].sum()), eligible=int(counts[:, 1].sum()),
                  embryos=len(values), mean=None, interval=None)
    if len(values):
        # Match the embryo draws for all metrics that share an eligible cohort.
        rng = np.random.default_rng(2026112304)
        boot = rng.choice(values, size=(10000, len(values))).mean(axis=1)
        result.update(mean=float(values.mean()), interval=np.quantile(boot, [.025,.975]).tolist())
    return result


def shuffled_control(groups, iterations=4999):
    rng = np.random.default_rng(2026112305)
    null = np.zeros(iterations)
    observed = []
    exchangeable = 0
    for g, n in groups:
        g, n = g[np.isfinite(g).all(axis=1)], n[np.isfinite(n).all(axis=1)]
        initial = g[:, None, 0] < n[None, :, 0]
        if not initial.any():
            continue
        # Permute cells independently within each class, preserving each follow-up vector.
        reversed_followup = (g[:, None, 1:] < n[None, :, 1:]).all(axis=2)
        observed.append(reversed_followup[initial].mean())
        exchangeable += int(len(g) > 1 or len(n) > 1)
        gix, nix = np.nonzero(initial)
        for j in range(iterations):
            ig, inn = rng.permutation(len(g)), rng.permutation(len(n))
            null[j] += reversed_followup[ig[gix], inn[nix]].sum() / len(gix)
    if not observed:
        return dict(eligible_embryos=0)
    observed_mean = float(np.mean(observed))
    null /= len(observed)
    exceed = int(np.count_nonzero(null >= observed_mean - 1e-14))
    return dict(eligible_embryos=len(observed), exchangeable_embryos=exchangeable, observed=observed_mean,
                shuffled_mean=float(null.mean()), shuffled_interval=np.quantile(null, [.025,.975]).tolist(),
                exceedances=exceed, iterations=iterations, one_sided_p=(exceed + 1) / (iterations + 1))


def main():
    targets, labels, series, quality = read_inputs()
    unit_rows, pairs, controls = [], [], []
    for target in targets:
        embryo = target['embryo']
        g_ids, n_ids = (sorted(labels[embryo][c]) for c in ('PrE', 'EPI'))
        g, n = (np.array([series[embryo, k] for k in ids]).reshape(-1, len(TIMES)) for ids in (g_ids, n_ids))
        diff = g[:, None, :] - n[None, :, :]
        signs = np.sign(diff).reshape(-1, len(TIMES))
        if (len(signs), int((signs[:,0] > 0).sum()), int((signs[:,0] == 0).sum())) != (
                target['pairs'], target['wins'], target['ties']):
            raise ValueError(f'First-frame recount failed for {embryo}')
        times, paths = measures(signs)
        if sum(paths[k] for k in ('always', 'returned', 'tie_then_reversed', 'ended_positive', 'ended_tied')) != paths['complete']:
            raise ValueError(f'Complete paths do not reconcile for {embryo}')
        unit_rows.append(dict(embryo=embryo, stage=target['stage'], times=times, paths=paths))
        for i, g_id in enumerate(g_ids):
            for j, n_id in enumerate(n_ids):
                pairs.append(dict(embryo=embryo, gata6=g_id, nanog=n_id,
                                  g_minus_n=[float(v) if np.isfinite(v) else None for v in diff[i,j]]))
        controls.append((g, n))
    times = {t:{key:aggregate([u['times'][j][key] for u in unit_rows])
                for key in unit_rows[0]['times'][j]} for j,t in enumerate(TIMES)}
    paths = {key:sum(u['paths'][key] for u in unit_rows) for key in unit_rows[0]['paths']}
    control = shuffled_control(controls)
    observed = times[20]['uninterrupted']['mean']
    if observed is not None and not np.isclose(control['observed'], observed, rtol=0, atol=1e-14):
        raise ValueError('Shuffled control baseline differs from the primary estimate')
    report = dict(times=times, paths=paths, shuffled=control, single_positive_cell_quality=quality,
                  hashes={p.name:checksum(p) for p in (DATA/'Lineage_2hr.csv', ENDPOINT/'predictions.json',
                          TARGET, Path(__file__), ROOT/'docs/progenitor_erk_reversal_persistence_protocol.md')})
    REVIEW.mkdir(exist_ok=True, parents=True)
    for name, obj in [('summary', report), ('embryos', unit_rows), ('pairs', pairs)]:
        (REVIEW / (name+'.json')).write_text(json.dumps(obj, indent=1, allow_nan=False)+'\n')
    for t, row in times.items():
        print(t, row['at_time'], row['uninterrupted'])
    print(paths, control)


if __name__ == '__main__':
    main()
