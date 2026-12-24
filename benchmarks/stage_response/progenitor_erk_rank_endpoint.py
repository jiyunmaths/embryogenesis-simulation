"""Held-out experimental marker forecasts from a single ERK-KTR observation."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.stats import rankdata

from benchmarks.stage_response.progenitor_erk_reporter_precision import DATA, HASHES

ROOT = Path(__file__).resolve().parents[2]
REVIEW = ROOT / 'archive/study-reviews/2026-11-23-progenitor-erk-rank-endpoint'
STAGES = ('32_64', '64_128')
CLASSES = ('EPI', 'DP', 'PrE')
FLAGS = {'Mitosis', 'Apoptosis', 'Bad Segmentation'}


def cohort(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != HASHES['Lineage_2hr.csv']:
        raise ValueError('Lineage table differs from the pinned release')
    frames = {0: {}, 115: {}}
    with path.open(newline='') as handle:
        bookends = [r for r in csv.DictReader(handle) if r['TimeM'] in ('0', '115')]
    starts = {(r['Embryo.Id'], r['MtUniqueID']) for r in bookends
              if r['TimeM'] == '0' and r['TE.ICM'] == 'ICM'}
    for r in bookends:
        key = (r['Embryo.Id'], r['MtUniqueID'])
        if key not in starts:
            continue
        t = int(r['TimeM'])
        if key in frames[t]:
            raise ValueError(f'Duplicate {key} at {t}')
        frames[t][key] = r
    rows = []
    by_embryo = defaultdict(list)
    for key, r in sorted(frames[0].items()):
        if r['TE.ICM'] != 'ICM':
            continue
        flags = set(r['Label'].split(';'))
        value = float(r['Value'])
        row = dict(embryo=key[0], track=key[1], stage=r['Stage'], rank=None,
                   primary=None, annotated=None, reason='invalid first frame')
        rows.append(row)
        if flags & FLAGS or not (math.isfinite(value) and value > 0):
            continue
        by_embryo[key[0]].append((row, value))
        if r['Identity'] in CLASSES and 'DN' not in flags:
            row['annotated'] = r['Identity']
        end = frames[115].get(key)
        if end is None:
            row['reason'] = 'track absent at minute 115'
        elif end['TE.ICM'] != 'ICM':
            row['reason'] = 'final track outside ICM'
        elif set(end['Label'].split(';')) & (FLAGS | {'DN'}):
            row['reason'] = 'flagged final annotation'
        elif end['Identity'] not in CLASSES:
            row['reason'] = 'unassigned final ICM marker class'
        else:
            row.update(primary=end['Identity'], reason='scored')
    for entries in by_embryo.values():
        values = [v for _, v in entries]
        ranks = 2 * (rankdata(values) - .5) / len(entries) - 1
        for (row, _), rank in zip(entries, ranks, strict=True):
            row['rank'] = float(rank)
    return rows


def arrays(rows, field):
    ids, group, counts = np.unique([r['embryo'] for r in rows], return_inverse=True,
                                   return_counts=True)
    stage = np.array([STAGES.index(r['stage']) for r in rows])
    label = np.array([CLASSES.index(r[field]) for r in rows])
    rank = np.array([r['rank'] for r in rows])
    return ids, group, 1 / counts[group], stage, label, rank


def softmax(logits):
    p = np.exp(logits - logits.max(axis=1, keepdims=True))
    return p / p.sum(axis=1, keepdims=True)


def fit(stage, rank, label, weights, n_stages):
    # Each stage receives 0.5 pseudo-count per class at rank zero.
    stage_matrix = np.eye(n_stages)[stage]
    design = np.column_stack([stage_matrix, rank])
    prior = np.column_stack([np.eye(n_stages), np.zeros(n_stages)])
    x = np.vstack([design, prior])
    target = np.vstack([np.eye(3)[label] * weights[:, None], np.full((n_stages, 3), .5)])
    mass = target.sum(axis=1, keepdims=True)
    base_counts = stage_matrix.T @ target[:len(label)] + .5
    base = base_counts / base_counts.sum(axis=1, keepdims=True)

    def loss(params):
        beta = params.reshape(-1, 3)
        p = softmax(x @ beta)
        value = -np.sum(target * np.log(p)) + .5 * np.sum(beta[-1] ** 2)
        grad = x.T @ (mass * p - target)
        grad[-1] += beta[-1]
        return value, grad.ravel()

    init = np.vstack([np.log(base), np.zeros(3)])
    opt = minimize(loss, init.ravel(), jac=True, method='L-BFGS-B',
                   options={'gtol': 1e-8, 'ftol': 1e-14})
    # Near a stationary point the line search can stop at machine precision.
    if not np.all(np.isfinite(opt.x)) or not np.all(np.abs(opt.jac) <= 5e-6):
        raise RuntimeError(f'Unresolved multinomial fit: {opt.message}, gradient {opt.jac}')
    return base, opt.x.reshape(n_stages + 1, 3)


def cv(group, weight, stage, label, rank):
    n = len(label)
    predictions = np.empty((2, n, 3))
    for embryo in np.unique(group):
        test = group == embryo
        train = ~test
        base, beta = fit(stage[train], rank[train], label[train], weight[train], 2)
        predictions[0, test] = base[stage[test]]
        predictions[1, test] = softmax(beta[stage[test]] + rank[test, None] * beta[-1])
    return predictions


def loss_by_cell(predictions, label):
    return -np.log(predictions[:, np.arange(len(label)), label])


def evaluate(rows, field, permutations=0):
    ids, group, weight, stage, label, rank = arrays(rows, field)
    predictions = cv(group, weight, stage, label, rank)
    losses = loss_by_cell(predictions, label)
    brier = ((predictions - np.eye(3)[label]) ** 2).sum(axis=2)
    hit = np.argmax(predictions, axis=2) == label
    records, folds = [], []
    for i, embryo in enumerate(ids):
        take = group == i
        crosses = rank[take & (label == 2)][:, None] - rank[take & (label == 0)]
        folds.append(dict(embryo=str(embryo), stage=rows[np.flatnonzero(take)[0]]['stage'],
                          cells=int(take.sum()), logloss=losses[:, take].mean(axis=1).tolist(),
                          brier=brier[:, take].mean(axis=1).tolist(),
                          accuracy=hit[:, take].mean(axis=1).tolist(),
                          prerepi=float(np.mean((crosses > 0) + .5 * (crosses == 0))) if crosses.size else None))
    for j, r in enumerate(rows):
        records.append(dict(embryo=r['embryo'], track=r['track'], stage=r['stage'],
                            rank=r['rank'], truth=r[field], stage_probs=predictions[0,j].tolist(),
                            rank_probs=predictions[1,j].tolist()))
    foldloss = np.array([f['logloss'] for f in folds])
    gains = foldloss[:, 0] - foldloss[:, 1]
    rng = np.random.default_rng(2026112302)
    boots = rng.choice(gains, size=(4000, len(ids)), replace=True).mean(axis=1)
    directional = [r['prerepi'] for r in folds if r['prerepi'] is not None]
    summary = dict(embryos=len(ids), cells=len(rows), classes=dict(Counter(r[field] for r in rows)),
                   logloss=foldloss.mean(axis=0).tolist(), gain=float(gains.mean()),
                   gain_interval=np.quantile(boots, [.025, .975]).tolist(),
                   accuracy=np.mean([r['accuracy'] for r in folds], axis=0).tolist(),
                   brier=np.mean([r['brier'] for r in folds], axis=0).tolist(),
                   improved=int((gains > 0).sum()), directional_embryos=len(directional),
                   pre_above_epi=float(np.mean(directional)) if directional else None, by_stage={}, by_class={})
    for s in STAGES:
        select = [f['stage'] == s for f in folds]
        summary['by_stage'][s] = dict(embryos=sum(select), cells=sum(r['stage']==s for r in rows),
                                      gain=float(gains[select].mean()))
    for c, name in enumerate(CLASSES):
        mask = label == c
        groups = np.unique(group[mask])
        summary['by_class'][name] = dict(embryos=len(groups), cells=int(mask.sum()),
            logloss=np.mean([losses[:,mask & (group == i)].mean(axis=1) for i in groups],axis=0).tolist(),
            recall=np.mean([hit[:,mask & (group == i)].mean(axis=1) for i in groups],axis=0).tolist())
    null = []
    if permutations:
        rng = np.random.default_rng(2026112301)
        indices = [np.flatnonzero(group == i) for i in range(len(ids))]
        for _ in range(permutations):
            shuffled = rank.copy()
            for ix in indices:
                shuffled[ix] = rng.permutation(rank[ix])
            randomized = cv(group, weight, stage, label, shuffled)
            shuffle_loss = loss_by_cell(randomized, label)
            null.append(float(np.dot(weight, shuffle_loss[0] - shuffle_loss[1]) / len(ids)))
        p = (1 + int(np.sum(np.array(null) >= summary['gain']))) / (1 + permutations)
        summary.update(permutations=permutations, shuffle_p=p, null_mean=float(np.mean(null)),
                       null_interval=np.quantile(null, [.025, .975]).tolist(),
                       passed=bool(summary['gain'] > 0 and p <= .05))
    return summary, folds, records, null


def earlier_transfer(train, earlier):
    _, _, weight, _, label, rank = arrays(train, 'primary')
    base, beta = fit(np.zeros_like(label), rank, label, weight, 1)
    records = []
    for r in earlier:
        p = softmax(beta[:1] + r['rank'] * beta[-1])[0]
        records.append(dict(embryo=r['embryo'], track=r['track'], rank=r['rank'], truth=r['primary'],
                            stage_probs=base[0].tolist(), rank_probs=p.tolist()))
    if not records:
        return dict(cells=0), records
    loss = [-np.mean([np.log(r[k][CLASSES.index(r['truth'])]) for r in records])
            for k in ('stage_probs', 'rank_probs')]
    return dict(embryos=len(set(r['embryo'] for r in records)), cells=len(records),
                logloss=loss, gain=loss[0]-loss[1]), records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=DATA / 'Lineage_2hr.csv')
    parser.add_argument('--out', type=Path, default=REVIEW)
    args = parser.parse_args()
    roster = cohort(args.data)
    study, cases = {}, {}
    for field in ('primary', 'annotated'):
        cells = [r for r in roster if r[field] and r['stage'] in STAGES]
        result, folds, records, null = evaluate(cells, field, 999 if field == 'primary' else 0)
        study[field] = result
        cases[field] = dict(folds=folds, predictions=records, shuffled_gains=null)
    train = [r for r in roster if r['primary'] and r['stage'] in STAGES]
    early = [r for r in roster if r['primary'] and r['stage'] == '<32']
    study['earlier'], cases['earlier'] = earlier_transfer(train, early)
    study['primary_roster_by_stage'] = {s: dict(Counter(r['reason'] for r in roster if r['stage']==s))
                                        for s in (*STAGES, '<32')}
    study['class_order'] = list(CLASSES)
    study['sha256'] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in
                       (args.data, Path(__file__), ROOT/'docs/progenitor_erk_rank_endpoint_protocol.md')}
    args.out.mkdir(exist_ok=True, parents=True)
    for name, data in [('summary', study), ('predictions', cases), ('roster', roster)]:
        (args.out / (name + '.json')).write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
    print(json.dumps(study['primary'], indent=2))


if __name__ == '__main__':
    main()
