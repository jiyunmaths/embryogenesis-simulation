"""Reference model against the Saiz calibration litters under three readings (desk analysis, post hoc, no new runs).

Reads the prepared calibration files (never the late litters) and the w15 run files of commitment-graded-v1.

    benchmark   embryos: EPI / all ICM cells (the benchmark's p_epi);   model: NANOG-high / all cells
    decided     embryos: EPI / (EPI + PrE);                             model: NANOG-high / (NANOG-high + GATA6-high)
    inner       embryos: as benchmark;                                  model: inner cells only

For each reading: per-litter control, treated and effect, the effect error, and the error a perfect model would be
expected to score from embryo and cell sampling alone (two-stage bootstrap).
"""
import json
from pathlib import Path

import numpy as np

from benchmarks import saiz_coupled_calibration as base

RUNS = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/commitment-graded-v1/runs')
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/reference-model-v1')
LITTERS, SEEDS = list(base.LITTERS), base.SEEDS


def embryo_counts():
    embryos = json.loads((base.DATA / 'calibration_embryos.json').read_text())
    records = [r for r in json.loads((base.DATA / 'split.json').read_text())['records'] if r['split'] == 'calibration']
    out = {}
    for l in LITTERS:
        for arm, tr in (('control', 'Control'), ('treated', 'PD03_1')):
            c = [embryos[r['Embryo_ID']]['counts'] for r in records if r['Experiment'] == l and r['Treatment'] == tr]
            out[l, arm] = np.array([[x.get('EPI', 0), x.get('PRE', 0), x.get('DP', 0) + x.get('DN', 0)] for x in c])
    return out


def embryo_value(a, reading):
    """Mean over embryos of the epiblast fraction under a reading; a: rows (EPI, PrE, undecided)."""
    den = a[:, :2].sum(1) if reading == 'decided' else a.sum(1)
    return float((a[:, 0] / den).mean())


def model_counts():
    out = {}
    for l in LITTERS:
        end = base.window(l)[1]
        for arm, tag in (('control', 'control'), ('treated', l)):
            rows = []
            for k in SEEDS:
                run = json.loads((RUNS / f'w15-{tag}-{k}.json').read_text())
                c = next(x for x in run['cells'] if abs(x['t'] - end) < 1e-9)
                lab, inn = np.array(c['labels']), np.array(c['inner'], bool)
                rows.append([(lab == 1).sum(), (lab == -1).sum(), (lab == 0).sum(), (lab[inn] == 1).sum(), (lab[inn] == -1).sum(), (lab[inn] == 0).sum()])
            out[l, arm] = np.array(rows)
    return out


def model_value(m, reading):
    if reading == 'inner':
        return float((m[:, 3] / m[:, 3:].sum(1)).mean())
    den = m[:, :2].sum(1) if reading == 'decided' else m[:, :3].sum(1)
    return float((m[:, 0] / den).mean())


def floor(emb, reading, draws=20000, seed=20261209):
    """Expected effect error of a model that predicts the observed means exactly, under resampling of embryos and cells."""
    rng = np.random.default_rng(seed)
    total = np.zeros(draws)
    for l in LITTERS:
        diff = 0.
        for arm, sign in (('treated', 1.), ('control', -1.)):
            a = emb[l, arm]
            k = a[rng.integers(0, len(a), (draws, len(a)))]
            den = k[..., :2].sum(2) if reading == 'decided' else k.sum(2)
            p = k[..., 0] / den
            diff = diff + sign * ((rng.binomial(den, p) / den).mean(1) - embryo_value(a, reading))
        total += abs(diff) / len(LITTERS)
    return dict(mean=float(total.mean()), p05=float(np.percentile(total, 5)), p95=float(np.percentile(total, 95)))


def main():
    emb, mod = embryo_counts(), model_counts()
    out = {}
    for reading in ('benchmark', 'decided', 'inner'):
        rows, errs = {}, []
        for l in LITTERS:
            oc, ot = (embryo_value(emb[l, a], 'decided' if reading == 'decided' else 'benchmark') for a in ('control', 'treated'))
            mc, mt = (model_value(mod[l, a], reading) for a in ('control', 'treated'))
            rows[l] = dict(observed=[oc, ot, ot - oc], model=[mc, mt, mt - mc], errors=[mc - oc, mt - ot, (mt - mc) - (ot - oc)])
            errs.append(abs(rows[l]['errors'][2]))
        out[reading] = dict(litters=rows, effect_error=float(np.mean(errs)), control_error=float(np.mean([abs(rows[l]['errors'][0]) for l in LITTERS])),
                            floor=floor(emb, 'decided' if reading == 'decided' else 'benchmark'))
    und = {l: {a: float((emb[l, a][:, 2] / emb[l, a].sum(1)).mean()) for a in ('control', 'treated')} for l in LITTERS}
    out['embryo_undecided'] = und
    out['model_undecided'] = {l: {a: float((mod[l, a][:, 2] / mod[l, a][:, :3].sum(1)).mean()) for a in ('control', 'treated')} for l in LITTERS}
    out['model_inner_cells'] = {l: {a: mod[l, a][:, 3:].sum(1).tolist() for a in ('control', 'treated')} for l in LITTERS}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'comparison.json').write_text(json.dumps(out, indent=1))
    for reading in ('benchmark', 'decided', 'inner'):
        r = out[reading]
        print(f"\n{reading}: effect error {100 * r['effect_error']:.2f} points, mean control error {100 * r['control_error']:.2f}; "
              f"perfect-model floor {100 * r['floor']['mean']:.2f} ({100 * r['floor']['p05']:.1f}-{100 * r['floor']['p95']:.1f})")
        for l in LITTERS:
            x = r['litters'][l]
            print('  ', l, 'observed', ' '.join(f'{v:.3f}' for v in x['observed']), '| model', ' '.join(f'{v:.3f}' for v in x['model']),
                  '| errors', ' '.join(f'{v:+.3f}' for v in x['errors']))
    print('\nundecided fraction, embryos (control, treated):', {l: [round(v, 3) for v in und[l].values()] for l in LITTERS})
    print('undecided fraction, model:', {l: list(out['model_undecided'][l].values()) for l in LITTERS})
    print('model inner cells per run:', out['model_inner_cells'])


if __name__ == '__main__':
    main()
