"""Independent rank-sum recount, plus a figure of the experimental units."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import rankdata

from benchmarks.stage_response.progenitor_circuit_erk_order import DATA, EXPERIMENT, REVIEW, sha


def rank_sum(erk, high_g, high_n):
    # Mann–Whitney U calculated from pooled midranks instead of a pair matrix.
    g, n = erk[high_g], erk[high_n]
    if min(len(g), len(n)) == 0:
        return None
    ranks = rankdata(np.r_[g, n])
    u = ranks[:len(g)].sum() - len(g) * (len(g) + 1) / 2
    return float(u / (len(g) * len(n)))


def main():
    rows = json.loads((REVIEW / 'unit_scores.json').read_text())
    report = json.loads((REVIEW / 'summary.json').read_text())
    with np.load(DATA / 'snapshots.npz') as data:
        ai = int(np.flatnonzero(data['ages'] == 50)[0])
        ti = 1 + int(np.flatnonzero(data['half_lives'] == 2.3)[0])
        si = int(np.flatnonzero(data['spread'] == 0.)[0])
        first = data['state'][0, ai, 0, si]
        final = data['state'][0, ai, ti, si]
        bg, bn = data['bounds'][:2]
    saved = rows['circuit']['age50_H2.3_spread0.0_level0_strict_all']
    model = []
    retained_pairs = 0
    for x, end, row in zip(first, final, saved, strict=True):
        g = (end[:, 0] >= .8*bg) & (end[:, 1] <= .1*bn)
        n = (end[:, 1] >= .8*bn) & (end[:, 0] <= .1*bg)
        v = rank_sum(x[:, 3], g, n)
        assert v == row['score']
        if v is not None:
            assert rank_sum(-x[:, 3], g, n) == 1 - v
            assert rank_sum(np.ones(len(g)), g, n) == .5
            model.append(v)
        retained_pairs += int(np.sum(g & (x[:, 0] >= .8*bg) & (x[:, 1] <= .1*bn))
                              * np.sum(n & (x[:, 1] >= .8*bn) & (x[:, 0] <= .1*bg)))
    assert retained_pairs == report['scenario']['age50_H2.3_spread0.0_level0_strict_already']['pairs']
    exp_cells = json.loads(EXPERIMENT.read_text())['primary']['predictions']
    experimental = []
    for row in rows['experiment']:
        cells = [c for c in exp_cells if c['embryo'] == row['embryo']]
        marker = np.array([c['truth'] for c in cells])
        erk = np.array([c['rank'] for c in cells])
        v = rank_sum(erk, marker == 'PrE', marker == 'EPI')
        assert v == row['score']
        if v is not None:
            experimental.append(v)
    assert sha(DATA/'snapshots.npz') == report['snapshot_hash']
    assert np.isclose(np.mean(model) - np.mean(experimental), report['difference'])
    (REVIEW / 'audit.json').write_text(json.dumps(dict(checked_preparations=len(saved),
        checked_embryos=len(rows['experiment']), model=float(np.mean(model)),
        experiment=float(np.mean(experimental)), already_separated_pairs=retained_pairs,
        model_reversal_and_tie_checks='passed'), indent=2) + '\n')

    fig, ax = plt.subplots(figsize=(8.2, 3.1), layout='constrained')
    for i, (scores, interval, color) in enumerate([(experimental, report['embryo_interval'], '#20737c'),
                                                   (model, report['model_interval'], '#87502c')]):
        ordered = sorted(scores)
        ax.scatter(np.asarray(ordered)*100, i + np.linspace(-.14, .14, len(scores)),
                   color=color, s=25, alpha=.85)
        ax.plot(np.array(interval)*100, [i+.28]*2, color=color, lw=2)
        ax.scatter(100*np.mean(scores), i+.28, marker='D', color=color, s=48)
    ax.axvline(50, color='#888888', ls=':', zorder=0)
    ax.set(xlim=(-3,103), ylim=(1.48,-.42), yticks=[0,1],
           yticklabels=['Mouse embryos (17)','Circuit preparations (10)'],
           xlabel='Pairs with higher starting ERK in the later GATA6-positive cell (%)')
    ax.spines[['right','top']].set_visible(False)
    fig.savefig(REVIEW / 'erk_order_comparison.png', dpi=160)
    plt.close(fig)


if __name__ == '__main__':
    main()
