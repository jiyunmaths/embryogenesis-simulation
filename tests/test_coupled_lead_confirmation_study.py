"""coupled-lead-confirmation-v1: the frozen configuration equals the exploratory arms it confirms; the job list; the
signal windows; the readings and the scorer on made-up run records (no model run, no outcome)."""
import copy

import numpy as np

from benchmarks import coupled_lead_confirmation as m
from benchmarks import explore_retention as x


def test_configuration_is_the_exploratory_lead():
    k2 = x.BATCHES['k2']
    assert m.options('control') == k2['layer_combo'] == m.options('control_repeat')
    assert m.options('block_032514_R4') == k2['block_032514_R4_layer_combo'] and m.options('block_051514_R3') == k2['block_051514_R3_layer_combo']
    assert m.options('control_fine') == dict(k2['layer_combo'], dt=.0625)
    assert {k: v for k, v in m.CONFIG.items() if k not in ('cav_n', 'part', 'part_from')} == x.BATCHES['m2']['lead']
    assert m.LITTERS == {l: w[0] for l, w in x.C1_WINDOWS.items()} and m.END == 27. and m.DT == .125


def test_jobs_and_windows():
    jobs = m.jobs()
    assert len(jobs) == 23 == len({m.name(j) for j in jobs})
    count = lambda arm: sum(j['arm'] == arm for j in jobs)
    assert count('control') == count('block_032514_R4') == count('block_051514_R3') == 5
    assert count('block_041114_R5') == count('block_072814_R3P') == count('control_repeat') == count('control_fine') == 2
    assert not set(m.SEEDS) & {1311, 1312, 1313, 1314, 1315, 1316, 1401, 1402} and set(m.SUBSET) <= set(m.SEEDS)
    assert m.windows() == ((16., 1e9, 1.15, 0.),) and m.windows(19.) == ((16., 19., 1.15, 0.), (19., 1e9, 0., 0.))
    assert m.windows(10.)[0] == (16., 10., 1.15, 0.)                                  # an empty first window: the block starts at 10
    assert set(m.FORECASTS) == {f'K{i}' for i in range(1, 25)}


def row(n, t, nanog, gata6, deep=6, lining=12, strict=20, water=480.):
    """A made-up saved step: the first 40 cells are ICM class; `deep` + `lining` cells are inside, on the side away
    from the cavity; the first `nanog` ICM cells are NANOG-high and the next `gata6` GATA6-high."""
    bits = max(int(np.ceil(np.log2(n))), 1)
    addresses = [format(i, f'0{bits}b') for i in range(n)]
    labels = [1] * nanog + [-1] * gata6 + [0] * (n - nanog - gata6)
    inside = deep + lining
    return dict(t=t, n=n, water_pl=water, addresses=addresses, labels=labels, cls='I' * min(40, n) + 'T' * max(n - 40, 0),
                inner='1' * strict + '0' * (n - strict), out_um2=[0.] * inside + [50.] * (n - inside),
                cav_face=[0.] * deep + [30.] * (n - deep), ctr=[[0., 0., -20.]] * inside + [[0., 0., 30.]] * (n - inside), cav=[0., 0., 25.],
                r_env=60., ng=[[1., 1.]] * n, crossing=0)


def run(arm, seed, nanog=20, gata6=20, **kw):
    rows = [row(40, 11., 1, 0), row(64, 17., 10, 12, strict=19), row(96, 21., 15, 20), row(124, 24.5, nanog, gata6, **kw), row(128, 27., nanog, gata6, **kw)]
    return dict(job=dict(arm=arm, seed=seed, end=27., opt=m.options(arm)), error=None, reached=27., rows=rows, rejected_steps=0, max_crossing=0,
                surface_area_max=0., wall=1., part_divisions=96, checks=dict(max_ligand_error=1e-12, lens_ledger_pl=dict(residual=1e-4)))


def table():
    out = {}
    for j in m.jobs():
        if j['arm'].startswith('block_'):
            late = j['arm'][6:] in m.LATE
            out[m.name(j)] = run(j['arm'], j['seed'], nanog=28 if late else 40, gata6=12 if late else 0, strict=12)
        else:
            out[m.name(j)] = run(j['arm'], j['seed'])
    return out


def test_clean_and_readings():
    r = run('control', 1501)
    assert m.clean(r) and not m.clean(None) and not m.clean(dict(r, error='x')) and not m.clean(dict(r, reached=26.875))
    assert not m.clean(dict(r, part_divisions=95)) and not m.clean(dict(r, checks=dict(r['checks'], max_ligand_error=1e-6)))
    bare = copy.deepcopy(r); del bare['rows'][-1]['cav']
    assert not m.clean(bare)
    s = m.stage_table(r)
    assert np.allclose(s['32-63'], [2.5, 0., 97.5]) and np.allclose(s['64-89'], [25., 30., 45.]) and np.allclose(s['120-999'], [50., 50., 0.])
    g = m.geometry(r['rows'][-1])
    assert g['strict'] == 20 and g['inside'] == 18 and abs(g['cos'] + 1.) < 1e-12
    assert g['deep'] == dict(n=6, nanog=6, gata6=0) and g['lining'] == dict(n=12, nanog=12, gata6=0)
    a = m.shape_at(r, 64)
    assert a['strict'] == 19. and m.shape_at(r, 80) is None
    q = m.readings(r)
    assert q['nanog_all'] == 20 / 128 and q['icm'] == 40 and q['icm_nanog'] == 20 and q['water'] == 480.


def test_clonality_separates_clonal_from_mixed_labels():
    w = row(128, 27., 20, 20)                                  # addresses in order: the first 20 ICM cells are whole clones
    c = m.clonality(w)
    assert c['n'] == 40 and c['agree'] == 1. and c['shuffled95'] < 1.
    w['labels'] = [1, -1] * 20 + [0] * 88                       # alternating within every clone
    c = m.clonality(w)
    assert c['agree'] == .5 and c['agree'] <= c['shuffled95']
    assert m.clonality(dict(w, labels=[0] * 128)) is None
    assert m.clonality(row(128, 27., 20, 20)) == m.clonality(row(128, 27., 20, 20))      # the shuffle is reproducible


def test_scorer_scores_every_item_and_handles_missing_runs(monkeypatch):
    monkeypatch.setattr(m, 'FORECASTS', {k: .5 for k in m.FORECASTS})
    observed = {l: dict(effect=e) for l, e in {'032514_R4': .16, '051514_R3': .23, '041114_R5': .69, '072814_R3P': .40}.items()}
    t = table()
    s = m.score(t, observed=observed)
    assert all(v is not None for v in s['outcomes'].values()) and s['scored'] == 24 and s['stats']['clean'] == 23
    o = s['outcomes']
    assert o['K1'] and o['K2'] and o['K6'] and o['K16'] and o['K17'] and o['K22'] and o['K23'] and o['K24']
    assert not o['K10']                                         # the made-up early blocks leave 40 of 128 cells NANOG-high
    assert not o['K7'] and o['K13'] and not o['K14'] and o['K15'] and o['K18'] and not o['K19'] and o['K20'] and not o['K21']
    e = s['stats']['effects']
    assert abs(e['032514_R4']['effect'] - 8 / 128) < 1e-12 and abs(e['041114_R5']['effect'] - 20 / 128) < 1e-12 and not o['K9']
    assert abs(s['stats']['effect_mae'] - 100. * np.mean([abs(8 / 128 - .16), abs(8 / 128 - .23), abs(20 / 128 - .69), abs(20 / 128 - .40)])) < 1e-9
    assert s['brier'] == .25
    del t['control-1503']                                       # one missing control: every five-history item is unscored
    s = m.score(t, observed=observed)
    o = s['outcomes']
    assert o['K1'] is False and all(o[k] is None for k in ('K2', 'K3', 'K8', 'K13', 'K20')) and o['K10'] is not None and o['K22'] is not None
    t['block_041114_R5-1501'] = dict(t['block_041114_R5-1501'], error='stopped')
    o = m.score(t, observed=observed)['outcomes']
    assert o['K10'] is None and o['K11'] is None
