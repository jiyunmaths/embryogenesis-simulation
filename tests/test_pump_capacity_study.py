"""Scorer of pump-capacity-v1 on made-up tables (no outcome of the study)."""
from benchmarks import pump_capacity as m

OBS = {l: dict(effect=.3) for l in m.LITTERS}


def run(variant, stage, seed, *, water=lambda t: 0., high=32, treated=.875, opened=9.2, undecided_until=10.):
    _, end, marks = m.plan(dict(variant=variant, stage=stage, seed=seed))
    n = 64
    frac = treated if stage else high / n
    labels = [1] * round(frac * n) + [-1] * (n - round(frac * n))
    times = sorted(set(marks) | {m.CELLS64, 20., 28., 9.5, 12., end})
    return dict(reached=end, planned_end=end, status=[], envelope_vol_error=0., surface_area_max=0., opened=[opened],
                ledger=dict(influx=10., efflux=0., residual_abs=0.), windows={s: list(m.window(s)) for s in m.LITTERS},
                cells=[dict(t=t, addresses=[str(i) for i in range(n)], labels=labels, inner=[True] * n) for t in marks],
                history=[dict(t=t, counts=[32, 32, 0 if t >= undecided_until else 5], water_pl=water(t), share=1.) for t in times])


def table(**kw):
    grow = lambda t: max(t - 9.5, 0.) * 27.
    t = {}
    for j in m.jobs():
        w = (lambda t: max(t - 18., 0.) * 27.) if j['variant'] == 'supply' else grow
        t[m.key(j)] = run(j['variant'], j['stage'], j['seed'], water=w, **kw)
    return t


def labels(n=32):
    return dict(zip([str(i) for i in range(64)], [1] * n + [-1] * (64 - n)))


def test_scorer_on_made_up_tables():
    ref = {k: dict(end=labels(), undecided_start=.5) for k in m.SEEDS}
    old = {k: labels() for k in m.SEEDS}
    s = m.score(table(), ref=ref, obs=OBS, old=old)
    o = s['outcomes']
    # growth 27 pL per unit = 16.9 pL/h; water at 64 cells 192; at the end 675; effect .875 - .5 = .375 against .3
    assert o == dict(P1=True, P2=True, P3=True, P4=True, P5=True, P6=True, P7=True, P8=True, P9=True, P10=True)
    assert abs(s['stats']['effect_mae'] - .075) < 1e-12 and abs(s['stats']['supply']['rate_pl_per_hour'][0] - 27. / 1.6) < 1e-9
    t = table(high=40, opened=11.)
    t['supply', None, 1311]['status'] = ['event limit']
    o = m.score(t, ref=ref, obs=OBS, old=old)['outcomes']
    assert (o['P1'], o['P3'], o['P8'], o['P9'], o['P10']) == (False, False, False, False, False)


def test_capacity_is_the_inflow_limit_result():
    assert abs(m.CAPACITY - 1.4438514970839628e-15 / 300. * 1e18) < 1e-3 and abs(m.CAP_PL_H - 17.33) < .01
