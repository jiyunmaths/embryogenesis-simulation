"""coupled-lead-step-convergence-v1: the options are the confirmed control at a smaller step; the job and reference
lists; the scorer on made-up run records (no model run, no outcome)."""
import numpy as np

from benchmarks import coupled_lead_confirmation as clc
from benchmarks import coupled_lead_step_convergence as m


def test_options_jobs_and_reference_list():
    control = clc.options('control')
    assert m.options('half') == dict(control, dt=.0625) == clc.options('control_fine') and m.options('quarter') == dict(control, dt=.03125)
    assert clc.DT == .125 and m.END == 27. and m.STEPS == dict(half=clc.DT / 2, quarter=clc.DT / 4)
    assert [m.name(j) for j in m.jobs()] == ['quarter-1501', 'quarter-1502', 'half-1503', 'half-1504', 'half-1505']
    assert set(m.HALF_NEW) | set(m.QUARTER) == set(m.SEEDS) == set(clc.SEEDS) and not set(m.HALF_NEW) & set(m.QUARTER)
    assert set(m.QUARTER) == set(clc.SUBSET)                                  # the quarter-step histories have a half-step reference run
    assert len(m.REFERENCE_RUNS) == 9 and set(m.REFERENCE_RUNS) <= {clc.name(j) for j in clc.jobs()}
    assert set(m.FORECASTS) == {f'S{i}' for i in range(1, 18)} and all(0. < v < 1. for v in m.FORECASTS.values())
    assert set(clc.pins()) < set(m.pins()) and len(m.pins()) == len(clc.pins()) + 4


def row(n, t, nanog, gata6, deep=6, lining=12, strict=20, water=480.):
    """A made-up saved step: the first 40 cells are ICM class; `deep` + `lining` cells are inside, on the side away
    from the cavity; the first `nanog` ICM cells are NANOG-high and the next `gata6` GATA6-high."""
    bits = max(int(np.ceil(np.log2(n))), 1)
    labels = [1] * nanog + [-1] * gata6 + [0] * (n - nanog - gata6)
    inside = deep + lining
    return dict(t=t, n=n, water_pl=water, addresses=[format(i, f'0{bits}b') for i in range(n)], labels=labels,
                cls='I' * min(40, n) + 'T' * max(n - 40, 0), inner='1' * strict + '0' * (n - strict),
                out_um2=[0.] * inside + [50.] * (n - inside), cav_face=[30.] * lining + [0.] * deep + [30.] * (n - inside),
                ctr=[[0., 0., -20.]] * inside + [[0., 0., 30.]] * (n - inside), cav=[0., 0., 25.], r_env=60., ng=[[1., 1.]] * n, crossing=0)


def run(strict=20, lining=12, deep=6, nanog=6, gata6=12, strict64=17, mid=(10, 14), water=480.):
    """ICM labels in the made-up rows: the first `lining` ICM cells line the cavity, so GATA6-high cells are listed first
    there by giving the lining the GATA6 block (labels are re-ordered below)."""
    def last(n, t):
        w = row(n, t, nanog, gata6, deep=deep, lining=lining, strict=strict, water=water)
        w['labels'] = [-1] * gata6 + [1] * nanog + [0] * (n - nanog - gata6)                # lining cells GATA6-high, deep cells NANOG-high
        return w
    rows = [row(40, 11., 1, 0), row(64, 17., *mid, strict=strict64), row(96, 21., 15, 20), last(124, 24.5), last(128, 27.)]
    return dict(job=dict(end=27.), error=None, reached=27., rows=rows, rejected_steps=0, max_crossing=0, surface_area_max=0., wall=1.,
                part_divisions=96, checks=dict(max_ligand_error=1e-12, lens_ledger_pl=dict(residual=1e-4)))


def tables(**quarter):
    reference = {tag: run() for tag in m.REFERENCE_RUNS}
    new = {m.name(j): run(**(quarter if j['arm'] == 'quarter' else {})) for j in m.jobs()}
    return new, reference


def test_made_up_rows_read_as_intended():
    r = clc.readings(run(lining=12, deep=6, nanog=6, gata6=12))
    assert r['end']['lining'] == dict(n=12, nanog=0, gata6=12) and r['end']['deep'] == dict(n=6, nanog=6, gata6=0)
    assert r['at128']['strict'] == 20. and r['at128']['inside'] == 18. and r['at64']['strict'] == 17. and r['icm_nanog'] == 6
    assert np.allclose(r['stages']['64-89'], [25., 35., 40.]) and np.allclose(r['stages']['90-119'], [37.5, 50., 12.5])


def test_identical_runs_pass_every_gap_item(monkeypatch):
    monkeypatch.setattr(m, 'FORECASTS', {k: .5 for k in m.FORECASTS})
    new, reference = tables()
    s = m.score(new, reference)
    o = s['outcomes']
    assert all(v is not None for v in o.values()) and s['scored'] == 17 and s['brier'] == .25 and s['stats']['clean'] == 5
    assert all(o[k] for k in ('S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'S7', 'S9', 'S10', 'S11', 'S12', 'S13', 'S14', 'S15', 'S17'))
    assert not o['S8'] and not o['S16']                 # 18 inside cells are under the embryo's range; 6 of 40 ICM cells NANOG-high
    assert s['stats']['quarter_strict_gap'] == [0., 0.] and s['stats']['half_strict_gap'] == [0., 0., 0.]
    assert set(s['stats']['by_step']) == {'1501', '1502', '1503', '1504', '1505'}
    assert s['stats']['by_step']['1503']['quarter'] is None and s['stats']['by_step']['1501']['repeat'] is not None


def test_gaps_are_measured_between_the_right_runs(monkeypatch):
    monkeypatch.setattr(m, 'FORECASTS', {k: .5 for k in m.FORECASTS})
    new, reference = tables(strict=26, lining=16, deep=12, mid=(20, 14))             # quarter: +6 strict, +10 inside, +25 points at 64-89
    s = m.score(new, reference)
    o = s['outcomes']
    assert s['stats']['quarter_strict_gap'] == [6., 6.] and s['stats']['quarter_inside_gap'] == [10., 10.]
    assert o['S2'] and not o['S3'] and not o['S4'] and o['S5'] and not o['S17'] and s['stats']['quarter_stage_gap'] == [25., 25.]
    assert o['S6'] and o['S11']                                                       # the half-step items do not read the quarter runs
    reference['control-1504'] = run(strict=11, strict64=13)                           # one coarse run far below its half-step run
    o = m.score(new, reference)['outcomes']
    assert not o['S6'] and not o['S10'] and o['S7'] and o['S2']
    new['half-1505'] = run(strict=19)
    assert not m.score(new, reference)['outcomes']['S7']


def test_missing_and_unclean_runs_leave_items_unscored(monkeypatch):
    monkeypatch.setattr(m, 'FORECASTS', {k: .5 for k in m.FORECASTS})
    new, reference = tables()
    del new['quarter-1502']
    o = m.score(new, reference)['outcomes']
    assert o['S1'] is False and all(o[k] is None for k in ('S2', 'S3', 'S4', 'S5', 'S17', 'S14', 'S15', 'S16'))
    assert all(o[k] is not None for k in ('S6', 'S7', 'S8', 'S9', 'S10', 'S11', 'S12', 'S13'))
    new, reference = tables()
    new['half-1503'] = dict(new['half-1503'], error='stopped')
    s = m.score(new, reference)
    o = s['outcomes']
    assert s['stats']['unclean'] == ['half-1503'] and all(o[k] is None for k in ('S6', 'S7', 'S11', 'S12', 'S13', 'S14'))
    assert o['S2'] is True and o['S17'] is True
