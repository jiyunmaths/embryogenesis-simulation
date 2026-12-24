"""half-dose-v1: the options are the frozen control plus one halved rate; the halved GATA6 production against the
written-out equations; the scorer on made-up run records (no model run, no outcome)."""
import numpy as np

from benchmarks import coupled_lead_confirmation as clc
from benchmarks import coupled_lead_step_convergence as conv
from benchmarks import half_dose as m
from embryo.regulation import RegulatoryNetwork


def test_options_jobs_and_reference_list():
    control = dict(clc.options('control'), dt=.0625)
    assert control == clc.options('control_fine') == conv.options('half')
    assert m.options('fgf4_half') == dict(control, fgf4_dose=.5) and m.options('gata6_half') == dict(control, gata6_dose=.5)
    assert [m.name(j) for j in m.jobs()][:4] == ['fgf4_half-1501', 'gata6_half-1501', 'fgf4_half-1502', 'gata6_half-1502']
    assert len(m.jobs()) == 10 and m.SEEDS == clc.SEEDS and m.END == 27. and m.STEP == clc.DT / 2
    assert sorted(m.reference_files()) == ['control_fine-1501', 'control_fine-1502', 'half-1503', 'half-1504', 'half-1505', 'quarter-1501', 'quarter-1502']
    assert set(m.FORECASTS) == {'H1'} | {f'F{i}' for i in range(1, 7)} | {f'G{i}' for i in range(1, 7)} | {f'C{i}' for i in range(1, 5)}
    assert all(0. < v < 1. for v in m.FORECASTS.values())
    assert set(conv.pins()) < set(m.pins()) and len(m.pins()) == len(conv.pins()) + 4


def test_halved_gata6_production_is_the_written_equation():
    rng = np.random.default_rng(3)
    n = 5
    kin = RegulatoryNetwork(np.eye(n))
    for _ in range(4):
        N, G, S = rng.uniform(.1, 9., n), rng.uniform(.01, 4., n), rng.uniform(.1, 8., n)
        y = np.r_[N, G, S]
        raw = np.array(kin.rhs(y), float)
        for dose in (.5, .25, 0.):
            rhs, jac = m.dose_kinetics(kin, dose)
            value = rhs(y)
            assert np.allclose(value[n:2 * n], (dose * S / (1. + N * N) - G) / kin.tau_g, rtol=1e-12, atol=1e-12)
            assert np.array_equal(value[:n], raw[:n]) and np.array_equal(value[2 * n:], raw[2 * n:])      # NANOG and ligand rows untouched
            h = 1e-6
            numeric = np.array([(rhs(y + h * e) - rhs(y - h * e)) / (2. * h) for e in np.eye(3 * n)]).T
            assert np.allclose(jac(y), numeric, rtol=1e-5, atol=1e-5)
        rhs, jac = m.dose_kinetics(kin, 1.)
        assert np.array_equal(rhs(y), raw) and np.array_equal(jac(y), np.array(kin.jacobian(y), float))
    # no GATA6 production: GATA6 decays to zero and NANOG goes to its unrepressed level, whatever the signal
    rhs, _ = m.dose_kinetics(kin, 0.)
    y = np.r_[np.full(n, 4.), np.full(n, .3), np.full(n, 6.)]
    for _ in range(4000):
        step = rhs(y)
        y[:2 * n] += .005 * step[:2 * n]
    assert np.all(y[n:2 * n] < 1e-6) and np.allclose(y[:n], kin.alpha, rtol=1e-4)


def test_dose_class_scales_secretion_only(monkeypatch):
    seen = {}

    def parent(self, vols, rates, *rest):
        seen['rates'] = np.array(rates, float)
        return 'done'

    monkeypatch.setattr(m.x.ExploreCavity, 'grn_step', parent)
    model = object.__new__(m.DoseCavity)
    model.fgf4_dose, model.gata6_dose, model.hd_calls, model.hd_intervals = .5, 1., 0, 0
    rates = np.array([[2., 3.], [4., 5.]])
    assert model.grn_step(None, rates, None, None, None, None, 0., .1, None) == 'done'
    assert np.array_equal(seen['rates'], [[1., 3.], [2., 5.]]) and np.array_equal(rates, [[2., 3.], [4., 5.]]) and model.hd_calls == 1
    model.fgf4_dose, model.gata6_dose = 1., .5
    native = m.pb.ref.integrate_grn_interval
    assert model.grn_step(None, rates, None, None, None, None, 0., .1, None) == 'done'
    assert np.array_equal(seen['rates'], rates) and m.pb.ref.integrate_grn_interval is native     # the patch is removed afterwards


def row(n, t, nanog, gata6, deep=6, lining=12, strict=24, water=480.):
    """A made-up saved step: the first 40 cells are ICM class; `deep` + `lining` cells are inside, away from the cavity."""
    bits = max(int(np.ceil(np.log2(n))), 1)
    inside = deep + lining
    return dict(t=t, n=n, water_pl=water, addresses=[format(i, f'0{bits}b') for i in range(n)],
                labels=[1] * nanog + [-1] * gata6 + [0] * (n - nanog - gata6),
                cls='I' * min(40, n) + 'T' * max(n - 40, 0), inner='1' * strict + '0' * (n - strict),
                out_um2=[0.] * inside + [50.] * (n - inside), cav_face=[30.] * lining + [0.] * deep + [30.] * (n - inside),
                ctr=[[0., 0., -20.]] * inside + [[0., 0., 30.]] * (n - inside), cav=[0., 0., 25.], r_env=60., ng=[[1., 1.]] * n, crossing=0)


def run(nanog=20, gata6=20, early=(1, 0), mid=(8, 14), late=(16, 20), arm=None, strict=24, lining=20, deep=12, water=480., onset=21., step=.0625):
    """Labels: `early` at 40 cells, `mid` at 64, `late` at 96 (seen at `onset`), then the final counts from 124 cells."""
    rows = [row(40, 11., *early), row(40, 11. + step, *early), row(64, 17., *mid), row(96, onset, *late),
            row(124, 24.5, nanog, gata6, strict=strict, lining=lining, deep=deep), row(128, 27., nanog, gata6, strict=strict, lining=lining, deep=deep, water=water)]
    r = dict(job=dict(end=27.), error=None, reached=27., rows=rows, rejected_steps=0, max_crossing=0, surface_area_max=0., wall=1.,
             part_divisions=96, checks=dict(max_ligand_error=1e-12, lens_ledger_pl=dict(residual=1e-4)))
    if arm:
        d = dict(dict(fgf4_dose=1., gata6_dose=1.), **m.ARMS[arm])
        r['dose'] = dict(fgf4=d['fgf4_dose'], gata6=d['gata6_dose'], calls=432, intervals=432 if arm == 'gata6_half' else 0)
    return r


def tables(fgf4=None, gata6=None):
    reference = {tag: run(step=m.REFERENCE_STEP[tag.rsplit('-', 1)[0]]) for tag in m.reference_files()}
    new = {m.name(j): run(arm=j['arm'], **((fgf4 if j['arm'] == 'fgf4_half' else gata6) or {})) for j in m.jobs()}
    return new, reference


def test_no_change_fails_the_direction_items_and_passes_the_rest(monkeypatch):
    monkeypatch.setattr(m, 'FORECASTS', {k: .5 for k in m.FORECASTS})
    s = m.score(*tables())
    o = s['outcomes']
    assert all(v is not None for v in o.values()) and s['scored'] == 17 and s['brier'] == .25 and s['stats']['clean'] == 10
    assert not any(o[k] for k in ('F1', 'F4', 'G1', 'G4', 'G5', 'G6')) and not o['F3'] and not o['G3']      # ratio 1 is outside the band
    assert all(o[k] for k in ('H1', 'F2', 'F5', 'F6', 'G2', 'C1', 'C2', 'C3', 'C4'))
    assert s['stats']['fgf4_half']['ratio'] == 1. and s['stats']['noise'] == {'1501': dict(pre=0., epi=0.), '1502': dict(pre=0., epi=0.)}


def test_a_partial_loss_passes_and_a_total_loss_does_not(monkeypatch):
    monkeypatch.setattr(m, 'FORECASTS', {k: .5 for k in m.FORECASTS})
    part = dict(nanog=28, gata6=10, mid=(8, 4), late=(20, 6), onset=22.)       # half the control's GATA6-high cells, seen later, more undecided at 96 cells
    s = m.score(*tables(fgf4=part, gata6=part))
    o = s['outcomes']
    assert all(o[k] for k in ('F1', 'F2', 'F3', 'F4', 'F5', 'F6', 'G1', 'G2', 'G3', 'G4', 'G5', 'G6'))
    assert s['stats']['gata6_half']['ratio'] == .5 and s['stats']['gata6_half']['t_pre'] == [22.] * 5 and s['stats']['gata6_half']['t_pre_control'] == [17.] * 5
    lost = dict(nanog=40, gata6=0, early=(30, 0), mid=(60, 0), late=(40, 0))   # every ICM-class cell NANOG-high, from 40 cells on
    s = m.score(*tables(fgf4=lost, gata6=lost))
    o = s['outcomes']
    assert o['F1'] and o['F4'] and not o['F2'] and not o['F3'] and not o['F6'] and not o['G2'] and not o['G5']
    assert o['G6'] is None and s['stats']['fgf4_half']['ratio'] == 0.          # no GATA6-high cells: the timing item is unscored


def test_shape_items_and_unclean_runs(monkeypatch):
    monkeypatch.setattr(m, 'FORECASTS', {k: .5 for k in m.FORECASTS})
    new, reference = tables(fgf4=dict(strict=30, water=600.))
    o = m.score(new, reference)['outcomes']
    assert not o['C1'] and not o['C4'] and o['C2'] and o['C3']
    new, reference = tables()
    new['gata6_half-1503']['dose']['intervals'] = 400                           # the dose was not applied at every network step
    s = m.score(new, reference)
    o = s['outcomes']
    assert s['stats']['unclean'] == ['gata6_half-1503'] and o['H1'] is False and o['F1'] is False and o['F2'] is True
    assert all(o[k] is None for k in ('G1', 'G2', 'G3', 'G4', 'G5', 'G6', 'C1', 'C2', 'C3', 'C4'))
    new, reference = tables()
    del new['fgf4_half-1505']
    o = m.score(new, reference)['outcomes']
    assert o['H1'] is False and o['F1'] is None and o['G2'] is True
