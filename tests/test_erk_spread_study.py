"""erk-spread-v1: the options are the frozen control plus the measured spread (and the half-dose arms' doses); the
spread process (size, memory, inheritance, identical across arms); the spread acting on the signal reading only; the
scorer on made-up run records (no model run, no outcome)."""
import math

import numpy as np

from benchmarks import coupled_lead_confirmation as clc
from benchmarks import erk_spread as m
from benchmarks import half_dose as hd


def test_options_jobs_and_pins():
    control = dict(clc.options('control'), dt=.0625)
    spread = dict(spread_sd=.17, spread_time=3.9)
    assert m.options('spread_control') == dict(control, **spread)
    assert m.options('spread_fgf4_half') == dict(control, fgf4_dose=.5, **spread)
    assert m.options('spread_gata6_half') == dict(control, gata6_dose=.5, **spread)
    names = [m.name(j) for j in m.jobs()]
    assert names[:4] == ['spread_control-1501', 'spread_fgf4_half-1501', 'spread_control-1502', 'spread_fgf4_half-1502']
    assert names[10:] == [f'spread_gata6_half-{k}' for k in m.SEEDS] and len(names) == 15 == len(set(names))
    assert m.CONTROL == {1501: 'control_fine-1501', 1502: 'control_fine-1502', 1503: 'half-1503', 1504: 'half-1504', 1505: 'half-1505'}
    assert set(m.FORECASTS) == {f'S{i}' for i in range(1, 14)} and all(0. < v < 1. for v in m.FORECASTS.values())
    assert set(hd.pins()) < set(m.pins()) and len(m.pins()) == len(hd.pins()) + 4
    assert m.SPREAD_TIME * 1.6 == 6.24 and m.SPREAD_SD == .17


def test_spread_size_memory_inheritance_and_identity_across_arms():
    held, cells, dt, values = {}, [format(i, '06b') for i in range(64)], .0625, []
    for k in range(4000):
        v, held = m.advance(held, cells, 1501, k * dt, dt, m.SPREAD_SD, m.SPREAD_TIME)
        values.append(v)
    v = np.array(values[800:])                                     # after about 13 memory times
    assert abs(v.std() - m.SPREAD_SD) < .02 and abs(v.mean()) < .03
    lag = int(round(m.SPREAD_TIME / dt))                           # one memory time: correlation 1/e
    r = np.corrcoef(v[:-lag].ravel(), v[lag:].ravel())[0, 1]
    assert abs(r - math.exp(-1.)) < .06
    # the zygote starts at zero; a daughter starts from its mother's value; nothing else is inherited
    assert m.inherited({}, '0110') == 0. and m.inherited({'01': .3}, '0110') == .3 and m.inherited({'01': .3, '011': -.2}, '0110') == -.2
    one, _ = m.advance({'01': .3}, ['010', '011'], 1501, 5., dt, .17, 3.9)
    a = math.exp(-dt / 3.9)
    assert np.allclose(one, a * .3 + .17 * math.sqrt(1 - a * a) * np.array([m.deviate(1501, 5., u) for u in ('010', '011')]))
    # the same history, time and address give the same deviate (so every arm of a history sees the same spread);
    # another history or another time does not
    assert m.deviate(1501, 5., '010') == m.deviate(1501, 5., '010')
    assert m.deviate(1501, 5., '010') != m.deviate(1502, 5., '010') and m.deviate(1501, 5., '010') != m.deviate(1501, 5.0625, '010')


def test_spread_multiplies_the_signal_reading_only(monkeypatch):
    monkeypatch.setattr(m.pb.BodyCavity if hasattr(m, 'pb') else m.x.pb.BodyCavity, 'treatment', lambda self, t: (1.15, .4) if t >= 16. else None)
    model = object.__new__(m.SpreadCavity)
    model.spread_sd, model.sp_applied, model.sp_now = 0., 0, None
    assert model.treatment(17.) == (1.15, .4) and model.treatment(3.) is None and model.sp_applied == 0
    model.spread_sd, model.sp_now = .17, np.array([.2, -.3, -.99])
    gain, offset = model.treatment(17.)
    assert np.allclose(gain, 1.15 * np.array([1.2, .7, m.FLOOR])) and offset == .4
    gain, offset = model.treatment(3.)                              # before the gain switch: gain 1, no offset
    assert np.allclose(gain, [1.2, .7, m.FLOOR]) and offset == 0. and model.sp_applied == 2


def row(n, t, nanog, gata6, strict=24, lining=12, deep=6, water=480., sp=0.):
    """A made-up saved step: the first 40 cells are ICM class; `deep` + `lining` cells are inside, away from the cavity.
    `sp`: a number (every cell's spread value) or a list."""
    bits = max(int(np.ceil(np.log2(n))), 1)
    inside = deep + lining
    labels = [1] * nanog + [-1] * gata6 + [0] * (n - nanog - gata6)
    return dict(t=t, n=n, water_pl=water, addresses=[format(i, f'0{bits}b') for i in range(n)], labels=labels,
                cls='I' * min(40, n) + 'T' * max(n - 40, 0), inner='1' * strict + '0' * (n - strict),
                out_um2=[0.] * inside + [50.] * (n - inside), cav_face=[30.] * lining + [0.] * deep + [30.] * (n - inside),
                ctr=[[0., 0., -20.]] * inside + [[0., 0., 30.]] * (n - inside), cav=[0., 0., 25.], r_env=60., ng=[[1., 1.]] * n,
                crossing=0, sp=list(sp) if isinstance(sp, (list, tuple, np.ndarray)) else [sp] * n)


def run(nanog=20, gata6=20, early=(1, 0), mid=(8, 14), late=(16, 20), arm=None, strict=24, onset=21., water=480., sp=0., settle=0.):
    """Labels `early` at 40 cells, `mid` at 64 (t 13 and 17), `late` at 96 (at `onset`), final counts from 124 cells;
    `settle` delays the 124-cell step (a longer approach to the final GATA6-high share)."""
    rows = [row(40, 11., *early, sp=0.), row(40, 11.0625, *early, sp=0.), row(64, 13., *mid, sp=sp), row(64, 17., *mid, sp=0.),
            row(96, onset, *late, sp=0.), row(124, 24.5 + settle, nanog, gata6, strict=strict, sp=0.),
            row(128, 27., nanog, gata6, strict=strict, water=water, sp=0.)]
    r = dict(job=dict(end=27.), error=None, reached=27., rows=rows, rejected_steps=0, max_crossing=0, surface_area_max=0., wall=1.,
             part_divisions=96, checks=dict(max_ligand_error=1e-12, lens_ledger_pl=dict(residual=1e-4)))
    if arm:
        d = dict(dict(fgf4_dose=1., gata6_dose=1.), **m.ARMS[arm])
        r['dose'] = dict(fgf4=d['fgf4_dose'], gata6=d['gata6_dose'], calls=432, intervals=432 if arm == 'spread_gata6_half' else 0)
        r['spread'] = dict(sd=m.SPREAD_SD, time=m.SPREAD_TIME, calls=432, applied=432)
    else:
        for w in rows:
            del w['sp']
    return r


def tables(control=None, fgf4=None, gata6=None, frozen=None):
    reference = {k: run(**(frozen or {})) for k in m.SEEDS}
    pick = dict(spread_control=control, spread_fgf4_half=fgf4, spread_gata6_half=gata6)
    new = {m.name(j): run(arm=j['arm'], **(pick[j['arm']] or {})) for j in m.jobs()}
    return new, reference


def test_no_change_and_partial_and_total_loss(monkeypatch):
    monkeypatch.setattr(m, 'FORECASTS', {k: .5 for k in m.FORECASTS})
    s = m.score(*tables())
    o = s['outcomes']
    assert all(v is not None for v in o.values()) and s['scored'] == 13 and s['stats']['clean'] == 15
    assert o['S1'] and o['S2'] and o['S6'] and o['S5'] and o['S11'] and o['S12'] and o['S13']   # kept share 1; same as the frozen control
    assert not o['S3'] and not o['S4'] and not o['S7'] and not o['S9']                    # ratio 1 outside the band; no rise; no slower settling
    part = dict(nanog=28, gata6=10, mid=(8, 4), late=(20, 6), onset=22.)                  # half the control's GATA6-high cells
    o = m.score(*tables(fgf4=part, gata6=part))['outcomes']
    assert o['S2'] and o['S3'] and o['S4'] and o['S6'] and o['S7']
    lost = dict(nanog=40, gata6=0, early=(30, 0), mid=(60, 0), late=(40, 0))
    s = m.score(*tables(fgf4=lost, gata6=lost))
    o = s['outcomes']
    assert not o['S2'] and not o['S3'] and o['S4'] and not o['S6'] and o['S7'] and not o['S13']     # 30 of 40 NANOG-high at 40 cells: 25% undecided
    assert s['stats']['spread_fgf4_half']['ratio'] == 0.


def test_control_items_settling_and_fate_prediction(monkeypatch):
    monkeypatch.setattr(m, 'FORECASTS', {k: .5 for k in m.FORECASTS})
    # the spread control differs from the frozen control: GATA6-high share 0.15 lower, settles later, fewer strictly inside
    o = m.score(*tables(control=dict(nanog=26, gata6=14, mid=(8, 2), late=(16, 6), strict=31, settle=2.)))['outcomes']
    assert not o['S5'] and o['S9'] and not o['S11']
    # spread values that sort the cells exactly by their end labels: fate predicted perfectly (AUC 1) -> S10 false
    sorted_sp = [-.1] * 10 + [.1] * 10 + [0.] * 44                    # ancestors (64 cells) of the final NANOG-high cells low, GATA6-high high
    s = m.score(*tables(control=dict(sp=sorted_sp)))
    assert s['stats']['auc'] == 1. and s['stats']['auc_cells'] == [100, 100] and not s['outcomes']['S10']
    s = m.score(*tables(control=dict(sp=0.)))                         # no information: AUC 0.5 -> S10 true
    assert s['stats']['auc'] == .5 and s['outcomes']['S10']
    # the five-history 64-89 table: (8, 14) of 40 -> 20 / 35 / 45, within 10 points of 17 / 35 / 48
    s = m.score(*tables())
    assert np.allclose(s['stats']['stage64'], [20., 35., 45.]) and s['outcomes']['S8']


def test_unclean_runs(monkeypatch):
    monkeypatch.setattr(m, 'FORECASTS', {k: .5 for k in m.FORECASTS})
    new, reference = tables()
    new['spread_fgf4_half-1503']['spread']['applied'] = 400              # the spread was not applied at every network step
    s = m.score(new, reference)
    assert s['stats']['unclean'] == ['spread_fgf4_half-1503'] and s['outcomes']['S1'] is False
    assert s['outcomes']['S2'] is None and s['outcomes']['S6'] is True and s['outcomes']['S12'] is None
    new, reference = tables()
    new['spread_control-1501']['rows'][3]['sp'] = None                  # a step without the spread record
    assert m.score(new, reference)['stats']['unclean'] == ['spread_control-1501']
