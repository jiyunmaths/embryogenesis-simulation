"""lumen-sign-v1: the arms equal the reference model until they act; the pump cut and the bolus work as designed and
keep the ledgers closed; scorer on made-up tables (no outcome)."""
import numpy as np

from benchmarks import lumen_sign as m
from embryo import reference_model as rm


def same(a, b, until):
    for x, y in zip(a['snapshots'], b['snapshots']):
        if x['t'] >= until - 1e-9:
            break
        assert x['addresses'] == y['addresses'] and x['labels'] == y['labels']
        assert np.array_equal(np.array(x['state']), np.array(y['state'])) and x['water'] == y['water']


def test_control_is_the_reference_model():
    a = m.build('control', m.CHECK_SEED, dt=.5, end=10.).run()
    kw = dict(m.CLOCK, activate=9.)
    b = rm.model(m.CHECK_SEED, dt=.5, end=10., **kw).run()
    same(a, b, 1e9)


def test_pump_cut_acts_only_from_its_start_and_holds_water():
    ctrl = m.build('control', m.CHECK_SEED, dt=.5, end=13.).run()
    model = m.LumenCavity(rm.params(m.CHECK_SEED, dt=.5, end=13., **dict(m.CLOCK, activate=9.)), supply=0., start=11.)
    cut = model.run()
    same(ctrl, cut, 11.)
    assert model.held_steps > 0
    w = {round(s['t'], 6): s['water'] for s in cut['snapshots']}
    assert w[13.] <= w[11.] * 1.01                         # growth stopped once the cut acts
    assert not cut['lens_status']


def test_bolus_raises_the_cavity_level_and_keeps_the_ligand_ledger():
    model = m.LumenCavity(rm.params(m.CHECK_SEED, dt=.5, end=13., **dict(m.CLOCK, activate=9.)), bolus=10., bolus_t=11.)
    out = model.run()                                        # the run raises if the ligand ledger does not close
    log = model.bolus_log
    assert log is not None and log['added'] > 0. and log['t'] >= 11. - 1e-9
    assert np.allclose(log['concentration'], 10. * log['tissue'])
    assert out['max_ligand_error'] < 1e-7


def run(g=20, n=30, u=14, g64=20, u64=10, nl=1., gl=1., w64=200., wend=600., read=1., held=0, bolus=None):
    cells = lambda t: dict(t=t, addresses=[str(i) for i in range(64)], labels=[1] * n + [-1] * g + [0] * (64 - n - g),
                           inner=[False] * 64, state=[[nl, gl, 1.]] * 64)
    cells64 = dict(cells(m.T64), labels=[1] * 30 + [-1] * g64 + [0] * u64)
    return dict(reached=m.END, planned_end=m.END, status=[], envelope_vol_error=0., surface_area_max=0., opened=[9.3],
                ledger=dict(influx=10., efflux=0., residual_abs=0.), rejected_steps=0, held_steps=held, bolus=bolus, body_log=[],
                cells=[cells(t) for t in (m.T32, m.T44)] + [cells64] + [cells(t) for t in (m.MID, m.END)],
                history=[dict(t=t, counts=[0, 0, 0], cells=64, water_pl=w) for t, w in ((m.T64, w64), (m.END, wend))],
                reading=[dict(t=t, mean=read, bodies=[1.]) for t in (15., 20., 30.)])


def table(**by_arm):
    return {m.key(j): run(**by_arm.get(j['arm'], {})) for j in m.jobs()}


def test_scorer_on_made_up_tables():
    t = table(hold_late=dict(g=19, wend=200., gl=.9, read=.9), half_late=dict(g=19, gl=.95), fgf_early=dict(g=22, n=32, u64=8),
              trap=dict(g=10), control_res=dict(g=21), hold_late_res=dict(g=18))
    s = m.score(t)
    assert s['outcomes'] == dict(L1=True, L2=True, L3=True, L4=False, L5=True, L6=False, L7=False, L8=True, L9=True, L10=True,
                                 L11=True, L12=True, L13=True, L14=True, L15=False)
    assert s['stats']['hold_late']['gata6_high'] == [19] * 10 and s['stats']['control']['water_end'] == [600.] * 10
    t = table(hold_late=dict(g=23, wend=700., gl=1.2, read=1.3), half_late=dict(g=21, gl=1.1), fgf_early=dict(g=20),
              trap=dict(g=20), control_res=dict(g=25), hold_late_res=dict(g=26))
    t['trap', 1312]['status'] = ['event limit']
    assert m.score(t)['outcomes'] == dict(L1=False, L2=False, L3=False, L4=True, L5=False, L6=True, L7=True, L8=True, L9=False,
                                          L10=False, L11=False, L12=False, L13=False, L14=False, L15=True)


def test_design():
    assert len(m.jobs()) == 45 and set(m.FORECASTS) == {f'L{i}' for i in range(1, 16)}
    assert all(m.CONTROL_OF[a] in m.ARMS for a in m.CONTROL_OF) and set(m.CONTROL_OF) | {'control'} == set(m.ARMS)
