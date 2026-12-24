"""fgf4-source-location-v1: the ICM-source rule keeps the all-cell total and weights by R(u); stored capacities untouched;
the control passes secretion unchanged and records only; the switch is passive without the rule (both chassis, exact);
the rule changes nothing before compaction and its records align with the snapshots; the scorer on made-up tables
(no outcome)."""
import numpy as np
import pytest

from benchmarks import fgf4_source_location as m
from benchmarks import oriented_division as od
from benchmarks import trophectoderm_layer as tl
from embryo import live_cavity as lc
from embryo import pocket_body as pb
from embryo import reference_model as rm


def model(source, marks=(5.,)):
    out = m.SourceCavity(rm.params(1316, dt=.5, end=10.), source=source, marks=marks)
    out.layer = {'0': (1., .8, 0.), '1': (0., 0., .8), '2': (.5, .3, .1)}
    out.grn_addresses = ['0', '1', '2']
    out.grn_options = {}
    return out


def test_source_rule(monkeypatch):
    seen = []
    end = np.array([[2., 0., 0.], [1., 0., 0.], [1., 0., 0.]])                       # NANOG amounts at the step end

    def fake(self, vols, rates, g, cap, amounts, *a):
        seen.append(np.array(rates, float))
        return 'net', end, None, 0.
    monkeypatch.setattr(pb.BodyCavity, 'grn_step', fake)
    rates, vols = np.array([[2., 1.], [4., 1.], [1., 1.]]), np.array([1., 2., 1.])
    amounts = np.array([[1., 0., 0.], [2., 0., 0.], [.5, 0., 0.]])                    # NANOG concentrations 1, 1, 0.5
    g = np.array([[0., 1., 2.], [1., 0., 0.], [2., 0., 0.]])
    cap = np.array([.1, .2, .1])
    flux = np.array([2., 4., .5])
    w = tl.rep(np.array([.8, 0., .3]))
    icm = model('icm')
    out = icm.grn_step(vols, rates, g, cap, amounts, None, 4.5, .5, None)
    assert out[0] == 'net' and icm.fgf_steps == 1
    scale = flux.sum() / (flux @ w)
    assert np.allclose(seen[-1][:, 0], rates[:, 0] * w * scale) and np.allclose(seen[-1][:, 1], 1.)
    assert np.isclose(seen[-1][:, 0] @ np.array([1., 1., .5]), flux.sum())            # total kept at the step start
    row = icm.source_trace[-1]
    assert row['t'] == 5. and np.isclose(row['scale'], scale) and np.isclose(row['share'], flux @ w / flux.sum())
    n1 = np.array([2., .5, 1.])
    assert np.isclose(row['mismatch'], (rates[:, 0] * w * scale) @ n1 / (rates[:, 0] @ n1) - 1.)
    cells = row['cells']                                                               # t = 5 is a mark
    cls = tl.classes([.8, 0., .3], [0., .8, .1])                                       # TE, ICM, unresolved
    L = lc.CFG['length_squared']
    assert list(cls) == [1, -1, 0] and cells['addresses'] == ['0', '1', '2']
    assert np.allclose(cells['link'], L * g.sum(axis=1)) and np.allclose(cells['te_link'], L * g[:, 0])
    assert np.allclose(cells['icm_link'], L * g[:, 1])
    assert np.allclose(cells['loss'], lc.CFG['theta'] * cap + rates[:, 1])
    assert np.array_equal(rates, [[2., 1.], [4., 1.], [1., 1.]])                       # stored capacities untouched
    plain = model(None, marks=())
    plain.grn_step(vols, rates, g, cap, amounts, None, 5., .5, None)
    assert seen[-1] is not None and np.array_equal(seen[-1], rates) and plain.fgf_steps == 0
    assert plain.source_trace[-1]['mismatch'] == 0. and np.isclose(plain.source_trace[-1]['scale'], scale)
    assert 'cells' not in plain.source_trace[-1]
    milli = model('milli', marks=())
    milli.grn_step(vols, rates, g, cap, amounts, None, 5., .5, None)
    small = 1. + m.MILLI * (w * scale - 1.)
    assert np.allclose(seen[-1][:, 0], rates[:, 0] * small) and milli.fgf_steps == 1
    assert np.isclose(seen[-1][:, 0] @ np.array([1., 1., .5]), flux.sum())            # the same total
    flat = model('icm', marks=())
    flat.layer = {a: (1., 0., 0.) for a in flat.layer}                                 # before compaction: exactly 1
    flat.grn_step(vols, rates, g, cap, amounts, None, 4., .5, None)
    assert np.array_equal(seen[-1][:, 0], rates[:, 0]) and flat.source_trace[-1]['scale'] == 1.
    with pytest.raises(ValueError):
        m.SourceCavity(rm.params(1316, dt=.5, end=10.), source='te')


def geometry(s):
    return [s['seal'], s['env_axis'], s['cell_axis'], s['contact_conductance']]


def settings(chassis):
    ch = m.CHASSIS[chassis]
    kw = dict(dt=.5, **m.CLOCKS[ch['clock']])
    if 'activate' in kw:
        kw['activate'] = round(kw['activate'] / .5) * .5
    return ch, kw


@pytest.mark.parametrize('chassis', ['ref', 'rad'])
def test_switch_is_passive(chassis):
    ch, kw = settings(chassis)
    plain = od.OrientedCavity(rm.params(1316, end=10., **kw), beta=ch['beta'], inherit=ch['inherit'], k=ch['k']).run()['snapshots']
    layered = m.SourceCavity(rm.params(1316, end=10., **kw), beta=ch['beta'], inherit=ch['inherit'], k=ch['k'], source=None).run()['snapshots']
    assert len(plain) == len(layered)
    for x, y in zip(plain, layered):
        assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and geometry(x) == geometry(y) and x['state'] == y['state']


def test_nothing_changes_before_compaction_and_records_align():
    ch, kw = settings('rad')
    runs = {}
    for source in (None, 'icm'):
        mod = m.SourceCavity(rm.params(1316, end=6., **kw), beta=ch['beta'], inherit=ch['inherit'], k=ch['k'], source=source, marks=(5.5,))
        runs[source] = (mod.run(), mod)
    a, b = (runs[s][0]['snapshots'] for s in (None, 'icm'))
    early = [(x, y) for x, y in zip(a, b) if x['t'] <= tl.T_C + 1e-9]
    assert early and all(x['state'] == y['state'] and x['labels'] == y['labels'] and geometry(x) == geometry(y) for x, y in early)
    assert all(r['scale'] == 1. for r in runs['icm'][1].source_trace if r['t'] <= tl.T_C + 1e-9)
    assert any(r['scale'] > 1. for r in runs['icm'][1].source_trace)
    result, mod = runs['icm']
    out = m.summarize(dict(arm='rad_icmsrc', clock=ch['clock'], seed=1316), result, mod, None, 'cpu', marks=(5.5,))
    assert out['levels_aligned'] and len(out['fgf_history']) == len(result['snapshots'])
    assert [lv['t'] for lv in out['levels']] == [5.5] and len(out['levels'][0]['sensed']) == len(out['levels'][0]['addresses'])
    assert out['fgf_steps'] > 0 and out['mismatch']['n'] > 0 and np.isfinite(out['mismatch']['p99'])


# ----------------------------------------------------------------------------- the scorer on made-up records
def fake_run(arm, seed, icm=(10, 11), whole=(32, 32), field=(1., 1., .05), mismatch=.001):
    """64 cells: `icm` (NANOG-high, GATA6-high) ICM-class inner cells; the rest TE-class outer cells, with whole-embryo
    label counts `whole`.  field = (ICM mean, TE mean, CV) of the sensed level at 44 cells."""
    labels = [1] * icm[0] + [-1] * icm[1]
    rest = [1] * (whole[0] - icm[0]) + [-1] * (whole[1] - icm[1])
    labels = labels + rest + [0] * (64 - len(labels) - len(rest))
    k = sum(icm)
    cell = lambda t: dict(t=t, addresses=[str(i) for i in range(64)], inner=[i < k for i in range(64)], labels=labels,
                          u=[0. if i < k else .8 for i in range(64)], v=[.8 if i < k else 0. for i in range(64)], y=[0.] * 64)
    hist = lambda t: dict(t=t, icm=field[0], te=field[1], un=None, inner=field[0], outer=field[1], all=1., cv=field[2],
                          scale=1., share=1., mismatch=0., start_total=1., end_total=1.)
    return dict(job=dict(arm=arm, clock=m.CHASSIS[m.ARMS[arm]['chassis']]['clock'], seed=seed), reached=34.5, planned_end=34.5,
                status=[], ledger=dict(influx=1., efflux=0., residual_abs=0.), envelope_vol_error=0., surface_area_max=0.,
                layer_aligned=True, levels_aligned=True, layer_cells=[cell(t) for t in m.MARKS], fgf_history=[hist(t) for t in m.MARKS],
                history=[dict(t=m.END, water_pl=400.)], opened=[], fgf_steps=1, mismatch=dict(n=1, p99=mismatch, max=mismatch),
                window_scale=dict(n=1, min=1., mean=1., max=1.))


def table(**changes):
    out = {}
    for a in m.ARMS:
        for k in m.SEEDS:
            kw = changes.get(a, {})
            out[m.key(dict(arm=a, clock=m.CHASSIS[m.ARMS[a]['chassis']]['clock'], seed=k))] = fake_run(a, k, **kw)
    return out


def test_scorer():
    base = table()
    old = {(a, k): base[m.key(dict(arm=a, clock=m.CHASSIS[m.ARMS[a]['chassis']]['clock'], seed=k))] for a in m.V2_ARM for k in m.SEEDS}
    first = m.score(table(rad_icmsrc=dict(icm=(9, 12), field=(1.2, 1., .05))), old=old)
    assert first['outcomes'] == dict(S1=True, S2=True, S3=True, S4=True, S5=True, S6=True, S7=True, S8=True, S9=True, S10=True)
    assert first['stats']['distance_64'] == dict(icmsrc=[2] * 5, milli=[0] * 5)
    changed = table(rad_icmsrc=dict(icm=(14, 1), whole=(40, 24)), rad_all=dict(field=(1., 1., .2)), ref_all=dict(whole=(33, 31)),
                    ref_icmsrc=dict(whole=(36, 28)), rad_milli=dict(icm=(11, 10), mismatch=.2))
    summary = m.score(changed, old=old)
    assert summary['outcomes'] == dict(S1=True, S2=False, S3=False, S4=False, S5=False, S6=False, S7=False, S8=False, S9=False, S10=False)
    assert summary['scored'] == 10 and summary['stats']['ref_icmsrc']['gate'] and not summary['stats']['rad_milli']['gate']
    assert summary['stats']['replay']['ref_all-1311'] is False and summary['stats']['replay']['rad_all-1311'] is True
