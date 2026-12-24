"""Unit tests for the live implicit-maintenance runner.  Synthetic rows and toy classes only; the
full live check is run separately at build."""
import numpy as np
import pytest

from benchmarks import blastocyst_live_implicit_maintenance_v2 as lim


def _row(t, share=0.9, label=('c', 'c'), clear=0.2, kind='observation'):
    return dict(t=t, share=share, label=list(label), clearance=clear, kind=kind)


def _result(shares=None, label=('c', 'c'), crossings=0, film=0.0, rejections=0):
    ts = np.round(np.arange(43.0, 48.0 + 1e-9, 0.005), 9)
    shares = shares if shares is not None else [0.9] * len(ts)
    return dict(rows=[_row(float(t), s, label) for t, s in zip(ts, shares)],
                boundary=[_row(44.0, 0.9, label, kind='boundary')],
                stats=[dict(crossings=crossings)], film_error=film, native_rejections=rejections)


def test_gate_pass_and_each_failure():
    assert lim.gate(_result())['passed']
    s = [0.9] * 1001
    s[500] = 0.79
    assert not lim.gate(_result(s))['passed']
    r = _result()
    r['rows'][10]['label'] = ['d', 'd']
    assert not lim.gate(r)['passed']
    r = _result()
    r['boundary'][0]['clearance'] = 0.005
    assert not lim.gate(r)['passed']
    assert not lim.gate(_result(crossings=1))['passed']
    assert not lim.gate(_result(film=1e-9))['passed']
    assert not lim.gate(_result(rejections=1))['passed']
    assert not lim.gate(dict(error='boom', rows=[], boundary=[]))['passed']


def test_clocks_agree():
    a = _result()
    b = _result([0.9 + 0.0009] * 1001)
    assert lim.clocks_agree(a, b)['agree']                  # 0.09 pp
    c = _result([0.9 + 0.0011] * 1001)
    assert not lim.clocks_agree(a, c)['agree']              # 0.11 pp
    d = _result(label=('e', 'e'))
    assert not lim.clocks_agree(a, d)['agree']


def test_verdicts():
    good = {(0.5, 0.005): _result(), (0.5, 0.0025): _result(),
            (0.25, 0.005): _result([0.3] * 1001), (0.25, 0.0025): _result([0.3] * 1001)}
    assert lim.verdict(good, 0.5)[0] == 'yes' and lim.verdict(good, 0.25)[0] == 'no'
    mixed = dict(good)
    mixed[(0.5, 0.0025)] = _result([0.79] + [0.9] * 1000)
    assert lim.verdict(mixed, 0.5)[0] == 'unresolved'
    err = dict(good)
    err[(0.25, 0.0025)] = dict(error='x')
    assert lim.verdict(err, 0.25)[0] == 'unresolved'


def test_switch_in_place_on_toy_classes():
    class Rec:
        def __init__(self, motion):
            self.motion = motion
            self.tail = []

    class Reg:
        def __init__(self):
            self.events = 0

    class Trial:
        radius_for_driver = None

    class Old:
        def __init__(self, *args):
            self.record, self.registry, self.trial = Rec(self), Reg(), Trial()
            self.native_budget = np.array([1.0, 2.0])
            self.net = 'old-net'
            self.original = {'move': 'unpatched'}

    class NewLaw(Old):
        def __init__(self, *args):
            super().__init__(*args)
            self.law_only = 'law'
            self.net = 'law-net'

        def shared_pressure(self):
            return 'shared'

    class Common:
        EXCLUDE = {'trial', 'pressure', 'model', 'geo', 'neck', 'original', 'net', 'record', 'registry'}

    class Law:
        Motion = NewLaw
        common = Common
        ACTIVE = None

        class persistent:
            current = None

    m = Old()
    m._live_args = ()
    m._live_rows = ['kept']
    m.native_budget = np.array([5.0, 6.0])
    m.record.tail = [1, 2]
    m.registry.events = 3
    Live = type('Live', (NewLaw,), {})
    out = lim.switch_in_place(m, Law, Live)
    assert out is m and type(m) is Live
    assert np.array_equal(m.native_budget, [5.0, 6.0])     # persistent state wins
    assert m.law_only == 'law' and m.net == 'law-net'     # law-only and excluded keys from the law Motion
    assert m.record.tail == [1, 2] and m.registry.events == 3
    assert m.record.motion is m and m._live_rows == ['kept']
    assert m.trial.radius_for_driver() == 'shared'
    assert Law.ACTIVE is m and Law.persistent.current is m
    assert m.original == {'move': 'unpatched'}           # v2: the live Motion's originals are kept


def test_exclude_matches_archived_helpers():
    law = lim.v4().law
    assert law.common.EXCLUDE == {'trial', 'pressure', 'model', 'geo', 'neck', 'original', 'net', 'record',
                                  'registry'}


def test_score_shapes():
    base = {(0.5, 0.005): _result(), (0.5, 0.0025): _result(),
            (0.25, 0.005): _result([0.3] * 1001), (0.25, 0.0025): _result([0.3] * 1001)}
    for v in base.values():
        v['branch'] = None
    sc = lim.score(base)
    assert sc['outcomes']['M1'] is True and sc['outcomes']['M2'] is False and sc['outcomes']['M4'] is True
    assert sc['outcomes']['M5'] is None
    assert sc['outcomes']['M3'] is (abs(90.0 - lim.REPLAY_MIN) <= 1.0)


def test_switch_keeps_unpatched_originals():
    """Regression for the v1 failure: a law Motion built while the model's `move` is patched with the
    live Motion's own method must not keep that patched method as its original."""
    class Model:
        @staticmethod
        def move():
            return 'real move'

    class Rec:
        def __init__(self, motion):
            self.motion = motion

    class Trial:
        radius_for_driver = None

    class Old:
        def __init__(self, *args):
            self.model = Model
            self.original = {'move': Model.move}          # captured before any patch
            self.record, self.registry, self.trial = Rec(self), type('R', (), {})(), Trial()

        def move(self):
            return self.original['move']()

    class NewLaw(Old):
        def shared_pressure(self):
            return 'shared'

    class Common:
        EXCLUDE = {'trial', 'pressure', 'model', 'geo', 'neck', 'original', 'net', 'record', 'registry'}

    class Law:
        Motion = NewLaw
        common = Common
        ACTIVE = None

        class persistent:
            current = None

    m = Old()
    m._live_args = ()
    saved = Model.move
    Model.move = m.move                                     # the archived loop patches move with the Motion's method
    try:
        lim.switch_in_place(m, Law, type('Live', (NewLaw,), {}))
        assert m.original['move'] is saved
        assert m.move() == 'real move'                      # no self-call
    finally:
        Model.move = staticmethod(saved)
