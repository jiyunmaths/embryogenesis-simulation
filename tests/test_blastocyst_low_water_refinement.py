"""Unit tests for the low-water refinement runner.  Synthetic rows only; archived files are read but no
new simulation is run."""
import re

import numpy as np
import pytest

from benchmarks import blastocyst_low_water_refinement as lw
from benchmarks import blastocyst_pressure_law_comparison as plc


def _row(dom=True, win=(('a', 'b'),), cont=True, share=0.9):
    return dict(dominant=dom, winner=list(win), contained=cont, share36=share)


def test_classify_robust_and_unresolved():
    rows = {dt: _row() for dt in lw.LADDER}
    assert lw.classify(rows)[0] == 'robust cavity'
    rows = {dt: _row(dom=False, share=0.4) for dt in lw.LADDER}
    assert lw.classify(rows)[0] == 'robust no cavity'
    rows = {0.25: _row(), 0.125: _row(), 0.0625: _row(win=(('c', 'd'),))}
    assert lw.classify(rows)[0] == 'unresolved'
    rows = {0.25: _row(share=0.95), 0.125: _row(share=0.89), 0.0625: _row(share=0.89)}
    assert lw.classify(rows)[0] == 'unresolved'          # share difference 0.06 > 0.05
    rows = {0.25: _row(), 0.125: _row(cont=False), 0.0625: _row()}
    assert lw.classify(rows)[0] == 'unresolved'
    assert lw.classify({0.25: _row(), 0.125: None, 0.0625: _row()})[0] == 'unresolved'


def test_score_true_false_and_missing():
    t = {('W40', 1314, dt): _row() for dt in lw.LADDER}
    t.update({('W40', 1315, dt): _row(dom=False) for dt in (0.125, 0.0625)})
    t.update({('L0', s, 0.125): _row(dom=False) for s in lw.SEEDS})
    sc = lw.score(t)
    assert sc['outcomes'] == {k: True for k in lw.FORECASTS}
    assert sc['brier'] == pytest.approx(np.mean([(p - 1) ** 2 for p in lw.FORECASTS.values()]))
    t[('W40', 1314, 0.0625)] = _row(dom=False)
    out = lw.score(t)['outcomes']
    assert out['R2'] is False and out['R3'] is False
    t[('L0', 1315, 0.125)] = None
    assert lw.score(t)['outcomes']['R5'] is None


def test_new_steps_use_bdf_and_existing_coarse_is_radau():
    src = (plc.SRC / 'run.py').read_text()
    m = re.search(r'clock = \("Radau".*?if dt==COARSE else \("BDF"', src)
    assert m and 'COARSE, FINE = .5, .25' in src
    assert all(dt != 0.5 for _, _, dt in lw.JOBS) and 0.5 not in lw.LADDER


def test_archived_rows_exist_and_score():
    for k in lw.ARCHIVED:
        r = lw.row(lw.load_prior(*k))
        assert set(('dominant', 'winner', 'contained', 'share36')) <= set(r)
    r = lw.row(lw.load_prior('W40', 1314, 0.25))
    assert r['dominant'] is True and r['winner'] == [('111100', '111111')] and r['contained']
    r = lw.row(lw.load_prior('W40', 1315, 0.25))
    assert r['contained'] is False


def test_compare_snapshots():
    s = [dict(t=float(t), n=64, water=0.4, wet=3, share=0.5, lead=[['a', 'b']], new_wet_pairs=[],
              labels=[1, -1], crossing=0) for t in (35.0, 36.0, 37.0)]
    assert lw.compare_snapshots(s, s)['passed']
    s2 = [dict(x) for x in s]
    s2[1]['share'] = 0.5 + 1e-9
    assert not lw.compare_snapshots(s2, s)['passed']
    s3 = [dict(x) for x in s]
    s3[0]['lead'] = [['c', 'd']]
    assert not lw.compare_snapshots(s3, s)['passed']
