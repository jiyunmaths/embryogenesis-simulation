"""Tests of the gene-rate-scale-v1 runner.  Synthetic rows only; no run is made."""
import json
import numpy as np
import pytest

from benchmarks import gene_rate_scale_study as g


def test_factor_is_the_measurement_not_a_dial():
    assert g.FACTOR == pytest.approx(1.6/(2.3/np.log(2.)), abs=5e-5)
    assert isinstance(g.FACTOR, float) and json.dumps(g.ARMS)


def test_arms_and_jobs():
    assert set(g.ARMS) == {'base', 'slow', 'slow_gata6_half'}
    assert len(g.jobs()) == 15
    assert [j['arm'] for j in g.jobs()[:2]] == ['base', 'slow']
    assert {j['arm'] for j in g.jobs()[-5:]} == {'slow_gata6_half'}


def test_options_put_the_factor_in_settings_and_leave_base_frozen():
    base, slow = g.options('base'), g.options('slow')
    assert 'gene_rate_scale' not in base['settings']
    assert slow['settings']['gene_rate_scale'] == pytest.approx(g.FACTOR)
    assert base['settings']['signal_treatment'] == slow['settings']['signal_treatment']
    assert {k: v for k, v in base.items() if k != 'settings'} == {k: v for k, v in slow.items() if k != 'settings'}
    assert g.options('slow_gata6_half')['gata6_dose'] == .5


def test_options_keep_the_frozen_clock_and_step():
    o = g.options('slow')
    assert o['dt'] == .0625 and o['clock'] == 3. and o['clock_z'] == .4
    assert o['settings']['commit_time'] == .5


def row(t, n, labels, cls=None):
    k = len(labels)
    return dict(t=t, n=n, labels=list(labels), cls=cls or 'I'*k,
                addresses=[f'{i:04b}' for i in range(k)],
                water_pl=400., out_um2=[0.]*k, ctr=[[0., 0., 1.]]*k,
                cav=[0., 0., -1.], cav_face=[100.]*k)


def test_settle_is_the_later_of_the_two_half_times():
    r = dict(rows=[row(10., 32, [0]*8), row(12., 64, [1, 1, 1, 1, 0, 0, 0, 0]),
                   row(14., 64, [1, 1, 1, 1, -1, -1, -1, -1])])
    assert g.settle(r) == 14.          # NANOG reaches half at 12, GATA6 only at 14


def test_settle_is_none_when_a_lineage_never_appears():
    r = dict(rows=[row(10., 32, [0]*8), row(14., 64, [1]*8)])
    assert g.settle(r) is None         # no GATA6-high cells at the end


def test_shares64_reads_the_last_row_in_the_band():
    r = dict(rows=[row(12., 64, [1, 1, -1, 0]), row(16., 70, [1, -1, -1, 0]), row(20., 128, [1, 1, 1, 1])])
    assert g.shares64(r) == (25.0, 50.0, 25.0)


def test_shares64_ignores_non_icm_cells():
    r = dict(rows=[row(12., 64, [1, -1, 0, 0], cls='IITT')])
    assert g.shares64(r) == (50.0, 50.0, 0.0)


def test_clean_requires_the_recorded_factor_to_match_the_arm():
    r = dict(gene_rate_scale=1.0)
    assert g.clean(r, 'slow') is False
    r = dict(gene_rate_scale=g.FACTOR)
    assert g.clean(r, 'base') is False


def test_pins_cover_the_edited_model_files_and_the_verifier():
    p = set(g.pins())
    for want in ('embryo/extracellular_amount.py', 'embryo/live_cavity.py', 'embryo/pocket_body.py',
                 'embryo/regulation.py', 'tests/test_gene_rate_scale.py',
                 'docs/gene_rate_scale_protocol.md', 'reviews/2026-12-19-claude-gene-rate-scale-verify.py'):
        assert want in p, want
