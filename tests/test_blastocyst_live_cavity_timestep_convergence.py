"""Fast tests of the timestep-convergence runner's rules (no model run)."""
import copy

import pytest

from benchmarks import blastocyst_live_cavity_timestep_convergence as tc
from embryo import live_cavity as lc


def row(t, leader=(('a', 'b'),), share=.9, wet=1, water=1., labels=None):
    return dict(t=t, n=64, wet=wet, water=water, share=share, clearance=.2, leader=[list(x) for x in leader],
                centroid=[0, 0, 0], labels=labels or {'x': 1, 'y': -1})


def run(**changes):
    rows = [row(t) for t in tc.CHECKPOINTS]
    for t, change in changes.get('at', {}).items():
        rows[tc.CHECKPOINTS.index(t)].update(change)
    return dict(rows=rows, qualified=changes.get('qualified', True))


def test_arms_and_forecasts():
    arms = tc.arms()
    assert len(arms) == 13 and set(tc.FORECASTS) == {f'T{i}' for i in range(1, 9)}
    for seed in tc.SEEDS:
        for dt in tc.LADDER:
            a = arms[tc.tag(seed, dt)]
            assert a['grn_clock'] == ('BDF', 1e-9, 1e-11) and a['slit_intervals'] == 512
    assert arms['H1']['dt'] * arms['H1']['hydraulic_fraction'] == pytest.approx(.125 * .01)
    assert arms['H2']['dt'] * arms['H2']['hydraulic_fraction'] == pytest.approx(.25 * .01)
    assert arms['P1']['cue'] != 1e-4 and abs(arms['P1']['cue'] / 1e-4 - 1) < 2e-8


def test_parameters_default_to_archived_choice():
    p = lc.LiveCavityParams.archived()
    assert p.grn_clock is None and p.slit_intervals is None
    assert lc.LiveCavity(p).intervals == 256
    assert lc.LiveCavity(lc.LiveCavityParams.archived(dt=.25)).intervals == 512
    assert lc.LiveCavity(lc.LiveCavityParams.archived(slit_intervals=512)).intervals == 512


def test_leader_maps_compartment_to_origin():
    result = dict(persistent_events=[dict(compartment=['cavity-1', 'cavity-1'], old_contact=['b', 'a'])])
    origin = tc.former(result)
    assert tc.leader(dict(lead=[['cavity-1', 'cavity-1']]), origin) == [('a', 'b')]
    assert tc.leader(dict(lead=[['b', 'a'], ['c', 'd']]), origin) == [('a', 'b'), ('c', 'd')]


@pytest.mark.parametrize('change,part', [
    (dict(leader=[['c', 'd']]), 'leader'), (dict(share=.84), 'share'), (dict(wet=2), 'wet'),
    (dict(water=1.06), 'water'), (dict(labels={'x': 1, 'y': 1}), 'labels')])
def test_each_part_of_the_agreement_rule(change, part):
    a, b = row(48.), row(48.)
    b.update(change)
    ok, parts = tc.agree_at(a, b)
    assert not ok and not parts[part] and sum(not v for v in parts.values()) == 1


def test_tolerances_are_inclusive_and_overlap_counts():
    a = row(48.)
    assert tc.agree_at(a, dict(row(48.), share=.86, water=1.04))[0]
    assert tc.agree_at(a, dict(row(48.), leader=[['a', 'b'], ['c', 'd']]))[0]


def test_horizon_stops_at_first_disagreement():
    c = tc.compare(run(), run(at={30.: dict(wet=3)}))
    assert c['horizon'] == 24. and not c['through_end']
    assert c['horizon_without_wet_count'] == 48.
    assert c['table'][-1]['agree']          # later agreement does not extend the horizon
    assert tc.compare(run(), run())['through_end']
    assert tc.compare(run(), run(at={12.: dict(wet=3)}))['horizon'] is None
    assert tc.compare(run(), run(qualified=False)) is None


def test_verdicts():
    yes, no = dict(through_end=True), dict(through_end=False)
    assert tc.verdict([no, yes, yes]) == 'converged at 0.125'
    assert tc.verdict([yes, no, yes]) == 'provisional at 0.0625'
    assert tc.verdict([yes, yes, no]) == 'not converged'
    assert tc.verdict([yes, None, yes]) == 'unscored'


def test_score_on_identical_and_on_divergent_runs():
    runs = {name: run() for name in tc.arms()}
    s = tc.score(runs)
    assert s['outcomes'] == dict(T1=True, T2=True, T3=True, T4=True, T5=True, T6=True, T7=True, T8=False)
    assert s['scored'] == 8 and s['sensitive'] is False
    runs = copy.deepcopy(runs)
    runs[tc.tag(1314, .0625)] = run(at={48.: dict(leader=[['c', 'd']], share=.3)})
    runs['P1'] = run(at={48.: dict(wet=5)})
    runs['H1'] = None
    s = tc.score(runs)
    assert s['verdicts'][1314] == 'not converged' and s['verdicts'][1315] == 'converged at 0.125'
    assert s['outcomes']['T1'] is False and s['outcomes']['T5'] is False and s['outcomes']['T4'] is True
    assert s['outcomes']['T7'] is None and s['outcomes']['T8'] is True and s['scored'] == 7
    assert s['ladders'][1314][-1]['horizon'] == 42.


def test_failed_ladder_run_leaves_forecasts_unscored():
    runs = {name: run() for name in tc.arms()}
    runs[tc.tag(1315, .0625)] = None
    s = tc.score(runs)
    assert s['outcomes']['T2'] is None and s['outcomes']['T3'] is None and s['outcomes']['T4'] is None
    assert s['outcomes']['T1'] is True
