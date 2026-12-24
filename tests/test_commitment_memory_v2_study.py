"""Version-2 scoring: version-1 statements unchanged, the replication statement, and this study's Brier score."""
import copy

from benchmarks import commitment_memory_v2 as st
from tests import test_commitment_memory_study as made


def test_replication_and_brier():
    old = made.table()
    new = copy.deepcopy(old)
    s = st.score(new, old, made.OBS)
    o = s['outcomes']
    assert o['R1'] is True and s['stats']['replication'] == dict(compared=105, differ=[]) and s['scored'] == 13
    assert {k: o[k] for k in st.v1.FORECASTS} == st.v1.score(new, made.OBS)['outcomes']
    assert abs(s['brier'] - sum((p - float(o[k]))**2 for k, p in st.FORECASTS.items()) / 13) < 1e-12
    assert s['held'] == sum((st.FORECASTS[k] >= .5) == o[k] for k in o)


def test_a_changed_label_or_a_missing_run_breaks_replication():
    old = made.table()
    new = copy.deepcopy(old)
    k = ('m8', '051514_R3', 1314)
    new[k]['cells'][-1]['labels'][0] *= -1
    assert st.score(new, old, made.OBS)['stats']['replication']['differ'] == ['m8-051514_R3-1314']
    del new[k]
    s = st.score(new, old, made.OBS)
    assert s['outcomes']['R1'] is False and s['outcomes']['C1'] is False


def test_runs_version_1_did_not_complete_are_not_compared():
    old = made.table()
    new = copy.deepcopy(old)
    for seed_key in [k for k in old if k[2] == 1312 and k[0] == 'm4']:
        old[seed_key]['error'] = 'boom'
        new[seed_key]['cells'][-1]['labels'][0] *= -1
    s = st.score(new, old, made.OBS)
    assert s['stats']['replication']['compared'] == 105 - 7 and s['outcomes']['R1'] is True
