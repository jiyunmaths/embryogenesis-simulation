"""polarity-sign-swap-v1: the felt-polarity mapping; with k = 0 the runner reproduces Codex's archived native and swap
results for a sample pair; with k = 0.725 the sign starts at the target birth (the earlier births still match the
archive) and the native arm keeps the native values; scorer on made-up records (no outcome)."""
import numpy as np
import pytest

from benchmarks import polarity_sign_swap as m


def test_felt_polarity_gives_the_corrected_tensions():
    wall = lambda p: 1. + .15 * m.felt(p, m.K)
    assert abs(m.K - .725) < 1e-12
    assert np.isclose(wall(1.), 1.15) and np.isclose(wall(0.), 1.725) and np.isclose(wall(0.) / wall(1.), 1.5)
    assert np.allclose(m.felt(np.linspace(0, 1, 5), 0.), np.linspace(0, 1, 5))


@pytest.fixture(scope='module')
def cohort():
    return m.sources()


def late_target(cohort):
    """A pair born in the second 8->16 batch, so the first batch's births are checked against the archive."""
    return next(s for s in cohort if s[2]['birth'] == 6.75)


def test_zero_k_reproduces_codex(cohort):
    seed, strength, target, archive = late_target(cohort)
    codex = m.codex_records()[seed, strength, target['mother']]
    native = m.capture(seed, strength, target, archive, 'native_k', k=0.)
    swapped = m.capture(seed, strength, target, archive, 'swap_k', k=0.)
    assert native['inside'] == codex['control_inside'] and swapped['inside'] == codex['single_inside']
    assert native['assigned'] == target['native_polarity'] and swapped['assigned'] == target['native_polarity'][::-1]
    assert native['felt_steps'] == swapped['felt_steps'] == 0


def test_corrected_sign_starts_at_the_birth(cohort):
    seed, strength, target, archive = late_target(cohort)
    r = m.capture(seed, strength, target, archive, 'native_k')        # raises if any earlier birth left the archive
    assert r['switch_time'] == target['birth'] == 6.75 and r['felt_steps'] > 0
    assert r['assigned'] == target['native_polarity'] and len(r['inside']) == 2 and m.clean(r)


def record(p, codex, arm, inside, ever=None):
    return dict(seed=p[0], strength=p[1], mother=p[2], arm=arm, inward=codex[p]['inward'], inside=list(inside),
                ever_inside=ever or [x > 0 for x in inside], quality=dict(lens_status=[], surface_area_max=0.))


def test_scorer_on_made_up_records():
    codex = m.codex_records()
    assert len(codex) == 78
    # reversal: native_k every inward lineage enters; swap_k none does, and outward sisters enter
    t = {}
    for p in codex:
        i = codex[p]['inward']
        t[(*p, 'native_k')] = record(p, codex, 'native_k', [2 if j == i else 0 for j in (0, 1)])
        t[(*p, 'swap_k')] = record(p, codex, 'swap_k', [0 if j == i else 1 for j in (0, 1)])
    s = m.score(t, codex)
    assert s['outcomes'] == dict(S1=True, S2=True, S3=True, S4=True, S5=True, S6=True, S7=True, S8=True)
    assert s['stats']['arms']['native_k']['inward'] == 78 and s['stats']['arms']['codex_native']['inward'] == 41
    # no effect: both arms copy Codex's native result; one failed run
    t = {(*p, a): record(p, codex, a, codex[p]['control_inside']) for p in codex for a in m.ARMS}
    first = sorted(codex)[0]
    t[(*first, 'swap_k')] = dict(seed=first[0], strength=first[1], mother=first[2], arm='swap_k', error='boom')
    s = m.score(t, codex)
    assert s['stats']['missing'] == 1 and s['outcomes'] == dict(S1=False, S2=False, S3=False, S4=True, S5=False, S6=True, S7=False, S8=False)
    # too many missing pairs: S2-S8 unscored
    for p in sorted(codex)[:9]:
        t[(*p, 'native_k')] = dict(seed=p[0], strength=p[1], mother=p[2], arm='native_k', error='boom')
    s = m.score(t, codex)
    assert s['outcomes']['S1'] is False and all(s['outcomes'][k] is None for k in ('S2', 'S3', 'S4', 'S5', 'S6', 'S7', 'S8'))


def test_design(cohort):
    assert len(cohort) == 78 and len(m.jobs()) == 156 and m.ARMS == ('native_k', 'swap_k')
    assert set(m.FORECASTS) == {f'S{i}' for i in range(1, 9)}
