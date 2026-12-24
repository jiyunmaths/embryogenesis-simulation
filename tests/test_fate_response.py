"""Scoring of the fate-response study on made-up run tables."""
import itertools

from benchmarks import fate_response as st

CELLS = [''.join(b) for b in itertools.product('01', repeat=6)]
SPLIT = {c: 1 if c[0] == '0' else -1 for c in CELLS}
ALL_N, ALL_G = dict.fromkeys(CELLS, 1), dict.fromkeys(CELLS, -1)
SWAP = {c: -v for c, v in SPLIT.items()}


def flipped(k):
    lab = dict(SPLIT)
    for c in CELLS[32:32 + k]:
        lab[c] = 1
    return lab


def run(arm, seed, end=SPLIT, release=SPLIT, water=80., **extra):
    snap = lambda t, lab: dict(t=t, addresses=CELLS, labels=[lab[c] for c in CELLS], inner=[False] * 64, state=[[0., 0., 4.]] * 64, water=0.)
    vals = [end[c] for c in CELLS]
    r = dict(job=dict(arm=arm, seed=seed), reached=42., history=[], cells=[snap(30., release), snap(42., end)], trace=[], ligand=[], body_log=[],
             end=dict(t=42., water=water, wet=0, share=1., lead=['B1'], counts=[vals.count(1), vals.count(-1), vals.count(0)]),
             first=dict(t=19.8, event='open', pair=['a', 'b']), opens=1,
             ledger=dict(influx=1., efflux=0., residual_abs=0.), status=[], envelope_vol_error=0., surface_area_max=0.)
    r.update(extra)
    return r


def table(**change):
    return {(arm, s): run(arm, s, **change.get(arm, {})) for arm in st.ARMS for s in st.SEEDS}


FULL = dict(block_late=dict(end=ALL_N, release=ALL_N, water=82.), add_late=dict(end=ALL_G, release=ALL_G), half_late=dict(end=flipped(10)),
            block_pulse6=dict(release=ALL_N), add_pulse6=dict(release=ALL_G))


def test_all_true():
    s = st.score(table(**FULL))
    assert all(s['outcomes'].values()), s['outcomes']
    assert s['stats']['changed_block_late'][1311] == 32 and s['stats']['counts_release_block_pulse6'][1311] == [64, 0, 0]


def test_all_false_where_possible():
    t = table(block_late=dict(end=flipped(20), water=90.), add_late=dict(end=flipped(5)), block_pulse1=dict(end=flipped(3)),
              block_pulse6=dict(end=ALL_N, release=flipped(10)), add_pulse6=dict(end=ALL_G), block_early_pulse=dict(end=SWAP))
    o = st.score(t)['outcomes']
    assert o == dict(R1=True, R2=False, R3=False, R4=False, R5=False, R6=False, R7=False, R8=False, R9=False, R10=True,
                     R11=False, R12=False), o


def test_gates():
    t = table(**FULL)
    t[('control', 1314)]['error'] = 'boom'
    del t[('add_pulse6', 1311)]
    s = st.score(t)
    o = s['outcomes']
    assert o['R1'] is False and o['R4'] is None and o['R5'] is None and o['R8'] is None and o['R11'] is None and o['R12'] is None
    assert o['R9'] is None and o['R2'] is True and o['R3'] is True and o['R6'] is True and o['R7'] is True and o['R10'] is True
    assert s['scored'] == 6


def test_brier():
    s = st.score(table(**FULL))
    want = sum((1 - p)**2 for p in st.FORECASTS.values()) / len(st.FORECASTS)
    assert abs(s['brier'] - want) < 1e-12
