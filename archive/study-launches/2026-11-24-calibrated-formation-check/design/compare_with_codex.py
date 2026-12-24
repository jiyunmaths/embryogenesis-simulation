"""Reported only, after the run is scored: do this run and Codex's 18:37 run agree? Written at registration from Codex's code, before opening its outputs.

Shared statistics must be equal to 1e-9 per embryo and gain setting. Verdicts are also recomputed here under Codex's rule (one fixed set of limits)."""
import json
import sys
from pathlib import Path

NAMES = dict(entry_sum='sum0', entry_contrast='d0', unresolved='unresolved', exit_N='exitN', exit_G='exitG', exit='exit',
             movement='move', centered_movement='move_demeaned', end_spread='spread')
LIMITS = dict(entry_sum=('F1', 'sum0', 'low'), movement=('F2', 'move', 'high'), exit=('F3', 'exit', 'high'), exit_G=('F4', 'exitG', 'high'))
TEST = ('NG-5', 'NG-7')


def compare(mine, codex, tol=1e-9):
    diffs, missing = {}, []
    for key, v in mine['grid'].items():
        n, g = key[1:].split('_G')
        for u in TEST:
            theirs = codex['embryos'][u][f'L_{n}_{g}']
            for a, b in NAMES.items():
                x, y = theirs.get(a), v['embryos'][u][b]
                if x is None or y is None:
                    missing.append((key, u, a)); continue
                diffs[key, u, a] = abs(x-y)
    worst = max(diffs, key=diffs.get) if diffs else None
    fixed = mine['limits']['N1_G1']
    under = {f: all((v['mean'][s] < fixed[s]) if side == 'low' else (v['mean'][s] > fixed[s]) for v in mine['grid'].values())
             for f, s, side in LIMITS.values()}
    verdicts = {f: dict(mine_nominal=mine['items'][f+'_nominal'], mine_robust=mine['items'][f+'_robust'], mine_robust_fixed_limits=under[f],
                        codex_nominal=codex['decisions'][c]['nominal'], codex_robust=codex['decisions'][c]['robust'])
                for c, (f, _, _) in LIMITS.items()}
    verdicts['F5'] = dict(mine_nominal=mine['items']['F5_nominal'], codex_nominal=codex['F5'])
    return dict(statistics=len(diffs), unavailable=missing, worst=worst, worst_difference=diffs.get(worst), agree=bool(diffs) and max(diffs.values()) <= tol,
                verdicts=verdicts)


if __name__ == '__main__':
    r = compare(json.loads((Path(sys.argv[1])/'result.json').read_text()), json.loads(Path(sys.argv[2]).read_text()))
    print(json.dumps(r, indent=1, default=str))
