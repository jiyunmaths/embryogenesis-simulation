"""Commitment-memory study, version 2: the registered design of commitment-memory-v1 rerun after one fault fix.

Protocol: docs/commitment_memory_v2_protocol.md.  Design, jobs, windows, run summary and the statements C1-C12 are
imported unchanged from the pinned version-1 runner.  Differences: the pocket-body movement step no longer follows a
graph row naming a body that closed in the water step (the fault that stopped ten version-1 runs); the forecasts are
re-made knowing version 1; one added statement R1 (the 95 runs version 1 completed are reproduced exactly).

Commands: check, register, run, score.
"""
import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from benchmarks import commitment_memory as v1

base = v1.base
ROOT = v1.ROOT
STUDY = 'commitment-memory-v2'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/commitment_memory_v2_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-08-claude-commitment-memory-v2-verify.py'
FORECASTS = dict(C1=.85, C2=.92, C3=.93, C4=.95, C5=.03, C6=.97, C7=.01, C8=.93, C9=.03, C10=.60, C11=.95, C12=.97, R1=.90)


def task(job):
    begin = time.monotonic()
    out = v1.summarize(job, *v1.simulate(job))
    out.update(job=job, wall=time.monotonic() - begin)
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{v1.name(job)}.json').write_text(json.dumps(out))
    return v1.name(job), out['wall'], out.get('error', '')[:200]


def same(a, b):
    """Two run records agree: fate labels at every snapshot, and the cells' labels and addresses at every mark."""
    pick = lambda r: [(c['t'], c['addresses'], c['labels']) for c in r['cells']]
    return a['history'] == b['history'] and pick(a) == pick(b)


def score(table, old, obs=None):
    """Version-1 scoring of C1-C12 on this table, R1 against the version-1 table `old`, Brier on this study's forecasts."""
    s = v1.score(table, obs)
    out, stats = s['outcomes'], s['stats']
    kept = [k for k, r in old.items() if base.complete(r)]
    differ = sorted('-'.join(str(x) for x in k) for k in kept if k not in table or not same(table[k], old[k]))
    stats['replication'] = dict(compared=len(kept), differ=differ)
    out['R1'] = (not differ) if kept else None
    scored = {k: v for k, v in out.items() if v is not None}
    return dict(stats=stats, outcomes=out, scored=len(scored),
                brier=sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None,
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def load_table(out):
    table = {}
    for job in v1.jobs():
        path = out / 'runs' / f'{v1.name(job)}.json'
        if path.exists():
            table[v1.key(job)] = json.loads(path.read_text())
    return table


def pins():
    files = [Path(__file__), Path(v1.__file__), Path(base.__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py',
             ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/extracellular_amount.py', ROOT / 'embryo/regulation.py',
             ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py', PROTOCOL, ROOT / 'tests/test_commitment_memory.py',
             ROOT / 'tests/test_commitment_memory_study.py', ROOT / 'tests/test_commitment_memory_v2_study.py',
             ROOT / 'tests/test_body_closing.py', ROOT / 'tests/test_signal_treatment.py',
             ROOT / 'benchmarks/stage_response/README.md', VERIFIER, base.DATA / 'calibration_embryos.json', base.DATA / 'split.json']
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if (OUT / 'registration.json').exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True, exist_ok=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS,
        windows={s: v1.window(s) for s in v1.STAGES}, jobs=len(v1.jobs()), pins=pins()), indent=1))
    print('registered', STUDY)


def cmd_score():
    summary = score(load_table(OUT), load_table(v1.OUT))
    (OUT / 'summary.json').write_text(json.dumps(summary, indent=1))
    return summary


def cmd_run(workers):
    reg = json.loads((OUT / 'registration.json').read_text())
    if reg['pins'] != pins():
        raise ValueError('pinned files changed since registration')
    if (OUT / 'runs').exists():
        raise FileExistsError('this study has already been run')
    os.nice(19)
    order = sorted(v1.jobs(), key=lambda j: -v1.plan(j)[1])
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in order]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score()['outcomes'], indent=1))


def cmd_check():
    """Plumbing outside the registered grid: history 1316 at step 0.5 (control and every stage) through summary and
    this study's scoring, with the same records standing in for version 1.  No model outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    kinds = [None, *v1.STAGES]
    with ProcessPoolExecutor(len(kinds)) as pool:
        made = dict(pool.map(v1.check_one, kinds))
    for kind, out in made.items():
        print(kind or 'control', 'finished' if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    table = {v1.key(j): dict(made[j['stage']], job=j) for j in v1.jobs()}
    result = score(table, table)
    assert all('error' not in v for v in made.values())
    assert all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
    assert result['outcomes']['R1'] is True and result['stats']['replication']['compared'] == len(table)
    print(f'check completed in {time.monotonic() - begin:.1f} s (no model outcome printed)')


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('check', 'register', 'score'):
        sub.add_parser(cmd)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=10)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    else:
        dict(check=cmd_check, register=cmd_register, score=cmd_score)[args.cmd]()


if __name__ == '__main__':
    main()
