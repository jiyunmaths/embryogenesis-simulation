"""Run the registered 108 signed-cue replays and publish both lineage comparisons."""
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import fcntl
from multiprocessing import get_context
from pathlib import Path
import shutil

from benchmarks.stage_response import entry_cue as E, entry_cue_maps as M


ROOT = E.STUDIES.parent / 'benchmarks'
OUT = ROOT / 'entry-cue-v1'
REG = E.REPO / 'docs/entry_cue_two_anchor_registration.json'


def qualify_anchors(out, results):
    by_key = {E.key(r['job']): r for r in results}
    worst = 0.
    same = True
    pairs = 0
    for r in results:
        j = r['job']
        if j['method'] != 'Radau':
            continue
        bdf = by_key.get(E.key(dict(j, method='BDF')))
        if bdf is None:
            continue
        a, b = bdf['last_cleavage'], r['last_cleavage']
        worst = max(worst, E.sample_log_difference([a], [b]))
        for threshold in E.THRESHOLDS:
            same &= (E.profiles(a['concentrations'], threshold) == E.profiles(b['concentrations'], threshold)).all()
        pairs += 1
    return dict(radau_pairs=pairs, last_cleavage_max_log=worst,
                profiles_agree=bool(same), passed=bool(pairs == 18 and same and worst < E.LIMITS['solver_log']))


def run():
    reg = E.R.read(REG)
    for k, sha in {**reg['code_sha256'], **reg['input_sha256']}.items():
        if M.digest(E.REPO / k) != sha:
            raise RuntimeError('Registration mismatch: ' + k)
    OUT.mkdir(exist_ok=True)
    lock = (OUT / 'coordinator.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    preserved = OUT / REG.name
    if preserved.exists() and M.digest(preserved) != M.digest(REG):
        raise RuntimeError('Existing output has a different registration')
    shutil.copyfile(REG, preserved)
    js = reg['jobs']
    if js != E.jobs():
        raise RuntimeError('Job manifest mismatch')
    results, failures, todo = [], [], []
    for j in js:
        folder = OUT / 'jobs' / E.key(j)
        if (folder / 'result.json').is_file():
            saved = E.R.read(folder / 'result.json')
            if saved['job'] != j or saved.get('last_cleavage') is None or M.digest(folder / 'samples.json') != saved['samples_sha256']:
                raise ValueError('Incompatible existing arm ' + E.key(j))
            results.append(saved)
        elif folder.exists():
            raise RuntimeError('Inspect incomplete job before restarting: ' + str(folder))
        else:
            todo.append(j)
    def priority(j):
        return (j['eps'] not in (0., .1), j['clock'] != 'fine', j['method'] != 'BDF',
                j['history'], j['eps'], -j['side'])
    def progress():
        E.write_json(OUT / 'status.json', dict(updated=datetime.now(timezone.utc).isoformat(),
                     total=len(js), completed=[E.key(r['job']) for r in results],
                     failures=failures, output=str(OUT)))
    progress()
    with ProcessPoolExecutor(max_workers=4, mp_context=get_context('fork')) as pool:
        pending = {pool.submit(E.run_job, j, str(OUT)): j for j in sorted(todo, key=priority)}
        for f in as_completed(pending):
            j = pending[f]
            try:
                results.append(f.result())
            except Exception as exc:
                failures.append(dict(job=j, error=repr(exc)))
            progress()
    E.write_json(OUT / 'results.json', results)
    arms = M.from_reference(OUT)
    M.save(OUT, 'reference', arms)
    summary = E.assess(OUT, results, failures)
    summary['both_anchor_check'] = qualify_anchors(OUT, results)
    summary['qualified'] &= summary['both_anchor_check']['passed']
    summary['registration_sha256'] = M.digest(REG)
    E.write_json(OUT / 'result.json', summary)
    if not summary['qualified']:
        raise RuntimeError('Part A reference gates failed, see result.json')


if __name__ == '__main__':
    run()
