"""Advance verified entry states on one GPU, score each completed geometry on CPU."""
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import subprocess
import time
import traceback

from embryo.reporting import write_json
from .zygote_granddaughter_prepare import ROOT, M
from .zygote_granddaughter_moving import run as mechanics
from .zygote_granddaughter_assay import run as assay,evaluate,PREFIX_SAMPLES


def score_case(case):
    for variant in ('primary','half_step','thin_geometry'):
        assay(case,variant,'moving')


def score_prefix(case):
    folder=ROOT/case
    while not (folder/'geometry'/f'sample-{PREFIX_SAMPLES:03}.npz').is_file():
        if (folder/'wave-failure.json').is_file():
            return
        time.sleep(20)
    for variant in ('primary','half_step'):
        write_json(folder/f'predivision-{variant}.json',evaluate(case,variant,'moving',[456],prefix=True))


def assess():
    pairs=[]
    for case in M.CASES:
        for variant in ('primary','half_step','thin_geometry'):
            row=M.B.read(ROOT/case/'moving'/variant/'summary.json')
            pairs.append((case,variant,row['bracket']))
    if any(pair is None for _,_,pair in pairs):
        write_json(ROOT/'moving-comparison.json',dict(universal_bracket=None,individual_brackets=pairs))
        return
    high=max(pair[1] for _,_,pair in pairs)
    common=[high-1,high]
    checks={}
    for case,variant,pair in pairs:
        folder=ROOT/case/'moving'/variant
        if list(pair)==common:
            rows={t:M.B.read(folder/f'dose-{t}.json')['families'] for t in common}
        else:
            rerun=evaluate(case,variant,'moving',common)
            write_json(folder/'common-dose-confirmation.json',rerun)
            rows={t:rerun['families'][str(t)] for t in common}
        checks[f'{case}_{variant}']={str(t):[k for k,r in rows[t].items() if not r['retained']] for t in common}
    if any(c[str(high)] for c in checks.values()) or not any(c[str(high-1)] for c in checks.values()):
        raise ValueError('Common threshold not confirmed')
    write_json(ROOT/'moving-comparison.json',dict(universal_bracket=common,individual_brackets=pairs,
               failures=checks,passed=True))


if __name__=='__main__':
    while not all((ROOT/c/'entry.json').exists() for c in M.CASES):
        service=subprocess.run(['systemctl','--user','is-active','zygote-granddaughter-prepare-v1.service'],
                               capture_output=True,text=True)
        if service.stdout.strip() not in ('active','activating') and not all((ROOT/c/'entry.json').exists() for c in M.CASES):
            raise RuntimeError('Entry reconstruction stopped; inspect the preparation journal')
        time.sleep(20)
    if not M.B.read(ROOT/'tiled-force-check.json')['passed']:
        raise ValueError('Missing tiled force qualification')
    with ProcessPoolExecutor(1,mp_context=multiprocessing.get_context('spawn')) as pool:
        tasks=[]
        for case in M.CASES:
            write_json(ROOT/'campaign-status.json',dict(stage='moving mechanics',case=case))
            tasks.append(pool.submit(score_prefix,case))
            try:
                mechanics(case)
            except BaseException:
                write_json(ROOT/case/'wave-failure.json',dict(traceback=traceback.format_exc(),ended=M.B.now()))
                raise
            tasks.append(pool.submit(score_case,case))
        for t in tasks:t.result()
    assess()
    write_json(ROOT/'campaign-status.json',dict(stage='complete'))
