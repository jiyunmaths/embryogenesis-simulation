"""Four-case absolute-tolerance correction, preserving the failed input assay."""
from __future__ import annotations
import argparse
import copy
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import multiprocessing
import os
from pathlib import Path
import shutil
import time
from .network_formation import REPO, digest, read, require, write_new
from .opposing_input_control import plan, solve_job, summarize

PROTOCOL=REPO/'docs/opposing_input_accuracy_protocol.json'


def correction_tasks(cfg,parent_result):
    """Reject any expansion beyond the four original near-zero log failures."""
    tasks=[t for t in plan(cfg) if t['arm'].endswith('opposing') and t['variant']=='BDF_original']
    expected={t['key']+':positive-log' for t in tasks}
    require(len(tasks)==4 and {c['name'] for c in parent_result['failed_checks']}==expected,'Unexpected failure set; do not expand correction')
    require(parent_result['complete'] and not parent_result['numerical_checks_passed'],'Require completed failed parent')
    return tasks


def solver_configuration(cfg,atol):
    require(atol==1e-15 and cfg['variants']['BDF_original']==dict(method='BDF',rtol=1e-10,atol=1e-12),'Changed numerical correction')
    corrected=copy.deepcopy(cfg);corrected['variants']['BDF_original']['atol']=atol
    return corrected


def compose_references(parent,root,tasks,corrected_keys):
    """Build a transparent view: new files for four cases, immutable links for 28."""
    parent,root=Path(parent),Path(root);references={}
    for t in tasks:
        if t['key'] in corrected_keys:continue
        for suffix in ['.npz','.json']:
            src=(parent/'cases'/(t['key']+suffix)).resolve();dst=root/'cases'/(t['key']+suffix)
            require(src.is_file() and not dst.exists() and not dst.is_symlink(),'Invalid reused reference')
            dst.symlink_to(src);references[str(dst.relative_to(root))]=dict(path=str(src),sha256=digest(src))
    return references


def run(root):
    correction=read(PROTOCOL);parent=Path(correction['parent_root']);root=Path(root)
    require(not root.exists(),'Preserve previous outputs')
    for path,pin in correction['parent_pins'].items():require(digest(path)==pin,'Changed pinned parent '+path)
    original=read(parent/'registration.json');cfg=original['protocol'];old=read(parent/'result.json')
    for path,pin in {**original['sources_sha256'],**cfg['parent_receipts'],**cfg['source_files']}.items():require(digest(path)==pin,'Changed producer/source '+path)
    manifest=read(parent/'artifact_manifest.json')
    require(all(digest(parent/p)==v['sha256'] for p,v in manifest['files'].items()),'Parent artifact changed')
    tasks=plan(cfg);selected=correction_tasks(cfg,old);selected_keys={t['key'] for t in selected}
    require(selected_keys==set(correction['solver_overrides']) and len(selected_keys)==correction['new_integrations']==4,'Changed four-case budget')
    numerical=solver_configuration(cfg,correction['corrected_atol'])
    override=numerical['variants']['BDF_original']
    require(all(v==override for v in correction['solver_overrides'].values()),'Changed solver overrides')
    paths=[PROTOCOL,Path(__file__).resolve(),REPO/'embryo/opposing_input_control.py',REPO/'embryo/graph_cleavage.py',
           REPO/'embryo/graph_daughter_exchange.py',REPO/'embryo/network_formation.py',REPO/'embryo/spatial_ligand.py',
           REPO/'embryo/tristable.py',REPO/'tests/test_opposing_input_accuracy.py',REPO/'docs/opposing_input_accuracy.md',
           REPO/'benchmarks/stage_response/opposing_input_accuracy_audit.py',REPO/'benchmarks/stage_response/opposing_input_control_audit.py']
    pins={str(p):digest(p) for p in paths}
    root.mkdir(parents=True);(root/'source').mkdir();(root/'cases').mkdir()
    for i,p in enumerate(paths):shutil.copyfile(p,root/'source'/f'{i:02d}-{p.name}')
    reused=compose_references(parent,root,tasks,selected_keys)
    write_new(root/'registration.json',dict(registered_at_utc=datetime.now(timezone.utc).isoformat(),protocol=cfg,correction=correction,
        sources_sha256=pins,tasks=tasks,executed_tasks=selected,reused_files=reused))
    for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[key]='1'
    started=time.perf_counter();fresh=[]
    with ProcessPoolExecutor(max_workers=2,mp_context=multiprocessing.get_context('spawn')) as pool:
        futures={pool.submit(solve_job,t,numerical,str(root)):t for t in selected}
        for future in as_completed(futures):
            try:fresh.append(future.result())
            except Exception as error:
                write_new(root/'failure.json',dict(task=futures[future],error=repr(error),completed=len(fresh)))
                for pending in futures:pending.cancel()
                raise
            print(f"Completed corrected case {len(fresh)}/4: {fresh[-1]['key']}",flush=True)
    records=[t for t in old['cases'] if t['key'] not in selected_keys]+fresh
    require(all(digest(p)==h for p,h in pins.items()),'Source changed during execution')
    require(all(digest(root/p)==v['sha256'] and str((root/p).resolve())==v['path'] for p,v in reused.items()),'Reused reference changed')
    result=summarize(root,cfg,records)
    result.update(integrations=len(fresh),evaluated_trajectories=len(records),reused_trajectories=28,cases=records,
        corrected_cases=sorted(selected_keys),solver_overrides=correction['solver_overrides'],elapsed_seconds=time.perf_counter()-started,
        original_failed_assay_preserved=True)
    write_new(root/'result.json',result)
    write_new(root/'completion.json',dict(result_sha256=digest(root/'result.json'),registration_sha256=digest(root/'registration.json')))
    print({k:result[k] for k in ['complete','integrations','evaluated_trajectories','numerical_checks_passed','failed_checks','elapsed_seconds']},flush=True)
    return result

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True);parser.add_argument('--execute',action='store_true')
    args=parser.parse_args();require(args.execute,'Read the registered correction and pass --execute');run(args.output)
