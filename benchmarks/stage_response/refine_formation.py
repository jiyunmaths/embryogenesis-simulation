"""Numerical-override wrapper around the existing parameterized formation assay."""
from __future__ import annotations
import argparse,copy,json,multiprocessing,os,shutil,time
from concurrent.futures import ProcessPoolExecutor,as_completed
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
from embryo.formation_assay import plan,solve_segment,summarize,trajectory
from embryo.network_formation import REPO,digest,read,require,write_new


def selected_tasks(base,repair,parent_result):
    expected='well_mixed-a0250-s11005-Radau-suffix:path'
    require(parent_result['complete'] and not parent_result['numerical_checks_passed'] and [v['name'] for v in parent_result['failed_checks']]==[expected],'Unexpected parent failure set')
    require(repair['context']=='well_mixed' and repair['sigma']==.025 and repair['seed']==11005,'Changed single condition')
    tasks=[t for stage in ['prefix','suffix'] for t in plan(base,stage) if t['context']==repair['context'] and t['sigma']==repair['sigma'] and t['seed']==repair['seed']]
    require(len(tasks)==repair['new_segment_integrations']==4 and {t['key'] for t in tasks}==set(repair['overrides']),'Changed four-segment budget')
    return tasks


def numerical_configuration(base,repair):
    result=copy.deepcopy(base)
    for variant in base['variants']:
        override=dict(method=base['variants'][variant]['method'],rtol=1e-13,atol=1e-16)
        require(all(v==override for k,v in repair['overrides'].items() if '-'+variant+'-' in k),'Changed tolerance correction')
        result['variants'][variant]=override
    return result


def convergence_diagnostics(root,base,repair,selected):
    from embryo.formation_assay import VectorReception
    diagnostics=[]
    for task in selected:
        if task['stage']!='suffix':continue
        old=trajectory(repair['parent_root'],task);new=trajectory(root,task);bounds=VectorReception(base,task['context'],np.ones(base['cells'])).upper_bounds;size=len(bounds)
        err=abs(old['state'][:,:size]-new['state'][:,:size])/bounds;i,j=np.unravel_index(err.argmax(),err.shape);late=old['times']>=80
        diagnostics.append(dict(variant=task['variant'],maximum_normalized_change=float(err[i,j]),peak_time=float(old['times'][i]),variable_index=int(j),
            cue_endpoint_change=float(err[old['times']==10].max()),late_maximum_change=float(err[late].max()),final_maximum_change=float(err[-1].max())))
    return diagnostics


def run(protocol,root):
    protocol=Path(protocol).resolve();repair=read(protocol);root=Path(root);parent=Path(repair['parent_root']);require(not root.exists(),'Preserve existing output')
    require(repair['version']=='formation-refinement-v1','Changed correction version')
    for path,pin in repair['parent_pins'].items():require(digest(path)==pin,'Changed parent '+path)
    original=read(parent/'registration.json');base=original['protocol'];old=read(parent/'result.json');audit=read(parent/'independent_audit.json')
    require({v['name'] for v in audit['failed']}=={v['name'] for v in old['failed_checks']},'Parent audit has extra disagreements')
    for path,pin in original['sources_sha256'].items():require(digest(path)==pin,'Changed source '+path)
    require(all(digest(parent/p)==v['sha256'] for p,v in read(parent/'artifact_manifest.json')['files'].items()),'Changed archived parent artifact')
    selected=selected_tasks(base,repair,old);selected_keys={t['key'] for t in selected};numeric=numerical_configuration(base,repair)
    all_tasks=[t for stage in ['prefix','suffix'] for t in plan(base,stage)]
    paths=[protocol,Path(__file__).resolve(),REPO/'docs/formation_refinement.md',REPO/'tests/test_formation_refinement.py',REPO/'embryo/formation_assay.py',
        REPO/'embryo/ligand_pulse.py',REPO/'embryo/network_formation.py',REPO/'embryo/spatial_ligand.py',REPO/'embryo/tristable.py',
        REPO/'benchmarks/stage_response/formation_refinement_audit.py']
    pins={str(p):digest(p) for p in paths};root.mkdir(parents=True);(root/'cases').mkdir();(root/'source').mkdir()
    for i,p in enumerate(paths):shutil.copyfile(p,root/'source'/f'{i:02d}-{p.name}')
    write_new(root/'registration.json',dict(registered_at_utc=datetime.now(timezone.utc).isoformat(),protocol=base,correction=repair,solver_overrides=repair['overrides'],
        sources_sha256=pins,tasks=all_tasks,executed_tasks=selected))
    records=[]
    for record in old['cases']:
        if record['key'] in selected_keys:continue
        for ext in ['.npz','.json']:(root/'cases'/(record['key']+ext)).symlink_to((parent/'cases'/(record['key']+ext)).resolve())
        records.append(record)
    for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[key]='1'
    started=time.perf_counter();fresh=[]
    with ProcessPoolExecutor(max_workers=2,mp_context=multiprocessing.get_context('spawn')) as pool:
        for stage in ['prefix','suffix']:
            futures={pool.submit(solve_segment,t,numeric,str(root)):t for t in selected if t['stage']==stage}
            for future in as_completed(futures):
                try:fresh.append(future.result())
                except Exception as error:
                    write_new(root/'failure.json',dict(task=futures[future],error=repr(error),new_completed=len(fresh)))
                    for pending in futures:pending.cancel()
                    raise
                print(f"Completed refined segment {len(fresh)}/4: {fresh[-1]['key']}",flush=True)
    require(all(digest(p)==h for p,h in pins.items()),'Source changed during execution')
    result=summarize(root,base,records+fresh)
    old_outcomes={v['key']:v for v in old['outcomes']};fields=['formed','final_band_codes','final_band_counts','late_minimum_band_counts','late_maximum_band_counts','late_band_stable_cells']
    result.update(segment_integrations=len(fresh),evaluated_segments=len(records)+len(fresh),reused_segments=len(records),new_trajectories=2,reused_trajectories=290,
        cases=records+fresh,solver_overrides=repair['overrides'],convergence_diagnostics=convergence_diagnostics(root,base,repair,selected),
        outcome_changes=[dict(key=v['key'],fields=[k for k in fields if v[k]!=old_outcomes[v['key']][k]]) for v in result['outcomes'] if any(v[k]!=old_outcomes[v['key']][k] for k in fields)],
        elapsed_seconds=time.perf_counter()-started,original_failed_matrix_preserved=True)
    write_new(root/'result.json',result);write_new(root/'completion.json',dict(result_sha256=digest(root/'result.json'),registration_sha256=digest(root/'registration.json')))
    print({k:result[k] for k in ['complete','numerical_checks_passed','failed_checks','outcome_changes','elapsed_seconds']},flush=True);return result

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--protocol',type=Path,required=True);parser.add_argument('--output',type=Path,required=True);parser.add_argument('--execute',action='store_true');args=parser.parse_args()
    require(args.execute,'Read the fixed numerical protocol and pass --execute');run(args.protocol,args.output)
