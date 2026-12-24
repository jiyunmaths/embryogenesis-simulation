"""A separately registered tighter-tolerance confirmation of all original cases."""
from __future__ import annotations
import argparse,json,platform,shutil,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
from multiprocessing import get_context
import numpy as np
import scipy
from benchmarks.stage_response.local_profile_challenge import sha,write,plan,worker,CaseStore,summarize,REPO
from benchmarks.stage_response.source_snapshot import snapshot_sources
from embryo.local_profile_challenge import validate
from embryo.progenitor_formation import production_bounds


def validate_accuracy(cfg,oldcfg,oldresult):
    """Only numerical solver tolerances and explicit registration prose may differ."""
    prose={'version','date','question','scope','stop','gate_before_launch','solvers'}
    for key,value in oldcfg.items():
        if key not in prose and cfg.get(key)!=value:raise ValueError('Changed original condition '+key)
    if list(cfg['solvers'])!=list(oldcfg['solvers']):raise ValueError('Changed original solver order')
    for name in oldcfg['solvers']:
        expected=dict(oldcfg['solvers'][name],rtol=1e-11,atol=1e-13)
        if cfg['solvers'][name]!=expected:raise ValueError('Only registered tighter tolerances are allowed')
    failed=[x['name'] for x in oldresult['numerical_checks'] if not x['passed']]
    if not oldresult['complete'] or oldresult['numerical_pass'] or failed!=['solver_path']:raise ValueError('Expected immutable sole solver_path failure')
    validate(cfg)


def compare_original(cfg,newresult,newstore,oldresult,oldstore):
    n=cfg['cells'];B=production_bounds(cfg['parameters']);scale=np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])];cases=[]
    for task in plan(cfg):
        key=(task['source_clock'],task['pi'],task['arm'],task['solver']);new=newstore.readout_case(key);old=oldstore.readout_case(key)
        cases.append(dict(key=task['key'],max_normalized_path=float(abs((new['state'][:,:5*n]-old['state'][:,:5*n])/scale).max()),max_normalized_window=float(abs((new['window_GN']-old['window_GN'])/B[:2]).max())))
    fields=['codes','effective','held_effective','held_sustained','sham_stable','sham_unstable','recovered','persisted','coexpressed','other','unresolved','ineffective','ineligible','source_sensitive'];mismatches={key:np.argwhere(np.asarray(oldresult['readouts'][key])!=np.asarray(newresult['readouts'][key])).tolist() for key in fields};robust={key:np.argwhere(np.asarray(oldresult['readouts']['robust'][key])!=np.asarray(newresult['readouts']['robust'][key])).tolist() for key in oldresult['readouts']['robust']}
    cases.sort(key=lambda r:r['key']);return dict(cases=cases,max_normalized_path=max(c['max_normalized_path'] for c in cases),max_normalized_window=max(c['max_normalized_window'] for c in cases),categorical_mismatches=mismatches,robust_mismatches=robust)



def source_names(cfg=None):
    return ['embryo/local_profile_challenge.py','benchmarks/stage_response/local_profile_challenge.py','benchmarks/stage_response/local_profile_challenge_audit.py','tests/test_local_profile_challenge.py','tests/test_local_profile_challenge_audit.py','docs/local_profile_challenge_protocol.json','docs/local_profile_challenge.md','benchmarks/stage_response/local_challenge_preflight.py','docs/local_profile_challenge_preflight.json','benchmarks/stage_response/local_profile_challenge_plot.py','embryo/growing_local_transport.py','embryo/noise_formation.py','embryo/progenitor_formation.py','embryo/tristable.py','embryo/identity_state_map.py','benchmarks/stage_response/source_snapshot.py','benchmarks/stage_response/growing_local_formation_audit.py','benchmarks/stage_response/local_profile_challenge_accuracy.py','benchmarks/stage_response/local_profile_challenge_accuracy_audit.py','tests/test_local_profile_challenge_accuracy.py','tests/test_local_profile_challenge_accuracy_audit.py','docs/local_profile_challenge_accuracy_protocol.json','docs/local_profile_challenge_accuracy.md']

def run(protocol,output):
    cfg=json.loads(Path(protocol).read_text());spec=cfg['accuracy_original'];oldroot=Path(spec['root'])
    for name,pin in spec['hashes'].items():
        if sha(oldroot/name)!=pin:raise ValueError('Changed original '+name)
    oldcfg=json.loads((oldroot/'registration.json').read_text());oldresult=json.loads((oldroot/'result.json').read_text());validate_accuracy(cfg,oldcfg,oldresult)
    oldpins=json.loads((oldroot/'sources.json').read_text())
    for name,pin in oldpins.items():
        if sha(REPO/name)!=pin:raise ValueError('Changed frozen original source '+name)
    for spec in [cfg['parent'],*cfg.get('provenance',{}).values()]:
        for name,pin in spec['hashes'].items():
            if sha(Path(spec['root'])/name)!=pin:raise ValueError('Changed inherited provenance '+name)
    tasks=plan(cfg)
    if len(tasks)!=cfg['maximum_integrations'] or 2*len(tasks)!=cfg['maximum_segments']:raise ValueError('Changed bounded task matrix')
    root=Path(output);root.mkdir(parents=True,exist_ok=False);(root/'cases').mkdir();shutil.copyfile(protocol,root/'registration.json')
    names=source_names(cfg)
    pins=snapshot_sources([REPO/p for p in names],REPO,root/'source');write(root/'sources.json',pins);shutil.copyfile(oldroot/'initial.npz',root/'initial.npz');shutil.copyfile(oldroot/'source_preflight.json',root/'source_preflight.json');initial=dict(np.load(root/'initial.npz',allow_pickle=False))
    write(root/'launch.json',dict(tasks=tasks,protocol_sha256=sha(root/'registration.json'),python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,workers=cfg['workers'],threads_per_worker=1,original_root=str(oldroot),original_result_sha256=sha(oldroot/'result.json')));started=time.perf_counter();records=[]
    with ProcessPoolExecutor(max_workers=cfg['workers'],mp_context=get_context('spawn')) as pool:
        futures={pool.submit(worker,cfg,str(root),task):task for task in tasks}
        for job in as_completed(futures):
            try:records.append(job.result())
            except Exception as error:
                write(root/'failure.json',dict(task=futures[job],error=repr(error),completed=len(records)))
                for pending in futures:pending.cancel()
                raise
            write(root/'progress.json',dict(phase='integrating',complete=False,completed=len(records),total=len(tasks),elapsed_seconds=time.perf_counter()-started))
    write(root/'progress.json',dict(phase='summarizing',complete=False,completed=len(records),total=len(tasks),elapsed_seconds=time.perf_counter()-started));result=summarize(cfg,initial,CaseStore(root));result['accuracy_comparison']=compare_original(cfg,result,CaseStore(root),oldresult,CaseStore(oldroot));result['original_numerical_failure']=dict(root=str(oldroot),result_sha256=sha(oldroot/'result.json'),failed_checks=[c for c in oldresult['numerical_checks'] if not c['passed']])
    if any(sha(REPO/name)!=pin for name,pin in pins.items()):raise ValueError('Source changed during accuracy confirmation')
    for name,pin in cfg['accuracy_original']['hashes'].items():
        if sha(oldroot/name)!=pin:raise ValueError('Original artifact changed during confirmation '+name)
    records.sort(key=lambda r:r['key']);result.update(cases=records,elapsed_seconds=time.perf_counter()-started,protocol_sha256=sha(root/'registration.json'),artifact_hashes={p.name:sha(p) for p in root.iterdir() if p.suffix in ['.json','.npz'] and p.name!='progress.json'});write(root/'result.json',result);write(root/'progress.json',dict(phase='complete_audit_pending',complete=False,elapsed_seconds=result['elapsed_seconds']));return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',default='docs/local_profile_challenge_accuracy_protocol.json');p.add_argument('--output',required=True);a=p.parse_args();r=run(a.protocol,a.output);print(json.dumps(dict(numerical_pass=r['numerical_pass'],elapsed_seconds=r['elapsed_seconds'])))
