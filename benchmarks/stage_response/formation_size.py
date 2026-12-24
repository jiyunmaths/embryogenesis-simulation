"""Bounded cell-number comparison, reusing qualified n=16 formation paths."""
from __future__ import annotations
import argparse,copy,json,multiprocessing,os,shutil,time
from concurrent.futures import ProcessPoolExecutor,as_completed
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
from embryo.formation_assay import cue_vector,plan,solve_segment,summarize
from embryo.network_formation import REPO,digest,read,require,write_new


def configurations(spec,base):
    require(spec['version']=='formation-cell-number-v1','Unknown size study')
    require(spec['cell_counts']==[8,16,32] and spec['amplitudes']==[.03,.1] and spec['seeds']==list(range(11001,11013)),'Changed bounded matrix')
    require(base['cells']==16 and base['epsilon']==0. and base['capacity_per_cell']==1.,'Changed baseline')
    require(spec['workers']==2,'Changed workers')
    configs={}
    for n in spec['cell_counts']:
        c=copy.deepcopy(base);c.update(version=spec['version'],cells=n,amplitudes=spec['amplitudes'],seeds=spec['seeds'],draws=[])
        c['question']=spec['question'];c['scope']=spec['scope']
        for seed in c['seeds']:
            raw=np.random.Generator(np.random.PCG64(seed)).standard_normal(n)
            c['draws'].append(dict(seed=seed,raw=raw.tolist(),centered=(raw-raw.mean()).tolist()))
            for sigma in c['amplitudes']:cue_vector(c,seed,sigma)
        count=len(c['contexts'])*len(c['variants'])*(1+len(c['seeds'])*len(c['amplitudes']))
        c['execution']=dict(workers=2,trajectories=count,prefix_integrations=count,suffix_integrations=count,segment_integrations=2*count,root_calls=0,fits=0,new_developmental_histories=0)
        configs[n]=c
    # A paired family shares raw draws, not centered gains across different n.
    for seed in spec['seeds']:
        large=next(d for d in configs[32]['draws'] if d['seed']==seed)
        for n,c in configs.items():
            draw=next(d for d in c['draws'] if d['seed']==seed)
            require(np.array_equal(draw['raw'],large['raw'][:n]),'Non-nested raw draw')
    for draw in configs[16]['draws']:
        require(draw==next(d for d in base['draws'] if d['seed']==draw['seed']),'Cannot reuse changed n16 draw')
    return configs


def paired_sizes(results,spec):
    rows=[]
    for variant in ['BDF','Radau']:
        for sigma in spec['amplitudes']:
            for context in ['local','well_mixed']:
                reference={o['seed']:o for o in results[16]['outcomes'] if (o['variant'],o['sigma'],o['context'])==(variant,sigma,context)}
                for n in [8,32]:
                    selected={o['seed']:o for o in results[n]['outcomes'] if (o['variant'],o['sigma'],o['context'])==(variant,sigma,context)}
                    pairs=[]
                    for seed in spec['seeds']:
                        a,b=selected[seed],reference[seed]
                        pairs.append(dict(seed=seed,formed_size=a['formed'],formed_n16=b['formed'],formation_difference=int(a['formed'])-int(b['formed']),band_fraction_difference=(np.array(a['final_band_counts'])/n-np.array(b['final_band_counts'])/16).tolist()))
                    rows.append(dict(cells=n,reference_cells=16,variant=variant,sigma=sigma,context=context,seed_pairs=pairs,
                        size_only=sum(p['formed_size'] and not p['formed_n16'] for p in pairs),n16_only=sum(p['formed_n16'] and not p['formed_size'] for p in pairs),
                        mean_formation_difference=float(np.mean([p['formation_difference'] for p in pairs])),mean_band_fraction_difference=np.mean([p['band_fraction_difference'] for p in pairs],axis=0).tolist()))
    return rows


def run(protocol,root):
    protocol=Path(protocol).resolve();spec=read(protocol);root=Path(root);require(not root.exists(),'Preserve previous output')
    for path,pin in spec['parent_pins'].items():require(digest(path)==pin,'Changed parent '+path)
    parent=Path(spec['parent_root']);old=read(parent/'result.json');preg=read(parent/'registration.json');base=preg['protocol']
    require(old['complete'] and old['numerical_checks_passed'] and read(parent/'independent_audit.json')['passed'],'Unqualified n16 parent')
    for path,pin in preg['sources_sha256'].items():require(digest(path)==pin,'Changed qualified producer '+path)
    configs=configurations(spec,base)
    paths=[protocol,Path(__file__).resolve(),REPO/'docs/formation_size.md',REPO/'tests/test_formation_size.py',REPO/'embryo/formation_assay.py',
        REPO/'embryo/ligand_pulse.py',REPO/'embryo/network_formation.py',REPO/'embryo/spatial_ligand.py',REPO/'embryo/tristable.py',
        REPO/'benchmarks/stage_response/formation_size_audit.py',REPO/'benchmarks/stage_response/formation_size_report.py',
        REPO/'benchmarks/stage_response/formation_size_execute.py']
    pins={str(p):digest(p) for p in paths};root.mkdir(parents=True);(root/'source').mkdir()
    for i,p in enumerate(paths):shutil.copyfile(p,root/'source'/f'{i:02d}-{p.name}')
    write_new(root/'registration.json',dict(registered_at_utc=datetime.now(timezone.utc).isoformat(),protocol=spec,sources_sha256=pins,
        configurations={str(n):c for n,c in configs.items()}))
    records={n:[] for n in configs};tasks={n:{s:plan(c,s) for s in ['prefix','suffix']} for n,c in configs.items()}
    for n,c in configs.items():
        sub=root/f'n{n}';sub.mkdir();(sub/'cases').mkdir();(sub/'source').mkdir()
        for i,p in enumerate(paths):shutil.copyfile(p,sub/'source'/f'{i:02d}-{p.name}')
        write_new(sub/'registration.json',dict(registered_at_utc=datetime.now(timezone.utc).isoformat(),protocol=c,sources_sha256=pins,tasks=tasks[n]['prefix']+tasks[n]['suffix']))
    for t in tasks[16]['prefix']+tasks[16]['suffix']:
        record=next(v for v in old['cases'] if v['key']==t['key']);require(record['solver']==configs[16]['variants'][t['variant']],'Unexpected n16 solver override')
        require(digest(parent/'cases'/f"{t['key']}.npz")==record['sha256'],'Changed reused path')
        require(read(parent/'cases'/f"{t['key']}.json")==record,'Changed reused record')
        for ext in ['.npz','.json']:(root/'n16'/'cases'/(t['key']+ext)).symlink_to((parent/'cases'/(t['key']+ext)).resolve())
        records[16].append(record)
    for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[key]='1'
    started=time.perf_counter();completed=0;total=spec['new_segments']
    with ProcessPoolExecutor(max_workers=2,mp_context=multiprocessing.get_context('spawn')) as pool:
        for stage in ['prefix','suffix']:
            futures={pool.submit(solve_segment,t,configs[n],str(root/f'n{n}')):(n,t) for n in [8,32] for t in tasks[n][stage]}
            for future in as_completed(futures):
                n,t=futures[future]
                try:records[n].append(future.result())
                except Exception as error:
                    write_new(root/'failure.json',dict(cells=n,task=t,error=repr(error),completed=completed))
                    for pending in futures:pending.cancel()
                    raise
                completed+=1;progress=dict(completed=completed,total=total,reused_segments=len(records[16]),stage=stage,cells=n,last=t['key'],elapsed_seconds=time.perf_counter()-started)
                tmp=root/'progress.tmp';tmp.write_text(json.dumps(progress,indent=2)+'\n');tmp.replace(root/'progress.json')
                if completed%20==0 or completed==total:print(json.dumps(progress),flush=True)
    require(completed==total,'Incomplete run')
    require(all(digest(p)==pin for p,pin in pins.items()),'Source changed during run')
    results={}
    for n,c in configs.items():
        sub=root/f'n{n}';r=summarize(sub,c,records[n]);r.update(cases=records[n],new_segment_integrations=0 if n==16 else len(records[n]),reused_segments=len(records[n]) if n==16 else 0)
        write_new(sub/'result.json',r);write_new(sub/'completion.json',dict(result_sha256=digest(sub/'result.json'),registration_sha256=digest(sub/'registration.json')));results[n]=r
    rows=[dict(cells=n,**row) for n,r in results.items() for row in r['population_summary']]
    result=dict(complete=True,numerical_checks_passed=all(r['numerical_checks_passed'] for r in results.values()),
        failed_checks=[dict(cells=n,**v) for n,r in results.items() for v in r['failed_checks']],
        population_summary=rows,paired_size_comparisons=paired_sizes(results,spec),
        evaluated_segments=sum(len(v) for v in records.values()),new_segment_integrations=completed,reused_segments=len(records[16]),
        represented_trajectories=sum(r['represented_trajectories'] for r in results.values()),numerical_gate_count=sum(len(r['checks']) for r in results.values()),
        children={str(n):dict(result_sha256=digest(root/f'n{n}'/'result.json'),registration_sha256=digest(root/f'n{n}'/'registration.json')) for n in configs},
        elapsed_seconds=time.perf_counter()-started,root_calls=0,fits=0,new_developmental_histories=0,experimental_comparison_performed=False)
    write_new(root/'result.json',result);write_new(root/'completion.json',dict(result_sha256=digest(root/'result.json'),registration_sha256=digest(root/'registration.json')))
    print(json.dumps({k:result[k] for k in ['complete','numerical_checks_passed','failed_checks','elapsed_seconds']},indent=2),flush=True)
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--execute',action='store_true');a=p.parse_args()
    require(a.execute,'Read protocol and pass --execute');run(a.protocol,a.output)
