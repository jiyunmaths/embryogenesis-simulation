"""Extract only consumed evidence, then analyze under a saved fixed specification."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
import time

import numpy as np
from embryo import cell_predictors as cp

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
CONFIG=REPO/'docs/cell_role_predictors_config.json'
DESIGN=REPO/'docs/cell_role_predictors.md'
REVIEWS={s:REPO/f'archive/study-reviews/2026-10-{d}-fresh-zygote-{s}/independent_review.json'
         for s,d in [('formation',13),('maintenance',14)]}


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        while block:=f.read(8*1024*1024):h.update(block)
    return h.hexdigest()


def write(path,obj):
    Path(path).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')


def load_verified(path,expected):
    raw=Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=expected:raise ValueError('Changed accepted input: '+str(path))
    return json.loads(raw)


def prepare():
    config=json.loads(CONFIG.read_text());root=Path(config['output_root'])
    if root.exists():raise FileExistsError(root)
    pins={};review_pins={};jobs=[]
    for stage,review in REVIEWS.items():
        content=json.loads(review.read_text())
        if not content[f'scoped_{stage}_timestep_accepted']:raise ValueError('Accepted source required')
        pins[stage]={str(Path(k).resolve()):v for k,v in content['original_files_sha256'].items()}
        review_pins[str(review)]=digest(review)
    inputs={}
    for h in config['histories']:
        for b in config['branches']:
            for clock in config['clocks']:
                key=f'h{h}_{b}_{clock}';paths={}
                for stage in config['windows']:
                    p=(REPO/f'output/studies/fresh-zygote-{stage}'/key/'gpu-history.json').resolve()
                    inputs[str(p)]=pins[stage][str(p)];paths[stage]=str(p)
                p=(REPO/'output/studies/fresh-zygote-formation'/key/'gpu-e00.npz').resolve()
                inputs[str(p)]=pins['formation'][str(p)];paths['checkpoint']=str(p)
                jobs.append(dict(key=key,history=h,branch=b,clock=clock,paths=paths))
    sources=[Path(cp.__file__),Path(__file__),CONFIG,DESIGN,REPO/'tests/test_cell_predictors.py']
    protocol=dict(created_utc=datetime.now(timezone.utc).isoformat(),config=config,jobs=jobs,
                  input_sha256=inputs,review_sha256=review_pins,source_sha256={str(p):digest(p) for p in sources},
                  independent_histories=3,new_histories=0,new_simulations=0)
    root.mkdir(parents=True);(root/'source_snapshot').mkdir();(root/'records').mkdir()
    for p in sources:shutil.copy2(p,root/'source_snapshot'/p.name)
    write(root/'protocol.json',protocol);write(root/'status.json',dict(state='prepared',completed=0))
    print('Prepared',root,'72 consumed files, 24 initial checkpoints; no full-field copies',flush=True)


def extract():
    config=json.loads(CONFIG.read_text());root=Path(config['output_root'])
    p=json.loads((root/'protocol.json').read_text());start=time.monotonic()
    for path,sha in {**p['source_sha256'],**p['review_sha256']}.items():
        if digest(path)!=sha:raise ValueError('Changed source/review '+path)
    if (root/'records.json').exists():raise FileExistsError('Extraction already complete')
    records=[]
    for j in p['jobs']:
        if (root/'records'/f"{j['key']}.json").exists():raise FileExistsError('Partial extraction: preserve and review')
        rows={s:load_verified(j['paths'][s],p['input_sha256'][j['paths'][s]]) for s in config['windows']}
        initial=rows['formation'][0];ids=initial['ids'];parents=initial['parents']
        if initial['time']!=18 or len(set(ids))!=16:raise ValueError('Wrong initial state')
        if np.std(np.log(initial['chemistry'][0]))>=.05:raise ValueError('Predictor not pre-pattern')
        for stage,rr in rows.items():
            for r in rr:
                if r['ids']!=ids or r['parents']!=parents or r['dividing_ids']:raise ValueError('Cell/lineage change')
                if np.min(r['chemistry'])<=0 or not np.isfinite(r['chemistry']).all():raise ValueError('Invalid chemistry')
            if not np.all(np.diff([r['time'] for r in rr])>0):raise ValueError('Nonmonotone history')
        for k in ['time','ids','chemistry','volumes','delta','polarity','centers','parents']:
            if rows['formation'][-1][k]!=rows['maintenance'][0][k]:raise ValueError('Boundary mismatch: '+k)
        source=j['paths']['checkpoint']
        if digest(source)!=p['input_sha256'][source]:raise ValueError('Checkpoint hash mismatch')
        with np.load(source,allow_pickle=False) as z:
            meta=json.loads(str(z['metadata']));cfg=meta['config']
            if meta['time']!=18 or z['ids'].tolist()!=ids or z['parents'].tolist()!=parents:raise ValueError('Checkpoint mismatch')
            if any(cfg[k]!=config[c] for k,c in [('signal_da','da'),('signal_dh','db'),('signal_beta','beta')]):raise ValueError('Kinetics mismatch')
            if cfg['signal_transport']!='conservative':raise ValueError('Wrong transport')
            phi=z['phi'];surface=cp.surface_attributes(phi,2*cfg['extent']/cfg['grid']);del phi
        vol=np.asarray(initial['volumes'])
        verr=float(np.max(abs(np.asarray(surface['volume'])/vol-1)))
        if verr>1e-6:raise ValueError('Reconstructed volume mismatch')
        x,spectrum=cp.features(initial,surface,config['da'],config['db'],config['beta'],config['forecast_duration'])
        r=dict(key=j['key'],history=j['history'],branch=j['branch'],clock=j['clock'],ids=ids,parents=parents,
               initial=initial,surface=surface,volume_relative_error=verr,features=x,spectrum=spectrum,
               outcomes={s:cp.outcome(rows[s],w).tolist() for s,w in config['windows'].items()})
        records.append(r);write(root/'records'/f"{j['key']}.json",r)
        write(root/'status.json',dict(state='extracting',completed=len(records),seconds=time.monotonic()-start))
        print('Extracted',j['key'],f'{time.monotonic()-start:.1f}s',flush=True)
    write(root/'records.json',records)
    write(root/'extraction.json',dict(seconds=time.monotonic()-start,records_sha256=digest(root/'records.json'),
        input_count=len(p['input_sha256']),checkpoint_copies=0,
        maximum_volume_relative_error=max(r['volume_relative_error'] for r in records)))
    write(root/'status.json',dict(state='extracted',completed=24,seconds=time.monotonic()-start))


def analyze():
    config=json.loads(CONFIG.read_text());root=Path(config['output_root']);start=time.monotonic()
    if (root/'analysis.json').exists():raise FileExistsError('Analysis already exists')
    p=json.loads((root/'protocol.json').read_text())
    for path,sha in p['source_sha256'].items():
        if digest(path)!=sha:raise ValueError('Changed registered source')
    r=json.loads((root/'records.json').read_text())
    out=cp.analyze(r,config)
    out['sisters']=[dict(history=a['history'],branch=a['branch'],clock=a['clock'],window=w,
                        **cp.sister_summary(a,y)) for a in r for w,y in
                   {**a['outcomes'],'initial':a['features']['initial_log_a']}.items()]
    comparisons=[]
    for h in config['histories']:
        for b in config['branches']:
            a,z=[next(x for x in r if (x['history'],x['branch'],x['clock'])==(h,b,c)) for c in config['clocks']]
            diff={w:float(np.max(abs(np.array(a['outcomes'][w])-z['outcomes'][w]))) for w in config['windows']}
            agree={w:{str(d):bool(np.array_equal(np.where(abs(np.array(a['outcomes'][w]))>d,np.sign(a['outcomes'][w]),0),
                                               np.where(abs(np.array(z['outcomes'][w]))>d,np.sign(z['outcomes'][w]),0)))
                      for d in config['deadbands']} for w in config['windows']}
            comparisons.append(dict(history=h,branch=b,outcome_difference=diff,role_agreement=agree,
                                    feature_max_absolute_difference={k:float(np.max(abs(np.array(a['features'][k])-z['features'][k]))) for k in a['features']}))
    fine={(a['window'],a['model'],a['history']):a for a in out['fits'] if a['clock']=='fine'}
    errors=[abs(a['r2']-fine[(a['window'],a['model'],a['history'])]['r2']) for a in out['fits'] if a['clock']=='coarse']
    gates=dict(role_agreement=all(v for c in comparisons for dd in c['role_agreement'].values() for v in dd.values()),
               outcome_agreement=max(v for c in comparisons for v in c['outcome_difference'].values())<.01,
               prediction_agreement=max(errors)<.02)
    out.update(clock_comparisons=comparisons,max_r2_clock_difference=max(errors),gates=gates,
               all_gates_pass=all(gates.values()),seconds=time.monotonic()-start)
    write(root/'analysis.json',out);write(root/'status.json',dict(state='analyzed_pending_review',completed=24,all_gates_pass=out['all_gates_pass']))
    print('Analysis',gates,'max R2 clock difference',max(errors),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','extract','analyze']);args=parser.parse_args()
    globals()[args.action]()
