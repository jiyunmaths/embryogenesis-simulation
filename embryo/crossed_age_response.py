"""Cross archived developmental target states and frozen recipient environments."""
import argparse,time
from pathlib import Path
import numpy as np
from .crossed_state_response import transplant
from .equal_amount_state_response import solve,amount_pulse,waveform,rms,TIMES
from .qualify_development_gpu import read,write,pin,digest,verify
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/crossed-age-response')
AGES=(18,78)

def effects(waves):
    e={(env,state):waves[env,state,'high']-waves[env,state,'low'] for env in AGES for state in AGES}
    out={f'state_separation_env{env}_state{state}':x for (env,state),x in e.items()}
    out.update({f'state_age_at_env{env}':e[env,78]-e[env,18] for env in AGES})
    out.update({f'environment_age_at_state{state}':e[78,state]-e[18,state] for state in AGES})
    out['age_interaction']=e[78,78]-e[78,18]-e[18,78]+e[18,18]
    return out

def checked_source(path,review):
    expected=review['evidence_sha256'][str(path.resolve())]
    if digest(path)!=expected:raise ValueError('Accepted source drift: '+str(path))

def prepare(root):
    if root.exists():raise FileExistsError(root)
    af=Path('docs/development_response_timing_assessment.json');a=read(af)
    if not a['scoped_development_response_timing_accepted']:raise ValueError('Missing timing acceptance')
    inputs=[af,Path('docs/crossed_age_response.md')];native={};parents={};reviews={}
    base=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/development-response-timing')
    for age in AGES:
        record=a['reviews'][str(age)];rf=Path(record['path']);pf=base/f't{age}'/'protocol.json'
        if digest(rf)!=record['sha256'] or digest(pf)!=record['protocol_sha256']:raise ValueError('Acceptance drift')
        parents[age]=read(pf);reviews[age]=read(rf);inputs.extend([rf,pf])
        for seed in [1101,1102,1103]:
            key=f'h{seed}_low_low_control_refined';f=base/f't{age}'/key/'history.json';checked_source(f,reviews[age]);inputs.append(f)
            row=read(f)[0];selection=next(x for x in parents[age]['selection'] if x['history']==seed)
            if row['time']!=age:raise ValueError('Wrong developmental age')
            u=np.array(row['chemistry']);v=np.array(row['volumes']);d=np.array(row['delta'])
            if max(abs(v@d).max(),abs(d.sum(1)).max(),abs(v[:,None]*d-(v[:,None]*d).T).max())>1e-10:raise ValueError('Nonconservative transport')
            native[seed,age]=dict(row=row,selection=selection,u=u,v=v,d=d,source=str(f.resolve()))
    contexts=[]
    for seed in [1101,1102,1103]:
        if native[seed,18]['selection']['ids']!=native[seed,78]['selection']['ids'] or native[seed,18]['selection']['dose']!=native[seed,78]['selection']['dose']:raise ValueError('Selection/dose mismatch')
        for position in ['low','high']:
            for env in AGES:
                n=native[seed,env];cell=n['row']['ids'].index(n['selection']['ids'][position])
                for age in AGES:
                    donor=native[seed,age]
                    if n['row']['ids']!=donor['row']['ids']:raise ValueError('Lineage correspondence')
                    for state in ['low','high']:
                        dc=donor['row']['ids'].index(donor['selection']['ids'][state]);u,transfer=transplant(n['u'],donor['u'],cell,dc,n['v']);dose=n['selection']['dose']
                        if not 0<dose<=.1*u[0,cell]*n['v'][cell]:raise ValueError('Unsafe matched dose')
                        trials=[]
                        for sign,label in [(0,'control'),(-1,'minus'),(1,'plus')]:
                            initial,delivered=amount_pulse(u,n['v'],cell,sign*dose);reuse=None
                            if env==age:
                                key=f'h{seed}_{position}_{state}_{label}_refined';j=next(j for j in parents[env]['jobs'] if j['key']==key)
                                np.testing.assert_allclose(initial,j['initial'],rtol=0,atol=1e-14)
                                initial=np.array(j['initial']);delivered=float((initial[0,cell]-u[0,cell])*n['v'][cell])
                                if abs(delivered-sign*dose)>1e-10*dose:raise ValueError('Reused dose mismatch')
                                reuse=base/f't{env}'/key/'chemistry.npz';checked_source(reuse,reviews[env]);inputs.append(reuse)
                            trials.append(dict(sign=sign,label=label,initial=initial.tolist(),delivered=delivered,reuse=str(reuse.resolve()) if reuse else None))
                        contexts.append(dict(key=f'h{seed}_{position}_env{env}_state{age}_{state}',history=seed,position=position,environment_age=env,state_age=age,state=state,cell=cell,cell_id=n['row']['ids'][cell],donor_cell_id=donor['row']['ids'][dc],ids=n['row']['ids'],recipient_source=n['source'],donor_source=donor['source'],initial=u.tolist(),transfer_amounts=transfer.tolist(),volumes=n['v'].tolist(),delta=n['d'].tolist(),dose=dose,trials=trials))
    p=dict(contexts=contexts,independent_histories=3,new_trajectories=72,reused_trajectories=72,windows=[6.,24.],times=TIMES.tolist(),source_sha256=pin([Path(__file__),Path('embryo/crossed_state_response.py'),Path('embryo/equal_amount_state_response.py'),Path('embryo/attribute_persistence.py'),Path('embryo/feedback_endpoint_bistability.py'),Path('tests/test_crossed_age_response.py')]),input_sha256=pin(set(inputs)))
    root.mkdir(parents=True);write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))

def assess(root,p,data):
    comparisons=[]
    for seed in [1101,1102,1103]:
        for pos in ['low','high']:
            cs=[c for c in p['contexts'] if c['history']==seed and c['position']==pos]
            for sign,label in [(-1,'minus'),(1,'plus')]:
                waves={m:{} for m in ['dop','radau']};error=0.
                for c in cs:
                    z=data[c['key']];key=(c['environment_age'],c['state_age'],c['state'])
                    for m in waves:waves[m][key]=waveform(z[label+'_'+m],z['control_'+m],c['volumes'][c['cell']],c['cell'],sign*c['dose'])
                    error=max(error,float(abs(waves['dop'][key]-waves['radau'][key]).max()))
                if error>1e-5:raise FloatingPointError('Normalized solver error')
                es={m:effects(w) for m,w in waves.items()}
                for window in p['windows']:
                    keep=TIMES<=window+1e-10;t=TIMES[keep]
                    for name in es['dop']:
                        threshold=max(.01,5*rms((es['dop'][name]-es['radau'][name])[keep],t));values={m:rms(es[m][name][keep],t) for m in es}
                        if (values['dop']>threshold)!=(values['radau']>threshold):raise FloatingPointError('Classification mismatch')
                        comparisons.append(dict(history=seed,position=pos,sign=sign,window=window,effect=name,distances=values,threshold=threshold,resolved=values['dop']>threshold,solver_waveform_max=error))
    return comparisons

def run(root):
    p=read(root/'protocol.json');s=read(root/'status.json')
    if s['state']!='prepared' or s['protocol_sha256']!=digest(root/'protocol.json'):raise ValueError('Not prepared')
    verify(p);began=time.monotonic();data={};results=[]
    try:
        for c in p['contexts']:
            write(root/'status.json',dict(state='running',completed=len(results),total=48,current=c['key']))
            folder=root/c['key'];folder.mkdir();arrays=dict(times=TIMES);errors=[]
            for trial in c['trials']:
                label=trial['label'];initial=np.array(trial['initial']);delta=np.array(c['delta'])
                if trial['reuse']:
                    with np.load(trial['reuse']) as z:
                        np.testing.assert_array_equal(z['times'],TIMES);arrays[label+'_dop']=z['frozen'].copy()
                    np.testing.assert_array_equal(arrays[label+'_dop'][0],initial)
                else:arrays[label+'_dop']=solve(initial,delta,'DOP853')
                arrays[label+'_radau']=solve(initial,delta,'Radau');err=float(abs(np.log(arrays[label+'_dop']/arrays[label+'_radau'])).max())
                if err>1e-5:raise FloatingPointError('Chemical solver gate')
                errors.append(dict(sign=trial['sign'],solver_log_error=err,reused=bool(trial['reuse'])))
            np.savez_compressed(folder/'paths.npz',**arrays);data[c['key']]=arrays
            r=dict(context=c,trials=errors,paths_sha256=digest(folder/'paths.npz'));results.append(r);write(folder/'result.json',r)
        comparisons=assess(root,p,data);verify(p)
        write(root/'summary.json',dict(results=results,comparisons=comparisons,seconds=time.monotonic()-began))
        write(root/'status.json',dict(state='completed_pending_review',completed=48,new_trajectories=72,reused_trajectories=72,seconds=time.monotonic()-began))
    except Exception as e:write(root/'status.json',dict(state='failed',completed=len(results),error=repr(e)));raise
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--root',type=Path,default=ROOT);a=parser.parse_args();globals()[a.action](a.root)
