"""Fixed-context coupling scan, singular-limit analysis and withdrawal checks."""
import argparse,json,time
from pathlib import Path
import numpy as np
from numpy.polynomial import Polynomial as P
from .fresh_crossed_context import equilibria
from .fresh_clamped_neighbors import local_system
from .cell_response_exchange import checked_solve
from .feedback_long import digest
from .parameter_robustness import verify
PARENT=Path('archive/study-runs/2026-10-14-fresh-crossed-context');ROOT=Path('archive/study-runs/2026-10-14-fresh-coupling-continuation')
GRID=np.unique(np.r_[0.,np.logspace(-8,0,201),np.linspace(0,1,101)])
def write(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def discriminant(k,p,q,beta,da,db):
    A=P([1,da*k]);B=P([beta,db*k]);a=-beta*A;b=B+P([0,beta*p]);c=-q*P([0,1])*A;d=P([0,0,p*q]);disc=b*b*c*c-4*a*c*c*c-4*b*b*b*d-27*a*a*d*d+18*a*b*c*d
    assert np.max(abs(disc.coef[:2]))<1e-10
    deflated=P(disc.coef[2:]);roots=deflated.roots();candidates=sorted(float(x.real) for x in roots if abs(x.imag)<1e-7 and 0<x.real<=1)
    return dict(deflated_coefficients=deflated.coef.tolist(),positive_candidates=candidates)
def prepare(root):
    if root.exists():raise FileExistsError(root)
    ap=Path('docs/fresh_crossed_context_assessment.json');a=json.loads(ap.read_text());assert a['scoped_numerical_acceptance'];assert digest(a['review_path'])==a['review_sha256'];assert digest(PARENT/'protocol.json')==a['protocol_sha256'];parent=json.loads((PARENT/'protocol.json').read_text());verify(parent);rv=json.loads(Path(a['review_path']).read_text());assert digest(PARENT/'summary.json')==rv['summary_sha256']
    inputs={str(p.absolute()):digest(p) for p in [ap,Path(a['review_path']),PARENT/'protocol.json',PARENT/'summary.json',Path('docs/fresh_coupling_continuation.md')]}
    for j in parent['jobs']:inputs[j['intact_source']]=digest(j['intact_source'])
    sources={str(p.absolute()):digest(p) for p in Path('embryo').glob('*.py')};sources[str(Path('tests/test_fresh_coupling_continuation.py').absolute())]=digest('tests/test_fresh_coupling_continuation.py');root.mkdir(parents=True);write(root/'protocol.json',dict(jobs=parent['jobs'],input_sha256=inputs,source_sha256=sources,grid=GRID.tolist(),histories=[1101,1102,1103]));write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))
def run(root):
    p=json.loads((root/'protocol.json').read_text());st=json.loads((root/'status.json').read_text());assert st['state']=='prepared' and st['protocol_sha256']==digest(root/'protocol.json');verify(p);started=time.monotonic();contexts=[];trials=[];arrays={};pairs=[];write(root/'status.json',dict(state='running'))
    try:
        for j in p['jobs']:
            with np.load(j['intact_source']) as z:states={a:z[a+'_control'][0] for a in ['untouched','exact','conservative']};ids=z['ids'];delta=z['delta']
            pair=[list(ids).index(i) for i in j['selection']['ids']]
            for arm,state in states.items():
                for pos,cell in enumerate(pair):
                    base=equilibria(state,delta,cell,j['beta'],j['da'],j['db']);k=base['exit_rate'];pi=base['activator_input'];q=base['inhibitor_input'];disc=discriminant(k,pi,q,j['beta'],j['da'],j['db']);scan=[]
                    for scale in GRID:
                        e=equilibria(state,delta*scale,cell,j['beta'],j['da'],j['db']);scan.append(dict(scale=float(scale),roots=e['roots']))
                    margin=q-4*j['beta']*pi;lim=[]
                    if margin>0:
                        for C in [(q-np.sqrt(q*margin))/(2*j['beta']),(q+np.sqrt(q*margin))/(2*j['beta'])]:
                            J=np.array([[2*j['beta']*C/q-1,-(j['beta']*C/q)**2],[0,-j['beta']]])
                            lim.append(dict(activator_slope=float(C),inhibitor_slope=float(q/j['beta']),max_growth=float(np.linalg.eigvals(J).real.max())))
                    key=f"{j['job_key']}_{arm}_{pos}";ctx=dict(key=key,history=j['seed'],branch=j['branch'],level=j['level'],arm=arm,context_id=int(ids[cell]),scan=scan,discriminant=disc,small_scale_margin=float(margin),small_scale_branches=lim);contexts.append(ctx)
                    if j['branch']=='polarity' and arm=='untouched' and pos==0:
                        design=[];scales=[1.,.1,.01,0.]
                        if disc['positive_candidates']:
                            fold=max(disc['positive_candidates']);scales+= [max(0,.9*fold),min(1,1.1*fold)]
                        for scale in sorted(set(scales)):
                            for idx,r in enumerate(base['roots']):
                                if r['stable']:design.append((scale,f'withdraw-root{idx}',np.array(r['state'])))
                        small=equilibria(state,.01*delta,cell,j['beta'],j['da'],j['db'])
                        for idx,r in enumerate(small['roots']):
                            if r['stable']:design.append((.01,f'local-root{idx}',1.01*np.array(r['state'])))
                        for n,(scale,kind,initial) in enumerate(design):
                            fun,jac=local_system(state,scale*delta,cell,j['beta'],j['da'],j['db']);times=np.arange(0,962,2.);path,error=checked_solve(fun,jac,initial,times);name=f'{key}_{n}';arrays[name]=path;res=float(abs(fun(960,path[-1])).max());growth=float(np.linalg.eigvals(jac(960,path[-1])).real.max());e=equilibria(state,scale*delta,cell,j['beta'],j['da'],j['db']);dist=[float(np.sqrt(np.mean(np.log(path[-1]/r['state'])**2))) for r in e['roots']];nearest=int(np.argmin(dist));settled=res<1e-6 and growth< -1e-8;matched=settled and dist[nearest]<1e-4
                            trials.append(dict(key=name,context=key,scale=scale,kind=kind,initial=initial.tolist(),solver_log_error=error,rhs_max=res,growth=growth,settled=settled,matched=matched,nearest_root=nearest,root_distance=dist[nearest],endpoint=path[-1].tolist()))
            write(root/'status.json',dict(state='running',contexts=len(contexts),trials=len(trials)))
        for i in range(0,len(contexts),12):
            for c,f in zip(contexts[i:i+6],contexts[i+6:i+12]):
                assert c['history']==f['history'] and c['branch']==f['branch'] and c['arm']==f['arm'] and c['context_id']==f['context_id']
                agree=[sum(r['stable'] for r in row['roots']) for row in c['scan']]==[sum(r['stable'] for r in row['roots']) for row in f['scan']];a=c['discriminant']['positive_candidates'];b=f['discriminant']['positive_candidates'];candidate_agree=len(a)==len(b) and all(abs(x-y)<1e-4 for x,y in zip(a,b));pairs.append(dict(coarse=c['key'],fine=f['key'],stable_counts_agree=agree,candidates_agree=candidate_agree));assert agree and candidate_agree
        np.savez_compressed(root/'paths.npz',times=np.arange(0,962,2.),**arrays);write(root/'summary.json',dict(contexts=contexts,trials=trials,pairs=pairs,seconds=time.monotonic()-started,paths_sha256=digest(root/'paths.npz')));verify(p);write(root/'status.json',dict(state='completed_pending_review',contexts=len(contexts),trials=len(trials),seconds=time.monotonic()-started))
    except Exception as e:
        write(root/'partial.json',dict(contexts=contexts,trials=trials));write(root/'status.json',dict(state='stopped',error=repr(e)));raise
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('action',choices=['prepare','run']);p.add_argument('--root',type=Path,default=ROOT);a=p.parse_args();globals()[a.action](a.root)
