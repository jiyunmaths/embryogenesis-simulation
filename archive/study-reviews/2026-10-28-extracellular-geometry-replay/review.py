"""Independent concentration-equation and saved-array audit; no embryo imports."""
from pathlib import Path
import argparse,hashlib,json,time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

def read(path):return json.loads(Path(path).read_text())
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def error(a,b):
    assert np.isfinite(a).all() and np.isfinite(b).all() and np.all(a>0) and np.all(b>0)
    return float(np.max(abs(np.log(a/b))))


class IndependentGeometry:
    def __init__(self,p,job):
        c=p['config'];s=p['sources'][job['clock']];allrows=read(s['rows']);self.origin=allrows[0]['time']
        self.events=[e for e in read(s['events']) if e['time']<=self.origin+c['duration']+1e-9]
        self.initial_ids=allrows[0]['ids'];self.events_by_parent={e['parent']:e for e in self.events}
        self.leaves=[ch for mother in self.initial_ids for ch in self.events_by_parent[mother]['children']]
        self.family={ch:mother for mother in self.initial_ids for ch in self.events_by_parent[mother]['children']}
        self.weight={}
        for e in self.events:
            vs=[e['volumes_after'][e['ids_after'].index(ch)] for ch in e['children']]
            for ch,v in zip(e['children'],vs):self.weight[ch]=v/sum(vs)
        window=[r for r in allrows if r['time']<=self.origin+c['duration']+1e-9]
        rows=window[::job['stride']]
        if rows[-1]['time']!=window[-1]['time']:rows.append(window[-1])
        self.gt=np.array([r['time']-self.origin for r in rows]);self.gs=[];anchors={}
        for row in rows:
            L=self.lift(row['ids']);v=np.array(row['volumes']);d=np.array(row['delta'])
            g=v[:,None]*d;np.fill_diagonal(g,0)
            assert abs(v@d).max()<1e-10 and abs(d.sum(1)).max()<1e-10 and abs(g-g.T).max()<1e-10
            g=(g+g.T)/2;assert np.all(g>=0)
            self.gs.append(L@g@L.T);anchors[row['time']-self.origin]=L@v
        for e in self.events:anchors[e['time']-self.origin]=self.lift(e['ids_before'])@e['volumes_before']
        self.vt=np.array(sorted(anchors));self.vs=np.array([anchors[t] for t in self.vt]);self.gs=np.array(self.gs)
        self.frozen=job['arm']=='division_only';self.c=c;self.qleaf=c['eta']*self.vs[0]

    def lift(self,ids):
        L=np.zeros((len(self.leaves),len(ids)))
        for i,ch in enumerate(self.leaves):
            if ch in ids:L[i,ids.index(ch)]=1
            else:L[i,ids.index(self.family[ch])]=self.weight[ch]
        np.testing.assert_allclose(L.sum(0),1,atol=1e-14)
        return L

    def sample(self,t,ids):
        C=(self.lift(ids)>0).astype(float).T
        if self.frozen:v,g=self.vs[0],self.gs[0]
        else:
            v=np.array([np.interp(t,self.vt,x) for x in self.vs.T])
            g=np.array([np.interp(t,self.gt,x) for x in self.gs.reshape(len(self.gt),-1).T]).reshape(len(self.leaves),-1)
        g=C@g@C.T;np.fill_diagonal(g,0)
        return C@v,g,C@self.qleaf,C

    def transfer(self,e):
        T=np.zeros((len(e['ids_after']),len(e['ids_before'])))
        for i,ch in enumerate(e['ids_after']):
            parent=ch if ch in e['ids_before'] else e['parent']
            T[i,e['ids_before'].index(parent)]=1 if ch==parent else self.weight[ch]
        return T


def inspect(args):
    root,rec=args;root=Path(root);p=read(root/'protocol.json');c=p['config'];job=rec['job'];geo=IndependentGeometry(p,job)
    for f in rec['files'].values():assert sha(f['path'])==f['sha256']
    arrays={key:dict(np.load(f['path'])) for key,f in rec['files'].items()}
    ref=arrays['Radau'];solver=error(ref['leaf'],arrays['BDF']['leaf']);steps=[]
    for dt in c['dt'] if job['refine'] else []:
        z=arrays[f'dt_{dt:g}'];np.testing.assert_array_equal(z['times'],ref['times'])
        steps.append(error(z['leaf'],ref['leaf']))
    z=np.load(p['formation']);initial=z['Radau'][0 if job['start']=='near_uniform' else -1].copy()
    ids=geo.initial_ids.copy();v,g,q,C=geo.sample(0,ids);scale=np.r_[v,v,c['eta']*v]
    state=np.r_[initial,0.,0.,0.];initialQ=float((initial[2*len(ids):]*c['eta']*v).sum())
    maxima=dict(concentration_log=0.,budget_relative=0.,event_relative=0.,birth_log=0.,frozen_log=0.)
    cursor=0;event_index=0;start=time.monotonic()
    for k,(lo,hi) in enumerate(zip(ref['knots'][:-1],ref['knots'][1:])):
        n=len(ids);a,g,q,C=geo.sample(lo,ids);b=geo.sample(hi,ids)[0];dv=(b-a)/(hi-lo)
        K=lambda g:np.diag(g.sum(1))-g
        def rhs(t,y):
            v,g,q,_=geo.sample(t,ids);N,G,F=y[:n],y[n:2*n],y[2*n:3*n];E=c['eta']*v
            secretion=q*N/c['tau_f'];bulk=c['theta']*E*F/c['tau_f'];uptake=(1-c['theta'])*q*F/c['tau_f']
            dN=c['alpha']/(1+(F*G/c['K']**2)**2)-N-dv/v*N
            dG=(F/(1+N*N)-G)/c['tau_g']-dv/v*G
            dF=(secretion-bulk-uptake-c['length_squared']*(K(g)@F)/c['tau_f'])/E-dv/v*F
            return np.r_[dN,dG,dF,secretion.sum(),bulk.sum(),uptake.sum()]
        # The saved time grid repeats the two sides of every geometry knot.
        count=2+int(np.count_nonzero((ref['common_times']>lo+1e-9)&(ref['common_times']<hi-1e-9)))
        ts=ref['times'][cursor:cursor+count]
        assert abs(ts[0]-lo)<1e-9 and abs(ts[-1]-hi)<1e-9
        sol=solve_ivp(rhs,(lo,hi),state,method='BDF',rtol=2e-11,atol=2e-13,t_eval=ts)
        assert sol.success and np.all(sol.y[:3*n]>0)
        for i,t in enumerate(ts):
            v,g,q,C=geo.sample(t,ids);leaf=sol.y[:3*n,i].reshape(3,n)@C
            maxima['concentration_log']=max(maxima['concentration_log'],error(leaf,ref['leaf'][cursor+i]))
            Q=float(sol.y[2*n:3*n,i]@(c['eta']*v));production,bulk,uptake=sol.y[-3:,i]
            residual=abs(Q-initialQ-production+bulk+uptake)/max(1.,initialQ,abs(production),abs(bulk)+abs(uptake))
            maxima['budget_relative']=max(maxima['budget_relative'],float(residual))
        state=sol.y[:,-1];cursor+=count
        event=next((e for e in geo.events if abs(e['time']-geo.origin-hi)<1e-9),None)
        if event:
            T=geo.transfer(event);newids=event['ids_after'];oldV=geo.sample(hi,ids)[0];newV=geo.sample(hi,newids)[0]
            oldscale=np.r_[oldV,oldV,c['eta']*oldV];newscale=np.r_[newV,newV,c['eta']*newV]
            newamount=(state[:3*n]*oldscale).reshape(3,n)@T.T
            state=np.r_[newamount.ravel()/newscale,state[-3:]]
            for name,data in arrays.items():
                if name=='frozen16':continue
                before=data[f'event_before_{event_index}'];after=data[f'event_after_{event_index}'];savedT=data[f'event_map_{event_index}']
                np.testing.assert_array_equal(T,savedT)
                np.testing.assert_allclose(after,(before.reshape(3,n)@T.T).ravel(),rtol=0,atol=1e-14)
                drift=abs(after.reshape(3,-1).sum(1)-before.reshape(3,-1).sum(1))/np.maximum(1,abs(before.reshape(3,-1).sum(1)))
                maxima['event_relative']=max(maxima['event_relative'],float(drift.max()))
                _,_,oldq,oldC=geo.sample(hi,ids);_,_,newq,newC=geo.sample(hi,newids)
                for old,new in [(oldV,newV),(oldq,newq),((1-c['theta'])*oldq,(1-c['theta'])*newq)]:
                    np.testing.assert_allclose(T@old,new,rtol=0,atol=1e-14)
                maxima['birth_log']=max(maxima['birth_log'],error((before/oldscale).reshape(3,n)@oldC,(after/newscale).reshape(3,-1)@newC))
            ids=newids;event_index+=1
    assert cursor==len(ref['times']) and event_index==16
    if 'frozen16' in arrays:
        maxima['frozen_log']=error(ref['common_leaf'],arrays['frozen16']['expected_leaf'])
    # Observational profiles only; no fate lock and no steady-state claim.
    x=brentq(lambda x:c['alpha']/(1+(x*x/(c['K']**2*(1+x*x)))**2)-x,1e-12,c['alpha'])
    gstar=x/(1+x*x);xm=c['alpha']/(1+(2*c['K'])**-4)
    def labels(y,low,high):
        N,G=y[0],y[1]
        return np.where((N>high*xm)&(G<gstar),1,np.where((N<low*xm)&(G>gstar),-1,0))
    leaf0=initial.reshape(3,-1)@(geo.lift(geo.initial_ids)>0).astype(float).T
    metrics={}
    for low,high in ((.15,.85),(.2,.8),(.25,.75)):
        old=labels(leaf0,low,high);new=labels(ref['common_leaf'][-1],low,high);resolved=old!=0
        metrics[f'{low:g}/{high:g}']=dict(N_high=int((new==1).sum()),G_high=int((new==-1).sum()),intermediate=int((new==0).sum()),
            initially_resolved_descendants=int(resolved.sum()),same_profile=int(((old==new)&resolved).sum()),
            switched=int(((new==-old)&resolved).sum()),unresolved_end=int(((new==0)&resolved).sum()))
    lim=c['limits'];checks=dict(solvers=solver<lim['solver_log'],event=maxima['event_relative']<lim['event_budget'],
        independent_concentration=maxima['concentration_log']<lim['concentration_log'],budget=maxima['budget_relative']<lim['continuous_budget'],
        frozen=maxima['frozen_log']<lim['frozen_log'],finest=not steps or steps[-1]<lim['finest_log'])
    return dict(key=job['key'],checks=checks,passed=all(checks.values()),solver_log=solver,refinement_errors=steps,
                refinement_ratios=[steps[i]/steps[i+1] for i in range(len(steps)-1)],maxima=maxima,
                final_N_log_sd=float(np.std(np.log(ref['common_leaf'][-1,0]))),profiles=metrics,seconds=time.monotonic()-start)


def main(root,output):
    root=Path(root);p=read(root/'protocol.json');s=read(root/'summary.json');start=time.monotonic()
    for group in ('source_sha256','input_sha256'):
        for path,h in p[group].items():assert sha(path)==h,path
    assert sha(root/'protocol.json')==s['protocol_sha256']
    old_geometry=read(read('docs/inheritance_pilot_assessment.json')['saved_data_audit'])['file_sha256']
    for source in p['sources'].values():
        for path in source.values():assert sha(path)==old_geometry[path],path
    old_chemistry=read(read('docs/extracellular_regulation_assessment.json')['review_path'])['arrays_sha256']
    assert sha(p['formation'])==old_chemistry[p['formation']]
    with ProcessPoolExecutor(4) as pool:rows=list(pool.map(inspect,[(str(root),rec) for rec in s['results']]))
    comparisons=[];contrasts=[]
    for init in ('near_uniform','patterned'):
        for arm in ('moving','division_only'):
            a=np.load(root/f'fine_{init}_{arm}/Radau.npz')['common_leaf'];b=np.load(root/f'refined_{init}_{arm}/Radau.npz')['common_leaf']
            err=error(a,b);comparisons.append(dict(kind='source_clock',start=init,arm=arm,max_log=err,passed=err<p['config']['limits']['source_clock_log']))
        a=np.load(root/f'refined_{init}_moving/Radau.npz')['common_leaf'];b=np.load(root/f'refined_{init}_moving_sparse/Radau.npz')['common_leaf']
        err=error(a,b);comparisons.append(dict(kind='snapshot',start=init,max_log=err,passed=err<p['config']['limits']['snapshot_log']))
        f=np.load(root/f'refined_{init}_division_only/Radau.npz')['common_leaf']
        contrasts.append(dict(start=init,maximum_log_difference=error(a,f),final_log_difference=error(a[-1],f[-1]),
                              final_RMS_log=float(np.sqrt(np.mean(np.log(a[-1]/f[-1])**2)))))
    assert comparisons==s['comparisons']
    out=dict(saved_data_consistent=True,all_gates_passed=all(r['passed'] for r in rows+comparisons),
             reviewed_utc=datetime.now(timezone.utc).isoformat(),protocol_sha256=sha(root/'protocol.json'),summary_sha256=sha(root/'summary.json'),
             review_source_sha256=sha(__file__),independent_histories=[1101],new_histories=0,results=rows,comparisons=comparisons,contrasts=contrasts,seconds=time.monotonic()-start)
    Path(output).write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k not in ('results',)},indent=2))


if __name__=='__main__':
    from datetime import datetime,timezone
    parser=argparse.ArgumentParser();parser.add_argument('--root',default='/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/extracellular-geometry-replay');parser.add_argument('--output',default=str(Path(__file__).with_name('review.json')))
    args=parser.parse_args();main(args.root,args.output)
