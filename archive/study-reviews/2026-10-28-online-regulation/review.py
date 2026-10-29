"""Independent concentration/dilution reference; no production chemistry imports."""
from pathlib import Path
import argparse, hashlib, json, time
from datetime import datetime, timezone
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

read = lambda f: json.loads(Path(f).read_text())
sha = lambda f: hashlib.sha256(Path(f).read_bytes()).hexdigest()
def error(a,b):
    assert np.isfinite(a).all() and np.isfinite(b).all() and np.all(a>0) and np.all(b>0)
    return float(abs(np.log(a/b)).max())


class NativeGeometry:
    def __init__(self, arrays, index):
        self.t = arrays[f'times_{index}']; self.v = arrays[f'volumes_{index}']; self.g = arrays[f'graphs_{index}']
        self.ids = arrays[f'ids_{index}'].tolist()
        assert np.all(np.diff(self.t)>0) and self.v.shape == (len(self.t),len(self.ids))
        assert np.all(self.v>0) and np.isfinite(self.v).all() and np.isfinite(self.g).all() and np.all(self.g>=0)
        np.testing.assert_allclose(self.g, self.g.transpose(0,2,1), rtol=0, atol=1e-12)
        assert np.all(np.diagonal(self.g,axis1=1,axis2=2)==0)

    def sample(self,t):
        assert self.t[0]-1e-10 <= t <= self.t[-1]+1e-10
        i = min(max(int(np.searchsorted(self.t,t,side='right')-1),0),len(self.t)-2)
        width = self.t[i+1]-self.t[i]; weight = min(max((t-self.t[i])/width,0.),1.)
        return ((1-weight)*self.v[i]+weight*self.v[i+1],
                (1-weight)*self.g[i]+weight*self.g[i+1], (self.v[i+1]-self.v[i])/width)


def equations(geo,q,u,c):
    n=len(q)
    def terms(t,y):
        v,g,dv=geo.sample(t);E=c['eta']*v;dil=dv/v;K=np.diag(g.sum(1))-g
        N,G,F=y[:n],y[n:2*n],y[2*n:3*n]
        return v,E,dil,K,N,G,F
    def rhs(t,y):
        v,E,dil,K,N,G,F=terms(t,y)
        secretion=q*N/c['tau_f'];bulk=c['theta']*E*F/c['tau_f'];uptake=u*F/c['tau_f']
        return np.r_[c['alpha']/(1+(F*G/c['K']**2)**2)-N-dil*N,
            (F/(1+N*N)-G)/c['tau_g']-dil*G,
            (secretion-bulk-uptake-c['length_squared']*(K@F)/c['tau_f'])/E-dil*F,
            secretion.sum(),bulk.sum(),uptake.sum()]
    def jac(t,y):
        v,E,dil,K,N,G,F=terms(t,y);z=F*G/c['K']**2
        slope=-2*c['alpha']*z/(1+z*z)**2/c['K']**2
        J=np.zeros((3*n+3,3*n+3));ii=np.arange(n)
        J[ii,ii]=-1-dil;J[ii,n+ii]=slope*F;J[ii,2*n+ii]=slope*G
        J[n+ii,ii]=-2*F*N/(1+N*N)**2/c['tau_g'];J[n+ii,n+ii]=-1/c['tau_g']-dil
        J[n+ii,2*n+ii]=1/(1+N*N)/c['tau_g'];J[2*n+ii,ii]=q/E/c['tau_f']
        J[2*n:3*n,2*n:3*n]=-c['length_squared']*K/E[:,None]/c['tau_f']
        J[2*n+ii,2*n+ii]-=(c['theta']+u/E)/c['tau_f']+dil
        J[3*n,ii]=q/c['tau_f'];J[3*n+1,2*n+ii]=c['theta']*E/c['tau_f'];J[3*n+2,2*n+ii]=u/c['tau_f']
        return J
    return rhs,jac


def inspect(args):
    root,clock,start_index=args;root=Path(root);p=read(root/'protocol.json');c=p['chemistry'];lim=p['config']['limits']
    folder=root/clock;history=read(folder/'history.json');events=read(folder/'events.json');mechanical=read(folder/'mechanical-events.json')
    arrays=dict(np.load(folder/'native-geometry.npz'));origin=history[0]['time']
    geos=[NativeGeometry(arrays,i) for i in range(len(events)+1)]
    assert len(events)==len(mechanical)==16 and len(history)==161
    accepted=read(p['reference_sources'][clock]['rows'])
    initial_ligand=np.array(history[0]['paths']['2']['amounts'])[:,2].sum(-1)
    online_budget=0.
    for row,old in zip(history,accepted):
        assert row['time']==old['time'] and row['ids']==old['ids']
        geo=next(x for x in geos if x.ids==row['ids'])
        v,g,_=geo.sample(row['elapsed']);d=np.asarray(old['delta']);expected=np.asarray(old['volumes'])[:,None]*d
        np.fill_diagonal(expected,0.)
        np.testing.assert_allclose(v,old['volumes'],rtol=0,atol=1e-13)
        np.testing.assert_allclose(g,(expected+expected.T)/2,rtol=0,atol=1e-13)
        for k in ('1','2'):
            path=row['paths'][k];a=np.asarray(path['amounts']);scale=np.stack((v,v,c['eta']*v))
            np.testing.assert_allclose(a/scale,path['concentrations'],rtol=1e-13,atol=1e-13)
            production,bulk,uptake=np.asarray(path['budget']).T
            residual=abs(a[:,2].sum(-1)-initial_ligand-production+bulk+uptake)
            denominator=np.maximum(1,np.maximum(initial_ligand,np.maximum(abs(production),abs(bulk)+abs(uptake))))
            online_budget=max(online_budget,float((residual/denominator).max()))
    event_error=0.;birth_error=0.;volume_adjustment=0.
    for e,m in zip(events,mechanical):
        assert e['time']==m['time'] and e['parent']==m['parent'] and e['ids_before']==m['ids_before'] and e['ids_after']==m['ids_after']
        before,after=e['ids_before'],e['ids_after'];children=m['children'];vnew=np.asarray(m['volumes_after'])
        vchildren=vnew[[after.index(ch) for ch in children]];frac=vchildren[0]/vchildren.sum()
        T=np.zeros((len(after),len(before)))
        for j,cell in enumerate(before):
            if cell==e['parent']:
                T[after.index(children[0]),j]=frac;T[after.index(children[1]),j]=1-frac
            else:T[after.index(cell),j]=1
        np.testing.assert_array_equal(T,e['transfer'])
        vbefore=np.asarray(e['volumes_before']);vafter=np.asarray(e['volumes_after'])
        volume_adjustment=max(volume_adjustment,float(abs(T@vbefore/vafter-1).max()))
        for k in ('1','2'):
            a,b=map(np.asarray,(e['paths'][k]['before'],e['paths'][k]['after']))
            np.testing.assert_allclose(b,a@T.T,rtol=0,atol=1e-13)
            event_error=max(event_error,float((abs(b.sum(-1)-a.sum(-1))/np.maximum(1,abs(a.sum(-1)))).max()))
            scale0=np.stack((vbefore,vbefore,c['eta']*vbefore));scale1=np.stack((vafter,vafter,c['eta']*vafter))
            birth_error=max(birth_error,error(b/scale1,(a/scale0)@(T>0).T))
        for name in ('q','u'):
            a,b=map(np.asarray,(e[name+'_before'],e[name+'_after']))
            np.testing.assert_allclose(T@a,b,rtol=0,atol=1e-14)
            event_error=max(event_error,float(abs(b.sum()-a.sum())/max(1,abs(a.sum()))))
    with np.load(p['formation']) as z:initial=z['Radau'][0 if start_index==0 else -1].copy()
    records=[]
    for row in history:
        records.append(dict(time=row['elapsed'],ids=row['ids'],one=np.array(row['paths']['1']['concentrations'])[start_index],
                            two=np.array(row['paths']['2']['concentrations'])[start_index]))
    for e in events:
        for side in ('before','after'):
            v=np.array(e['volumes_'+side]);scale=np.stack((v,v,c['eta']*v))
            records.append(dict(time=e['time']-origin,ids=e['ids_'+side],
                one=np.array(e['paths']['1'][side])[start_index]/scale,two=np.array(e['paths']['2'][side])[start_index]/scale))
    paths={};max_budget=0.;ref_errors={};full_errors={};started=time.monotonic()
    for method in ('Radau','BDF'):
        state=np.r_[initial,0.,0.,0.];q=c['eta']*geos[0].v[0];u=(1-c['theta'])*q
        initialQ=float((initial.reshape(3,-1)[2]*c['eta']*geos[0].v[0]).sum());saved=[]
        path_error=0.;full_error=0.
        for index,geo in enumerate(geos):
            n=len(geo.ids);lo,hi=geo.t[[0,-1]]
            selections=[row for row in records if row['ids']==geo.ids and lo-1e-9<=row['time']<=hi+1e-9]
            times=np.unique(np.r_[lo,[min(max(row['time'],lo),hi) for row in selections],hi])
            rhs,jac=equations(geo,q,u,c)
            sol=solve_ivp(rhs,(lo,hi),state,method=method,jac=jac,rtol=1e-9,atol=1e-11,max_step=.01875,t_eval=times)
            assert sol.success and np.isfinite(sol.y).all() and np.all(sol.y[:3*n]>0)
            for row in selections:
                ix=int(np.argmin(abs(times-row['time'])));assert abs(times[ix]-row['time'])<1e-9
                y=sol.y[:3*n,ix].reshape(3,n)
                path_error=max(path_error,error(y,row['two']));full_error=max(full_error,error(y,row['one']))
                saved.append(dict(time=row['time'],ids=geo.ids,concentrations=y.tolist()))
            for j,t in enumerate(times):
                v,_,_=geo.sample(t);Q=float(sol.y[2*n:3*n,j]@(c['eta']*v));production,bulk,uptake=sol.y[-3:,j]
                residual=abs(Q-initialQ-production+bulk+uptake)/max(1.,initialQ,abs(production),abs(bulk)+abs(uptake))
                max_budget=max(max_budget,float(residual))
            state=sol.y[:,-1]
            if index<len(events):
                e=events[index];T=np.array(e['transfer']);v=geo.v[-1];w=geos[index+1].v[0]
                assert abs(hi-geos[index+1].t[0])<1e-10
                oldscale=np.stack((v,v,c['eta']*v));newscale=np.stack((w,w,c['eta']*w))
                state=np.r_[((state[:3*n].reshape(3,n)*oldscale)@T.T/newscale).ravel(),state[-3:]]
                q,u=T@q,T@u
        paths[method]=saved;ref_errors[method]=path_error;full_errors[method]=full_error
    assert len(paths['Radau'])==len(records)==len(paths['BDF'])
    solver=max(error(np.array(a['concentrations']),np.array(b['concentrations'])) for a,b in zip(paths['Radau'],paths['BDF']))
    steps=max(error(row['one'],row['two']) for row in records)
    # Recalculate the reported comparison with the earlier 0.075 reference.
    with np.load(Path(p['config']['reference'])/f"{clock}_{('near_uniform','patterned')[start_index]}_moving/Radau.npz") as z:
        older=z['common_leaf']
    children={e['parent']:e['children'] for e in mechanical}
    leaves=[ch for mother in p['mother_ids'] for ch in children[mother]]
    family={ch:mother for mother,chs in children.items() for ch in chs}
    common=[row for row in history if abs(row['elapsed']/.15-round(row['elapsed']/.15))<1e-8]
    lifted=np.array([np.array(row['paths']['2']['concentrations'])[start_index][:,
        [row['ids'].index(ch if ch in row['ids'] else family[ch]) for ch in leaves]] for row in common])
    recorded_error=error(lifted,older)
    last=np.array(history[-1]['paths']['2']['concentrations'])[start_index]
    x=brentq(lambda x:c['alpha']/(1+(x*x/(c['K']**2*(1+x*x)))**2)-x,1e-12,c['alpha'])
    xm=c['alpha']/(1+(2*c['K'])**-4);gs=x/(1+x*x)
    profiles={}
    for low,high in ((.15,.85),(.2,.8),(.25,.75)):
        labels=np.where((last[0]>high*xm)&(last[1]<gs),1,np.where((last[0]<low*xm)&(last[1]>gs),-1,0))
        profiles[f'{low:g}/{high:g}']=dict(N_high=int((labels==1).sum()),G_high=int((labels==-1).sum()),intermediate=int((labels==0).sum()))
    name=('near_uniform','patterned')[start_index];file=folder/f'independent-{name}.json'
    file.write_text(json.dumps(paths)+'\n')
    checks=dict(solvers=solver<lim['solver_log'],native_reference=max(ref_errors.values())<lim['chemical_log'],
        substep=steps<lim['chemical_log'],event=event_error<lim['event_budget'],birth=birth_error<lim['birth_log'],
        volume_adjustment=volume_adjustment<lim['event_volume_adjustment'],budget=max_budget<lim['continuous_budget'],
        online_budget=online_budget<lim['online_budget'],recorded_reference=recorded_error<lim['recorded_geometry_log'])
    return dict(clock=clock,start=name,passed=all(checks.values()),checks=checks,solver_log=solver,
                native_reference_log=ref_errors,full_step_reference_log=full_errors,substep_log=steps,
                event_error=event_error,birth_log=birth_error,volume_adjustment=volume_adjustment,budget_error=max_budget,
                online_budget_error=online_budget,recorded_reference_log=recorded_error,
                profiles=profiles,final_N_log_sd=float(np.std(np.log(last[0]))),seconds=time.monotonic()-started,
                reference_file=str(file),reference_sha256=sha(file))


def main(root,output):
    root=Path(root);p=read(root/'protocol.json');s=read(root/'summary.json');started=time.monotonic()
    for group in ('source_sha256','input_sha256'):
        for f,h in p[group].items():assert sha(f)==h,f
    assert s['protocol_sha256']==sha(root/'protocol.json')
    for rec in s['results']:
        assert rec['full_endpoint_bitwise_equal'] and rec['matched_observations']==161 and rec['event_count']==16
        for f in rec['files'].values():assert sha(f['path'])==f['sha256']
    with ProcessPoolExecutor(4) as pool:
        rows=list(pool.map(inspect,[(str(root),clock,j) for clock in p['config']['clocks'] for j in range(2)]))
    a=read(root/'fine/history.json');b=read(root/'refined/history.json');comparisons=[]
    for j,name in enumerate(('near_uniform','patterned')):
        maximum=0.
        for x,y in zip(a,b):
            assert abs(x['elapsed']-y['elapsed'])<1e-9 and x['ids']==y['ids']
            maximum=max(maximum,error(np.array(x['paths']['2']['concentrations'])[j],np.array(y['paths']['2']['concentrations'])[j]))
        comparisons.append(dict(start=name,max_log=maximum,passed=maximum<p['config']['limits']['source_clock_log']))
    out=dict(saved_data_consistent=True,all_gates_passed=s['passed'] and all(x['passed'] for x in rows+comparisons),
        results=rows,source_clock=comparisons,online_comparisons=s['results'],independent_histories=[1101],new_histories=0,
        protocol_sha256=sha(root/'protocol.json'),summary_sha256=sha(root/'summary.json'),review_source_sha256=sha(__file__),
        seconds=time.monotonic()-started,reviewed_utc=datetime.now(timezone.utc).isoformat())
    Path(output).write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--root',required=True)
    parser.add_argument('--output',default=str(Path(__file__).with_name('review.json')))
    args=parser.parse_args();main(args.root,args.output)
