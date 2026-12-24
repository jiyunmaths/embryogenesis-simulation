"""Factor dilution, ligand kinetics and exchange volume on fresh zero-cue paths."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

from . import fresh_spatial_cue_inheritance as source
from .zygote_single_cell_pulse import advance, marker_derivatives


E = source.E
OUT = source.ROOT.with_name('fresh-zero-cue-volume-v2')
PROTOCOL = E.REPO/'docs/fresh_zero_cue_volume_protocol.md'
FACTORS = ('D','P','U','X')
GROUPS = tuple(product((0,1),repeat=3))  # dilution, uptake, exchange
GROUP_BITS = np.asarray(GROUPS)
NAMES = [ ''.join(k for k,b in zip(FACTORS,(d,p,u,x),strict=True) if b) or 'matched'
          for d,u,x in GROUPS for p in (0,1)]
LIMIT = 1e-5


class Replay:
    def __init__(self,c,initial,v):
        self.c = c
        self.scale = np.array([1.,1.,c['eta']])[None,:,None,None]
        self.y = np.broadcast_to(initial[None,:,:,None],(8,3,len(v),2)).copy()
        self.initial = self.y[:,2].sum(axis=1)
        self.budget = np.zeros_like(self.initial)
        self.exchange = np.zeros_like(self.initial)
        self.reference = np.stack((self.y[0,:,:,0],self.y[7,:,:,1]))
        self.homogeneous = initial.sum(axis=1)[:,None,None].copy()
        self.budget_error = 0.
        self.reference_errors = np.zeros(2)
        self.physical_exchange_error = 0.
        self.seed_threshold = {}
        self.max_spread = np.zeros((3,16))

    def concentrations(self,volumes):
        vd = volumes[GROUP_BITS[:,0]]
        return self.y/(self.scale*vd[:,None,:,None])

    def record(self,v,t,addresses):
        values = self.concentrations(v).transpose(1,2,0,3).reshape(3,len(addresses),-1)
        log = np.log(values)
        spread = np.ptp(log,axis=1)
        self.max_spread = np.maximum(self.max_spread,spread)
        for j in np.flatnonzero(spread.max(axis=0)>LIMIT):
            name = NAMES[j]
            if name in self.seed_threshold:
                continue
            marker = int(spread[:,j].argmax())
            a,b = log[marker,:,j].argmin(),log[marker,:,j].argmax()
            self.seed_threshold[name] = dict(time=t, cells=len(addresses), species=('N','G','F')[marker],
                    addresses=[addresses[a],addresses[b]], log_range=float(spread[marker,j]))

    def physical_reference(self,a,b,ga,gb,q,u,t,dt):
        # Both end members must reduce to the ordinary conservative amount solver.
        for i in (0,1):
            y = self.reference[i,:,:,None].copy()
            advance(y,a[i],b[i],ga,gb,q,u,self.c,None,t,dt)
            self.reference[i] = y[...,0]
        actual = np.stack((self.y[0,:,:,0],self.y[7,:,:,1]))
        self.reference_errors = np.maximum(self.reference_errors,
            abs(np.log(actual/self.reference)).max(axis=(1,2)))
        no_edges = np.zeros((1,1))
        advance(self.homogeneous,np.array([a[0].sum()]),np.array([b[0].sum()]),
                no_edges,no_edges,np.array([q.sum()]),np.array([u.sum()]),self.c,None,t,dt)

    def advance(self,a,b,ga,gb,q,u,left,right,step,addresses):
        c = self.c
        steps = max(1,int(np.ceil((right-left)/step-1e-10)))
        dt = (right-left)/steps
        eye = np.eye(len(q))[None]
        diag = np.arange(len(q))
        dilution, uptake, exchange = GROUP_BITS.T
        for s in range(steps):
            v = a+(b-a)*(s/steps)
            vm = a+(b-a)*((s+.5)/steps)
            vn = a+(b-a)*((s+1)/steps)
            graph = ga+(gb-ga)*((s+.5)/steps)
            vd = vm[dilution,:,None]
            start_vd = v[dilution,:,None]
            capacity = c['eta']*vd
            net_uptake = u[None,:,None]/(c['tau_f']*c['eta']*vm[uptake,:,None])
            laplacian = -graph.copy()
            laplacian[diag,diag] = graph.sum(1)
            exchange_scale = vd/vm[exchange,:,None]
            flux = (c['length_squared']/c['tau_f'])*laplacian
            loss = exchange_scale*flux[None]/capacity.transpose(0,2,1)
            loss[:,diag,diag] += (c['theta']/c['tau_f']+net_uptake)[...,0]
            ligand = self.y[:,2]/(c['eta']*start_vd)
            old = self.y[:,:2].transpose(1,0,2,3)
            half = old+.5*dt*marker_derivatives(old,start_vd,ligand,c)
            # The two columns independently choose matched or native production volume.
            prod = (q[None,:,None]*half[0])/(c['tau_f']*vm.T[None])
            middle = np.linalg.solve(eye+.5*dt*loss,self.y[:,2]+.5*dt*prod)
            middle_f = middle/capacity
            self.y[:,:2] += dt*marker_derivatives(half,vd,middle_f,c).transpose(1,0,2,3)
            self.y[:,2] += 2*(middle-self.y[:,2])
            net_exchange = -(exchange_scale*(flux[None]@middle_f)).sum(axis=1)
            net_loss = ((c['theta']/c['tau_f']+net_uptake)*middle).sum(axis=1)
            self.exchange += dt*net_exchange
            self.budget += dt*(prod.sum(axis=1)-net_loss+net_exchange)
            self.physical_exchange_error = max(self.physical_exchange_error,
                float(abs(net_exchange[[0,7]]).max()))
            self.record(vn,left+(s+1)*dt,addresses)
        if not np.isfinite(self.y).all() or np.any(self.y<=0):
            raise FloatingPointError('Nonpositive or nonfinite replay state')
        self.budget_error = max(self.budget_error,float(abs(self.y[:,2].sum(axis=1)-self.initial-self.budget).max()))
        self.physical_reference(a,b,ga,gb,q,u,right-left,step)

    def birth(self,T):
        self.y = T@self.y
        self.reference = self.reference@T.T

    def score(self,v,addresses):
        order = np.argsort(addresses)
        values = self.concentrations(v).transpose(0,3,1,2).reshape(16,3,len(v[0]))[:,:,order]
        labels = E.network(len(order)).classify(values.reshape(16,-1),E.PRIMARY)
        uniform = self.homogeneous[:,0,0]/(v[0].sum()*self.scale[0,:,0,0])
        uniform_label=E.network(1).classify(uniform,E.PRIMARY).item()
        if np.any(labels[0]!=uniform_label):
            raise ValueError('Matched arm diverged from its homogeneous concentration solution')
        return dict(addresses=np.asarray(addresses)[order],
                matched_vs_homogeneous_log=float(abs(np.log(values[0]/uniform[:,None])).max()),
                homogeneous_label=uniform_label, arms={
            name:dict(labels=row, counts=[int(np.sum(row==label)) for label in (1,-1,0)],
                      both_profiles=bool(np.any(row==1) and np.any(row==-1)),
                      native_matches=int(np.sum(row==labels[-1])),
                      max_log_spread=np.ptp(np.log(y),axis=1))
            for name,row,y in zip(NAMES,labels,values,strict=True)})


def run(case):
    seed,dt = case
    folder = source.ROOT/f'h{seed}'
    verdict = E.R.read(folder/'complete.json')
    if verdict['time']!=source.END or verdict['births']!=63:
        raise ValueError('Incomplete source developmental history')
    first = E.R.read(folder/'observations'/'000000.json')
    events,mechanics = [E.R.read(folder/k) for k in ('events.json','mechanical-events.json')]
    loc = {first['ids'][0]:''}
    c = E.chemistry()
    w = np.array(first['volumes'])
    q,u = c['eta']*w,(1-c['theta'])*c['eta']*w
    initial = np.array(first['concentrations'])[0]*np.array([1,1,c['eta']])[:,None]*w
    model = Replay(c,initial,w)
    anchors = {}
    volume_error = share_error = 0.
    with np.load(folder/'native-geometry.npz') as data:
        for i in range(64):
            geo = E.R.REF.Geometry(data,i)
            addresses = [loc[j] for j in geo.ids]
            share = w/w.sum()
            vv = np.stack((geo.v.sum(axis=1)[:,None]*share,geo.v),axis=1)
            volume_error = max(volume_error,float(abs(vv[:,0].sum(axis=1)-vv[:,1].sum(axis=1)).max()))
            share_error = max(share_error,float(np.max(np.ptp(q/vv[:,0],axis=1))))
            model.record(vv[0],geo.t[0],addresses)
            if i==31:
                anchors['last_cleavage'] = model.score(vv[0],addresses)
            for k in range(len(geo.t)-1):
                a,b = geo.t[k:k+2]
                model.advance(vv[k],vv[k+1],geo.g[k],geo.g[k+1],q,u,a,b,dt,addresses)
                if b==source.STAGE:
                    anchors['t24'] = model.score(vv[k+1],addresses)
            if i==63:
                anchors['t31.5'] = model.score(vv[-1],addresses)
                break
            e,m = events[i],mechanics[i]
            if e['ids_before']!=geo.ids or e['time']!=geo.t[-1] or e['ids_after']!=data[f'ids_{i+1}'].tolist():
                raise ValueError('Misaligned recorded division')
            T = np.asarray(e['transfer'])
            np.testing.assert_allclose(T.sum(0),1,atol=1e-12,rtol=0)
            np.testing.assert_allclose(T@q,e['q_after'],atol=1e-12,rtol=0)
            np.testing.assert_allclose(T@u,e['u_after'],atol=1e-12,rtol=0)
            model.birth(T)
            w,q,u = T@vv[-1,0],T@q,T@u
            loc.update(zip(m['children'],m['child_addresses'],strict=True))
    baseline = {}
    for key,step in (('last_cleavage',round(events[30]['time']/source.DT)),
                     ('t24',round(source.STAGE/source.DT)),('t31.5',round(source.END/source.DT))):
        row = E.R.read(folder/'observations'/f'{step:06d}.json')
        order = np.argsort(row['addresses'])
        values = np.array(row['concentrations'])[0][:,order]
        labels = E.network(len(order)).classify(values.ravel(),E.PRIMARY)
        if not np.array_equal(np.asarray(row['addresses'])[order],anchors[key]['addresses']):
            raise ValueError('Readout address order differs from the recorded lineage')
        baseline[key] = int(np.sum(labels!=anchors[key]['arms']['DPUX']['labels']))
    if (model.budget_error>=1e-8 or model.physical_exchange_error>=1e-10
            or model.reference_errors[1]>=1e-7 or volume_error>=1e-12 or share_error>=1e-12
            or any(baseline.values())):
        raise ValueError(f'Volume replay failed validation, {seed}, {dt}, {baseline}, '
                         f'{model.budget_error}, {model.reference_errors}, {volume_error}, {share_error}, '
                         f'{model.physical_exchange_error}')
    out = dict(seed=seed,dt=dt,anchors=anchors,first_resolved_spread=model.seed_threshold,
               max_log_spread={name:s for name,s in zip(NAMES,model.max_spread.T,strict=True)},
               native_label_disagreements=baseline,max_ligand_budget=model.budget_error,
               max_physical_exchange_imbalance=model.physical_exchange_error,
               max_physical_reference_log=dict(zip(('matched','native'),model.reference_errors,strict=True)),
               max_volume_error=volume_error,
               max_matched_volumetric_secretion_range=share_error,
               effective_exchange_budget=dict(zip(NAMES,model.exchange.ravel(),strict=True)))
    E.write_json(OUT/f'h{seed}-{dt:g}.json',out)
    print(seed,dt,{n:a['counts'] for n,a in anchors['t24']['arms'].items()},flush=True)
    return out


def main():
    OUT.mkdir(exist_ok=True)
    steps = (.001875,.0009375)
    cases = [(seed,dt) for seed in source.HISTORIES for dt in steps]
    E.write_json(OUT/'registration.json',dict(protocol_sha256=E.sha(PROTOCOL),
                code_sha256=E.sha(Path(__file__)), cases=cases,factors=FACTORS,arms=NAMES,
                reference_followup='Added exact homogeneous invariant after v1 failed a log-error check'))
    with ProcessPoolExecutor(max_workers=len(cases)) as pool:
        results = list(pool.map(run,cases))
    comparison = {}
    for a,b in zip(results[::2],results[1::2],strict=True):
        by_anchor = {}
        for t in a['anchors']:
            first,second = [r['anchors'][t]['arms'] for r in (a,b)]
            errors = {n:int(np.sum(first[n]['labels']!=second[n]['labels'])) for n in NAMES}
            if errors['matched'] or errors['DPUX'] or t=='t24' and any(
                    first[n]['both_profiles']!=second[n]['both_profiles'] for n in NAMES):
                raise ValueError(f'Primary comparison changed on refinement in {a["seed"]}, {t}')
            by_anchor[t] = errors
        comparison[str(a['seed'])] = dict(
            counts={t:{n:r['counts'] for n,r in x['arms'].items()} for t,x in b['anchors'].items()},
            label_disagreements=by_anchor, first_resolved_spread=b['first_resolved_spread'])
    E.write_json(OUT/'comparison.json',dict(histories=comparison,protocol_sha256=E.sha(PROTOCOL)))


if __name__=='__main__':
    main()
