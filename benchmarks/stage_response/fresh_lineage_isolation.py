"""Replay first-cleavage isolation while retaining exchange within each lineage."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

from . import fresh_neighbor_signal_formation as formation


E, source = formation.E, formation.source
OUT = source.ROOT.with_name('fresh-lineage-isolation-v1')
PROTOCOL = E.REPO/'docs/fresh_lineage_isolation_protocol.md'
ARMS = ('intact', 'lineage_blocked', 'exchange_off')
CUES = ('strong0', 'strong1')


class LineageReadouts:
    def __init__(self):
        model = E.network(1)
        lo,hi = E.PRIMARY
        x = model.alpha/(1+(2*model.K)**-4)
        self.lo,self.hi,self.gstar = lo*x,hi*x,model.uniform()[1]
        self.anchors = {}
        self.windows = {}
        self.spread = {a:np.zeros((2,2)) for a in ARMS}

    def record(self, branches, volumes, addresses, groups, time, anchor=None):
        for arm,y in branches.items():
            n,g = y[:2]/volumes[:,None]
            labels = np.where((n>self.hi)&(g<self.gstar),1,
                              np.where((n<self.lo)&(g>self.gstar),-1,0))
            for i,cue in enumerate(CUES):
                for bit,ids in enumerate(groups):
                    row = labels[ids,i]
                    self.spread[arm][i,bit] = max(self.spread[arm][i,bit],
                                                  float(np.ptp(np.log(n[ids,i]))))
                    key = (arm,cue,str(bit))
                    window = self.windows.setdefault(key,dict(first=None,last=None,count=0))
                    if np.any(row==1) and np.any(row==-1):
                        if window['first'] is None:
                            window['first'] = time
                        window['last'] = time
                        window['count'] += 1
            if anchor:
                report = self.anchors.setdefault(anchor,dict(time=time))
                report[arm] = {cue:dict(
                    labels=dict(zip(addresses,labels[:,i],strict=True)),
                    lineages={str(bit):formation.counts(labels[group,i])
                              for bit,group in enumerate(groups)})
                              for i,cue in enumerate(CUES)}


def run(case):
    seed,dt = case
    folder = source.ROOT/f'h{seed}'
    first = E.R.read(folder/'observations'/'000000.json')
    events,mechanics = [E.R.read(folder/k) for k in ('events.json','mechanical-events.json')]
    if len(events)!=63 or len(mechanics)!=63:
        raise ValueError('Expected the completed 64-cell trajectory')
    c = E.chemistry()
    v = np.asarray(first['volumes'])
    q,u = c['eta']*v,(1-c['theta'])*c['eta']*v
    base = np.asarray(first['concentrations'])[[0,0]]
    y0 = np.ascontiguousarray(base.transpose(1,2,0)*np.stack((v,v,c['eta']*v))[...,None])
    branches = {'intact':y0}
    origins = {'intact':y0[2].sum(0)}
    ledger = {'intact':np.zeros(2)}
    max_budget = {arm:0. for arm in ARMS}
    names = {first['ids'][0]:''}
    scoring = LineageReadouts()
    min_conductance_fraction = 1.
    max_conductance_fraction = 0.
    with np.load(folder/'native-geometry.npz') as archive:
        for i in range(64):
            geo = E.R.REF.Geometry(archive,i)
            addresses = [names[cell] for cell in geo.ids]
            groups = [np.flatnonzero([address.startswith(bit) for address in addresses])
                      for bit in ('0','1')]
            subsets = [np.ix_(group,group) for group in groups]
            left = float(geo.t[0])
            va,ga = geo.sample(left)
            if i:
                scoring.record(branches,va,addresses,groups,left,'last_initial_birth' if i==31 else None)
            points = set(geo.t[1:])
            if i==31:
                points.add(source.STAGE)
            for right in sorted(points):
                vb,gb = geo.sample(right)
                ledger['intact'] += formation.advance(branches['intact'],va,vb,ga,gb,q,u,c,
                                                       None,right-left,dt)
                max_budget['intact'] = max(max_budget['intact'],float(abs(
                    branches['intact'][2].sum(0)-origins['intact']-ledger['intact']).max()))
                if i:
                    for arm in ARMS[1:]:
                        for bit,group in enumerate(groups):
                            a,b = ga[subsets[bit]],gb[subsets[bit]]
                            if arm=='exchange_off':
                                a,b = np.zeros_like(a),np.zeros_like(b)
                            state = np.ascontiguousarray(branches[arm][:,group])
                            ledger[arm][bit] += formation.advance(state,va[group],vb[group],a,b,
                                                        q[group],u[group],c,None,right-left,dt)
                            branches[arm][:,group] = state
                            residual = abs(state[2].sum(0)-origins[arm][bit]-ledger[arm][bit])
                            max_budget[arm] = max(max_budget[arm],float(residual.max()))
                    if i>=31 and gb.sum()>0:
                        ratio = sum(gb[s].sum() for s in subsets)/gb.sum()
                        min_conductance_fraction = min(min_conductance_fraction,ratio)
                        max_conductance_fraction = max(max_conductance_fraction,ratio)
                    anchor = 't24' if right==source.STAGE else 't31.5' if right==source.END else None
                    scoring.record(branches,vb,addresses,groups,float(right),anchor)
                left,va,ga = float(right),vb,gb
            if i==63:
                break
            e,m = events[i],mechanics[i]
            if e['ids_before']!=geo.ids or e['time']!=left:
                raise ValueError('Recorded division clock mismatch')
            transfer = np.asarray(e['transfer'])
            np.testing.assert_allclose(transfer.sum(0),1.,atol=1e-12,rtol=0.)
            q,u = transfer@q,transfer@u
            np.testing.assert_allclose(q,e['q_after'],atol=1e-12,rtol=0.)
            np.testing.assert_allclose(u,e['u_after'],atol=1e-12,rtol=0.)
            names.update(zip(m['children'],m['child_addresses'],strict=True))
            if i:
                oldbits = [a[0] for a in addresses]
                newbits = [names[cell][0] for cell in e['ids_after']]
                if np.any(transfer[np.not_equal.outer(newbits,oldbits)]!=0):
                    raise ValueError('Birth transfers amounts between first-cleavage lineages')
            for arm,state in branches.items():
                branches[arm] = np.ascontiguousarray(transfer@state)
            if i==0:
                intact = branches['intact']
                dose = formation.STRONG*intact[0,:,0].mean()
                for j,cell in enumerate(e['ids_after']):
                    sign = 1 if names[cell]=='0' else -1
                    intact[0,j] += sign*dose*np.array([1.,-1.])
                order = np.argsort([names[cell] for cell in e['ids_after']])
                for arm in ARMS[1:]:
                    branches[arm] = intact.copy()
                    origins[arm] = intact[2,order].copy()
                    ledger[arm] = np.zeros((2,2))
    prior = E.R.read(formation.OUT/f'h{seed}-{dt:g}.json')
    for cue in CUES:
        if scoring.anchors['t24']['intact'][cue]['labels']!=prior['arms']['native'][cue]['labels']:
            raise ValueError('Intact t=24 strong-cue labels failed to reproduce')
    if (left!=source.END or set(scoring.anchors)!={'last_initial_birth','t24','t31.5'}
            or max(max_budget.values())>=1e-8
            or any(not np.isfinite(y).all() or y.min()<=0 for y in branches.values())):
        raise ValueError('Incomplete or invalid replay')
    out = dict(history=seed,dt=dt,first_cleavage=events[0]['time'],anchors=scoring.anchors,
               ligand_budget_residuals=max_budget,retained_conductance_range_after_32_cells=(
                   min_conductance_fraction,max_conductance_fraction),max_log_N_spread=scoring.spread,
               coexistence=[dict(arm=a,cue=c0,lineage=b,**v) for (a,c0,b),v in scoring.windows.items()])
    E.write_json(OUT/f'h{seed}-{dt:g}.json',out)
    print(seed,dt,{arm:{cue:x['lineages'] for cue,x in a.items()}
                   for arm,a in scoring.anchors['t31.5'].items() if arm in ARMS},flush=True)
    return out


def main():
    OUT.mkdir(exist_ok=True)
    cases = list(product(source.HISTORIES,formation.STEPS))
    sources = [formation.OUT/'comparison.json',formation.OUT/'registration.json']
    sources.extend(source.ROOT/f'h{h}'/name for h in source.HISTORIES for name in
                   ('native-geometry.npz','events.json','mechanical-events.json','observations/000000.json'))
    E.write_json(OUT/'registration.json',dict(cases=cases,arms=ARMS,cues=CUES,
        protocol_sha256=E.sha(PROTOCOL),code_sha256=E.sha(Path(__file__)),
        sources={str(p):E.sha(p) for p in sources}))
    with ProcessPoolExecutor(max_workers=len(cases)) as pool:
        runs = list(pool.map(run,cases))
    histories = {}
    for coarse,fine in zip(runs[::2],runs[1::2],strict=True):
        diffs = {anchor:{arm:{cue:sum(row['labels'][a]!=coarse['anchors'][anchor][arm][cue]['labels'][a]
                       for a in row['labels']) for cue,row in fine['anchors'][anchor][arm].items()}
                         for arm in ARMS} for anchor in fine['anchors']}
        same_mixed = [x['count']>0 for x in coarse['coexistence']]==[x['count']>0 for x in fine['coexistence']]
        histories[str(fine['history'])] = dict(**fine,timestep_disagreements=diffs,
                                               same_coexistence_outcomes=same_mixed)
    E.write_json(OUT/'comparison.json',dict(histories=histories))


if __name__=='__main__':
    main()
