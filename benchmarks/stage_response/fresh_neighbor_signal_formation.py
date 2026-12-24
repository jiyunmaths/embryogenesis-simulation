"""Test early neighbor dependence on recorded fresh developmental geometries."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

from . import fresh_spatial_cue_inheritance as source
from .fresh_spatial_cue_score import labels, counts
from .zygote_single_cell_pulse import advance, marker_derivatives


E = source.E
OUT = source.ROOT.with_name('fresh-neighbor-signal-formation-v1')
PROTOCOL = E.REPO/'docs/fresh_neighbor_signal_formation_protocol.md'
ENTRY, END, STRONG = 16.2, 24., .0001
STEPS = (.001875, .0009375)
CUES = (*source.ARMS, 'strong0', 'strong1')
NETWORKS = ('native', 'isolated', 'pooled')
SHADOWS = ('self_replay', 'crossed_replay')


class RecipientReplay:
    """Replay native incoming ligand while keeping each recipient's own outflow."""

    def __init__(self, initial, partners, q, u, chemistry):
        self.y = np.stack([initial, initial], axis=1)
        self.selector = np.stack((np.arange(len(q)), partners))
        self.q, self.u, self.c = q[:, None], u[:, None], chemistry
        self.max_self_log = 0.
        self.degree_seconds = np.zeros((2,len(q),initial.shape[-1]))

    def observer(self, initial, va, vb, ga, gb, a, b):
        # In the native integrator the ligand amount at the implicit midpoint
        # is the arithmetic mean of the two endpoint amounts.
        previous = initial[2].copy()
        last_time, last_v, last_g = a, va, ga

        def observe(native, volumes, t):
            nonlocal previous, last_time, last_v, last_g
            c = self.c
            step = t-last_time
            g = ga+(gb-ga)*np.clip((t-a)/(b-a), 0., 1.)
            mid_g = .5*(last_g+g)
            mid_volumes = .5*(last_v+volumes)
            kappa = c['length_squared']/c['tau_f']
            old_f = self.y[2]/(c['eta']*last_v[:,None])
            half = self.y[:2]+.5*step*marker_derivatives(self.y[:2],last_v[:,None],old_f,c)
            capacity = c['eta']*mid_volumes[:,None]
            degree = mid_g.sum(1)[:,None]
            native_mid = (previous+native[2])/(2*capacity)
            neighbor = ((mid_g@native_mid)/degree)[self.selector]
            incoming = kappa*degree*neighbor
            production = self.q*half[0]/(mid_volumes[:,None]*c['tau_f'])
            loss = c['theta']/c['tau_f']+(self.u/c['tau_f']+kappa*degree)/capacity
            amount_mid = (self.y[2]+.5*step*(production+incoming))/(1+.5*step*loss)
            self.y[:2] += step*marker_derivatives(half, mid_volumes[:,None], amount_mid/capacity,c)
            self.y[2] += 2*(amount_mid-self.y[2])
            self.degree_seconds += step*neighbor
            self.max_self_log = max(self.max_self_log,
                                    float(np.max(abs(np.log(self.y[:,0]/native)))))
            previous = native[2].copy()
            last_time, last_v, last_g = t, volumes.copy(), g
        return observe


def equal_graph(graph):
    n = len(graph)
    g = np.full_like(graph, graph.sum()/(n*(n-1)))
    np.fill_diagonal(g, 0.)
    return g


def marker_labels(amounts, volumes, chemistry):
    scale = np.stack((volumes, volumes, chemistry['eta']*volumes))
    return labels((amounts/scale[...,None]).transpose(2,0,1))


def scores(arrays, volumes, chemistry, addresses):
    native = marker_labels(arrays['native'],volumes,chemistry)
    groups = [np.array([a[0]==bit for a in addresses]) for bit in ('0','1')]
    report = {}
    for name, amounts in arrays.items():
        values = marker_labels(amounts,volumes,chemistry)
        report[name] = {}
        for cue, row, baseline in zip(CUES,values,native,strict=True):
            profiles = [counts(row[group]) for group in groups]
            report[name][cue] = dict(
                population=counts(row), lineages=profiles,
                mixed_lineages=sum(bool(p['N'] and p['G']) for p in profiles),
                direct_reversals=[a for a,x in zip(addresses,row*baseline,strict=True) if x==-1],
                labels=dict(zip(addresses,row,strict=True)))
    return report


def run(case):
    seed, dt = case
    folder = source.ROOT/f'h{seed}'
    first = E.R.read(folder/'observations'/'000000.json')
    cue = E.R.read(folder/'cue.json')
    events, mechanics = [E.R.read(folder/k) for k in ('events.json','mechanical-events.json')]
    c = E.chemistry()
    v = np.asarray(first['volumes'])
    q,u = c['eta']*v,(1-c['theta'])*c['eta']*v
    initial = np.asarray(first['concentrations'])[[0,1,2,0,0]]
    y = np.ascontiguousarray(initial.transpose(1,2,0)*np.stack((v,v,c['eta']*v))[...,None])
    initial_ligand = y[2].sum(0)
    branches = {'native': y}
    budgets = {'native': np.zeros(len(CUES))}
    partner = None
    target = None
    worst_budget = 0.
    names = {first['ids'][0]:''}
    with np.load(folder/'native-geometry.npz') as archive:
        for i in range(32):
            geom = E.R.REF.Geometry(archive,i)
            addresses = [names[k] for k in geom.ids]
            left = float(geom.t[0])
            right = END if i==31 else float(geom.t[-1])
            if i==31 and not left<ENTRY<END<=float(geom.t[-1]):
                raise ValueError('The intervention requires one uninterrupted 32-cell epoch')
            points = set(geom.t[(geom.t>left)&(geom.t<right)]) | {right}
            if i==31:
                points.add(ENTRY)
            va,ga = geom.sample(left)
            for b in sorted(points):
                vb,gb = geom.sample(b)
                native = branches['native']
                observe = target.observer(native,va,vb,ga,gb,left,b) if target is not None else None
                budgets['native'] += advance(native,va,vb,ga,gb,q,u,c,None,b-left,dt,
                                             dose_observer=observe,start_time=left)
                if target is not None:
                    zero = np.zeros_like(ga)
                    for key,g0,g1 in (('isolated',zero,zero),('pooled',equal_graph(ga),equal_graph(gb))):
                        budgets[key] += advance(branches[key],va,vb,g0,g1,q,u,c,None,b-left,dt)
                worst_budget = max(worst_budget,*(float(abs(state[2].sum(0)-initial_ligand-budgets[key]).max())
                                                   for key,state in branches.items()))
                if b==ENTRY:
                    partner = [addresses.index(('0' if a[0]=='1' else '1')+a[1:]) for a in addresses]
                    target = RecipientReplay(native,partner,q,u,c)
                    for key in NETWORKS[1:]:
                        branches[key] = native.copy()
                        budgets[key] = budgets['native'].copy()
                left,va,ga = b,vb,gb
            if i==31:
                break
            e,m = events[i],mechanics[i]
            if e['ids_before']!=geom.ids or e['time']!=right:
                raise ValueError('Invalid source cleavage clock')
            transfer = np.asarray(e['transfer'])
            np.testing.assert_allclose(transfer.sum(0),1.,atol=1e-12,rtol=0.)
            q,u = transfer@q,transfer@u
            np.testing.assert_allclose(q,e['q_after'],atol=1e-12,rtol=0.)
            np.testing.assert_allclose(u,e['u_after'],atol=1e-12,rtol=0.)
            y = np.ascontiguousarray(transfer@y)
            branches['native'] = y
            names.update(zip(m['children'],m['child_addresses'],strict=True))
            if i==0:
                slot = e['ids_after'].index(cue['ids'][0])
                if names[cue['ids'][0]]!='0':
                    raise ValueError('Unexpected first-cleavage address order')
                strong = STRONG*y[0,:,0].mean()
                delta = np.r_[cue['delta_child0'],strong,-strong]
                y[0,slot,1:] += delta
                y[0,1-slot,1:] -= delta
    shadow_amounts = {key:target.y[:,j] for j,key in enumerate(SHADOWS)}
    combined = {**branches,**shadow_amounts}
    if any(not np.isfinite(z).all() or z.min()<=0 for z in combined.values()):
        raise FloatingPointError('Invalid marker or ligand amount in replay')
    assessment = scores(combined,vb,c,addresses)
    baseline = E.R.read(folder/'observations'/f'{round(END/source.DT):06d}.json')
    baseline = dict(zip(baseline['addresses'],labels(np.asarray(baseline['concentrations'])).T,strict=True))
    baseline_disagreement = {
        cue_name:sum(int(baseline[a][i])!=assessment['native'][cue_name]['labels'][a] for a in addresses)
        for i,cue_name in enumerate(source.ARMS)}
    self_disagreements = {
        cue_name:sum(assessment['self_replay'][cue_name]['labels'][a]!=assessment['native'][cue_name]['labels'][a]
                     for a in addresses) for cue_name in CUES}
    if (worst_budget>=1e-8 or target.max_self_log>=1e-8 or any(self_disagreements.values())
            or any(baseline_disagreement.values())):
        raise ValueError(f'Native or self replay did not qualify: {seed} {dt} {worst_budget} '
                         f'{target.max_self_log} {self_disagreements} {baseline_disagreement}')
    data = dict(history=seed,dt=dt,anchors=dict(entry=ENTRY,end=END),arms=assessment,
                native_label_disagreements=baseline_disagreement,self_label_disagreements=self_disagreements,
                max_budget_error=worst_budget,max_self_log=target.max_self_log,
                partners=dict(zip(addresses,[addresses[i] for i in partner],strict=True)),
                mean_native_neighbor_input=dict(zip(addresses,target.degree_seconds[0]/(END-ENTRY),strict=True)))
    E.write_json(OUT/f'h{seed}-{dt:g}.json',data)
    print(seed,dt,{a:{cue:len(x['direct_reversals']) for cue,x in rows.items()}
                   for a,rows in assessment.items()},flush=True)
    return data


def main():
    OUT.mkdir(exist_ok=True)
    cases = list(product(source.HISTORIES,STEPS))
    E.write_json(OUT/'registration.json',dict(cases=cases,cues=CUES,
        protocol_sha256=E.sha(PROTOCOL),code_sha256=E.sha(Path(__file__)),entry=ENTRY,end=END,
        population_branches=NETWORKS,recipient_branches=SHADOWS))
    with ProcessPoolExecutor(max_workers=len(cases)) as pool:
        runs = list(pool.map(run,cases))
    result = {}
    for coarse,fine in zip(runs[::2],runs[1::2],strict=True):
        result[str(fine['history'])] = dict(
            **fine, timestep_disagreements={
                arm:{cue:sum(row['labels'][a]!=coarse['arms'][arm][cue]['labels'][a] for a in row['labels'])
                     for cue,row in cues.items()} for arm,cues in fine['arms'].items()})
    E.write_json(OUT/'comparison.json',dict(histories=result, protocol_sha256=E.sha(PROTOCOL)))


if __name__=='__main__':
    main()
