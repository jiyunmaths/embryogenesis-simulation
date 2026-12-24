"""Compare intact and production-matched weakened G-to-N inhibition."""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, replace
from pathlib import Path
from types import FunctionType

import numpy as np
from numpy.polynomial import Polynomial

from . import fresh_spatial_cue_inheritance as source
from .zygote_single_cell_pulse import advance as original_advance


E = source.E
OUT = source.ROOT.with_name('fresh-g-inhibition-v2')
PROTOCOL = E.REPO/'docs/fresh_g_inhibition_protocol.md'
WEIGHTS = (1.,.5)
COMMON, PULSE, WITHDRAW = 4.5, 24.15, 24.65


@dataclass(frozen=True)
class Arm:
    mode: str
    cue: str
    pulse: float = COMMON


DEVELOPMENT = tuple(Arm(mode,cue) for mode in ('intact','weak') for cue in source.ARMS)
MEMORY = tuple(Arm(mode,cue,pulse) for mode in ('intact_fixed','weak_fixed','late_weak_fixed')
               for cue in source.ARMS for pulse in (COMMON,2.,5.8))
ARMS = DEVELOPMENT+MEMORY


def config(arms):
    c = dict(E.chemistry())
    c['reference_G'] = float(E.network(1).uniform()[1])
    c['weight'] = np.array([1. if a.mode.startswith('intact') else .5 for a in arms])
    return c


def marker_derivatives(y,v,sensed,c):
    n,g = y[:2]/v
    inhibition = c['weight']*g+(1.-c['weight'])*c['reference_G']
    return np.stack((v*c['alpha']/(1+(sensed*inhibition/c['K']**2)**2)-y[0],
                     (v*sensed/(1+n*n)-y[1])/c['tau_g']))


# Use the established amount solver and replace only the intracellular response.
advance = FunctionType(original_advance.__code__,
          dict(original_advance.__globals__,marker_derivatives=marker_derivatives))
advance.__kwdefaults__ = original_advance.__kwdefaults__


def equilibria():
    model = E.network(1)
    n0,g0,f0 = model.uniform()
    n = Polynomial([0.,1.])
    denominator = 1.+n*n
    results = {}
    for w in WEIGHTS:
        inhibition = (1.-w)*g0*denominator+w*COMMON
        equation = (n-model.alpha)*denominator**2+n*(COMMON/model.K**2)**2*inhibition**2
        states = []
        for real in sorted(float(x.real) for x in equation.roots() if abs(x.imag)<1e-9 and 0<x.real<model.alpha):
            g = COMMON/(1+real**2)
            z = COMMON*(w*g+(1.-w)*g0)/model.K**2
            dn_dg = -2*model.alpha*z*COMMON*w/(model.K**2*(1+z*z)**2)
            dg_dn = -2*COMMON*real/(model.tau_g*(1+real**2)**2)
            jacobian = np.array([[-1.,dn_dg],[dg_dn,-1./model.tau_g]])
            growth = float(np.linalg.eigvals(jacobian).real.max())
            states.append(dict(N=real,G=g,largest_real_eigenvalue=growth,stable=growth<0,
                               label=int(model.classify([real,g,COMMON],E.PRIMARY)[0])))
        states_at_entry = marker_derivatives(np.array([[[n0]],[[g0]]]),np.ones((1,1)),
             np.array([[f0]]),dict(config(DEVELOPMENT),weight=np.array([w])))
        if abs(states_at_entry).max()>=1e-10:
            raise ValueError('Weakening changed the uniform zygote equilibrium')
        results[str(w)] = states
    return dict(zygote=[n0,g0,f0],fixed_ligand=COMMON,equilibria=results)


def counts(labels):
    return dict(N=int(np.sum(labels==1)),G=int(np.sum(labels==-1)),intermediate=int(np.sum(labels==0)))


def concentrations(y,v,c):
    return (y/(np.array([1,1,c['eta']])[:,None,None]*v[None,:,None])).transpose(2,0,1)


def classify(values):
    n = values.shape[-1]
    return E.network(n).classify(values.reshape(len(values),-1),E.PRIMARY)


def frame(y,v,c,addresses):
    values = concentrations(y,v,c)
    return {a:values[:,:,j].copy() for j,a in enumerate(addresses)}


def table(capture):
    ly = classify(np.stack(list(capture.values()),axis=-1))
    return [dict(arm=a.__dict__,counts=counts(x),profile_by_address=dict(zip(capture,x.tolist(),strict=True)))
            for a,x in zip(ARMS,ly,strict=False)]


def run(case):
    seed,dt = case
    folder = source.ROOT/f'h{seed}'
    complete = E.R.read(folder/'complete.json')
    if complete['time']!=source.END or complete['births']!=63 or complete['cells']!=64:
        raise ValueError('Missing qualified fresh geometry')
    first = E.R.read(folder/'observations'/'000000.json')
    cue = E.R.read(folder/'cue.json')
    events,mechanics = [E.R.read(folder/name) for name in ('events.json','mechanical-events.json')]
    if events[31]['time']<=WITHDRAW:
        raise ValueError('A mother divides before the pulse is over')
    c = config(DEVELOPMENT)
    v = np.array(first['volumes'])
    q,u = c['eta']*v,(1-c['theta'])*c['eta']*v
    y0 = np.array(first['concentrations']).transpose(1,2,0)*v*np.array([1,1,c['eta']])[:,None,None]
    y = np.tile(y0,(1,1,2))
    initial = y[2].sum(0)
    budget = np.zeros(len(DEVELOPMENT))
    names = {first['ids'][0]:''}
    captures,first_exit,expected = {},{},{}
    worst_budget = 0.
    weak_peak_counts = np.zeros((3,2), dtype=int)
    weak_min = np.full(3,np.inf)
    weak_max = np.full(3,-np.inf)
    times = {source.STAGE,PULSE,WITHDRAW,source.END}
    times.update(round(e['time']+lag,11) for e in events[31:] for lag in (1.,3.))
    common_input = np.r_[np.zeros(len(DEVELOPMENT)),np.full(len(MEMORY),COMMON)]
    pulse_input = np.r_[np.zeros(len(DEVELOPMENT)),[a.pulse for a in MEMORY]]
    branch = np.r_[np.arange(len(DEVELOPMENT)),[DEVELOPMENT.index(
                   Arm('weak' if a.mode=='weak_fixed' else 'intact',a.cue)) for a in MEMORY]]

    with np.load(folder/'native-geometry.npz') as data:
        for i in range(64):
            geo = E.R.REF.Geometry(data,i)
            addresses = [names[k] for k in geo.ids]
            interval_times = sorted(set(geo.t[1:]) | {t for t in times if geo.t[0]<t<geo.t[-1]})
            v,g = geo.sample(geo.t[0])
            if i==31:
                captures['last_cleavage'] = frame(y,v,c,addresses)
            if i>31:
                event = mechanics[i-1]
                a = event['parent_address']
                daughters = event['child_addresses']
                captures[(a,'birth')] = frame(y,v,c,addresses)
                for child in daughters:
                    expected[child] = expected[a]
                    first_exit[child] = np.full(len(ARMS),np.inf)
            born = [j for j,a in enumerate(addresses) if len(a)==6]
            if born:
                born_addresses = [addresses[j] for j in born]
                reference = np.stack([expected[a] for a in born_addresses],axis=1)
                exit_times = np.stack([first_exit[a] for a in born_addresses],axis=1)

                def probe(state,volume,t):
                    current = classify(concentrations(state[:,born],volume[born],c))
                    departed = (reference!=0)&(current!=reference)
                    exit_times[departed] = np.minimum(exit_times[departed],t)

            else:
                probe = None

            def observe_step(state,volume,t):
                values = concentrations(state[:,:,3:6],volume,c)
                weak_labels = classify(values)
                weak_peak_counts[:] = np.maximum(weak_peak_counts,np.column_stack(
                    [np.sum(weak_labels==label,axis=1) for label in (1,-1)]))
                weak_min[:] = np.minimum(weak_min,values.min(axis=(0,2)))
                weak_max[:] = np.maximum(weak_max,values.max(axis=(0,2)))
                if probe is not None:
                    probe(state,volume,t)

            observe_step(y,v,geo.t[0])
            for a,b in zip([geo.t[0],*interval_times[:-1]],interval_times):
                vb,gb = geo.sample(b)
                levels = None if b<=source.STAGE else (pulse_input if PULSE<=a and b<=WITHDRAW else common_input)
                budget += advance(y,v,vb,g,gb,q,u,c,levels,b-a,dt,dose_observer=observe_step,start_time=a)
                v,g = vb,gb
                if not np.isfinite(y).all() or y.min()<=0:
                    raise FloatingPointError('Invalid regulatory replay amounts')
                worst_budget = max(worst_budget,float(abs(y[2].sum(0)-initial-budget).max()))
                if b==source.STAGE:
                    y,initial,budget = (np.ascontiguousarray(x[...,branch]) for x in (y,initial,budget))
                    c = config(ARMS)
                if b in times:
                    captures[b] = frame(y,v,c,addresses)
            if born:
                first_exit.update({a:exit_times[:,j] for j,a in enumerate(born_addresses)})
            if i==63:
                break
            e,m = events[i],mechanics[i]
            if e['ids_before']!=geo.ids or e['time']!=geo.t[-1] or e['ids_after']!=data[f'ids_{i+1}'].tolist():
                raise ValueError('Broken lineage or event time')
            T = np.asarray(e['transfer'])
            np.testing.assert_allclose(T.sum(0),1,atol=1e-12,rtol=0)
            np.testing.assert_allclose(T@q,e['q_after'],atol=1e-12,rtol=0)
            np.testing.assert_allclose(T@u,e['u_after'],atol=1e-12,rtol=0)
            if i>=31:
                a = m['parent_address']
                point = frame(y,v,c,addresses)[a]
                captures[(a,'mother')] = point
                observed = classify(point[:,:,None])[:,0]
                prior = classify(captures[source.STAGE][a][:,:,None])[:,0]
                expected[a] = np.r_[observed[:len(DEVELOPMENT)],prior[len(DEVELOPMENT):]]
            y,q,u = np.ascontiguousarray(T@y),T@q,T@u
            names.update(zip(m['children'],m['child_addresses'],strict=True))
            if i==0:
                j = e['ids_after'].index(cue['ids'][0])
                increment = np.tile(np.r_[0.,cue['delta_child0']],2)
                y[0,j] += increment
                y[0,1-j] -= increment
    baseline = {}
    for key,source_time in (('last_cleavage',events[30]['time']),
                            (source.STAGE,source.STAGE),(source.END,source.END)):
        row = E.R.read(folder/'observations'/f'{round(source_time/source.DT):06d}.json')
        labs = classify(np.array(row['concentrations']))
        replayed = classify(np.stack([captures[key][a][:len(source.ARMS)] for a in row['addresses']],axis=-1))
        baseline[str(key)] = int(np.sum(labs!=replayed))
    if any(baseline.values()) or worst_budget>=1e-8:
        raise ValueError(f'Intact endpoint or amount balance failed: {baseline}, {worst_budget}')
    families = rate_families(captures,expected,first_exit,mechanics[31:])
    out = dict(history=seed,dt=dt,initial=table(captures['last_cleavage']),
               t24=table(captures[source.STAGE]),end=table(captures[source.END]),
               weak_peak_resolved_by_cue=dict(zip(source.ARMS,weak_peak_counts,strict=True)),
               weak_min_concentrations=weak_min,weak_max_concentrations=weak_max,
               families=families,baseline_label_disagreements=baseline,max_ligand_budget=worst_budget)
    E.write_json(OUT/f'h{seed}-{dt:g}.json',out)
    print(seed,dt,[(i['arm']['mode'],i['arm']['cue'],i['counts']) for i in out['t24'][:6]],flush=True)
    return out


def rate_families(saved,expected,first_exit,events):
    families = []
    for e in events:
        a,children,t = e['parent_address'],e['child_addresses'],e['time']
        before = classify(saved[(a,'mother')][:,:,None])[:,0]
        daughter = np.stack([np.stack([saved[key][x] for x in children],axis=-1)
                             for key in ((a,'birth'),round(t+1,11),round(t+3,11),source.END)])
        daughter_labels = np.stack([classify(values) for values in daughter])
        original = expected[a]
        at_pulse = classify(saved[PULSE][a][:,:,None])[:,0]
        at_end_pulse = classify(saved[WITHDRAW][a][:,:,None])[:,0]
        for j,arm in enumerate(ARMS):
            origin = int(original[j])
            kept = bool(origin and before[j]==origin and np.all(daughter_labels[:,j]==origin))
            continuous = bool(kept and all(np.isinf(first_exit[x][j]) for x in children))
            row = dict(arm=arm.__dict__,address=a,origin=origin, mother=int(before[j]),
                       daughters=daughter_labels[:,j].tolist(),continuous_retention=continuous,
                       milestones_retained=kept,final_both_match=bool(origin and np.all(daughter_labels[-1,j]==origin)))
            if j>=len(DEVELOPMENT):
                ref = ARMS.index(replace(arm,pulse=COMMON))
                log_displacement = float(abs(np.log(saved[WITHDRAW][a][j,:2]/saved[WITHDRAW][a][ref,:2])).max())
                final_log = float(abs(np.log(daughter[-1,j,:2]/daughter[-1,ref,:2])).max())
                row.update(pre_pulse=int(at_pulse[j]),withdrawal=int(at_end_pulse[j]),
                           withdrawal_log_displacement=log_displacement,final_log_vs_sham=final_log,
                           pulse_effective=log_displacement>=.1,
                           recovered=bool(kept and at_pulse[j]==origin and log_displacement>=.1 and final_log<.05))
            families.append(row)
    return families


def summarize(results):
    histories = {}
    for base,refined in zip(results[::2],results[1::2],strict=True):
        if any(not np.array_equal(base['weak_peak_resolved_by_cue'][cue],
                                  refined['weak_peak_resolved_by_cue'][cue]) for cue in source.ARMS):
            raise ValueError('Transient weak development classifications changed on refinement')
        counts_by_arm = {}
        categories_by_arm = {}
        disagree = []
        for a,b in zip(base['families'],refined['families'],strict=True):
            keys = ('arm','address','origin','mother','daughters','continuous_retention','recovered')
            if any(a.get(k)!=b.get(k) for k in keys):
                disagree.append([a['address'],a['arm']])
        for arm in ARMS:
            key = f'{arm.mode}/{arm.cue}/{arm.pulse:g}'
            rows = [r for r in refined['families'] if r['arm']==arm.__dict__]
            if len(rows)!=32:
                raise ValueError('Missing maternal addresses')
            counts_by_arm[key] = {}
            categories_by_arm[key] = {}
            for name,label in (('N',1),('G',-1),('intermediate',0)):
                found = [r for r in rows if r['origin']==label]
                counts_by_arm[key][name] = dict(total=len(found),
                    intact_before_division=sum(int(r['mother']==label) for r in found),
                    retained=sum(int(r['milestones_retained']) for r in found),
                    continuous=sum(int(r['continuous_retention']) for r in found),
                    effective=sum(int(r.get('pulse_effective',False)) for r in found),
                    recovered=sum(int(r.get('recovered',False)) for r in found))
                categories_by_arm[key][name] = counts(np.asarray([v for r in found for v in r['daughters'][-1]]))
        histories[str(base['history'])] = dict(t24=refined['t24'],end=refined['end'],
                    families=counts_by_arm,final_daughter_counts=categories_by_arm,clock_disagreements=disagree,
                    weak_peak_resolved_by_cue=refined['weak_peak_resolved_by_cue'])
    E.write_json(OUT/'comparison.json',dict(histories=histories,equilibria=equilibria(),
                protocol_sha256=E.sha(PROTOCOL)))


if __name__=='__main__':
    steps = (.001875,.0009375)
    cases = [(h,dt) for h in source.HISTORIES for dt in steps]
    OUT.mkdir(exist_ok=True)
    E.write_json(OUT/'registration.json',dict(protocol_sha256=E.sha(PROTOCOL),code_sha256=E.sha(Path(__file__)),
                cases=cases,arms=[a.__dict__ for a in ARMS],mechanism=equilibria()))
    with ProcessPoolExecutor(max_workers=len(cases)) as pool:
        summarize(list(pool.map(run,cases)))
