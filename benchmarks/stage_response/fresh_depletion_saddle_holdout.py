"""Freeze local separatrix scores before two-cell losses in held-out histories."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache, partial
from itertools import product, repeat
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

from . import fresh_intact_depletion as depletion
from . import zygote_common_input_continuous as archive
from .zygote_partial_sham_terminal_hold import equilibrium_branches


E, source, formation, base = depletion.E, depletion.source, depletion.formation, depletion.base
OUT = depletion.OUT.with_name('fresh-depletion-saddle-holdout-v1')
PROTOCOL = E.REPO/'docs/fresh_depletion_saddle_holdout_protocol.md'
HISTORIES = (1202,1203)
END = 26.5


def history_folder(history):
    return archive.ROOT/f'h{history}-fine'


@lru_cache(maxsize=2)
def reference(history,dt,*,ligand=False,folder=None,stage=None,end=END):
    folder = history_folder(history) if folder is None else folder
    complete = E.R.read(folder/'complete.json')
    if complete['cells']!=64 or abs(complete['time']-end)>1.e-10:
        raise ValueError('Missing held-out 64-cell geometry')
    if stage is None:
        stage = source.SAMPLE*np.floor((complete['first_birth']-depletion.WINDOW)/source.SAMPLE)+1.e-12
    solver = base.Replay(history,dt,folder=folder,stage=stage+1.e-12,end=end)
    if solver.events[31]['time']<stage+depletion.WINDOW:
        raise ValueError('Ligand readout window overlaps the first division')
    c = solver.c
    event = solver.events[0]
    q,u = (np.asarray(event[f'{key}_before']) for key in ('q','u'))
    with np.load(folder/'native-geometry.npz') as saved:
        geo = E.R.REF.Geometry(saved,0)
        v,_ = geo.sample(0.)
        y = E.network(1).uniform()[:,None,None]*np.stack((v,v,c['eta']*v))[...,None]
        for left,right in zip(geo.t[:-1],geo.t[1:],strict=True):
            va,ga = geo.sample(left)
            vb,gb = geo.sample(right)
            formation.advance(y,va,vb,ga,gb,q,u,c,None,right-left,dt)
    if geo.t[-1]!=event['time'] or geo.ids!=event['ids_before']:
        raise ValueError('Unexpected held-out first-cleavage clock')
    y = np.ascontiguousarray((np.asarray(event['transfer'])@y).repeat(2,axis=-1))
    amount = 3.e-5*y[0,:,0].mean()
    for j,k in enumerate(event['ids_after']):
        y[0,j] += (1 if solver.names[k]=='0' else -1)*amount*np.array([1.,-1.])
    snapshots,traces = {},{}

    def record(t,state,v,g,addresses):
        snapshots[round(t/source.DT)] = dict(time=float(t),amounts=state.copy(),volumes=v.copy(),
                 conductance=g.copy(),addresses=addresses.copy(),labels=formation.marker_labels(state,v,c))

    def advance(left,right,addresses,*args):
        if len(addresses)!=32 or left>=stage+depletion.WINDOW:
            return formation.advance(*args)
        midpoints = []

        def collect(_f,fm):
            midpoints.append(fm.copy())

        budget = formation.advance(*args,ligand_observer=collect)
        traces[left,right] = (addresses,np.stack(midpoints))
        return budget

    sham = solver.run(event['time'],y,observer=record,stepper=advance if ligand else None)
    return solver,snapshots,sham,traces


def saddle_distance(n,g,ligand,c):
    roots = equilibrium_branches(ligand,c)
    if [r['stable'] for r in roots]!=[True,False,True]:
        return None,None
    saddle = roots[1]['state']
    state = np.log([n,g])
    center = np.log(saddle)

    def rhs(_t,log_y):
        y = np.exp(log_y)
        return formation.marker_derivatives(y,1.,ligand,c)/y

    h = 1.e-5*np.eye(2)
    jac = np.column_stack([(rhs(0.,center+x)-rhs(0.,center-x))/(2.e-5) for x in h])
    eigenvalues,vectors = np.linalg.eig(jac)
    stable = vectors[:,np.argmin(eigenvalues)]
    stable *= np.sign(stable[0])
    if eigenvalues.min()>=0 or eigenvalues.max()<=0 or min(stable)<=0:
        raise ValueError('Unexpected saddle eigenstructure')
    radius = 2.*(1.+np.linalg.norm(state-center))

    def stop(_t,x):
        return np.linalg.norm(x-center)-radius

    stop.terminal = True
    best = (np.linalg.norm(state-center),center,stable)
    for side in (-1.,1.):
        orbit = solve_ivp(lambda t,x:-rhs(t,x), (0.,50.), center+side*1.e-6*stable,
                          method='DOP853', dense_output=True, events=stop,rtol=1.e-10,atol=1.e-12)
        if not len(orbit.t_events[0]):
            raise ValueError('Saddle manifold did not cover the required distance range')
        dist = np.linalg.norm(orbit.y.T-state,axis=1)
        j = int(np.argmin(dist))
        t0,t1 = orbit.t[max(0,j-1)],orbit.t[min(j+1,len(dist)-1)]
        opt = minimize_scalar(lambda t: np.sum((orbit.sol(t)-state)**2),bounds=(t0,t1),method='bounded',
                              options={'xatol':1.e-12})
        x = orbit.sol(opt.x)
        distance = np.linalg.norm(x-state)
        if distance < best[0]:
            best = (distance,x,-side*rhs(0.,x))
    distance,point,tangent = best
    signed = float(np.copysign(distance,tangent[0]*(state-point)[1]-tangent[1]*(state-point)[0]))
    fate = solve_ivp(rhs,(0.,100.),state,method='LSODA',rtol=1.e-10,atol=1.e-12)
    residuals = [np.linalg.norm(fate.y[:,-1]-np.log(roots[j]['state'])) for j in (0,2)]
    if not fate.success or min(residuals)>1.e-4:
        return None,'unresolved_frozen_fate'
    settled_g = residuals[0]<residuals[1]
    if (signed>0)!=settled_g:
        raise ValueError('A frozen fate disagrees with its separatrix side')
    return signed,'G_high' if settled_g else 'N_high'


def prepare(history, *, replay=reference):
    _,rows = depletion.select(history,prepare=replay)
    scores = {}
    for dt in formation.STEPS:
        solver,snapshots,_,_ = replay(history,dt)
        by_case = []
        for row in rows:
            if 'tick' not in row:
                continue
            sample = snapshots[row['tick']]
            i = depletion.CUES.index(row['cue'])
            target = base.CLASSES[row['arm']]
            cells = []
            for a in row['intermediate']:
                j = sample['addresses'].index(a)
                v = sample['volumes'][j]
                n,g,f = sample['amounts'][:,j,i]/(v*np.array([1.,1.,solver.c['eta']]))
                distance,fate = saddle_distance(n,g,f,solver.c)
                cells.append(dict(mother=a,saddle_score=None if distance is None else -target*distance,
                                  frozen_fate=fate,starting_ligand=f,starting_N=n,starting_G=g))
            by_case.append(dict(cue=row['cue'],lineage=row['lineage'],arm=row['arm'],cells=cells))
        scores[f'{dt:g}'] = by_case
    return history,rows,scores


def rank(groups,fields):
    scores = {k:[] for k in fields}
    for group in groups:
        yes = [x for x in group if x['recruited']]
        no = [x for x in group if not x['recruited']]
        for a,b in product(yes,no):
            for k in fields:
                delta = a[k]-b[k]
                scores[k].append(.5 if abs(delta)<=1.e-12 else float(delta>0))
    return dict(pairs=len(scores[fields[0]]),**{k:float(np.mean(x)) if x else None for k,x in scores.items()})


def summarize(results):
    rows = [r for run in results for r in run['rows']]
    summary = {}
    for arm in ('all',*base.CLASSES):
        groups = [r['candidates'] for r in rows if arm=='all' or r['arm']==arm]
        shared = [[x for x in group if x['saddle_score'] is not None] for group in groups]
        for label,members,fields in [('all',groups,('marker_score','ligand_score')),
                                     ('shared',shared,('saddle_score','marker_score','ligand_score'))]:
            flat = [x for group in members for x in group]
            summary[arm,label] = dict(candidates=len(flat),recruited=sum(x['recruited'] for x in flat),
                                      pooled=rank([flat],fields),within=rank(members,fields))
    return {arm:{label:summary[arm,label] for label in ('all','shared')} for arm in ('all',*base.CLASSES)}


def evaluate(histories, destination, replay):
    with ProcessPoolExecutor(max_workers=4) as pool:
        candidate_data = list(pool.map(partial(prepare,replay=replay),histories))
        frozen = destination/'predictions-before-depletion.json'
        candidate_record = {str(h):dict(selections=rows,scores=pred) for h,rows,pred in candidate_data}
        if frozen.exists():
            if E.R.read(frozen)!=candidate_record:
                raise ValueError('Previously frozen predictions changed')
        else:
            E.write_json(frozen,candidate_record)
        forecast_hash = E.sha(frozen)
        print('Frozen predictions',forecast_hash,flush=True)
        selections = {h:rows for h,rows,pred in candidate_data}
        cases = list(product(histories,formation.STEPS))
        runs = list(pool.map(partial(depletion.run,prepare=replay,destination=destination),cases,repeat(selections)))
    if E.sha(frozen)!=forecast_hash:
        raise ValueError('Frozen predictions changed during depletion')
    predictions = E.R.read(frozen)
    for result in runs:
        rows = predictions[str(result['history'])]['scores'][f"{result['dt']:g}"]
        for r,p in zip(result['rows'],rows,strict=True):
            if any(r[k]!=p[k] for k in ('cue','lineage','arm')):
                raise ValueError('Candidate order changed after freezing')
            for x,score in zip(r['candidates'],p['cells'],strict=True):
                if any(x[k]!=score[k] for k in ('mother','starting_N','starting_G')):
                    raise ValueError('Candidate state changed after freezing')
                x.update(score)
    changes = []
    for coarse,fine in zip(runs[::2],runs[1::2],strict=True):
        for a,b in zip(coarse['rows'],fine['rows'],strict=True):
            for x,y in zip(a['candidates'],b['candidates'],strict=True):
                if x['recruited']!=y['recruited'] or x['birth']!=y['birth'] or x['end']!=y['end']:
                    changes.append([fine['history'],b['cue'],b['lineage'],b['arm'],y['mother']])
    E.write_json(destination/'comparison.json',dict(runs=runs,predictions_sha256=forecast_hash,
        fine=summarize(runs[1::2]),coarse=summarize(runs[::2]),timestep_disagreements=changes))


def main():
    OUT.mkdir(exist_ok=True)
    inputs = [Path(depletion.__file__),Path(base.__file__),Path(formation.advance.__code__.co_filename),
              Path(equilibrium_branches.__code__.co_filename)]
    inputs.extend(history_folder(h)/name for h in HISTORIES for name in
                  ('native-geometry.npz','complete.json','events.json','mechanical-events.json'))
    E.write_json(OUT/'registration.json',dict(histories=HISTORIES,clock='fine',end=END,window=depletion.WINDOW,
        protocol_sha256=E.sha(PROTOCOL),code_sha256=E.sha(Path(__file__)),inputs={str(p):E.sha(p) for p in inputs}))
    evaluate(HISTORIES,OUT,reference)


if __name__=='__main__':
    main()
