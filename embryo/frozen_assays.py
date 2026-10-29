"""Reusable, configuration-driven CPU assays on frozen chemical contexts.

python -m embryo.frozen_assays prepare --config ... --root ...
python -m embryo.frozen_assays run --root ...

Historical studies stay immutable. This framework stores compact contexts,
roots, trajectories and provenance, instead of another study-specific solver.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
import hashlib
import json
import multiprocessing
from pathlib import Path
import time

import numpy as np
from numpy.polynomial import Polynomial as P
from scipy.integrate import solve_ivp
from scipy.optimize import root

from .kinetics import Kinetics


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


@dataclass(frozen=True)
class Context:
    exit_rate: float
    activator_input: float
    inhibitor_input: float
    da: float = 0.02
    db: float = 0.55

    def rhs(self, state, kinetics, scale):
        a, b = state
        return kinetics.reaction(state) + scale*np.array([
            self.activator_input-self.da*self.exit_rate*a,
            self.inhibitor_input-self.db*self.exit_rate*b])

    def jacobian(self, state, kinetics, scale):
        return kinetics.local_jacobian(state) - scale*np.diag(
            [self.da*self.exit_rate, self.db*self.exit_rate])

    def polynomial(self, kinetics, scale):
        """Eliminate b; positive roots of this polynomial are equilibria.

        (rho+s*p-A*a)*(beta*a²+s*q)*(1+kappa*a²)+B*a²=0.
        The a=0 factor at s=0 is extraneous and must be excluded.
        """
        A = 1 + scale*self.da*self.exit_rate
        B = kinetics.beta + scale*self.db*self.exit_rate
        return (P([kinetics.rho+scale*self.activator_input, -A]) *
                P([scale*self.inhibitor_input, 0, kinetics.beta]) *
                P([1, 0, kinetics.kappa]) + P([0, 0, B]))

    def equilibria(self, kinetics, scale):
        B = kinetics.beta + scale*self.db*self.exit_rate
        records = []
        for z in self.polynomial(kinetics, scale).roots():
            if abs(z.imag) > 1e-9*max(abs(z.real), 1e-10) or z.real <= 0:
                continue
            a = float(z.real)
            state = np.array([a, (kinetics.beta*a*a+scale*self.inhibitor_input)/B])
            residual = float(abs(self.rhs(state, kinetics, scale)).max())
            growth = float(np.linalg.eigvals(self.jacobian(state, kinetics, scale)).real.max())
            if residual > 1e-8*max(1, *state):
                raise RuntimeError('Equilibrium residual failed')
            records.append(dict(state=state.tolist(), residual=residual,
                                growth=growth, stable=growth < -1e-8))
        return sorted(records, key=lambda r: r['state'][0])


def fold_between(context, kinetics, lo, hi):
    """Locate a root-count transition; check the actual equilibrium Jacobian.

    This locates detected folds, not a proof that no unsampled fold exists.
    """
    nlo = len(context.equilibria(kinetics, lo))
    for _ in range(35):
        mid = np.sqrt(lo*hi)
        if len(context.equilibria(kinetics, mid)) == nlo:
            lo = mid
        else:
            hi = mid
    s0 = (lo+hi)/2
    candidates = context.equilibria(kinetics, s0*1.0001)
    if len(candidates) < 3:
        candidates = context.equilibria(kinetics, s0*.9999)
    if len(candidates) < 3:
        raise RuntimeError('Cannot initialize fold solve')
    states = [r['state'][0] for r in candidates]
    i = int(np.argmin(np.diff(np.log(states))))
    a0 = np.sqrt(states[i]*states[i+1])

    def equations(log_as):
        a, s = np.exp(log_as)
        B = kinetics.beta+s*context.db*context.exit_rate
        b = (kinetics.beta*a*a+s*context.inhibitor_input)/B
        J = context.jacobian([a,b], kinetics, s)
        return [context.rhs([a,b], kinetics, s)[0]/a,
                J[0,0] + J[0,1]*2*kinetics.beta*a/B]

    solved = root(equations, np.log([a0, s0]), tol=1e-10)
    a, s = np.exp(solved.x)
    if np.max(np.abs(equations(solved.x))) > 1e-8 or not 0 < s <= 1:
        raise RuntimeError('Fold solve failed')
    b = (kinetics.beta*a*a+s*context.inhibitor_input)/(kinetics.beta+s*context.db*context.exit_rate)
    eigen = np.linalg.eigvals(context.jacobian([a,b], kinetics, s))
    return dict(scale=float(s), state=[float(a),float(b)],
                eigenvalues_real=eigen.real.tolist(),
                equation_residual=float(np.max(np.abs(equations(solved.x)))),
                root_counts_below_above=[len(context.equilibria(kinetics, s*f)) for f in [.99,1.01]])


def integrate(context, kinetics, initial, segments, method, rtol=1e-11, atol=1e-13):
    """Each segment specifies duration, scale_start/end, and output samples.

    Splitting at every schedule boundary avoids integrating through a jump.
    Each solver carries its own endpoint, including through the waiting control.
    """
    state = np.array(initial, dtype=float)
    paths, times, offset = [state[None]], [np.array([0.])], 0.
    for segment in segments:
        duration = segment['duration']
        if duration == 0:
            continue
        start, end = segment['scale_start'], segment['scale_end']
        scale = lambda t: start+(end-start)*np.clip(t/duration,0,1)
        options = dict(jac=lambda t,y: context.jacobian(y,kinetics,scale(t))) if method != 'DOP853' else {}
        t = np.linspace(0,duration,segment['samples'])
        sol = solve_ivp(lambda t,y: context.rhs(y,kinetics,scale(t)),
                        (0,duration),state,t_eval=t,method=method,rtol=rtol,atol=atol,**options)
        if not sol.success or not np.isfinite(sol.y).all() or np.any(sol.y<=0):
            raise RuntimeError('Invalid ODE solution: '+sol.message)
        paths.append(sol.y.T[1:]); times.append(offset+t[1:])
        state = sol.y[:,-1]; offset += duration
    return np.concatenate(times), np.concatenate(paths)


def endpoint(context, kinetics, state, scale, roots):
    distances = [float(np.sqrt(np.mean(np.log(state/r['state'])**2))) for r in roots]
    nearest = int(np.argmin(distances))
    residual = float(abs(context.rhs(state,kinetics,scale)).max())
    growth = float(np.linalg.eigvals(context.jacobian(state,kinetics,scale)).real.max())
    matched = residual < 1e-6 and growth < -1e-8 and distances[nearest]<1e-4
    label = ('single' if len(roots)==1 else ('low' if nearest==0 else 'high' if nearest==len(roots)-1 else 'intermediate'))
    return dict(endpoint=state.tolist(), residual=residual, growth=growth,
                root_distance=distances[nearest], outcome=label if matched else 'unresolved')


def prepare(config_path, output):
    config = json.loads(Path(config_path).read_text())
    if output.exists():
        raise FileExistsError(output)
    parent = Path(config['parent'])
    assessment = Path(config['assessment'])
    accepted = json.loads(assessment.read_text())
    assert accepted['scoped_numerical_acceptance']
    assert digest(parent/'protocol.json') == accepted['protocol_sha256']
    assert digest(accepted['review_path']) == accepted['review_sha256']
    review = json.loads(Path(accepted['review_path']).read_text())
    assert digest(parent/'summary.json') == review['summary_sha256']
    protocol = json.loads((parent/'protocol.json').read_text())
    summary = json.loads((parent/'summary.json').read_text())
    pins = {str(p.resolve()): digest(p) for p in [Path(config_path),assessment,parent/'protocol.json',parent/'summary.json',Path(accepted['review_path'])]}
    for path in config['sources']:
        pins[str(Path(path).resolve())] = digest(path)
    contexts = []
    for job, result in zip(protocol['jobs'],summary['results']):
        assert job['job_key']==result['job']['job_key']
        source = Path(job['intact_source'])
        # Validate small consumed input against the accepted parent's pinned bytes.
        assert digest(source) == protocol['input_sha256'][str(source)]
        pins[str(source)] = digest(source)
        with np.load(source) as data:
            ids, delta = data['ids'], data['delta']
            indices = [list(ids).index(i) for i in job['selection']['ids']]
            for arm in config['arms']:
                state = data[arm+'_control'][0]
                for pos, cell in enumerate(indices):
                    row = delta[cell].copy(); row[cell]=0
                    ctx = Context(float(-delta[cell,cell]),float(job['da']*(row@state[0])),float(job['db']*(row@state[1])),job['da'],job['db'])
                    old = next(c for c in result['contexts'] if c['arm']==arm and c['context_id']==int(ids[cell]))
                    contexts.append(dict(key=f"{job['job_key']}_{arm}_{pos}",history=job['seed'],branch=job['branch'],level=job['level'],arm=arm,position=pos,cell_id=int(ids[cell]),context=asdict(ctx),beta=job['beta'],starts=state[:,indices].T.tolist(),baseline=old))
    output.mkdir(parents=True)
    write(output/'protocol.json',dict(config=config,contexts=contexts,sha256=pins,
                                    independent_histories=sorted({c['history'] for c in contexts})))
    write(output/'status.json',dict(state='prepared',protocol_sha256=digest(output/'protocol.json')))


def worker(args):
    folder, metadata, variant, config = args
    folder=Path(folder); folder.mkdir()
    ctx=Context(**metadata['context']); kinetics=Kinetics(beta=metadata['beta'],**variant)
    scan=[]
    for scale in config['coupling_grid']:
        scan.append(dict(scale=scale,roots=ctx.equilibria(kinetics,scale)))
    folds=[]
    positive=[r for r in scan if r['scale']>0]
    for a,b in zip(positive[:-1],positive[1:]):
        if len(a['roots'])!=len(b['roots']):
            folds.append(fold_between(ctx,kinetics,a['scale'],b['scale']))
    full=ctx.equilibria(kinetics,1.); arrays={}; trials=[]
    def trial(key,initial,segments,scale):
        t, path=integrate(ctx,kinetics,initial,segments,'DOP853')
        _, other=integrate(ctx,kinetics,initial,segments,'Radau')
        error=float(abs(np.log(path/other)).max())
        arrays[key+'_times']=t; arrays[key]=path
        return dict(key=key,initial=list(initial),segments=segments,final_scale=scale,
                    solver_log_error=error,**endpoint(ctx,kinetics,path[-1],scale,ctx.equilibria(kinetics,scale)))
    hold=dict(duration=config['post_duration'],scale_start=1.,scale_end=1.,samples=config['post_samples'])
    for i,initial in enumerate(metadata['starts']):
        trials.append(dict(assay='crossed',start_index=i,**trial('crossed_'+str(i),initial,[hold],1.)))
    if metadata['branch']==config['withdrawal_branch'] and metadata['arm']=='untouched' and metadata['position']==0:
        for schedule in config['schedules']:
            for i,r in enumerate(full):
                if not r['stable']:
                    continue
                for target in config['withdrawal_targets']:
                    duration=schedule['duration']; kind=schedule['kind']; segments=[]
                    if duration:
                        segments.append(dict(duration=duration,scale_start=1.,scale_end=1. if kind=='wait' else target,samples=201))
                    segments.append(dict(duration=config['post_duration'],scale_start=target,scale_end=target,samples=config['post_samples']))
                    key=f"{kind}_{duration}_{target}_{i}"
                    trials.append(dict(assay='withdrawal',schedule=kind,duration=duration,start_branch='single' if len(full)==1 else ('low' if i==0 else 'high'),**trial(key,r['state'],segments,target)))
    result=dict(metadata=metadata,variant=variant,scan=scan,folds=folds,trials=trials,
                crossed_log_separation=float(np.sqrt(np.mean(np.log(np.array(trials[0]['endpoint'])/trials[1]['endpoint'])**2))))
    np.savez_compressed(folder/'paths.npz',**arrays)
    result['paths_sha256']=digest(folder/'paths.npz')
    write(folder/'result.json',result)
    return dict(folder=str(folder),result_sha256=digest(folder/'result.json'),
                max_solver_log_error=max(t['solver_log_error'] for t in trials),
                unresolved=sum(t['outcome']=='unresolved' for t in trials),trials=len(trials))


def run(output):
    protocol=json.loads((output/'protocol.json').read_text())
    status=json.loads((output/'status.json').read_text())
    assert status['state']=='prepared' and status['protocol_sha256']==digest(output/'protocol.json')
    for path,expected in protocol['sha256'].items():
        assert digest(path)==expected, path
    config=protocol['config']; tasks=[]; completed=[]; started=time.monotonic()
    for v,variant in enumerate(config['variants']):
        for metadata in protocol['contexts']:
            tasks.append((str(output/(metadata['key']+f'_v{v}')),metadata,variant,config))
    write(output/'status.json',dict(state='running',completed=0,total=len(tasks)))
    try:
        with ProcessPoolExecutor(config['workers'],mp_context=multiprocessing.get_context('spawn')) as pool:
            for result in pool.map(worker,tasks):
                completed.append(result)
                write(output/'status.json',dict(state='running',completed=len(completed),total=len(tasks),seconds=time.monotonic()-started))
        for path,expected in protocol['sha256'].items():
            assert digest(path)==expected, path
        write(output/'summary.json',dict(results=completed,seconds=time.monotonic()-started,protocol_sha256=digest(output/'protocol.json')))
        write(output/'status.json',dict(state='completed_pending_review',completed=len(completed),seconds=time.monotonic()-started))
    except Exception as error:
        write(output/'status.json',dict(state='stopped',completed=len(completed),error=repr(error)))
        raise


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=['prepare','run'])
    parser.add_argument('--config',type=Path)
    parser.add_argument('--root',type=Path,required=True)
    args=parser.parse_args()
    configuration=json.loads((args.config if args.action=='prepare' else args.root/'protocol.json').read_text())
    if args.action=='run':configuration=configuration['config']
    if configuration.get('kind')=='network_transport':
        from . import network_assays
        if args.action=='prepare':network_assays.prepare(args.config,args.root)
        else:network_assays.run(args.root)
    elif configuration.get('kind')=='network_continuation':
        from . import frozen_network
        if args.action=='prepare':frozen_network.prepare(args.config,args.root)
        else:frozen_network.run(args.root)
    elif configuration.get('kind')=='network_population':
        from . import population_assays
        if args.action=='prepare':population_assays.prepare(args.config,args.root)
        else:population_assays.run(args.root)
    elif configuration.get('kind')=='network_regulation':
        from . import regulatory_assays
        if args.action=='prepare':regulatory_assays.prepare(args.config,args.root)
        else:regulatory_assays.run(args.root)
    elif args.action=='prepare':
        prepare(args.config,args.root)
    else:
        run(args.root)
