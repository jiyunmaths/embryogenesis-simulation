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
import re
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


def make_local_model(config, arm, start):
    """Construct one declared local model; no assay can change its parameters."""
    from .tristable import TristableCircuit
    if config['model'] == 'demot2016':
        return TristableCircuit(config['parameters'], config['signal'], config['arms'][arm])
    if config['model'] == 'demot2016_endogenous':
        from .tristable import EndogenousPairCircuit
        restart = config['kind'] == 'local_circuit_restart'
        gamma = (config['conditions'][start]['gamma'] if restart else
                 config['condition_parameters'][start]['gamma'])
        initial_ligand = (config['initial_ligand'] if restart else
                          config['starts'][start][-1])
        return EndogenousPairCircuit(config['parameters'], config['ligand_parameters'],
            gamma, config['arms'][arm], initial_ligand=initial_ligand)
    raise ValueError('Unsupported local circuit')


def prepare_local_circuit(config_path, output):
    """Pin a bounded local-circuit comparison before any integrations."""
    from .tristable import TristableCircuit
    output = Path(output)
    if output.exists():
        raise FileExistsError(output)
    config = json.loads(Path(config_path).read_text())
    if config['kind'] != 'local_circuit' or config['model'] not in ('demot2016', 'demot2016_endogenous'):
        raise ValueError('Unsupported local circuit')
    pair = config['model'] == 'demot2016_endogenous'
    model = make_local_model(config, next(iter(config['arms'])), next(iter(config['starts'])))
    source = Path(config['source_ode'])
    for name in ('ode', 'paper'):
        if digest(config['source_' + name]) != config['source_' + name + '_sha256']:
            raise ValueError('Changed published source: ' + name)
    entries = {'param': {}, 'ini': {}}
    for kind, text in re.findall(r'^\s*(param|par|ini)\s+([^\r\n]+)', source.read_text(), re.M):
        kind = 'param' if kind == 'par' else kind
        for assignment in text.split(','):
            key, value = assignment.strip().split('=')
            entries[kind][key.strip()] = float(value)
    params = entries['param']
    if pair:
        gamma = params.pop('gamma')
        ligand = {name: params.pop(name) for name in ('vsf', 'Kaf', 'z', 'kdf')}
        ligand['basal'] = params.pop('vsf0')
        # In this source kdf is extracellular loss, while kdfr is receptor loss.
        # Remove kdf before TristableCircuit's single-cell legacy alias handling.
        if (TristableCircuit(params, 1.).parameters != model.parameters or
                ligand != config['ligand_parameters']):
            raise ValueError('Configuration differs from author ODE coefficients')
        state_order = ['G1', 'N1', 'FGFR2_1', 'ERK1', 'G2', 'N2', 'FGFR2_2', 'ERK2', 'F']
        author_start = [entries['ini'][key] for key in
                        ('G1', 'N1', 'FR1', 'ERK1', 'G2', 'N2', 'FR2', 'ERK2')]
        author_start.append((entries['ini']['Fp1']+entries['ini']['Fp2'])/2)
        if set(config['condition_parameters']) != set(config['starts']):
            raise ValueError('Every paired start needs declared condition parameters')
        expected_gamma = dict(author_zero_genes=0., receptor_plus=0., receptor_minus=0.,
                              gamma_plus=gamma, gamma_minus=-gamma)
        if (set(config['starts']) != set(expected_gamma) or any(
                config['condition_parameters'][key] != dict(gamma=value)
                for key,value in expected_gamma.items())):
            raise ValueError('Changed declared sensing-bias controls')
        expected_starts = {key: list(author_start) for key in expected_gamma}
        epsilon = config['perturbation_epsilon']
        if not np.isfinite(epsilon) or epsilon <= 0:
            raise ValueError('A positive receptor perturbation is required')
        expected_starts['receptor_plus'][2] *= 1+epsilon
        expected_starts['receptor_plus'][6] = 2*author_start[2]-expected_starts['receptor_plus'][2]
        plus = expected_starts['receptor_plus']
        expected_starts['receptor_minus'] = plus[4:8]+plus[:4]+plus[8:]
        if config['starts'] != expected_starts or config['initial_ligand'] != author_start[-1]:
            raise ValueError('Author initial condition or matched perturbation changed')
        if not 0 < config['late_window'] <= config['duration']:
            raise ValueError('Late observation window must lie inside the fixed duration')
        validation = dict(parameters=True, ligand=True, author_initial=True,
                          sensing_bias_controls=True, mean_ligand_reduction=True)
    else:
        signal = params.pop('Fp')
        if TristableCircuit(params, signal).parameters != model.parameters or signal != model.signal:
            raise ValueError('Configuration differs from author ODE coefficients')
        state_order = ['G', 'N', 'FGFR2', 'ERK']
        author_start = [entries['ini'][key] for key in ('G', 'N', 'FR', 'ERK')]
        validation = dict(parameters=True, signal=True, author_initial=True)
    if (config['state_order'] != state_order or
            config['starts']['author_zero_genes'] != author_start):
        raise ValueError('Author initial condition or state order changed')
    for start, y in config['starts'].items():
        model = make_local_model(config, next(iter(config['arms'])), start)
        y = np.asarray(y)
        if y.shape != model.upper_bounds.shape or not np.isfinite(y).all() or np.any(y < 0) or np.any(y > model.upper_bounds):
            raise ValueError('Initial condition outside physical box')
    expected = len(config['arms']) * len(config['starts']) * len(config['variants'])
    if expected != config['budget']['integrations'] or expected != config['budget']['root_calls']:
        raise ValueError('Configuration exceeds declared calculation budget')
    if config['primary_variant'] not in config['variants']:
        raise ValueError('Missing primary numerical variant')
    sources = [Path(config_path), source, Path(config['source_paper'])]
    sources.extend(Path(path) for path in config['sources'])
    pins = {str(path.resolve()): digest(path) for path in sources}
    output.mkdir(parents=True)
    write(output/'protocol.json', dict(config=config, sha256=pins,
          independent_histories=0, experimental_datasets=0,
          source_validation=validation))
    write(output/'status.json', dict(state='prepared', total=expected,
          protocol_sha256=digest(output/'protocol.json')))


def prepare_local_restart(config_path, output):
    """Pin a matched continuation from each solver's unpolished parent endpoint.

    Historical source-code paths need not match the current implementation. The
    accepted parent's protocol, outcomes and independent review are immutable
    consumed inputs; its old live-code paths are not consumed by this assay.
    """
    output = Path(output)
    if output.exists():
        raise FileExistsError(output)
    config = json.loads(Path(config_path).read_text())
    if (config['kind'] != 'local_circuit_restart' or
            config['model'] != 'demot2016_endogenous'):
        raise ValueError('Unsupported local restart')
    parent = Path(config['parent'])
    required = {'protocol.json', 'summary.json', 'paths.npz', 'status.json',
                'independent_review.json'}
    if set(config['parent_sha256']) != required:
        raise ValueError('Every consumed parent artifact must be pinned')
    pins = {}
    for name, expected in config['parent_sha256'].items():
        path = parent/name
        if digest(path) != expected:
            raise ValueError('Changed parent artifact: '+name)
        pins[str(path.resolve())] = expected
    old = json.loads((parent/'protocol.json').read_text())
    summary = json.loads((parent/'summary.json').read_text())
    status = json.loads((parent/'status.json').read_text())
    review = json.loads((parent/'independent_review.json').read_text())
    hashes = config['parent_sha256']
    if (status['state'] != 'completed' or not status['independent_review_passed'] or
            not summary['numerical_checks_passed'] or not review['passed'] or
            not review['numerical_checks_passed_independent'] or review['failures']):
        raise ValueError('Parent needs completed numerical and independent acceptance')
    for artifact, metadata in (('protocol.json', [status, summary, review]),
                               ('summary.json', [status, review]),
                               ('paths.npz', [summary, review]),
                               ('independent_review.json', [status])):
        field = artifact.removesuffix('.json').removesuffix('.npz')+'_sha256'
        if any(item[field] != hashes[artifact] for item in metadata):
            raise ValueError('Inconsistent parent acceptance hashes: '+artifact)
    original = old['config']
    intervention = config.get('restart_intervention', 'sensing_bias')
    if intervention not in ('sensing_bias', 'autoactivation'):
        raise ValueError('Unsupported restart intervention')
    immutable = ('model', 'parameters', 'ligand_parameters', 'initial_ligand',
                 'state_order', 'arms', 'variants', 'primary_variant',
                 'source_ode_sha256', 'source_paper_sha256')
    if any(config[key] != original[key] for key in immutable):
        raise ValueError('Restart changes the accepted model or numerical variants')
    expected_conditions = {}
    if intervention == 'autoactivation':
        if (config.get('parent_arm') != 'published' or
                config['arms'] != dict(published=True, without_autoactivation=False) or
                original['kind'] != 'local_circuit_restart' or
                original['arms'].get(config['parent_arm']) is not True):
            raise ValueError('Autoactivation removal needs the accepted self-activated source arm')
        for orientation in ('plus', 'minus'):
            parent_start = orientation+'_withdraw'
            if original['conditions'].get(parent_start, {}).get('gamma') != 0.:
                raise ValueError('Autoactivation removal needs an unbiased parent continuation')
            expected_conditions[orientation] = dict(parent_start=parent_start, gamma=0.,
                                                   intervention='continue')
        expected_mirrors = [['plus', 'minus']]
    else:
        if 'parent_arm' in config:
            raise ValueError('Sensing-bias continuations must preserve each original arm')
        for orientation in ('plus', 'minus'):
            parent_start = 'gamma_'+orientation
            gamma = original['condition_parameters'][parent_start]['gamma']
            for change in ('maintain', 'withdraw'):
                expected_conditions[orientation+'_'+change] = dict(
                    parent_start=parent_start, gamma=gamma if change == 'maintain' else 0.,
                    intervention=change)
        expected_mirrors = [['plus_maintain', 'minus_maintain'],
                            ['plus_withdraw', 'minus_withdraw']]
    if config['conditions'] != expected_conditions:
        raise ValueError('Restart conditions differ from the declared matched intervention')
    if config['mirror_pairs'] != expected_mirrors:
        raise ValueError('Restart needs the declared cell-exchange mirror controls')
    if 'starts' in config or 'condition_parameters' in config:
        raise ValueError('Restart starts must come only from raw parent outcomes')
    if not 0 < config['late_window'] <= config['duration']:
        raise ValueError('Late observation window must lie inside the fixed duration')
    expected = len(config['arms'])*len(config['conditions'])*len(config['variants'])
    if any(config['budget'][key] != expected for key in ('integrations', 'root_calls')):
        raise ValueError('Configuration exceeds declared calculation budget')
    if (config['budget']['new_histories'] != 0 or config['budget']['parameter_fits'] != 0 or
            config['budget']['experimental_datasets'] != 0):
        raise ValueError('A restart is a numerical comparison, not a new cohort or fit')
    records = {record['key']: record for record in summary['cases']}
    if len(records) != len(summary['cases']):
        raise ValueError('Duplicate parent outcome keys')
    initial = {}
    with np.load(parent/'paths.npz', allow_pickle=False) as saved:
        if not np.array_equal(saved['times'], np.linspace(0., original['duration'], original['samples'])):
            raise ValueError('Parent sampling clock differs from accepted configuration')
        for arm in config['arms']:
            for condition, settings in config['conditions'].items():
                model = make_local_model(config, arm, condition)
                parent_arm = config['parent_arm'] if intervention == 'autoactivation' else arm
                for variant in config['variants']:
                    key = '__'.join((arm, condition, variant))
                    parent_key = '__'.join((parent_arm, settings['parent_start'], variant))
                    record = records[parent_key]
                    physical = saved[parent_key+'__sampled_states'][-1]
                    budgets = saved[parent_key+'__sampled_budgets'][-1]
                    internal_physical = saved[parent_key+'__internal_states'][-1]
                    internal_budgets = saved[parent_key+'__internal_budgets'][-1]
                    if (record['arm'] != parent_arm or record['start'] != settings['parent_start'] or
                            record['variant'] != variant or
                            not np.array_equal(physical, record['endpoint']['state']) or
                            np.max(abs(physical-internal_physical)/model.upper_bounds) > 1e-12 or
                            np.max(abs(budgets-internal_budgets)/np.maximum(1., abs(budgets))) > 1e-12):
                        raise ValueError('Parent endpoint/variant continuity is inconsistent')
                    augmented = np.r_[physical, budgets]
                    if (augmented.shape != (11,) or not np.isfinite(augmented).all() or
                            np.any(physical < 0) or np.any(physical > model.upper_bounds) or
                            np.any(budgets < 0) or
                            float(model.budget_error(physical[-1], *budgets)) > config['limits']['budget']):
                        raise ValueError('Parent initial state fails physical or cumulative budget checks')
                    parent_model = make_local_model(original, parent_arm, settings['parent_start'])
                    if intervention == 'autoactivation':
                        contrast = (physical[:2]-physical[4:6])/model.upper_bounds[:2]
                        threshold = config['limits']['persistent_contrast']
                        late = _pair_descriptors(parent_model,
                            saved[parent_key+'__sampled_states'], saved['times'], original)
                        if not (contrast.prod() < 0 and np.all(abs(contrast) > threshold) and
                                late['late_opposing_gene_contrast']):
                            raise ValueError('Autoactivation removal needs established opposing parent contrasts')
                    before = parent_model.augmented_rhs(augmented)
                    after = model.augmented_rhs(augmented)
                    replay = float(np.max(abs(before[:9]-record['endpoint']['rhs'])))
                    unchanged = np.ones(11, dtype=bool)
                    if intervention == 'autoactivation' and not config['arms'][arm]:
                        unchanged[[0, 1, 4, 5]] = False
                    elif settings['intervention'] == 'withdraw':
                        unchanged[[3, 7]] = False
                    nontarget = float(np.max(abs((after-before)[unchanged])))
                    if max(replay, nontarget) > 1e-12:
                        raise ValueError('Restart changes more than the declared intervention')
                    initial[key] = dict(parent_key=parent_key, physical=physical.tolist(),
                        budgets=budgets.tolist(), parent_replay_error=replay,
                        intervention_nontarget_derivative_error=nontarget,
                        intervention_derivative_change=(after-before).tolist(),
                        derivative_continuity_passed=True)
    sources = [Path(config_path), Path(config['source_ode']), Path(config['source_paper'])]
    sources.extend(Path(path) for path in config['sources'])
    for name in ('ode', 'paper'):
        if digest(config['source_'+name]) != config['source_'+name+'_sha256']:
            raise ValueError('Changed published source: '+name)
    pins.update({str(path.resolve()): digest(path) for path in sources})
    output.mkdir(parents=True)
    write(output/'protocol.json', dict(config=config, sha256=pins,
        restart_initials=initial, independent_histories=0, experimental_datasets=0,
        source_validation=dict(parent_numerical_acceptance=True, parent_independent_review=True,
            exact_model_and_variants=True, raw_variant_endpoints=True, cumulative_budgets=True)))
    write(output/'status.json', dict(state='prepared', total=expected,
                                    protocol_sha256=digest(output/'protocol.json')))


def _local_diagnostics(model, state, config, is_root=False):
    """Rates, spectra and physical bounds; endpoint and root gates stay distinct."""
    y = np.asarray(state); limits = config['limits']; f = model.rhs(y)
    jac = model.jacobian(y); eig = np.linalg.eigvals(jac)
    absolute = float(np.max(abs(f)))
    relative = float(np.max(abs(f)/np.maximum(abs(y), limits['relative_floor'])))
    violation = float(max(0., np.max(-y/model.upper_bounds), np.max(y/model.upper_bounds-1)))
    prefix = 'root' if is_root else 'endpoint'
    result = dict(state=y.tolist(), rhs=f.tolist(), absolute_rhs=absolute, relative_rhs=relative,
        stationary=absolute <= limits[prefix+'_absolute_rhs'] and relative <= limits[prefix+'_relative_rhs'],
        physical=violation <= limits['physical_box'] and (not is_root or bool(np.all(y > 0))),
        box_violation=violation, growth=float(eig.real.max()),
        eigenvalues_real=eig.real.tolist(), eigenvalues_imag=eig.imag.tolist())
    if is_root:
        numeric = np.column_stack([model.rhs(y.astype(complex)+1e-25j*e).imag/1e-25 for e in np.eye(len(y))])
        result.update(jacobian=jac.tolist(), jacobian_error=float(np.max(abs(jac-numeric))))
    if hasattr(model, 'uniform_spectrum'):
        result['uniform_modes'] = model.uniform_spectrum(y, tolerance=limits['symmetry'])
        modes = result['uniform_modes']
        modes['stationarity_required_separately'] = True
        if modes['eligible']:
            for name in ('symmetric', 'antisymmetric'):
                values = np.asarray(modes[name+'_eigenvalues'])[:, 0]
                modes[name+'_growth'] = float(values.max())
                modes[name+'_unstable_modes'] = int(np.count_nonzero(values > limits['stability_margin']))
    return result


def _pair_descriptors(model, states, times, config):
    """Continuous cell contrasts; numerical preparations are never fate labels."""
    y = np.atleast_2d(states)
    difference = (y[:, :4]-y[:, 4:8])/model.upper_bounds[:4]
    gene = np.max(abs(difference[:, :2]), axis=1)
    full = np.max(abs(difference), axis=1)
    initial = float(full[0])
    late = np.asarray(times) >= config['duration']-config['late_window']
    threshold = config['limits']['persistent_contrast']
    opposite = difference[:, 0]*difference[:, 1] < 0
    return dict(final_signed_G=float(difference[-1, 0]),
        final_signed_N=float(difference[-1, 1]),
        maximum_gene_contrast=float(gene.max()), final_gene_contrast=float(gene[-1]),
        maximum_full_contrast=float(full.max()), initial_full_contrast=initial,
        maximum_full_gain=float(full.max()/initial) if initial > 0 else None,
        maximum_gene_gain=float(gene.max()/initial) if initial > 0 else None,
        gain_denominator='initial maximum box-normalized four-coordinate cell contrast',
        late_minimum_G_contrast=float(abs(difference[late, 0]).min()),
        late_minimum_N_contrast=float(abs(difference[late, 1]).min()),
        late_opposing_gene_contrast=bool(np.all(opposite[late]) and
            np.all(abs(difference[late, :2]) > threshold)))


def _restart_descriptors(model, states, times, config):
    """Retention is eligible only when both genes start with opposing contrasts."""
    y = np.atleast_2d(states)
    difference = (y[:, :2]-y[:, 4:6])/model.upper_bounds[:2]
    initial = difference[0]
    threshold = config['limits']['persistent_contrast']
    late = np.asarray(times) >= config['duration']-config['late_window']
    eligible = bool(initial[0]*initial[1] < 0 and np.all(abs(initial) > threshold))
    descriptors = _pair_descriptors(model, y, times, config)
    same_orientation = bool(np.all(difference[late]*initial > 0))
    descriptors.update(starting_split_eligible=eligible,
        initial_signed_G=float(initial[0]), initial_signed_N=float(initial[1]),
        late_same_orientation_as_initial=same_orientation,
        late_retained_split=eligible and descriptors['late_opposing_gene_contrast'] and same_orientation)
    for index, name in enumerate(('G', 'N')):
        denominator = abs(initial[index])
        descriptors['final_'+name+'_retention_ratio'] = (
            float(abs(difference[-1, index])/denominator) if denominator > threshold else None)
        descriptors['late_minimum_'+name+'_retention_ratio'] = (
            float(abs(difference[late, index]).min()/denominator) if denominator > threshold else None)
    return descriptors


def _restart_arm_summaries(config, records, groups, arrays):
    """Summarize matched restarts without treating mirrors as independent units."""
    result = {}; limits = config['limits']
    permutation = [4, 5, 6, 7, 0, 1, 2, 3, 8]
    for arm in config['arms']:
        mirrors = []; primary = []
        for plus, minus in config['mirror_pairs']:
            physical_error = 0.; budget_error = 0.
            model = make_local_model(config, arm, plus)
            for variant in config['variants']:
                left = '__'.join((arm, plus, variant))
                right = '__'.join((arm, minus, variant))
                a = arrays[left+'__sampled_states']
                b = arrays[right+'__sampled_states'][:, permutation]
                physical_error = max(physical_error, float(np.max(abs(a-b)/model.upper_bounds)))
                a = arrays[left+'__sampled_budgets']; b = arrays[right+'__sampled_budgets']
                budget_error = max(budget_error, float(np.max(abs(a-b)/np.maximum(1., np.maximum(abs(a), abs(b))))))
            mirrors.append(dict(pair=[plus, minus], normalized_error=physical_error,
                budget_normalized_error=budget_error,
                passed=max(physical_error, budget_error) <= limits['mirror']))
        for record in records:
            if record['arm'] != arm or record['variant'] != config['primary_variant']:
                continue
            initial = np.asarray(record['initial'])
            model = make_local_model(config, arm, record['start'])
            root_difference = (np.asarray(record['root']['state'])[:2]-
                np.asarray(record['root']['state'])[4:6])/model.upper_bounds[:2]
            initial_difference = (initial[:2]-initial[4:6])/model.upper_bounds[:2]
            root_split = bool(root_difference.prod() < 0 and np.all(abs(root_difference) > limits['persistent_contrast']))
            root_orientation = bool(np.all(root_difference*initial_difference > 0))
            eligible = record['contrast']['starting_split_eligible']
            primary.append(dict(start=record['start'], **config['conditions'][record['start']],
                parent_key=record['restart_source']['parent_key'], trajectory=record['contrast'],
                endpoint_stationary=record['endpoint']['stationary'],
                root_verified=record['root']['verified'], root_accepted=record['root']['accepted'],
                root_signed_G=float(root_difference[0]), root_signed_N=float(root_difference[1]),
                root_opposing_gene_contrast=root_split,
                root_same_orientation_as_initial=root_orientation,
                root_retained_split=eligible and record['root']['accepted'] and root_split and root_orientation,
                root_uniform_modes=record['root']['uniform_modes']))
        result[arm] = dict(qualified=all(g['qualified'] for g in groups if g['arm'] == arm) and
            all(row['passed'] for row in mirrors), mirror_controls=mirrors, cases=primary)
    return result


def _pair_arm_summaries(config, records, groups, arrays):
    """Symmetry and cell-exchange checks on all numerical variants."""
    result = {}; limits = config['limits']; permutation = [4, 5, 6, 7, 0, 1, 2, 3, 8]
    for arm in config['arms']:
        model = make_local_model(config, arm, 'author_zero_genes')
        symmetric_error = 0.; mirrors = []
        for variant in config['variants']:
            key = '__'.join((arm, 'author_zero_genes', variant))
            y = arrays[key+'__sampled_states']
            symmetric_error = max(symmetric_error,
                float(np.max(abs(y[:, :4]-y[:, 4:8])/model.upper_bounds[:4])))
        for plus, minus in [('receptor_plus', 'receptor_minus'), ('gamma_plus', 'gamma_minus')]:
            error = 0.
            for variant in config['variants']:
                a = arrays['__'.join((arm, plus, variant))+'__sampled_states']
                b = arrays['__'.join((arm, minus, variant))+'__sampled_states'][:, permutation]
                error = max(error, float(np.max(abs(a-b)/model.upper_bounds)))
            mirrors.append(dict(pair=[plus, minus], normalized_error=error,
                                passed=error <= limits['mirror']))
        primary = [r for r in records if r['arm'] == arm and r['variant'] == config['primary_variant']]
        scientific_cases = []
        for record in primary:
            key = record['key']; model = make_local_model(config, arm, record['start'])
            path = arrays[key+'__sampled_states']
            scientific_cases.append(dict(start=record['start'], gamma=model.gamma,
                trajectory=_pair_descriptors(model, path, arrays['times'], config),
                endpoint_stationary=record['endpoint']['stationary'],
                root_verified=record['root']['verified'], root_accepted=record['root']['accepted'],
                root_signed_G=float((record['root']['state'][0]-record['root']['state'][4])/model.upper_bounds[0]),
                root_signed_N=float((record['root']['state'][1]-record['root']['state'][5])/model.upper_bounds[1]),
                root_uniform_modes=record['root']['uniform_modes']))
        symmetry_passed = symmetric_error <= limits['symmetry']
        result[arm] = dict(qualified=all(g['qualified'] for g in groups if g['arm'] == arm) and
            symmetry_passed and all(row['passed'] for row in mirrors),
            symmetric_control_error=symmetric_error, symmetric_control_passed=symmetry_passed,
            mirror_controls=mirrors, cases=scientific_cases)
    return result


def run_local_circuit(output):
    """Bounded local-circuit comparison using the pinned configuration only."""
    output = Path(output); protocol = json.loads((output/'protocol.json').read_text())
    status = json.loads((output/'status.json').read_text())
    protocol_sha256 = digest(output/'protocol.json')
    if status['state'] != 'prepared' or status['protocol_sha256'] != protocol_sha256:
        raise ValueError('Only an unchanged prepared study can run')
    if (output/'paths.npz').exists() or (output/'summary.json').exists():
        raise FileExistsError('Saved study outcomes already exist')
    def verify():
        if digest(output/'protocol.json') != protocol_sha256:
            raise ValueError('Changed prepared protocol')
        for path, expected in protocol['sha256'].items():
            if digest(path) != expected:
                raise ValueError('Changed pinned input: ' + path)
    verify()
    config = protocol['config']; limits = config['limits']; started = time.monotonic()
    restart = config['kind'] == 'local_circuit_restart'
    starts = config['conditions'] if restart else config['starts']
    times = np.linspace(0., config['duration'], config['samples'])
    arrays = {'times': times}; records = []; groups = []
    write(output/'status.json', dict(state='running', completed=0,
          total=config['budget']['integrations'], protocol_sha256=digest(output/'protocol.json')))
    try:
        for arm, autoactivation in config['arms'].items():
            for start in starts:
                model = make_local_model(config, arm, start)
                nphysical = len(model.upper_bounds)
                augmented = hasattr(model, 'budget_initial')
                integration_rhs = model.augmented_rhs if augmented else model.rhs
                integration_jacobian = model.augmented_jacobian if augmented else model.jacobian
                group = []; paths = []
                for variant, settings in config['variants'].items():
                    key = '__'.join((arm, start, variant))
                    if restart:
                        source = protocol['restart_initials'][key]
                        initial = source['physical']
                        integration_initial = np.r_[initial, source['budgets']]
                    else:
                        initial = config['starts'][start]
                        integration_initial = np.r_[initial, model.budget_initial] if augmented else initial
                    sol = solve_ivp(lambda t,y: integration_rhs(y), (0., config['duration']), integration_initial,
                        jac=lambda t,y: integration_jacobian(y), dense_output=True,
                        max_step=config['max_step'], **settings)
                    if not sol.success:
                        raise RuntimeError('ODE solver failed for '+key+': '+sol.message)
                    sampled_all = sol.sol(times).T; internal_all = sol.y.T
                    if not np.isfinite(sampled_all).all() or not np.isfinite(internal_all).all():
                        raise RuntimeError('Nonfinite ODE states: '+key)
                    y = sampled_all[:, :nphysical]; internal = internal_all[:, :nphysical]
                    violation = float(max(0., np.max(-y/model.upper_bounds), np.max(y/model.upper_bounds-1),
                                          np.max(-internal/model.upper_bounds), np.max(internal/model.upper_bounds-1)))
                    end = _local_diagnostics(model, y[-1], config)
                    solved = root(model.rhs, y[-1], jac=model.jacobian, tol=config['root_tolerance'],
                                  options={'maxfev': config['root_max_evaluations']})
                    polished = _local_diagnostics(model, solved.x, config, is_root=True)
                    movement = float(np.max(abs(solved.x-y[-1])/model.upper_bounds))
                    polished.update(optimizer_success=bool(solved.success), message=str(solved.message),
                        nfev=int(solved.nfev), scaled_movement=movement)
                    polished['verified'] = (polished['physical'] and polished['stationary'] and
                        polished['jacobian_error'] <= limits['jacobian'] and movement <= limits['root_scaled_movement'])
                    if 'uniform_modes' in polished:
                        modes = polished['uniform_modes']
                        polished['mode_decomposition_passed'] = (not modes['eligible'] or
                            modes['block_error'] <= limits['uniform_mode'])
                        polished['verified'] = polished['verified'] and polished['mode_decomposition_passed']
                    polished['accepted'] = polished['verified'] and polished['growth'] < -limits['stability_margin']
                    record = dict(key=key, arm=arm, start=start, variant=variant, initial=initial,
                        solver=dict(success=bool(sol.success), message=sol.message,
                                    nfev=int(sol.nfev), njev=int(sol.njev), nlu=int(sol.nlu)),
                        trajectory_physical=violation <= limits['physical_box'], box_violation=violation,
                        endpoint=end, root=polished)
                    if restart:
                        record.update(initial_budgets=source['budgets'], restart_source=source)
                    if augmented:
                        sampled_budgets, internal_budgets = sampled_all[:, nphysical:], internal_all[:, nphysical:]
                        budget_error = float(max(np.max(model.budget_error(y[:, -1], *sampled_budgets.T)),
                            np.max(model.budget_error(internal[:, -1], *internal_budgets.T))))
                        descriptor = _restart_descriptors if restart else _pair_descriptors
                        record.update(budget_error=budget_error, budget_passed=budget_error <= limits['budget'],
                                      contrast=descriptor(model, y, times, config))
                        arrays[key+'__sampled_budgets'] = sampled_budgets
                        arrays[key+'__internal_budgets'] = internal_budgets
                    records.append(record); group.append(record); paths.append(y)
                    arrays[key+'__sampled_states'] = y
                    arrays[key+'__internal_times'] = sol.t
                    arrays[key+'__internal_states'] = internal
                    write(output/'status.json', dict(state='running', completed=len(records),
                        total=config['budget']['integrations'], seconds=time.monotonic()-started,
                        protocol_sha256=protocol_sha256))
                absolute, positive_log, eligible, root_pair = 0., 0., 0, 0.
                for i in range(len(group)):
                    for j in range(i):
                        a, b = paths[i], paths[j]
                        absolute = max(absolute, float(np.max(abs(a-b)/model.upper_bounds)))
                        mask = (a > limits['log_eligibility']*model.upper_bounds) & (b > limits['log_eligibility']*model.upper_bounds)
                        eligible += int(mask.sum())
                        if np.any(mask):
                            positive_log = max(positive_log, float(np.max(abs(np.log(a[mask]/b[mask])))))
                        root_pair = max(root_pair, float(np.max(abs(np.array(group[i]['root']['state'])-
                                                                  group[j]['root']['state'])/model.upper_bounds)))
                agreement = (absolute <= limits['solver_normalized_absolute'] and eligible > 0 and
                             positive_log <= limits['solver_positive_log'] and root_pair <= limits['root_pair'])
                groups.append(dict(arm=arm, start=start, normalized_absolute=absolute,
                    positive_log=positive_log, eligible_log_values=eligible, root_pair=root_pair,
                    solver_agreement=agreement, qualified=agreement and all(
                        r['trajectory_physical'] and r.get('budget_passed', True) and r['root']['verified'] for r in group)))
        if restart:
            arms = _restart_arm_summaries(config, records, groups, arrays)
        elif config['model'] == 'demot2016_endogenous':
            arms = _pair_arm_summaries(config, records, groups, arrays)
        else:
            arms = {}
            for arm in config['arms']:
                primary = [r for r in records if r['arm'] == arm and r['variant'] == config['primary_variant']]
                accepted = [r for r in primary if r['root']['accepted']]
                points = np.array([r['root']['state'] for r in accepted]); representatives = []; ambiguous = False
                pair_distances = [float(np.max(abs(point-other)/model.upper_bounds))
                                  for i,point in enumerate(points) for other in points[:i]]
                ambiguous = any(limits['duplicate_root'] < distance < limits['distinct_root']
                                for distance in pair_distances)
                for point in points:
                    distances = [float(np.max(abs(point-other)/model.upper_bounds)) for other in representatives]
                    if not distances or min(distances) >= limits['distinct_root']:
                        representatives.append(point)
                    elif min(distances) > limits['duplicate_root']:
                        ambiguous = True
                qualified = all(g['qualified'] for g in groups if g['arm'] == arm) and not ambiguous
                intermediate = []; ordering = []
                if qualified and len(representatives) == 3:
                    for i, point in enumerate(representatives):
                        others = np.delete(np.array(representatives), i, axis=0)
                        if np.all(point[:2] > others[:, :2].min(axis=0)+limits['intermediate_margin']*model.upper_bounds[:2]) and np.all(
                                point[:2] < others[:, :2].max(axis=0)-limits['intermediate_margin']*model.upper_bounds[:2]):
                            intermediate.append(i)
                for i, point in enumerate(representatives):
                    for j in range(i):
                        difference = (point-representatives[j])/model.upper_bounds
                        ordering.append(dict(pair=[j, i], G_difference=float(difference[0]),
                            N_difference=float(difference[1]), concordant=bool(difference[0]*difference[1] > 0)))
                arms[arm] = dict(qualified=qualified, accepted_starts=[r['start'] for r in accepted],
                    distinct_stable_roots=len(representatives) if qualified else None,
                    representative_states=[point.tolist() for point in representatives], ambiguous_clustering=ambiguous,
                    pairwise_root_distances=pair_distances,
                    intermediate_representatives=intermediate,
                    supports_three_stable_with_intermediate=qualified and len(representatives) == 3 and len(intermediate) == 1,
                    coordinate_pair_ordering=ordering,
                    G_sorted_N_strictly_decreasing=bool(len(representatives)>1 and np.all(np.diff(
                        np.array(sorted(representatives, key=lambda point: point[0]))[:,1]) < 0)))
        verify()
        np.savez_compressed(output/'paths.npz', **arrays)
        summary = dict(cases=records, groups=groups, arms=arms,
            numerical_checks_passed=all(g['qualified'] for g in groups) and
                (config['model'] != 'demot2016_endogenous' or all(a['qualified'] for a in arms.values())),
            independent_histories=0, experimental_datasets=0, parameter_fits=0,
            integrations=len(records), root_calls=len(records), seconds=time.monotonic()-started,
            protocol_sha256=digest(output/'protocol.json'), paths_sha256=digest(output/'paths.npz'))
        write(output/'summary.json', summary)
        write(output/'status.json', dict(state='completed_pending_review', completed=len(records),
            protocol_sha256=digest(output/'protocol.json'), summary_sha256=digest(output/'summary.json'),
            seconds=summary['seconds']))
    except Exception as error:
        write(output/'status.json', dict(state='stopped', completed=len(records), error=repr(error),
            protocol_sha256=digest(output/'protocol.json')))
        raise


def run_local_restart(output):
    """Execute exactly one prepared continuation; never substitute polished roots."""
    protocol = json.loads((Path(output)/'protocol.json').read_text())
    if protocol['config']['kind'] != 'local_circuit_restart':
        raise ValueError('Expected a local circuit restart')
    return run_local_circuit(output)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=['prepare','run'])
    parser.add_argument('--config',type=Path)
    parser.add_argument('--root',type=Path,required=True)
    args=parser.parse_args()
    configuration=json.loads((args.config if args.action=='prepare' else args.root/'protocol.json').read_text())
    if args.action=='run':configuration=configuration['config']
    if configuration.get('kind')=='local_circuit_restart':
        if args.action=='prepare':prepare_local_restart(args.config,args.root)
        else:run_local_restart(args.root)
    elif configuration.get('kind')=='local_circuit':
        if args.action=='prepare':prepare_local_circuit(args.config,args.root)
        else:run_local_circuit(args.root)
    elif configuration.get('kind')=='network_transport':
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
