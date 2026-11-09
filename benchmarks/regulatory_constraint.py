"""Saved-state audit of the current circuit's signal-independent N/G constraint.

No ODE integration, root search, parameter fit or experimental data access.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import importlib.util
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from embryo.regulatory_context import concentration_equations
from embryo.regulatory_equilibria import FrozenEquilibria
from embryo.regulatory_response import network

_spec = importlib.util.spec_from_file_location('constraint_joint_marker', REPO/'benchmarks/stage_response/joint_marker.py')
_joint = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_joint)
rho = _joint.rho


def read(path):
    return json.loads(Path(path).read_text())


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def write(path, value):
    with Path(path).open('x') as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write('\n')


def _positive(*values):
    arrays = [np.asarray(v, float) for v in values]
    if any(not np.isfinite(v).all() or np.any(v <= 0) for v in arrays):
        raise ValueError('Positive finite concentrations and coefficients required')
    return arrays


def stationary_curve(N, alpha=10., K=.9):
    N, alpha, K = _positive(N, alpha, K)
    if np.any(N >= alpha):
        raise ValueError('Stationary curve requires 0 < N < alpha')
    return K*np.exp(.25*(np.log(alpha-N)-np.log(N))-.5*np.log1p(N*N))


def log_curve_derivative(N, alpha=10.):
    N, alpha = _positive(N, alpha)
    if np.any(N >= alpha):
        raise ValueError('Stationary derivative requires 0 < N < alpha')
    return -alpha/(4*N*(alpha-N))-N/(1+N*N)


def transient_identity(N, G, S, alpha=10., K=.9, tau_g=.1):
    """D vanishes on the stationary N/G curve, not necessarily at steady state."""
    N, G, S, alpha, K, tau_g = _positive(N, G, S, alpha, K, tau_g)
    Y = S*G/K**2
    Z = G*G*(1+N*N)/K**2
    ndot = alpha/(1+Y*Y)-N
    gdot = (S/(1+N*N)-G)/tau_g
    D = N/alpha*(1+Z*Z)-1
    term_N = -ndot*(1+Y*Y)/alpha
    term_G = -N/alpha*(tau_g*gdot*G*(1+N*N)/K**2)*(Z+Y)
    magnitude = abs(term_N)+abs(term_G)
    defect = abs(D-term_N-term_G)/np.maximum(1., np.maximum(abs(D), magnitude))
    return dict(D=D, term_N=term_N, term_G=term_G,
                contribution_magnitude=magnitude, identity_defect=defect,
                N_rhs=ndot, G_rhs=gdot)


def rank_metrics(states, alpha, limits):
    """All registered numerical variants, one sample; no jitter or dropped cells."""
    states = np.asarray(states, float)
    if states.ndim != 3 or states.shape[1] != 3:
        raise ValueError('Expected variant by three species by cell')
    raw = [rho(y[0], y[1]) for y in states]
    tied = [rho(y[0], y[1], limits['rank_tie_absolute']) for y in states]
    ranges = np.ptp(states[:, :2], axis=2)/alpha
    spread = None if any(x is None for x in raw) else max(raw)-min(raw)
    shift = None if any(x is None for x in raw+tied) else max(abs(a-b) for a, b in zip(raw, tied))
    reasons = []
    if states.shape[2] < 5 or np.any(ranges <= limits['rank_range']):
        reasons.append('insufficient_cell_count_or_range')
    if spread is None or shift is None:
        reasons.append('undefined_rank')
    if spread is not None and spread > limits['rank_spread']:
        reasons.append('numerical_rank_spread')
    if shift is not None and shift > limits['rank_tie_shift']:
        reasons.append('near_tie_sensitivity')
    return dict(raw_rho=raw, tied_rho=tied, ranges_over_alpha=ranges.tolist(),
                numerical_spread=spread, tie_shift=shift, qualified=not reasons, reasons=reasons)


def inventory_pins(value, output=None):
    output = {} if output is None else output
    if isinstance(value, dict):
        if 'path' in value and 'sha256' in value:
            path, digest = value['path'], value['sha256']
            if path in output and output[path] != digest:
                raise ValueError('Contradictory inventory hashes: '+path)
            output[path] = digest
        for item in value.values():
            inventory_pins(item, output)
    elif isinstance(value, list):
        for item in value:
            inventory_pins(item, output)
    return output


def verify(pins):
    for path, expected in pins.items():
        if sha(path) != expected:
            raise ValueError('Changed pinned input: '+path)


def validate_arrays(arrays, snapshot, metadata, config):
    n = config['expected_cells']; count = config['expected_samples']
    model = network(snapshot); scale = model.scale.reshape(3, n)
    y, a, times = (arrays[k] for k in ('concentrations', 'amounts', 'times'))
    internal, iy = arrays['internal_amount_states'], arrays['internal_concentrations']
    if y.shape != (count, 3, n) or a.shape != y.shape or times.shape != (count,):
        raise ValueError('Unexpected saved observation shape')
    if times[0] != 0 or times[-1] != config['duration'] or np.any(np.diff(times) <= 0):
        raise ValueError('Invalid elapsed observation clock')
    for values in (y, a, internal[:, :3*n], iy):
        if not np.isfinite(values).all() or np.any(values <= 0):
            raise ValueError('Nonpositive/nonfinite original state; no clipping allowed')
    np.testing.assert_allclose(a, y*scale, rtol=1e-13, atol=1e-15)
    np.testing.assert_allclose(internal[:, :3*n].reshape(-1, 3, n), iy*scale, rtol=1e-13, atol=1e-15)
    # phenotype_screen retains accepted raw amounts, but serializes sampled
    # amounts by concentration*scale. Check each representation exactly along
    # its actual serialization path instead of equating a rounded roundtrip
    # with the original extensive state.
    initial_amounts = np.asarray(snapshot['amounts'], float)
    initial_concentrations = initial_amounts/scale
    np.testing.assert_array_equal(internal[0, :3*n].reshape(3, n), initial_amounts)
    np.testing.assert_array_equal(y[0], initial_concentrations)
    np.testing.assert_array_equal(a[0], initial_concentrations*scale)
    np.testing.assert_array_equal(arrays['signals'], y[:, 2])
    np.testing.assert_array_equal(arrays['internal_signals'], iy[:, 2])
    if not np.all(arrays['phase_indices'] == 0):
        raise ValueError('Native fixed-context assay expected')
    case = metadata['case']
    if case['name'] != 'native' or any(case[k] != 1 for k in ('q_factor', 'g_factor', 'n_factor')):
        raise ValueError('Native secretion/uptake/intracellular state required')
    segments = case['segments']
    if len(segments) != 1 or segments[0] != dict(duration=config['duration'], signal_scale=1., signal_offset=0.):
        raise ValueError('Unmodified native signal required')
    if metadata['mode'] != 'full' or metadata['clipping_count'] or metadata['source_ligand_projection_max_abs'] != 0:
        raise ValueError('Original full ligand dynamics without projection required')
    budget_error = 0.
    for amounts, budgets in ((a.reshape(count, -1), arrays['budgets']), (internal[:, :3*n], internal[:, 3*n:])):
        prod, bulk, uptake = budgets.T
        initial = float(np.asarray(snapshot['amounts'])[2].sum())
        residual = abs(amounts[:, 2*n:].sum(1)-initial-prod+bulk+uptake)
        denominator = np.maximum(1., np.maximum(initial, np.maximum(abs(prod), abs(bulk)+abs(uptake))))
        budget_error = max(budget_error, float(np.max(residual/denominator)))
    if budget_error >= config['limits']['budget']:
        raise ValueError('Saved ligand budget failed')
    return budget_error


def state_metrics(y, rhs, config, spectrum=None):
    c = config; p = c['parameters']; n = y.shape[1]
    identity = transient_identity(*y, **{k: p[k] for k in ('alpha', 'K', 'tau_g')})
    f = rhs(0., np.r_[y.ravel(), np.zeros(3)])[:3*n].reshape(3, n)
    absolute = float(abs(f).max())
    relative = float(np.max(abs(f)/np.maximum(y, c['limits']['relative_floor'])))
    eligible = (y[0] > 0) & (y[0] < p['alpha'])
    curve_error = None if not np.any(eligible) else float(np.max(abs(np.log(
        y[1, eligible]/stationary_curve(y[0, eligible], p['alpha'], p['K'])))))
    return dict(rho=rho(y[0], y[1]), ligand_min=float(y[2].min()), ligand_max=float(y[2].max()),
        ligand_range=float(np.ptp(y[2])), ligand_log_sd=float(np.std(np.log(y[2]))),
        absolute_rhs=absolute, relative_rhs=relative,
        species_absolute_rhs=np.max(abs(f), axis=1).tolist(),
        steady=bool(absolute < c['limits']['steady_absolute'] and relative < c['limits']['steady_relative']),
        max_abs_D=float(abs(identity['D']).max()), max_identity_defect=float(identity['identity_defect'].max()),
        max_abs_N_contribution=float(abs(identity['term_N']).max()), max_abs_G_contribution=float(abs(identity['term_G']).max()),
        stationary_curve_log_error=curve_error, stationary_curve_eligible_cells=int(eligible.sum()),
        curve_agreement_is_not_stationarity=True, spectrum=spectrum)


def run(inventory_path, config_path, output):
    inventory_path, config_path, output = map(Path, (inventory_path, config_path, output))
    if output.exists():
        raise FileExistsError(output)
    config = read(config_path); inventory = read(inventory_path)
    if sha(inventory_path) != config['inventory_sha256']:
        raise ValueError('Inventory changed since registration')
    if [s['key'] for s in inventory['sources']] != config['sources'] or inventory['independent_units'] != 3:
        raise ValueError('Fixed six-source/three-history cohort required')
    pins = inventory_pins(inventory)
    pins[str(inventory_path.resolve())] = config['inventory_sha256']
    pins[str(config_path.resolve())] = sha(config_path)
    pins.update(config.get('source_sha256', {}))
    verify(pins)
    protocol = read(inventory['protocol']['path'])
    verify(protocol['pinned_sha256'])
    output.mkdir(parents=True, exist_ok=False)
    write(output/'registration.json', dict(created_utc=datetime.now(timezone.utc).isoformat(),
        config=config, input_sha256=pins, inherited_source_pins=protocol['pinned_sha256']))
    begin = time.monotonic(); cases = []; diagnostic_arrays = {}
    for source in inventory['sources']:
        key = source['key']; snapshot = read(source['snapshot']['path'])
        original = read(source['native_result']['path'])
        if not source['native_case_passed'] or not source['native_full_all_solver_comparisons_passed'] or not original['cases']['native']['passed']:
            raise ValueError('Unqualified native source: '+key)
        if protocol['pinned_sha256'][source['snapshot']['path']] != source['snapshot']['sha256']:
            raise ValueError('Snapshot not pinned by parent')
        verify(original['input_sha256'])
        frozen = FrozenEquilibria(snapshot); rhs = concentration_equations(snapshot)[0]
        local_config = dict(config, parameters=snapshot['config']); variants = {}; paths = []; times = None
        for variant in config['variants']:
            item = source['array_variants'][variant]
            for record in (item['array'], item['companion']):
                if original['saved_sha256'][record['path']] != record['sha256']:
                    raise ValueError('Native result output pin mismatch')
            companion = read(item['companion']['path'])
            if not companion['checks']['passed'] or not item['checks']['passed']:
                raise ValueError('Original solver checks failed')
            with np.load(item['array']['path'], allow_pickle=False) as z:
                arrays = {k: z[k] for k in z.files}
            budget = validate_arrays(arrays, snapshot, companion['metadata'], config)
            if times is None:
                times = arrays['times']
            np.testing.assert_array_equal(times, arrays['times'])
            y = arrays['concentrations']; paths.append(y)
            identity = transient_identity(y[:, 0], y[:, 1], arrays['signals'], **{k: snapshot['config'][k] for k in ('alpha','K','tau_g')})
            maximum = float(identity['identity_defect'].max())
            if maximum > config['limits']['identity']:
                raise ValueError('Transient algebraic identity failed')
            diagnostic, _, _ = frozen.diagnostics(y[-1].ravel(), config['limits'])
            variants[variant] = dict(budget_error=budget, identity_defect_max=maximum,
                start=state_metrics(y[0], rhs, local_config),
                end=state_metrics(y[-1], rhs, local_config, diagnostic))
            if variant == config['primary_variant']:
                for name in ('D','term_N','term_G','contribution_magnitude','identity_defect'):
                    diagnostic_arrays[key+'__'+name] = identity[name]
        paths = np.asarray(paths)
        solver_log = max(float(abs(np.log(a)-np.log(b)).max()) for a,b in itertools.combinations(paths,2))
        if solver_log >= config['limits']['solver_log']:
            raise ValueError('Registered native solver comparison failed')
        ranks = [rank_metrics(paths[:, ti], snapshot['config']['alpha'], config['limits']) for ti in range(len(times))]
        diagnostic_arrays[key+'__times'] = times
        for name in ('raw_rho','tied_rho','ranges_over_alpha','qualified','numerical_spread','tie_shift'):
            diagnostic_arrays[key+'__'+name] = np.asarray([r[name] for r in ranks], dtype=bool if name=='qualified' else float)
        primary = config['variants'].index(config['primary_variant'])
        diagnostic_arrays[key+'__ligand_range'] = np.ptp(paths[primary,:,2],axis=1)
        cases.append(dict(key=key,history=source['history'],clock=source['clock'],source_time=source['source_time'],
            variants=variants,solver_log=solver_log,source_clock_qualification=source['source_clock_qualification'],
            rank_start=ranks[0],rank_end=ranks[-1],rank_qualified_samples=sum(r['qualified'] for r in ranks),
            nearly_inverse_qualified_samples=sum(r['qualified'] and r['raw_rho'][primary]<=config['limits']['nearly_inverse_rho'] for r in ranks),
            rank_unqualified_samples=[dict(index=i,reasons=r['reasons']) for i,r in enumerate(ranks) if not r['qualified']]))
    verify(pins); verify(protocol['pinned_sha256'])
    np.savez_compressed(output/'diagnostics.npz', **diagnostic_arrays)
    result = dict(status='complete',diagnostic_checks_passed=True,cases=cases,
        independent_histories=config['independent_histories'],independent_units=3,
        new_histories=0,new_integrations=0,new_roots=0,experimental_data_opened=False,
        parent_review_complete=inventory['overall_review_complete'],parent_review_passed=inventory['overall_review_passed'],
        source_clock_qualified_histories=[h for h in config['independent_histories'] if all(s['source_clock_qualification']['robust'] for s in inventory['sources'] if s['history']==h)],
        stationary_constraint='G=K*(alpha/N-1)**0.25/sqrt(1+N**2); strictly decreasing independently of spatial signal',
        claim_boundary='Circuit structure and saved-data diagnostic; not biological validation or a qualified three-history developmental outcome',
        seconds=time.monotonic()-begin,diagnostics_sha256=sha(output/'diagnostics.npz'),
        registration_sha256=sha(output/'registration.json'))
    write(output/'summary.json',result)
    return result


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inventory',required=True,type=Path)
    parser.add_argument('--config',required=True,type=Path)
    parser.add_argument('--output',required=True,type=Path)
    args=parser.parse_args();result=run(args.inventory,args.config,args.output)
    print(json.dumps({k:v for k,v in result.items() if k!='cases'},indent=2))
