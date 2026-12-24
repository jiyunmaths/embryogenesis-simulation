"""Registered saved-state rim force-balance test for the free four-cell panel.

python -m benchmarks.rim_force_balance --protocol docs/rim_force_balance_protocol.json --output <dir>

Reads the six completed full-clock paths; adds no physical step, map or root.
"""
from __future__ import annotations
import argparse, hashlib, json, math, shutil, time
from pathlib import Path
import numpy as np
from embryo import rim_force_balance as R
from embryo.vertex_complex import tetrahedral_mesh

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def jsonable(value):
    if isinstance(value, dict):
        return {(k if isinstance(k, str) else '_'.join(map(str, k)) if isinstance(k, tuple) else str(k)): jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [jsonable(v) for v in value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (np.floating, np.integer, np.bool_)):
        return value.item()
    return value


def order(coarse, fine, n_coarse, n_fine):
    if coarse <= 0 or fine <= 0:
        return float('inf')
    return math.log(coarse/fine)/math.log(n_fine/n_coarse)


def speeds(x, cells, patches, classes, gm, gc, mobility, length):
    force = R.constrained_force(x, cells, patches, gm, gc)
    m = force['masses']
    v = -mobility*force['residual']/m[:, None]
    remaining, tangential = R.split_velocity(x, v, patches, classes)
    w = m/m.sum()
    rms = lambda u: math.sqrt(float(np.sum(w[:, None]*u*u)))/length
    return rms(v), rms(remaining), rms(tangential)


def decide(protocol, cases, controls):
    """Registered decisions from case and control summaries (pure function, tested)."""
    rules = protocol['decision_rules']
    limits = {int(k): v for k, v in rules['quadratic_rim_limits'].items()}
    refined = {c['subdivisions']: c for c in cases if c['clock'] == 'refined'}
    validity = dict(
        speed_reproduced=all(c['speed_reproduction_relative'] <= rules['reproduction_relative'] for c in cases),
        one_facet_reproduced=all(c['one_facet_reproduction_relative'] <= rules['reproduction_relative'] for c in cases),
        control_quadratic_order=controls['quadratic_order_12_24'] >= rules['control_quadratic_order_min'],
        control_one_facet_order=controls['one_facet_order_12_24'] <= rules['control_one_facet_order_max'])
    d1 = all(c['discrete_rim_force_max'] <= rules['discrete_rim_force_max'] for c in cases)
    q = {n: refined[n]['quadratic_rim_rms_max'] for n in sorted(refined)}
    trend = all(q[a] > q[b] for a, b in zip(sorted(q), sorted(q)[1:]))
    q_order = order(q[9], q[12], 9, 12)
    d2 = all(c['quadratic_rim_rms_max'] <= limits[c['subdivisions']] for c in cases) and trend and q_order >= rules['quadratic_order_min']
    d3 = all(c['remaining_rms_speed_max'] <= rules['remaining_speed_max'] for c in cases)
    if not all(validity.values()):
        outcome = 'invalid'
    elif not d1:
        outcome = 'rim_force_imbalance'
    elif not d2:
        outcome = 'equilibrated_but_rim_geometry_biased'
    else:
        outcome = 'rim_failure_is_estimator_bias'
    return dict(validity=validity, D1_discrete_equilibrium=d1, D2_rim_geometry_converges=d2,
        D3_settling_is_reparameterization=d3, quadratic_refined=q, quadratic_trend_decreasing=trend,
        quadratic_order_9_12=q_order, outcome=outcome,
        settling=('reparameterization_drift' if d3 else 'shape_still_moving'))


def run(protocol_path, output):
    started = time.perf_counter()
    protocol_path = Path(protocol_path)
    protocol = json.loads(protocol_path.read_text())
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    for rel, digest in protocol['sources'].items():
        if sha(ROOT/rel) != digest:
            raise RuntimeError(f'Source changed after registration: {rel}')
        (output/'source'/rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT/rel, output/'source'/rel)
    shutil.copy2(protocol_path, output/'registration.json')
    parent = Path(protocol['parent_root'])
    gm, gc, mob = (protocol['physics'][k] for k in ('gamma_medium', 'gamma_contact', 'mobility'))
    cases = []
    for spec in protocol['cases']:
        path = parent/'analysis/cases'/f"{spec['id']}.npz"
        receipt = json.loads(path.with_suffix('.json').read_text())
        if sha(path) != spec['arrays_sha256'] or receipt['arrays_sha256'] != spec['arrays_sha256'] or not receipt['trajectory_complete'] or receipt['final_time'] != 180.:
            raise RuntimeError(f"Parent case changed or incomplete: {spec['id']}")
        with np.load(path, allow_pickle=False) as raw:
            times, vertices = raw['times'], raw['vertices']
            cells = [raw[f'cell_faces_{i}'] for i in range(4)]
            length = float(raw['reference_length'])
            if (float(raw['gamma_medium']), float(raw['gamma_contact']), float(raw['mobility'])) != (gm, gc, mob):
                raise RuntimeError('Parent physics differ from registration')
        patches = R.topology(cells)
        classes = R.classify(patches, vertices.shape[1])
        late = np.flatnonzero(times >= protocol['late_window'][0])
        rows = [speeds(vertices[i], cells, patches, classes, gm, gc, mob, length) for i in late]
        snaps = {}
        for when in protocol['force_snapshot_times']:
            ids = np.flatnonzero(times == when)
            if len(ids) != 1:
                raise RuntimeError('Registered snapshot missing')
            snaps[str(when)] = R.snapshot(vertices[ids[0]], cells, gm, gc, mob, length, protocol['quadratic_ring_depth'])
        final = snaps[str(protocol['force_snapshot_times'][-1])]
        rms, remaining, tangential = map(np.asarray, zip(*rows))
        cases.append(dict(id=spec['id'], subdivisions=spec['subdivisions'], clock=spec['clock'],
            late_times=times[late], rms_speed=rms, remaining_rms_speed=remaining, tangential_rms_speed=tangential,
            rms_speed_max=float(rms.max()), remaining_rms_speed_max=float(remaining.max()),
            tangential_squared_fraction_min=float(np.min(tangential**2/rms**2)),
            speed_reproduction_relative=abs(float(rms.max())/spec['archived_late_rms_speed_scaled']-1),
            one_facet_reproduction_relative=abs(final['one_facet_rim_rms_max']/spec['archived_raw_facet_rim_force_rms_scaled']-1),
            discrete_rim_force_max=max(s['discrete_rim_force_max'] for s in snaps.values()),
            quadratic_rim_rms_max=max(s['quadratic_rim_rms_max'] for s in snaps.values()),
            one_facet_rim_rms_max=max(s['one_facet_rim_rms_max'] for s in snaps.values()),
            snapshots=snaps, vertex_classes={c: int(np.sum(classes == c)) for c in R.CLASSES}))
    controls = dict(meshes={})
    for n in protocol['controls']['subdivisions']:
        mesh = tetrahedral_mesh(n, 1., protocol['physics']['q_target'])
        s = R.snapshot(mesh['vertices'], mesh['cell_faces'], gm, gc, mob, (3/(4*math.pi))**(1/3), protocol['quadratic_ring_depth'])
        controls['meshes'][str(n)] = dict(one_facet=s['one_facet_rim_rms_max'], quadratic=s['quadratic_rim_rms_max'], discrete_rim_force_rms=s['discrete_rim_force_rms'])
    cm = controls['meshes']
    controls['quadratic_order_12_24'] = order(cm['12']['quadratic'], cm['24']['quadratic'], 12, 24)
    controls['one_facet_order_12_24'] = order(cm['12']['one_facet'], cm['24']['one_facet'], 12, 24)
    decision = decide(protocol, cases, controls)
    result = dict(version=protocol['version'], registration_sha256=sha(protocol_path), cases=cases, controls=controls,
        decision=decision, elapsed_seconds=time.perf_counter()-started, new_physical_steps=0, new_trajectories=0,
        scope=protocol['scope'])
    (output/'result.json').write_text(json.dumps(jsonable(result), indent=1))
    result['result_sha256'] = sha(output/'result.json')
    (output/'receipt.json').write_text(json.dumps(dict(result_sha256=result['result_sha256'], outcome=decision['outcome'],
        settling=decision['settling'], elapsed_seconds=result['elapsed_seconds']), indent=1))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--protocol', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    r = run(args.protocol, args.output)
    print(json.dumps(dict(outcome=r['decision']['outcome'], settling=r['decision']['settling'], elapsed=r['elapsed_seconds']), indent=1))
