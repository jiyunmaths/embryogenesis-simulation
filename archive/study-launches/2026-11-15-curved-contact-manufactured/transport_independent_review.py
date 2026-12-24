"""Post-run literal transport reader for the manufactured contact panel.

This reader never imports the production fixture, stepping or assessment code.
It checks saved arrays and independently integrates a stated analytic geometry.
It does not validate mesh embedding, continuous collision safety or mechanics.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

EVENTS = (.25, .75)
MESHES = (12, 24, 48)
CLOCKS = (32, 64, 128)
CASES = ('moving_finite', 'moving_impermeable', 'fixed_contact', 'static')
TIMES = np.linspace(0., 1., 17)
V = 4*math.pi/3
CAPACITY = np.array([V, V, V, V, 16*V])
INITIAL = CAPACITY*np.array([1., .1, .4, .2, .2])


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def exact_areas(t, case, n=None, *, with_residual=False):
    """Independent radius root and regular polygon area, based on cap volume."""
    d = 1.8 if case == 'static' else 2.-.2*math.cos(2*math.pi*t)
    def values(distance):
        if distance >= 2.:
            return 0., 4*math.pi, 0.
        z = distance/2
        # Cap is removed from a sphere and the remainder has volume V.
        def volume(r):
            h = r-z
            return 4*math.pi*r**3/3-math.pi*h*h*(r-h/3)-V
        r = brentq(volume, 1., 2**(1/3), xtol=5e-15)
        return math.pi*(r-z)*(r+z), 2*math.pi*r*(r+z), abs(volume(r))/V
    a, free, residual = values(d)
    fixed, free_fixed, fixed_residual = values(1.8)
    if case == 'fixed_contact':
        a = fixed
    factor = 1. if n is None else n*math.sin(math.pi/n)/math.pi
    areas = np.zeros((5, 5))
    areas[0, 1] = areas[1, 0] = factor*a
    areas[2, 3] = areas[3, 2] = factor*fixed
    areas[0, 4] = areas[4, 0] = areas[1, 4] = areas[4, 1] = free
    areas[2, 4] = areas[4, 2] = areas[3, 4] = areas[4, 3] = free_fixed
    return (areas, max(residual, fixed_residual)) if with_residual else areas


def permeability(case):
    p = np.full((5, 5), .2)
    p[-1, :] = p[:, -1] = 0. if case == 'moving_impermeable' else .025
    np.fill_diagonal(p, 0.)
    return p


def analytic_reference(case, rtol=2e-12, atol=2e-14):
    """Independently integrate amounts and all pair transfers, segment by segment."""
    y = np.r_[INITIAL.copy(), np.zeros(25)]
    observations = np.empty((len(TIMES), 5)); observations[0] = INITIAL
    transfers = []
    p = permeability(case)
    for lo, hi in zip((0., *EVENTS), (*EVENTS, 1.)):
        old = y[5:].copy()
        def rhs(t, state):
            t = min(max(t, np.nextafter(lo, hi)), np.nextafter(hi, lo))
            g = p*exact_areas(t, case)
            c = state[:5]/CAPACITY
            f = g*(c[:, None]-c[None, :])
            return np.r_[-f.sum(axis=1), f.ravel()]
        result = solve_ivp(rhs, (lo, hi), y, method='Radau', rtol=rtol, atol=atol,
                           max_step=1/128, dense_output=True)
        if not result.success or not np.isfinite(result.y).all():
            raise RuntimeError('independent Radau failed: '+result.message)
        selected = (TIMES > lo) & (TIMES <= hi)
        observations[selected] = result.sol(TIMES[selected])[:5].T
        y = result.y[:, -1].copy()
        transfers.append((y[5:]-old).reshape(5, 5))
    return observations, np.asarray(transfers)


def audit_raw(path, case, n, max_step, initial, *, p=None, require_common_observations=True):
    """Reconstruct geometry, amount budget, direct gap and event brackets."""
    with np.load(path, allow_pickle=False) as z:
        required = {'times', 'amounts', 'transfers', 'conductances', 'capacities', 'areas', 'event_times'}
        if not required.issubset(z.files):
            raise ValueError(f'{path}: missing arrays {sorted(required-set(z.files))}')
        t, m, f, g, cap, area, events = [np.array(z[k]) for k in
            ('times', 'amounts', 'transfers', 'conductances', 'capacities', 'areas', 'event_times')]
    k = len(t)-1
    if (t.ndim != 1 or k < 1 or m.shape != (k+1,5) or f.shape != (k,5,5) or g.shape != (k,5,5)
            or cap.shape != (k,5) or area.shape != (k,5,5) or events.shape != (2,)
            or any(not np.isfinite(a).all() for a in (t,m,f,g,cap,area,events))):
        raise ValueError(f'{path}: nonfinite or malformed arrays')
    if not np.array_equal(events, EVENTS):
        raise ValueError(f'{path}: wrong event times')
    if (t[0] != 0. or t[-1] != 1. or np.any(np.diff(t) <= 0)
            or np.max(np.diff(t)) > max_step+2e-14 or not np.allclose(m[0],initial,rtol=0,atol=1e-13)):
        raise ValueError(f'{path}: invalid clock or initial amounts')
    if any(np.count_nonzero(t == e) != 1 for e in EVENTS):
        raise ValueError(f'{path}: missing or duplicate event boundary')
    if any(lo < e < hi for lo,hi in zip(t[:-1],t[1:]) for e in EVENTS):
        raise ValueError(f'{path}: an interval straddles an event')
    p = permeability(case) if p is None else p
    midpoint = (t[:-1]+t[1:])/2
    expected = [exact_areas(x, case, n, with_residual=True) for x in midpoint]
    area_expected = np.stack([x[0] for x in expected])
    volume_residual = max(x[1] for x in expected)
    g_expected = area_expected*p
    gap = np.array([(2.-.2*math.cos(2*math.pi*x)) > 2. for x in midpoint])
    change = np.diff(m,axis=0)
    area_err = float(np.max(abs(area-area_expected)))
    cond_err = float(np.max(abs(g-g_expected)))
    cap_err = float(np.max(abs(cap-CAPACITY)))
    drift = float(np.max(abs(m.sum(axis=1)-sum(initial)))/sum(initial))
    balance = float(np.max(abs(change+f.sum(axis=2))))
    antisym = float(np.max(abs(f+f.transpose(0,2,1))))
    zero_gap = bool(np.all(g[gap,0,1] == 0.) and np.all(f[gap,0,1] == 0.))
    gap_required = case in ('moving_finite','moving_impermeable')
    if gap_required and not np.any(gap):
        raise ValueError(f'{path}: no strictly positive gap interval')
    brackets = []
    bracket_details = []
    for e, left_gap, right_gap in ((.25, False, True), (.75, True, False)):
        ix = int(np.flatnonzero(t == e)[0]); a,b = midpoint[ix-1:ix+1]
        if case != 'static':
            la, ra = (2.-.2*math.cos(2*math.pi*x) > 2. for x in (a,b))
            ok = la == left_gap and ra == right_gap and (b-a <= max_step+2e-14)
        else:
            ok = bool(np.all(area[:,0,1]>0.))
        brackets.append(bool(ok))
        bracket_details.append({'event':e, 'left_midpoint':float(a), 'right_midpoint':float(b),
            'width':float(b-a), 'left_separation':float(1.8 if case == 'static' else 2.-.2*math.cos(2*math.pi*a)),
            'right_separation':float(1.8 if case == 'static' else 2.-.2*math.cos(2*math.pi*b)), 'passed':bool(ok)})
    index = []
    if require_common_observations:
        for sample in TIMES:
            found = np.flatnonzero(abs(t-sample) <= 2e-14)
            if len(found) != 1:
                raise ValueError(f'{path}: common observation missing or ambiguous')
            index.append(int(found[0]))
    transfers = np.asarray([f[(t[:-1] >= lo)&(t[1:] <= hi),0,1].sum()
                            for lo,hi in zip((0.,*EVENTS),(*EVENTS,1.))])
    valid = (volume_residual <= 1e-12 and area_err <= 2e-12 and cond_err <= 2e-12 and cap_err <= 2e-12 and
             drift <= 1e-12 and balance <= 1e-11 and antisym <= 1e-11 and
             np.min(m) >= -1e-13 and all(brackets) and (not gap_required or zero_gap))
    return {'valid':bool(valid), 'area_error':area_err, 'volume_residual':volume_residual, 'conductance_error':cond_err,
            'capacity_error':cap_err, 'amount_drift':drift, 'balance_error':balance,
            'antisymmetry_error':antisym, 'minimum_amount':float(np.min(m)),
            'gap_intervals':int(gap.sum()), 'direct_gap_zero':zero_gap,
            'brackets':brackets, 'bracket_details':bracket_details, 'observed_concentration':m[index]/CAPACITY,
            'interval_transfers':transfers, 'change_max':float(np.max(abs(m/CAPACITY-initial/CAPACITY)))}


def check_pins(manifest):
    files = manifest.get('files_sha256')
    required_names = {'curved_contact_manufactured_protocol.md', 'curved_contact_manufactured.py',
        'curved_contact_manufactured_panel.py', 'curved_contact_fixture.py', 'curved_contact_transport.py',
        'curved_contact_mesh_audit.py', 'vertex_intersection.py', 'power_partition.py',
        'vertex_doublet_independent_equations.py', 'test_curved_contact_fixture.py',
        'test_curved_contact_transport.py', 'test_curved_contact_mesh_audit.py',
        'test_curved_contact_manufactured_panel.py'}
    if (not isinstance(files, dict) or len(files) != len(required_names)
            or {Path(name).name for name in files} != required_names):
        raise ValueError('missing or incomplete source manifest pins')
    bad = []
    for name, digest in files.items():
        path = Path(name)
        if not path.is_file() or sha(path) != digest:
            bad.append(name)
    return bad


def reference_saved_error(path, expected):
    """Check saved event and observation arrays against the independent solve."""
    with np.load(path, allow_pickle=False) as z:
        required = {'times', 'amounts', 'transfers', 'event_times', 'observed_times', 'observed_amounts'}
        if not required.issubset(z.files):
            raise ValueError(f'{path}: incomplete reference arrays')
        times, amounts, transfers, events, obs_t, obs = [np.asarray(z[k]) for k in
            ('times','amounts','transfers','event_times','observed_times','observed_amounts')]
    if (times.shape != (4,) or amounts.shape != (4,5) or transfers.shape != (3,5,5)
            or events.shape != (2,) or obs_t.shape != TIMES.shape or obs.shape != (len(TIMES),5)
            or any(not np.isfinite(x).all() for x in (times,amounts,transfers,events,obs_t,obs))
            or not np.array_equal(times, (0.,*EVENTS,1.)) or not np.array_equal(events,EVENTS)
            or not np.array_equal(obs_t,TIMES)):
        raise ValueError(f'{path}: malformed reference arrays')
    expected_obs, expected_transfer = expected
    return float(max(np.max(abs(obs-expected_obs)),
                     np.max(abs(amounts-expected_obs[[0,4,12,16]])),
                     np.max(abs(transfers-expected_transfer))))


def review(root):
    root=Path(root)
    with (root/'manifest.json').open() as f: manifest=json.load(f)
    with (root/'result.json').open() as f: result=json.load(f)
    with (root/'transport_summary.json').open() as f: summary=json.load(f)
    if manifest.get('study') != 'curved-contact-manufactured-v1' or result.get('version') != 'curved-contact-manufactured-v1':
        raise ValueError('study manifest or result version mismatch')
    if result.get('case_count') != 36 or result.get('control_count') != 18 or result.get('errors') or not result.get('pins_unchanged'):
        raise ValueError('panel incomplete or source pins changed')
    pin_errors = check_pins(manifest)
    if pin_errors: raise ValueError('source pin mismatch: '+', '.join(pin_errors))
    case_ids = {f'{case}_n{n}_dt{clock}' for case in CASES for n in MESHES for clock in CLOCKS}
    control_ids = {f'{kind}_n{n}_dt{clock}' for kind in ('uniform','zero') for n in MESHES for clock in CLOCKS}
    if set(summary.get('cases',{})) != case_ids or set(summary.get('controls',{})) != control_ids:
        raise ValueError('case or control IDs do not match declared complete panel')
    for section, ids in (('cases',case_ids),('controls',control_ids)):
        for name in sorted(ids):
            path = root/(name+'.npz')
            if not path.is_file() or sha(path) != summary[section][name].get('saved_sha256'):
                raise ValueError(f'{path}: missing file or raw array hash mismatch')
    if sha(root/'shifted_clock.npz') != summary.get('shifted',{}).get('saved_sha256'):
        raise ValueError('shifted clock missing or raw array hash mismatch')
    refs={case:analytic_reference(case) for case in CASES}
    tighter={case:analytic_reference(case,rtol=4e-13,atol=4e-15) for case in CASES}
    ref_error={case:float(np.max(abs(refs[case][0]/CAPACITY-tighter[case][0]/CAPACITY))) for case in CASES}
    checks={'reference_stable':max(ref_error.values()) <= 1e-9}
    reference_comparison = {}
    for case in CASES:
        for level in ('normal', 'tight'):
            name = f'reference_{case}_{level}.npz'
            error = reference_saved_error(root/name, refs[case])
            reference_comparison[name] = error
            checks['saved_'+name] = error <= 1e-9
    data={}
    for name in sorted(case_ids):
        case, tail = name.rsplit('_n',1); ns, cs = tail.split('_dt')
        n, clock = int(ns), int(cs)
        r=audit_raw(root/(name+'.npz'),case,n,1/clock,INITIAL)
        r['concentration_error']=float(np.max(abs(r['observed_concentration']-refs[case][0]/CAPACITY)))
        r['interval_transfer_error']=float(np.max(abs(r['interval_transfers']-refs[case][1][:,0,1])))
        checks[name] = r['valid'] and r['concentration_error'] <= {12:.005,24:.002,48:.001}[n]
        if n == 48 and clock == 128: checks[name] &= r['interval_transfer_error'] <= .002
        data[name]=r
    controls={}
    for name in sorted(control_ids):
        kind, tail=name.split('_n'); ns,cs=tail.split('_dt'); n,clock=int(ns),int(cs)
        initial=CAPACITY*.2 if kind == 'uniform' else INITIAL
        p=None if kind == 'uniform' else np.zeros((5,5))
        r=audit_raw(root/(name+'.npz'),'moving_finite',n,1/clock,initial,p=p)
        checks[name]=r['valid'] and r['change_max'] <= 1e-12
        controls[name]=r
    shifted=audit_raw(root/'shifted_clock.npz','moving_finite',48,.19,INITIAL,
                      require_common_observations=False)
    checks['shifted']=shifted['valid']
    for case in CASES:
        rows=[data[f'{case}_n48_dt{clock}']['observed_concentration'] for clock in CLOCKS]
        d1,d2=(float(np.max(abs(rows[i]-rows[i+1]))) for i in (0,1))
        checks['clock_'+case]=d1<=.001 and d2<=.0005 and d2<=d1+1e-10
    # Producer saves full exact-area midpoint paths without separate raw hashes.
    exact=[]
    for clock in CLOCKS:
        r=audit_raw(root/f'exact_area_dt{clock}.npz','moving_finite',None,1/clock,INITIAL)
        checks[f'exact_area_{clock}']=r['valid']
        exact.append(r['observed_concentration'])
    d1,d2=(float(np.max(abs(exact[i]-exact[i+1]))) for i in (0,1))
    checks['exact_clock']=d2<=d1+1e-10 and np.max(abs(exact[-1]-refs['moving_finite'][0]/CAPACITY))<=.0005
    # These are produced only after completion, not pre-run commitments.
    post_hashes = {str(path.relative_to(root)):sha(path) for path in sorted(root.rglob('*')) if path.is_file()}
    def plain(x):
        if isinstance(x,np.ndarray):return x.tolist()
        if isinstance(x,np.generic):return x.item()
        if isinstance(x,dict):return {k:plain(v) for k,v in x.items()}
        if isinstance(x,(tuple,list)):return [plain(v) for v in x]
        return x
    return plain({'scope':'independent saved passive transport and prescribed geometry only; not mesh or mechanics review',
        'passed':all(checks.values()), 'failed_checks':[k for k,v in checks.items() if not v], 'checks':checks,
        'reference_stability':ref_error, 'saved_reference_max_errors':reference_comparison,
        'cases':data, 'controls':controls, 'shifted':shifted,
        'input_pins_verified':len(manifest['files_sha256']),
        'post_result_artifact_sha256':post_hashes,
        'raw_hash_scope':'all 36 cases, all 18 controls, shifted clock compared to producer summary; exact-area paths were not individually hashed in producer summary',
        'manifest_sha256':sha(root/'manifest.json'), 'result_sha256':sha(root/'result.json'),
        'summary_sha256':sha(root/'transport_summary.json')})


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--root',required=True)
    parser.add_argument('--output',required=True)
    args=parser.parse_args()
    report=review(args.root)
    with Path(args.output).open('x') as f:
        json.dump(report,f,indent=2,allow_nan=False,sort_keys=True); f.write('\n')
    print(json.dumps({'passed':report['passed'],'failed_checks':report['failed_checks']}))


if __name__ == '__main__':main()
