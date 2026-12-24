"""Independent saved-array reconstruction; no producer imports or integration."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def audit(root):
    root = Path(root)
    cfg = json.loads((root/'registration.json').read_text())
    result = json.loads((root/'result.json').read_text())
    initial = dict(np.load(root/'initial.npz'))
    parent_root = Path(cfg['parent']['root'])
    parent = dict(np.load(parent_root/'initial.npz'))
    checks = []
    def check(name, condition):
        checks.append(dict(name=name, passed=bool(condition)))
    for f, h in cfg['parent']['hashes'].items():
        check('parent/'+f, digest(parent_root/f) == h)
    check('registration', digest(root/'registration.json') == result['protocol_sha256'])
    for f, h in result['artifact_hashes'].items():
        check('artifact/'+f, digest(root/f) == h)
    for f, h in json.loads((root/'sources.json').read_text()).items():
        check('snapshot/'+f, digest(root/'source'/Path(f).name) == h)
        check('live/'+f, digest(Path(__file__).resolve().parents[2]/f) == h)
    check('same IDs', np.array_equal(initial['ids'], parent['ids']) and initial['ids'].tolist() == result['population_ids'])
    for k in ('ref_x', 'ref_F', 'ref_alive', 'ref_left', 'ref_right', 'sites'):
        check('initial/'+k, np.array_equal(initial[k], parent[k]))
    P, L = len(initial['ids']), len(cfg['omega_levels'])
    for s in range(4):
        for li in range(L):
            for bi in range(2):
                expected = np.array([parent['ref_x'][0, li, bi, q, initial['sites'][li, q, 0]] for q in range(P)])
                check(f'initial probe/{s}/{li}/{bi}', np.array_equal(initial['probe_x'][s, li, bi], expected))
    p = cfg['parameters']
    B = np.array([(p['vsg1']+p['vsg2'])/p['kdg'], (p['vsn1']+p['vsn2'])/p['kdn']])
    declared = {c['name']: c for c in result['checks']}
    def decision(name, value, limit):
        rec = declared[name]
        check('gate/'+name, np.isclose(value, rec['value'], rtol=0, atol=1e-14) and rec['limit'] == limit and rec['passed'] == (value <= limit))
    computed = {}
    for name, spec in cfg['variants'].items():
        ref = dict(np.load(root/(name+'-reference.npz')))
        probe = dict(np.load(root/(name+'-probe.npz')))
        oldref = dict(np.load(parent_root/(name+'-reference.npz')))
        oldprobe = dict(np.load(parent_root/(name+'-probe.npz')))
        dt = cfg['fine_step']/spec['factor']
        check(name+'/dt', float(probe['dt']) == dt and float(ref['dt']) == dt)
        check(name+'/steps', int(probe['steps']) == round((cfg['duration']-cfg['insertion_time'])/dt) == int(ref['steps']))
        check(name+'/sample times', np.array_equal(ref['times'], np.arange(cfg['insertion_time']+1, cfg['duration']+.5)) and np.array_equal(ref['times'], probe['times']))
        invalid = not all(bool(z['all_finite']) and all(np.isfinite(v).all() for v in z.values()) for z in (ref, probe))
        invalid |= any((z['state'] < 0).any() or (z['state'][..., 3] > 1).any() for z in (ref, probe)) or bool((ref['ligand'] < 0).any())
        decision(name+'/physical', invalid, 0)
        same = np.array_equal(probe['initial_state'], initial['probe_x']) and all(np.array_equal(ref[a], initial['ref_'+b]) for a, b in [('initial_state', 'x'), ('initial_ligand', 'F'), ('left', 'left'), ('right', 'right'), ('alive', 'alive')])
        decision(name+'/same_start_map', not same, cfg['limits']['same_start'])
        decision(name+'/prefix_sham', float(probe['max_prefix']), cfg['limits']['prefix_sham'])
        prefix = ref['times'] <= cfg['switch_time']
        check(name+'/saved prefix', np.array_equal(probe['state'][prefix, 2], probe['state'][prefix, 0]) and np.array_equal(probe['state'][prefix, 3], probe['state'][prefix, 1]))
        switch_i = np.flatnonzero(ref['times'] == cfg['switch_time'])[0]
        check(name+'/switch continuity', np.array_equal(probe['switch_state'], probe['state'][switch_i]))
        gap = max(float(np.abs(ref[k]-oldref[k]).max()) for k in ('state', 'ligand', 'window_GN'))
        decision(name+'/reference_replay', gap, cfg['limits']['parent_replay'])
        gap = max(float(np.abs(probe[k][:, :2]-oldprobe[k][:, :, 1]).max()) for k in ('state', 'window_GN'))
        decision(name+'/control_replay', gap, cfg['limits']['parent_replay'])
        mapping = 0.
        for s in range(4):
            for li in range(L):
                for bi in range(2):
                    for q in range(P):
                        h = initial['sites'][li, q, 0]
                        before_source = [0, 1, 0, 1][s]
                        after_source = [0, 1, 1, 0][s]
                        expected = np.where(ref['times'] < cfg['switch_time'], ref['ligand'][:, before_source, li, bi, q, h], ref['ligand'][:, after_source, li, bi, q, h])
                        mapping = max(mapping, float(np.abs(probe['input'][:, s, li, bi, q]-expected).max()))
                        # Last step into t=200 uses the original input; the next step switches.
                        oldexpected = np.where(probe['times'] <= cfg['switch_time'], probe['last_reference_input'][:, before_source, li, bi, q], probe['last_reference_input'][:, after_source, li, bi, q])
                        check(f'{name}/old-time selection/{s}/{li}/{bi}/{q}', np.array_equal(probe['last_step_input'][:, s, li, bi, q], oldexpected))
                        check(f'{name}/switch inputs/{s}/{li}/{bi}/{q}', probe['switch_input_before'][s, li, bi, q] == ref['ligand'][switch_i, before_source, li, bi, q, h] and probe['switch_input_after'][s, li, bi, q] == ref['ligand'][switch_i, after_source, li, bi, q, h])
        decision(name+'/input_mapping', mapping, cfg['limits']['input_mapping'])
        amount = (initial['ref_F']*initial['ref_alive']).sum(-1)
        residual = (ref['ligand']*initial['ref_alive']).sum(-1)-amount-ref['production']+ref['loss']
        scale = 1+amount+ref['production']+ref['loss']
        check(name+'/sampled budget', (np.abs(residual)/scale).max() <= cfg['limits']['relative_ligand_budget'])
        check(name+'/reference amount', np.array_equal(amount, ref['reference_amount']))
        decision(name+'/budget', float(ref['max_budget']), cfg['limits']['relative_ligand_budget'])
        decision(name+'/transport', float(ref['max_transport']), cfg['limits']['transport_sum'])
        for kind, z in [('ref', ref), ('probe', probe)]:
            check(name+'/'+kind+'/boundary', np.issubdtype(z['boundary_hits'].dtype, np.integer) and (z['boundary_hits'] >= 0).all() and (z['boundary_hits'] <= z['steps']).all() and (z['boundary_correction'] >= 0).all())
        rows = []
        for li, omega in enumerate(cfg['omega_levels']):
            times = {}
            for ti, t in enumerate(cfg['readout_times']):
                w = probe['window_GN'][ti, :, li]
                g, n = w[..., 0]/B[0], w[..., 1]/B[1]
                codes = np.full(g.shape, 3, np.int8)
                codes[(n >= .8) & (g <= .1)] = 0
                codes[(g >= .8) & (n <= .1)] = 1
                codes[(g >= .25) & (n >= .25)] = 2
                loss = (codes != 0).astype(int)
                actual = dict(host_codes=codes, host_loss=loss.mean(-1), mean_GN=(w/B).mean(-2),
                              band_fractions=np.stack([(codes == k).mean(-1) for k in range(4)], -1))
                saved = result['rows'][name][li]['times'][str(t)]
                for key, v in actual.items():
                    check(f'{name}/{omega}/{t}/{key}', np.allclose(v, saved[key], rtol=0, atol=1e-14))
                flags = {}
                for bi, topology in enumerate(cfg['topologies']):
                    for a, b in [(2, 1), (3, 1), (2, 0), (3, 0), (2, 3)]:
                        key = topology+'/'+cfg['schedules'][a]+'-minus-'+cfg['schedules'][b]
                        values = (loss[a, bi]-loss[b, bi]).astype(float)
                        mean = float(values.mean())
                        se = float(values.std(ddof=1)/np.sqrt(P))
                        flag = abs(mean) >= cfg['limits']['mechanism_fraction'] and abs(mean) > cfg['limits']['mechanism_standard_errors']*se
                        rec = saved['contrasts'][key]
                        check(f'{name}/{omega}/{t}/contrast/{key}', np.isclose(rec['mean'], mean, rtol=0, atol=1e-14) and np.isclose(rec['standard_error'], se, rtol=0, atol=1e-14) and rec['populations'] == P and rec['criterion_met'] == flag)
                        flags[key] = flag
                times[str(t)] = dict(actual, flags=flags)
            rows.append(dict(times=times))
        computed[name] = rows
    f = g = 0.
    disagreements = 0
    for li, (a, b) in enumerate(zip(computed['h2'], computed['h4'])):
        for t, x in a['times'].items():
            y = b['times'][t]
            for key in ('host_loss', 'band_fractions'):
                f = max(f, float(np.abs(x[key]-y[key]).max()))
            g = max(g, float(np.abs(x['mean_GN']-y['mean_GN']).max()))
            same = x['flags'] == y['flags']
            disagreements += not same
            rec = next(d for d in result['timestep']['details'] if d['omega'] == cfg['omega_levels'][li] and d['time'] == t)
            check(f'criterion stability/{li}/{t}', rec['contrast_decisions_agree'] == same)
            check(f'band disagreements/{li}/{t}', np.array_equal(((x['host_codes'] == 0) != (y['host_codes'] == 0)).sum(-1), rec['loss_status_disagreements']))
    decision('timestep/fractions', f, cfg['limits']['fraction_difference'])
    decision('timestep/mean_GN', g, cfg['limits']['mean_normalized_host_GN_difference'])
    decision('timestep/contrast_decisions', disagreements, cfg['limits']['contrast_decision_disagreement'])
    check('summary numerical_pass', result['numerical_pass'] == all(c['passed'] for c in result['checks']))
    check('scope', result['new_developmental_histories'] == 0)
    return dict(passed=all(c['passed'] for c in checks), check_count=len(checks), checks=checks,
                failures=[c['name'] for c in checks if not c['passed']], result_sha256=digest(root/'result.json'), additional_integrations=0)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root')
    args = p.parse_args()
    a = audit(args.root)
    print(json.dumps({k: a[k] for k in ('passed', 'check_count', 'failures')}))
    if not a['passed']:
        raise SystemExit(1)
