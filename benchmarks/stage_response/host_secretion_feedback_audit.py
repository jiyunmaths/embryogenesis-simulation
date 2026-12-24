"""Independent transplant/source-law reconstruction; no model imports or integration."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bands(values, B):
    g, n = values[..., 0]/B[0], values[..., 1]/B[1]
    code = np.full(g.shape, 3, np.int8)
    code[(n >= .8) & (g <= .1)] = 0
    code[(g >= .8) & (n <= .1)] = 1
    code[(g >= .25) & (n >= .25)] = 2
    return code


def audit(root):
    root = Path(root)
    cfg = json.loads((root/'registration.json').read_text())
    result = json.loads((root/'result.json').read_text())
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
    check('parent qualified', json.loads((parent_root/'result.json').read_text())['numerical_pass'])
    p, l = cfg['parameters'], cfg['ligand_parameters']
    B = np.array([(p['vsg1']+p['vsg2'])/p['kdg'], (p['vsn1']+p['vsn2'])/p['kdn']])
    declared = {c['name']: c for c in result['checks']}
    def decision(name, value, limit):
        rec = declared[name]
        check('gate/'+name, np.isclose(value, rec['value'], rtol=0, atol=1e-14) and rec['limit'] == limit and rec['passed'] == (value <= limit))
    computed = {}
    for name, spec in cfg['variants'].items():
        initial = dict(np.load(root/(name+'-initial.npz')))
        data = dict(np.load(root/(name+'.npz')))
        oldref = dict(np.load(parent_root/(name+'-reference.npz')))
        oldprobe = dict(np.load(parent_root/(name+'-probe.npz')))
        at = int(np.flatnonzero(oldref['times'] == cfg['start_time'])[0])
        after = oldref['times'] > cfg['start_time']
        dt = cfg['fine_step']/spec['factor']
        P, L = len(initial['ids']), len(cfg['omega_levels'])
        check(name+'/IDs', np.array_equal(initial['ids'], parent['ids']) and initial['ids'].tolist() == result['population_ids'] and P == cfg['subset_size'])
        check(name+'/sites', np.array_equal(initial['sites'], parent['sites']))
        check(name+'/clock', float(data['dt']) == dt and int(data['steps']) == round((cfg['duration']-cfg['start_time'])/dt) and np.array_equal(data['times'], np.arange(cfg['start_time']+1, cfg['duration']+.5)))
        check(name+'/parent window', np.array_equal(initial['parent_window_GN'], oldprobe['window_GN'][cfg['parent_readout_times'].index(cfg['start_time']), 2]))
        check(name+'/native initial', np.array_equal(initial['x'][0], oldref['state'][at, 1]))
        for k in ('alive', 'left', 'right'):
            check(name+'/initial '+k, all(np.array_equal(initial[k][b], parent['ref_'+k][1]) for b in range(3)))
        check(name+'/ligand initial', all(np.array_equal(initial['F'][b], oldref['ligand'][at, 1]) for b in range(3)))
        mask = np.zeros(initial['F'].shape[1:], bool)
        host = np.empty(data['state'].shape[:5]+(4,))
        window = np.empty(data['window_GN'].shape[:5]+(2,))
        for li in range(L):
            for bi in range(2):
                for q in range(P):
                    h = int(initial['sites'][li, q, 0])
                    mask[li, bi, q, h] = True
                    check(f'{name}/host transplant/{li}/{bi}/{q}', np.array_equal(initial['x'][1, li, bi, q, h], oldprobe['state'][at, 2, li, bi, q]) and np.array_equal(initial['x'][2, li, bi, q, h], oldprobe['state'][at, 2, li, bi, q]))
                    host[:, :, li, bi, q] = data['state'][:, :, li, bi, q, h]
                    window[:, :, li, bi, q] = data['window_GN'][:, :, li, bi, q, h]
        check(name+'/host mask', np.array_equal(mask, initial['host_mask']))
        check(name+'/nonhost transplant', all(np.array_equal(initial['x'][b][~mask], initial['x'][0][~mask]) for b in (1, 2)))
        invalid = not bool(data['all_finite']) or not all(np.isfinite(v).all() for v in data.values())
        invalid |= bool((data['state'] < 0).any() or (data['state'][..., 3] > 1).any() or (data['ligand'] < 0).any())
        decision(name+'/physical', invalid, 0)
        same = all(np.array_equal(data[a], initial[b]) for a, b in [('initial_state', 'x'), ('initial_ligand', 'F'), ('left', 'left'), ('right', 'right'), ('alive', 'alive')])
        same &= all(np.array_equal(initial[k][1], initial[k][2]) for k in ('x', 'F', 'left', 'right', 'alive'))
        decision(name+'/matched_start', not same, cfg['limits']['same_start'])
        N = data['old_N']
        power = N**l['z']
        raw = l['basal']+l['vsf']*(power/(l['Kaf']**l['z']+power))
        expected = raw.copy()
        expected[:, 1] = np.where(mask, raw[:, 0], raw[:, 1])
        check(name+'/sampled sources', np.array_equal(data['used_source'], expected))
        decision(name+'/source_mapping', float(data['max_source_mapping']), cfg['limits']['source_mapping'])
        oldF = data['old_F']
        exchange = cfg['edge_conductance']*(np.take_along_axis(oldF, data['left'][None], -1)+np.take_along_axis(oldF, data['right'][None], -1)-2*oldF)
        finalF = oldF+(expected-l['kdf']*oldF+exchange)*dt
        check(name+'/sampled ligand updates', np.allclose(finalF, data['ligand'], rtol=0, atol=1e-14))
        check(name+'/sampled conservative transport', np.abs((exchange*initial['alive']).sum(-1)).max() <= float(data['max_transport'])+1e-14)
        amount = (initial['F']*initial['alive']).sum(-1)
        residual = (data['ligand']*initial['alive']).sum(-1)-amount-data['production']+data['loss']
        scale = 1+amount+data['production']+data['loss']
        check(name+'/sampled budget', (np.abs(residual)/scale).max() <= float(data['max_budget'])+1e-14)
        check(name+'/reference amount', np.array_equal(amount, data['reference_amount']))
        check(name+'/no override in own-source branches', np.array_equal(data['override_amount'][:, [0, 2]], np.zeros_like(data['override_amount'][:, [0, 2]])))
        decision(name+'/budget', float(data['max_budget']), cfg['limits']['relative_ligand_budget'])
        decision(name+'/transport', float(data['max_transport']), cfg['limits']['transport_sum'])
        environment = max(float(np.abs(data['ligand'][:, 1]-data['ligand'][:, 0]).max()), float((np.abs(data['state'][:, 1]-data['state'][:, 0])*(~mask)[..., None]).max()))
        check(name+'/saved replay environment', environment == 0.)
        decision(name+'/replay_environment', float(data['max_environment']), cfg['limits']['replay_environment'])
        gap = max(float(np.abs(data['state'][:, 0]-oldref['state'][after, 1]).max()), float(np.abs(data['ligand'][:, 0]-oldref['ligand'][after, 1]).max()))
        decision(name+'/native_replay', gap, cfg['limits']['parent_replay'])
        gap = float(np.abs(host[:, 1]-oldprobe['state'][after, 2]).max())
        for ti, t in enumerate(cfg['readout_times']):
            if t in cfg['parent_readout_times']:
                pi = cfg['parent_readout_times'].index(t)
                gap = max(gap, float(np.abs(window[ti, 1]-oldprobe['window_GN'][pi, 2]).max()))
        decision(name+'/source_replay_host', gap, cfg['limits']['parent_replay'])
        check(name+'/boundary records', np.issubdtype(data['boundary_hits'].dtype, np.integer) and (data['boundary_hits'] >= 0).all() and (data['boundary_hits'] <= data['steps']).all() and (data['boundary_correction'] >= 0).all())
        codes = bands(window, B)
        initial_codes = bands(initial['parent_window_GN'], B)
        rows = []
        for li, omega in enumerate(cfg['omega_levels']):
            times = {}
            for ti, t in enumerate(cfg['readout_times']):
                c = codes[ti, :, li]
                loss, gd = (c != 0).astype(int), (c == 1).astype(int)
                actual = dict(host_codes=c, host_loss=loss.mean(-1), host_G=gd.mean(-1), mean_GN=(window[ti, :, li]/B).mean(-2), band_fractions=np.stack([(c == k).mean(-1) for k in range(4)], -1))
                saved = result['rows'][name][li]['times'][str(t)]
                for k, v in actual.items():
                    check(f'{name}/{omega}/{t}/{k}', np.allclose(v, saved[k], rtol=0, atol=1e-14))
                flags = {}
                for bi, topology in enumerate(cfg['topologies']):
                    for suffix, values in [('G_dominant', gd[:, bi]), ('outside_N', loss[:, bi])]:
                        d = (values[2]-values[1]).astype(float)
                        mean, se = float(d.mean()), float(d.std(ddof=1)/np.sqrt(P))
                        flag = abs(mean) >= cfg['limits']['mechanism_fraction'] and abs(mean) > cfg['limits']['mechanism_standard_errors']*se
                        key = topology+'/'+suffix
                        rec = saved['contrasts'][key]
                        check(f'{name}/{omega}/{t}/contrast/{key}', np.isclose(rec['mean'], mean, rtol=0, atol=1e-14) and np.isclose(rec['standard_error'], se, rtol=0, atol=1e-14) and rec['populations'] == P and rec['criterion_met'] == flag)
                        flags[key] = flag
                    keep, was_g = initial_codes[li, bi] != 0, initial_codes[li, bi] == 1
                    rec = saved['parent_departure_subset'][topology]
                    check(f'{name}/{omega}/{t}/subset/{topology}', rec['eligible'] == int(keep.sum()) and rec['G_eligible'] == int(was_g.sum()) and rec['band_counts'] == [np.bincount(c[b, bi, keep], minlength=4).tolist() for b in range(3)] and rec['G_start_band_counts'] == [np.bincount(c[b, bi, was_g], minlength=4).tolist() for b in range(3)])
                times[str(t)] = dict(actual, flags=flags)
            rows.append(dict(times=times))
        computed[name] = rows
    f = g = 0.
    decisions = 0
    for li, (a, b) in enumerate(zip(computed['h2'], computed['h4'])):
        for t, x in a['times'].items():
            y = b['times'][t]
            for k in ('host_loss', 'host_G', 'band_fractions'):
                f = max(f, float(np.abs(x[k]-y[k]).max()))
            g = max(g, float(np.abs(x['mean_GN']-y['mean_GN']).max()))
            same = x['flags'] == y['flags']
            decisions += not same
            rec = next(d for d in result['timestep']['details'] if d['omega'] == cfg['omega_levels'][li] and d['time'] == t)
            check(f'contrast stability/{li}/{t}', rec['contrast_decisions_agree'] == same)
            check(f'individual bands/{li}/{t}', np.array_equal((x['host_codes'] != y['host_codes']).sum(-1), rec['individual_band_disagreements']))
    decision('timestep/fractions', f, cfg['limits']['fraction_difference'])
    decision('timestep/mean_GN', g, cfg['limits']['mean_normalized_host_GN_difference'])
    decision('timestep/contrast_decisions', decisions, cfg['limits']['contrast_decision_disagreement'])
    check('summary acceptance', result['numerical_pass'] == all(c['passed'] for c in result['checks']))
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
