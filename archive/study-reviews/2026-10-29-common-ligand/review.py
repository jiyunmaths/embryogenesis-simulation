"""Separate saved-array audit and compact figure; does not rerun the experiment."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

from datetime import datetime, timezone
import itertools
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from scipy.optimize import brentq

from embryo.common_ligand import digest, read
from embryo.frozen_assays import write

REPO = Path(__file__).resolve().parents[3]
ROOT = Path(read(REPO/'docs/common_ligand_config.json')['root'])/'sampling-recovery'


def main():
    p = read(ROOT/'protocol.json'); a = read(ROOT/'assessment.json'); status = read(ROOT/'status.json')
    assert status['state'] == 'complete' and a['complete'] and a['passed']
    assert a['protocol_sha256'] == digest(ROOT/'protocol.json')
    hashes = {}
    for file, expected in p['pinned_sha256'].items():
        assert digest(file) == expected, file
        hashes[file] = expected
    variants = [f'{method}_{tol}' for method, tol in itertools.product(('Radau', 'BDF'), ('original', 'tighter'))]
    recipes = [f'pchip_{spacing}_{v}' for spacing in (1, 2) for v in variants]+['linear_1_Radau_tighter']
    primary = 'pchip_1_Radau_tighter'; arrays = {}; errors = {}; max_batch_roundoff = 0.
    alpha, K = p['parameters']['alpha'], p['parameters']['K']
    ns = brentq(lambda n: alpha/(1+(n*n/(K*K*(1+n*n)))**2)-n, 1e-12, alpha)
    gs = ns/(1+ns*ns); xm = alpha/(1+(2*K)**-4)
    def labels(y, lo, hi):
        N, G = y.T
        return np.where((N>hi*xm)&(G<gs), 1, np.where((N<lo*xm)&(G>gs), -1, 0))
    def error(x, y):
        return float(np.max(abs(np.log(x)-np.log(y))))
    for j in p['jobs']:
        key = j['key']; record = read(ROOT/'cases'/(key+'.json'))
        assert record['passed'] and record['source_exact'] and record['job'] == j
        assert digest(record['file']) == record['sha256'] == a['output_sha256'][record['file']]
        hashes[record['file']] = record['sha256']
        hashes[str(ROOT/'cases'/(key+'.json'))] = digest(ROOT/'cases'/(key+'.json'))
        with np.load(record['file'], allow_pickle=False) as z:
            d = {k: z[k] for k in z.files}
        arrays[key] = d
        assert len(record['integrations']) == 27 and len(record['canonical_sampling']) == 4
        max_batch_roundoff = max(max_batch_roundoff, *(v['relative_roundoff'] for v in record['canonical_sampling']))
        assert max_batch_roundoff < 1e-13
        with np.load(j['source_arrays'], allow_pickle=False) as old:
            np.testing.assert_array_equal(d['input_times'][::8], old['times'])
            for v in variants:
                np.testing.assert_array_equal(d['source_'+v][::8], old[v][:, :, record['source_records'][v]['change']['target']])
        e = dict(solver_log=0., replay_log=0., input_refinement_log=0., interpolation_log=0.)
        for initial in ('N_high', 'G_high', 'self'):
            values = {r: d[initial+'__'+r] for r in recipes}
            for r, y in values.items():
                assert np.all(np.isfinite(y)) and np.all(y > 0)
                expected = p['initials'][initial] if initial != 'self' else d['source_Radau_tighter'][0, :2]
                np.testing.assert_array_equal(y[0], expected)
                assert record['integrations'][initial+'__'+r]['minimum_internal'] > 0
                if initial == 'self':
                    e['replay_log'] = max(e['replay_log'], error(y, d['source_Radau_tighter'][::8, :2]))
            for spacing in (1, 2):
                for u, v in itertools.combinations(variants, 2):
                    e['solver_log'] = max(e['solver_log'], error(values[f'pchip_{spacing}_{u}'], values[f'pchip_{spacing}_{v}']))
            for v in variants:
                e['input_refinement_log'] = max(e['input_refinement_log'], error(values['pchip_1_'+v], values['pchip_2_'+v]))
            e['interpolation_log'] = max(e['interpolation_log'], error(values[primary], values['linear_1_Radau_tighter']))
            for lo, hi in ((.15, .85), (.2, .8), (.25, .75)):
                calculated = [labels(values[r], lo, hi) for r in recipes]
                recorded = a['cases'][key]['profiles'][initial][f'{lo:g}/{hi:g}']
                assert recorded['endpoint'] == calculated[0][-1]
                assert recorded['endpoint_agreement'] == all(x[-1] == calculated[0][-1] for x in calculated)
                assert recorded['trajectory_agreement'] == all(np.array_equal(x, calculated[0]) for x in calculated)
                assert recorded['retained_throughout'] == all(np.all(x == x[0]) for x in calculated)
        e['source_solver_log'] = max(error(d['source_'+u], d['source_'+v]) for u, v in itertools.combinations(variants, 2))
        assert e == a['cases'][key]['errors']
        assert all(value < p['config']['limits'].get(name, p['config']['limits']['solver_log']) for name, value in e.items())
        errors[key] = e
    def scores(y, t):
        q = np.log(y[:, 0])-np.log(y[:, 1]); mask = t >= t[-1]-1.-1e-12
        return np.array([q[-1], np.sum((q[mask][1:]+q[mask][:-1])*np.diff(t[mask])/2)])
    for family in ('state_separations', 'input_effects'):
        for row in a[family]:
            b, recipient = row['branch'], row['recipient']; values = {}
            terms = ([(row['stage'], 'N_high', 1), (row['stage'], 'G_high', -1)]
                     if family == 'state_separations' else [('daughters', row['initial'], 1), ('mothers', row['initial'], -1)])
            for clock in ('fine', 'refined'):
                values[clock] = np.array([sum(sign*scores(arrays[f'{stage}_{b}_{clock}_{recipient}'][initial+'__'+r],
                    arrays[f'{stage}_{b}_{clock}_{recipient}']['times']) for stage, initial, sign in terms) for r in recipes])
            numerical = np.maximum(np.ptp(values['fine'], axis=0), np.ptp(values['refined'], axis=0))
            clock_diff = np.max(abs(values['fine']-values['refined']), axis=0)
            bound = np.maximum(.01, 5*np.maximum(numerical, clock_diff))
            all_values = np.r_[values['fine'], values['refined']]
            for i, name in enumerate(('endpoint', 'last_unit_mean')):
                for clock in ('fine', 'refined'):
                    assert abs(row[name][clock]-values[clock][recipes.index(primary), i]) < 1e-12
                assert abs(row[name]['resolution_bound']-bound[i]) < 1e-12
                assert row[name]['resolved'] == (np.all(all_values[:, i] > bound[i]) or np.all(all_values[:, i] < -bound[i]))
    clock_errors = {}
    for stage, branch, recipient in itertools.product(('mothers', 'daughters'), ('control', 'combined'), ('N_high', 'G_high')):
        fine = f'{stage}_{branch}_fine_{recipient}'; refined = f'{stage}_{branch}_refined_{recipient}'
        clock_errors[fine] = max(error(arrays[fine][initial+'__'+r], arrays[refined][initial+'__'+r])
                                 for initial in ('N_high', 'G_high') for r in recipes)
    assert clock_errors == a['source_clock_errors'] and max(clock_errors.values()) < .01
    summary = dict(passed=True, complete=True, reviewed_utc=datetime.now(timezone.utc).isoformat(),
        independent_histories=[1101], new_histories=0, input_cases=16, integrations=496,
        protocol_sha256=digest(ROOT/'protocol.json'), assessment_sha256=digest(ROOT/'assessment.json'),
        verified_hashes=hashes, max_batch_roundoff=max_batch_roundoff,
        maxima={k: max(e[k] for e in errors.values()) for k in next(iter(errors.values()))},
        source_clock_log=max(clock_errors.values()),
        audit_script_sha256=digest(__file__), seconds=status['seconds'])
    write(REPO/'docs/common_ligand_review.json', summary)
    write(REPO/'docs/common_ligand_assessment.json', a)
    figure(arrays)
    print(json.dumps({k: v for k, v in summary.items() if k != 'verified_hashes'}, indent=2))


def figure(data):
    fig, axes = plt.subplots(2, 2, figsize=(10, 6), sharex=True, constrained_layout=True)
    colors = dict(mothers='#7C4D9A', daughters='#007F83')
    for col, branch in enumerate(('control', 'combined')):
        axes[0, col].set_title('Feedback off' if branch == 'control' else 'Combined mechanics feedback')
        for stage in ('mothers', 'daughters'):
            d = data[f'{stage}_{branch}_refined_G_high']; color = colors[stage]
            axes[0, col].plot(d['input_times'], d['source_Radau_tighter'][:, 2], color=color, label=stage.capitalize())
            for initial, style in (('N_high', '-'), ('G_high', '--')):
                y = d[initial+'__pchip_1_Radau_tighter']
                axes[1, col].plot(d['times'], np.log(y[:, 0]/y[:, 1]), color=color, ls=style)
        axes[0, col].set_ylabel('Imposed ligand F(t)')
        axes[1, col].set_ylabel('Intracellular log(N/G)')
        axes[1, col].set_xlabel('Time after state transfer (model units)')
        for row in (0, 1):
            axes[row, col].spines[['top', 'right']].set_visible(False)
            axes[row, col].grid(alpha=.15)
    axes[0, 0].legend(frameon=False)
    axes[1, 0].legend(handles=[Line2D([0], [0], color='#333333', label='Same N-high initial state'),
        Line2D([0], [0], color='#333333', ls='--', label='Same G-high initial state')], frameon=False, loc='center right')
    fig.suptitle('Common ligand input preserves an initial-state difference over 12 units\n'
                 'Selected G-high recipient environment (family 23), reused history 1101', fontsize=12)
    for suffix in ('png', 'pdf'):
        fig.savefig(Path(__file__).with_name('common-ligand.'+suffix), dpi=180)
    plt.close(fig)


if __name__ == '__main__':
    main()
