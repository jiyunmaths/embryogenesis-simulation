"""Plot saved conservative-partition outcomes; no new scientific calculations.

The experimental units remain preparations. Daughter/family summaries are
descriptive nested measurements, with the original maternal denominator fixed.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np


ARM_LABELS = {'undivided': 'Undivided', 'copied': 'Copied',
              'partitioned': 'Partitioned'}
ARM_COLORS = {'undivided': '#5b6570', 'copied': '#1768ac',
              'partitioned': '#d06b22'}
FAMILY_COLORS = ['#2b9b83', '#e1ab42', '#b5bcc4']


def _mean_se(values, axis=0):
    values = np.asarray(values, float)
    mean = values.mean(axis)
    n = values.shape[axis]
    se = values.std(axis, ddof=1)/np.sqrt(n) if n > 1 else np.zeros_like(mean)
    return mean, se


def _status(result, audit):
    qualified = bool(result.get('numerical_pass') and audit.get('qualified'))
    return qualified, ('Numerically qualified' if qualified else
                       'PROVISIONAL: numerical qualification incomplete')


def _decorate(ax):
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(axis='y', color='#dfe3e8', lw=.6, alpha=.8)


def _save(fig, root, name):
    fig.savefig(root/(name+'.png'), dpi=180, bbox_inches='tight')
    fig.savefig(root/(name+'.svg'), bbox_inches='tight')
    plt.close(fig)


def _lookup(cfg, result):
    rows = result['outcomes']
    values = {(o['population_id'], o['arm'], o['method']): o for o in rows}
    expected = {(p, a, m) for p in result['population_ids']
                for a in cfg['arms'] for m in cfg['methods']}
    if len(rows) != len(expected) or set(values) != expected:
        raise ValueError('Incomplete or duplicated saved preparation/arm/method outcomes')
    return values


def _family_fractions(row, key):
    counts = np.asarray(row[key])
    sizes = np.asarray(row['family_sizes'])
    return np.array([(counts == sizes).mean(),
                     ((counts > 0) & (counts < sizes)).mean(),
                     (counts == 0).mean()])


def _family_panel(ax, cfg, result, lookup, field, title):
    populations = result['population_ids']
    methods = cfg['methods']
    width = .34
    for ai, arm in enumerate(cfg['arms']):
        for mi, method in enumerate(methods):
            values = np.array([_family_fractions(lookup[(p, arm, method)], field)
                               for p in populations])
            mean, se = _mean_se(values)
            x = ai+(mi-.5)*.38
            base = 0.
            for ci, color in enumerate(FAMILY_COLORS):
                ax.bar(x, mean[ci], bottom=base, width=width,
                       color=color, edgecolor='white', lw=.6,
                       hatch='//' if method == 'BDF' else None)
                base += mean[ci]
            ax.errorbar(x, mean[0], yerr=se[0], color='#26313b',
                        capsize=2., marker='_', ms=5., lw=.9)
    ax.set_xticks(np.arange(len(cfg['arms'])),
                  [ARM_LABELS[a] for a in cfg['arms']])
    ax.set_ylim(-.015, 1.055)
    ax.set_ylabel(f"Fraction of {cfg['cells']} maternal families")
    ax.set_title(title+'\nHatched BDF left; solid Radau right',
                 fontsize=10.5, loc='left')
    _decorate(ax)


def transmission_figure(cfg, result, audit, cases, root):
    lookup = _lookup(cfg, result)
    primary = 'Radau'
    populations = result['population_ids']
    P = len(populations)
    fig, axes = plt.subplots(2, 2, figsize=(12.7, 10.2))
    qualified, status = _status(result, audit)
    fig.suptitle('Transmission of mature profiles after one conservative partition',
                 fontsize=15.5, y=.995)
    fig.text(.5, .946, status, ha='center', fontsize=11,
             color='#266f53' if qualified else '#a33324')
    _family_panel(axes[0, 0], cfg, result, lookup, 'family_band_counts',
                  'Source band at both observations')
    _family_panel(axes[0, 1], cfg, result, lookup, 'family_retained_counts',
                  'Source band + closeness to undivided profile')
    ax = axes[1, 0]
    fractions = cfg['daughter_capacities']
    maximum_distances = {}
    for arm in ['copied', 'partitioned']:
        maximum_distances[arm] = max(
            float(np.max(lookup[(p, arm, primary)]['cell_rms_vs_undivided']))
            for p in populations)
        for di, capacity in enumerate(fractions):
            per = []
            for p in populations:
                row = lookup[(p, arm, primary)]
                c = cases[(p, arm, primary)]['capacities']
                selected = np.isclose(c, capacity, rtol=0., atol=1e-14)
                if selected.sum() != cfg['cells']:
                    raise ValueError('Unexpected daughter capacity classes')
                per.append(np.asarray(row['cell_rms_vs_undivided'])[:, selected].mean(-1))
            mean, se = _mean_se(per)
            ax.errorbar(cfg['readout_times'], mean, yerr=se,
                        color=ARM_COLORS[arm], ls='-' if di == 0 else '--',
                        marker='o' if di == 0 else 's', ms=5., lw=1.6,
                        markerfacecolor=ARM_COLORS[arm] if di == 0 else 'white',
                        capsize=3.)
    ax.axhline(cfg['limits']['profile_GN_distance'], color='#747f89',
               ls=':', lw=1.)
    ax.text(.03, .83,
            'Maximum individual distance at either readout:\n'
            f"copied {maximum_distances['copied']:.3g}; "
            f"partitioned {maximum_distances['partitioned']:.3g}\n"
            f"Dotted line: criterion {cfg['limits']['profile_GN_distance']:g}",
            transform=ax.transAxes, ha='left', va='top', fontsize=8.3,
            color='#4a535c')
    ax.set_ylim(bottom=0.)
    ax.set_xticks(cfg['readout_times'])
    ax.set_xlabel('Elapsed model time')
    ax.set_ylabel('Normalized daughter G/N RMS distance')
    ax.set_title('Distance from corresponding undivided mother\nRadau; cohort mean ± SE',
                 fontsize=10.5, loc='left')
    _decorate(ax)
    ax = axes[1, 1]
    source_count = result['source_opposing_count']
    for ai, arm in enumerate(cfg['arms']):
        for mi, method in enumerate(cfg['methods']):
            count = sum(lookup[(p, arm, method)]['retained_opposing'] for p in populations)
            x = ai+(mi-.5)*.36
            ax.bar(x, count, width=.31, color=ARM_COLORS[arm],
                   alpha=.55 if method == 'BDF' else 1.,
                   edgecolor=ARM_COLORS[arm], hatch='//' if method == 'BDF' else None)
            ax.text(x, count+.25, str(count), ha='center', fontsize=8.8)
    ax.axhline(source_count, color='#747f89', ls=':', lw=1.)
    ax.set_xticks(np.arange(len(cfg['arms'])),
                  [ARM_LABELS[a] for a in cfg['arms']])
    ax.set_ylim(0., P+2.6)
    ax.set_ylabel(f'Retained opposing preparations / {P}')
    ax.set_title(f'Primary denominator: all {P} preparations\n'
                 f'Conditional denominator: {source_count} source patterns',
                 loc='left', fontsize=10.5)
    _decorate(ax)
    handles = [Patch(facecolor=c, label=l) for c, l in zip(FAMILY_COLORS,
                ['All family members retain', 'One of two daughters retains',
                 'No family member retains'])]
    handles += [Line2D([], [], color=ARM_COLORS[a], lw=2, label=ARM_LABELS[a])
                for a in ['copied', 'partitioned']]
    handles += [Line2D([], [], color='#4a535c', ls=style, marker=marker,
                       label=f'Daughter capacity {capacity:g}')
                for capacity, style, marker in zip(fractions, ['-', '--'], ['o', 's'])]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.5, .075),
               ncol=3, frameon=False, fontsize=8.8)
    fig.text(.5, .013,
             f"Families are the original {cfg['cells']} mothers per preparation; undivided families "
             'contain one cell, divided families two. Black bars show SE for full-family retention.\n'
             f"All {P} reused preparations remain the cohort units; daughters, methods and arms "
             'are nested measurements. Opposing counts require ≥2 all-N and ≥2 all-G families.\n'
             'Copied equivalence is expected algebraically. Profile transmission under this mapping '
             'does not establish autonomous memory or biological inheritance.',
             ha='center', va='bottom', fontsize=8.2)
    fig.tight_layout(rect=(0., .24, 1., .92), h_pad=2.7, w_pad=2.4)
    _save(fig, root, 'profile-partition-transmission')


def ligand_figure(cfg, result, audit, cases, root):
    lookup = _lookup(cfg, result)
    populations = result['population_ids']
    primary = 'Radau'
    P = len(populations)
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 5.9))
    qualified, status = _status(result, audit)
    fig.suptitle('Conserved partition changes nonlinear secretion and the shared signal',
                 fontsize=15., y=.995)
    fig.text(.5, .91, status, ha='center', fontsize=11,
             color='#266f53' if qualified else '#a33324')
    ax = axes[0]
    jitter = np.linspace(-.14, .14, P)
    for ai, arm in enumerate(cfg['arms']):
        values = np.array([lookup[(p, arm, primary)]['initial_source_rate_relative_change']
                           for p in populations])*100.
        mean, se = _mean_se(values)
        ax.scatter(ai+jitter, values, color=ARM_COLORS[arm], s=13., alpha=.6)
        ax.errorbar(ai, mean, yerr=se, color='#26313b', marker='D',
                    ms=5., capsize=5., lw=1.4)
    ax.axhline(0., color='#747f89', lw=.8)
    ax.set_xticks(np.arange(len(cfg['arms'])),
                  [ARM_LABELS[a] for a in cfg['arms']], rotation=20)
    ax.set_ylabel('Initial total secretion change (%)')
    ax.set_title('All preparation-level source changes', fontsize=10.5, loc='left')
    _decorate(ax)
    native = np.array([cases[(p, 'undivided', primary)]['signal'] for p in populations])
    times = np.asarray(cases[(populations[0], 'undivided', primary)]['times'])
    for ai, arm in enumerate(cfg['arms']):
        F = np.array([cases[(p, arm, primary)]['signal'] for p in populations])
        if F.shape != native.shape:
            raise ValueError('Mismatched saved ligand sample grids')
        for ax, values in [(axes[1], F), (axes[2], F-native)]:
            mean, se = _mean_se(values)
            ax.plot(times, mean, color=ARM_COLORS[arm],
                    ls='--' if arm == 'copied' else '-', lw=1.7)
            ax.fill_between(times, mean-se, mean+se,
                            color=ARM_COLORS[arm], alpha=.11)
    axes[1].set_title('Full finite shared-pool dynamics', fontsize=10.5, loc='left')
    axes[1].set_ylabel('Endogenous ligand concentration F')
    axes[2].set_title('Matched difference from undivided', fontsize=10.5, loc='left')
    axes[2].set_ylabel('Ligand concentration difference')
    axes[2].axhline(0., color='#747f89', lw=.8)
    for ax in axes[1:]:
        ax.set_xlabel('Elapsed model time')
        _decorate(ax)
    fig.legend(handles=[Line2D([], [], color=ARM_COLORS[a],
               ls='--' if a == 'copied' else '-', lw=2, label=ARM_LABELS[a])
               for a in cfg['arms']], loc='lower center',
               bbox_to_anchor=(.5, .105), ncol=3, frameon=False, fontsize=9.)
    fig.text(.5, .02,
             f"Radau visualization; BDF/Radau agreement is independently audited. Mean ± SE across {P} reused preparations.\n"
             f"Total effective capacity remains {cfg['cells']}; endogenous ligand amount and inherited budgets "
             'are unchanged at division. Copied trajectories should overlap undivided.\n'
             'Equal G/N/R amount proxies in unequal capacities alter concentrations and nonlinear secretion; '
             'the signal is not clamped or reset. No independent lineage-memory mechanism is added.',
             ha='center', va='bottom', fontsize=8.4)
    fig.tight_layout(rect=(0., .22, 1., .84), w_pad=2.1)
    _save(fig, root, 'profile-partition-ligand')


def plot(root):
    root = Path(root)
    cfg = json.loads((root/'registration.json').read_text())
    result = json.loads((root/'result.json').read_text())
    if not result.get('complete'):
        raise ValueError('A completed saved result is required')
    audit_path = root/'independent_audit.json'
    audit = json.loads(audit_path.read_text()) if audit_path.exists() else {}
    cases = {}
    for row in result['outcomes']:
        if row['method'] == 'Radau':
            with np.load(root/'cases'/(row['key']+'.npz'), allow_pickle=False) as z:
                cases[(row['population_id'], row['arm'], row['method'])] = {
                    key: z[key] for key in ['times', 'signal', 'capacities']}
    transmission_figure(cfg, result, audit, cases, root)
    ligand_figure(cfg, result, audit, cases, root)
    return dict(root=str(root), qualified=_status(result, audit)[0],
                figures=['profile-partition-transmission', 'profile-partition-ligand'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', required=True)
    print(json.dumps(plot(parser.parse_args().root)))
