"""Plot the registered communication-context by one-division comparison.

Reads completed saved summaries only. No trajectories, fits, cohort selection
or change to the observation model. Shared controls remain explicitly reused.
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


CONTEXTS = ['shared', 'local']
ARMS = ['undivided', 'divided']
COLORS = {'shared': '#1768ac', 'local': '#bc5b26'}
BANDS = ['N band', 'G band', 'Coexpressing', 'Other']
CONTRASTS = [
    ('shared_divided_minus_undivided', 'Division effect: shared'),
    ('local_divided_minus_undivided', 'Division effect: local'),
    ('local_minus_shared_undivided', 'Local − shared: undivided'),
    ('local_minus_shared_divided', 'Local − shared: divided'),
    ('difference_of_differences', 'Interaction: local − shared division effects'),
]


def _status(result, audit):
    qualified = bool(result.get('numerical_pass') and audit.get('qualified'))
    return qualified, ('Numerically qualified' if qualified else
                       'PROVISIONAL: numerical qualification incomplete')


def _mean_se(value, axis):
    value = np.asarray(value, float)
    n = value.shape[axis]
    return value.mean(axis), (value.std(axis, ddof=1)/np.sqrt(n)
                             if n > 1 else np.zeros_like(value.mean(axis)))


def _decorate(ax):
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(axis='y', color='#dfe3e8', lw=.6, alpha=.8)


def _save(fig, root, name):
    fig.savefig(root/(name+'.png'), dpi=180, bbox_inches='tight')
    fig.savefig(root/(name+'.svg'), bbox_inches='tight')
    plt.close(fig)


def _arm_style(arm, ri):
    return dict(ls='-' if arm == 'undivided' else '--',
                marker='o' if ri == 0 else 's',
                markerfacecolor=None if ri == 0 else 'white',
                lw=1.5, ms=4.4)


def _legend(contexts=True, raw=False):
    handles = []
    if contexts:
        handles += [Line2D([], [], color=COLORS[c], lw=2,
                           label=c.capitalize()+(' (reused)' if c == 'shared' else ' (new)'))
                    for c in CONTEXTS]
    handles += [Line2D([], [], color='#4a535c', ls='-', label='Undivided: 16'),
                Line2D([], [], color='#4a535c', ls='--', label='Divided: 16 → 32'),
                Line2D([], [], color='#4a535c', ls='none', marker='o', label='Fine h'),
                Line2D([], [], color='#4a535c', ls='none', marker='s',
                       markerfacecolor='white', label='Coarse 2h')]
    if raw:
        handles += [Line2D([], [], color='#4a535c', ls='none', marker='x',
                           label='Raw cell fraction: h'),
                    Line2D([], [], color='#4a535c', ls='none', marker='+',
                           label='Raw cell fraction: 2h')]
    return handles


def _core(result, context, arm):
    return result['contexts'][context]['readouts'][arm]


def _validate(cfg, result):
    shape = (2, len(cfg['readout_times']), cfg['populations'], 4)
    for context in CONTEXTS:
        for arm in ARMS:
            core = _core(result, context, arm)
            for key in ['capacity_fractions', 'unweighted_fractions']:
                x = np.asarray(core[key], float)
                if x.shape != shape or not np.isfinite(x).all():
                    raise ValueError('Unexpected saved fraction shape/content: '+context+'/'+arm+'/'+key)
            retained = np.asarray(core['retained_capacity'], bool)
            pre = np.asarray(core['preexisting'], bool)
            maintained = np.asarray(core['maintenance'], bool)
            new = np.asarray(core['new_formation'], bool)
            if retained.shape != (2, cfg['populations']) or pre.shape != retained.shape:
                raise ValueError('Unexpected retained/pre-event shape')
            if not np.array_equal(maintained | new, retained) or (maintained & new).any():
                raise ValueError('Conditional categories do not partition retention')
            if not np.array_equal(maintained, pre & retained) or not np.array_equal(new, ~pre & retained):
                raise ValueError('Conditional categories disagree with eligibility')
        if not np.array_equal(_core(result, context, 'undivided')['preexisting'],
                              _core(result, context, 'divided')['preexisting']):
            raise ValueError('Within-context pre-event flags must share a prefix')
    for name, _ in CONTRASTS:
        if len(result['contrasts'][name]) != 2:
            raise ValueError('Both steps required for contrast '+name)


def profile_figure(cfg, result, audit, root):
    fig, axes = plt.subplots(4, 2, figsize=(11.6, 12.8), sharex=True, sharey=True)
    qualified, status = _status(result, audit)
    fig.suptitle('Profile formation with shared or local endogenous ligand', fontsize=16, y=.996)
    fig.text(.5, .964, status, ha='center', fontsize=11,
             color='#266f53' if qualified else '#a33324')
    for ci, context in enumerate(CONTEXTS):
        for band in range(4):
            ax = axes[band, ci]
            for arm in ARMS:
                core = _core(result, context, arm)
                mean, se = _mean_se(core['capacity_fractions'], 2)
                raw = np.asarray(core['unweighted_fractions']).mean(2)
                for ri in range(2):
                    style = _arm_style(arm, ri)
                    if ri == 0:
                        style['markerfacecolor'] = COLORS[context]
                    ax.errorbar(cfg['readout_times'], mean[ri, :, band], yerr=se[ri, :, band],
                                color=COLORS[context], capsize=2, **style)
                    ax.plot(cfg['readout_times'], raw[ri, :, band], color=COLORS[context],
                            marker='x' if ri == 0 else '+', ls='none', ms=7, alpha=.7)
            title = BANDS[band]
            if band == 0:
                title = context.capitalize()+(' (qualified controls reused)' if context == 'shared' else ' (new local runs)')+'\n'+title
            ax.set_title(title, fontsize=10.8, loc='left')
            ax.set_ylim(-.035, 1.035)
            ax.set_yticks([0, .25, .5, .75, 1.])
            ax.set_xticks(cfg['readout_times'])
            if ci == 0:
                ax.set_ylabel('Mean capacity fraction')
            if band == 3:
                ax.set_xlabel('Elapsed model time')
            _decorate(ax)
    fig.legend(handles=_legend(contexts=False, raw=True), loc='lower center',
               bbox_to_anchor=(.5, .072), ncol=3, fontsize=8.8, frameon=False)
    fig.text(.5, .012,
             f"Connected markers: capacity fractions, mean ± SE across all {cfg['populations']} reused preparations; "
             'crosses: unweighted cell fractions averaged per preparation.\n'
             f"Total capacity {cfg['cells']}; split at {cfg['division_time']:g} into 0.45/0.55 daughters; "
             f"noise stops at {cfg['noise_stop']:g}. h={cfg['fine_step']:g}, 2h={2*cfg['fine_step']:g}.\n"
             'Local communication changes both source mixing and finite exchange. Bands are regulatory profiles, '
             'not calibrated lineages. Cells and arms are nested measurements.',
             fontsize=8.3, ha='center', va='bottom')
    fig.tight_layout(rect=(0, .135, 1, .948), h_pad=1.6, w_pad=2)
    _save(fig, root, 'growing-local-formation-profiles')


def effects_figure(cfg, result, audit, root):
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 11.1))
    qualified, status = _status(result, audit)
    fig.suptitle('Preparation-level formation, maintenance and context effects', fontsize=16, y=.995)
    fig.text(.5, .952, status, ha='center', fontsize=11,
             color='#266f53' if qualified else '#a33324')
    P = cfg['populations']
    times = np.r_[cfg['division_time'], cfg['readout_times']]
    ax = axes[0, 0]
    for context in CONTEXTS:
        for arm in ARMS:
            core = _core(result, context, arm)
            pre = np.asarray(core['preexisting'], bool)
            post = np.asarray(core['capacity_opposing'], bool)
            counts = np.concatenate([pre[:, None].sum(-1), post.sum(-1)], axis=1)
            for ri in range(2):
                style = _arm_style(arm, ri)
                if ri == 0:
                    style['markerfacecolor'] = COLORS[context]
                ax.plot(times, counts[ri], color=COLORS[context], **style)
    ax.axvline(cfg['division_time'], color='#aab2ba', ls=':', lw=.8)
    ax.axvline(cfg['noise_stop'], color='#aab2ba', ls=':', lw=.8)
    ax.set_ylim(0, P+1.5)
    ax.set_xticks(times)
    ax.set_ylabel(f'Capacity-opposing preparations / {P}')
    ax.set_xlabel('Registered observations; not exact onset times')
    ax.set_title('N capacity ≥ 2 and G capacity ≥ 2\nTime-50 point uses the pre-event 40–50 window',
                 fontsize=10.7, loc='left')
    _decorate(ax)

    ax = axes[0, 1]
    outcome_colors = ['#2b9b83', '#9a6eb0', '#c0c6cd']
    labels = []
    eligibilities = []
    for ci, context in enumerate(CONTEXTS):
        pre = np.asarray(_core(result, context, 'undivided')['preexisting'], bool).sum(-1)
        eligibilities.append(f'{context.capitalize()} pre/non-pre h: {pre[0]}/{P-pre[0]}; '
                             f'2h: {pre[1]}/{P-pre[1]}')
        for ai, arm in enumerate(ARMS):
            core = _core(result, context, arm)
            retained = np.asarray(core['retained_capacity'], bool)
            maintained = np.asarray(core['maintenance'], bool)
            new = np.asarray(core['new_formation'], bool)
            x = ci*2+ai
            labels.append(context.capitalize()+'\n'+('16' if arm == 'undivided' else '16 → 32'))
            for ri in range(2):
                counts = [maintained[ri].sum(), new[ri].sum(), (~retained[ri]).sum()]
                xpos = x+(ri-.5)*.37
                bottom = 0
                for count, color in zip(counts, outcome_colors):
                    ax.bar(xpos, count, width=.33, bottom=bottom, color=color,
                           edgecolor='white', lw=.6, hatch=None if ri == 0 else '//')
                    if count:
                        ax.text(xpos, bottom+count/2, str(count), ha='center', va='center', fontsize=8.1)
                    bottom += count
    ax.set_xticks(range(4), labels, fontsize=8.9)
    ax.set_ylim(0, P+1)
    ax.set_ylabel(f'Preparation count / {P}')
    ax.set_title('Retained at all 100/150/200 windows: h left; 2h hatched\n'+
                 '\n'.join(eligibilities), fontsize=9.5, loc='left')
    _decorate(ax)

    ax = axes[1, 0]
    for ci, (key, label) in enumerate(CONTRASTS):
        for ri, contrast in enumerate(result['contrasts'][key]):
            y = ci+(ri-.5)*.22
            color = '#1768ac' if ri == 0 else '#bc5b26'
            ax.errorbar(contrast['mean'], y, xerr=contrast['standard_error'],
                        marker='o' if ri == 0 else 's', markerfacecolor=color if ri == 0 else 'white',
                        color=color, ms=5, capsize=3, ls='none')
            text = 'resolved' if contrast['resolved'] else 'unresolved'
            ax.text(1.10, y, text, fontsize=7.8, ha='left', va='center')
    ax.axvline(0, color='#56616c', lw=.8)
    for x in [-.25, .25]:
        ax.axvline(x, color='#aab2ba', lw=.8, ls=':')
    ax.set_yticks(range(5), [label for _, label in CONTRASTS], fontsize=8.1)
    ax.invert_yaxis()
    ax.set_xlim(-2.08, 2.08)
    ax.set_xticks([-2, -1, 0, 1, 2])
    ax.set_xlabel('Paired retained-profile contrast (± SE); h blue, 2h orange')
    ax.set_title('Five fixed contrasts: all preparations paired\nResolved requires |mean| ≥ 0.25 and |mean| > 2 SE',
                 fontsize=10.4, loc='left')
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(axis='x', color='#dfe3e8', lw=.6)

    ax = axes[1, 1]
    for context in CONTEXTS:
        for arm in ARMS:
            sd = np.asarray(_core(result, context, arm)['weighted_cell_GN_sd'], float)
            mean, se = _mean_se(np.sqrt((sd**2).mean(-1)), 2)
            for ri in range(2):
                style = _arm_style(arm, ri)
                if ri == 0:
                    style['markerfacecolor'] = COLORS[context]
                ax.errorbar(cfg['readout_times'], mean[ri], yerr=se[ri],
                            color=COLORS[context], capsize=2, **style)
    ax.set_ylim(bottom=0)
    ax.set_xticks(cfg['readout_times'])
    ax.set_ylabel('Within-preparation G/N dispersion (mean ± SE)')
    ax.set_xlabel('Elapsed model time')
    ax.set_title('Continuous contrast without activity-band thresholds\nRMS of normalized G and N capacity-weighted SDs',
                 fontsize=10.5, loc='left')
    _decorate(ax)

    handles = _legend()+[Patch(facecolor=c, label=l) for c, l in zip(outcome_colors,
        ['Pre-existing + retained', 'Newly observed + retained', 'Not retained at all three windows'])]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.5, .081),
               ncol=3, fontsize=8.6, frameon=False)
    mismatch = []
    for context in CONTEXTS:
        m = result['contexts'][context]['mismatches']
        mismatch.append(f"{context}: {len(m['cell_bands'])} cell bands, "
                        f"{len(m['capacity_opposing'])} opposing, "
                        f"{len(m['retained_preparations'])} retained, {len(m['prewindow_bands'])} pre-event bands")
    fig.text(.5, .012,
             'Cross-step mismatch entries — '+ '; '.join(mismatch)+'.\n'
             f'{P} reused preparations; shared controls are reused, not new runs. '
             'Pre-existing eligibility is context-specific; the conditional subsets need not match.\n'
             'Local division changes transport discretization and capacity-scaled fluctuations; '
             'this does not isolate mechanical cleavage. Neither local graph has an unstable linear mode at the uniform root.',
             ha='center', va='bottom', fontsize=8.1)
    fig.tight_layout(rect=(0, .235, 1, .925), h_pad=2.9, w_pad=3)
    _save(fig, root, 'growing-local-formation-effects')


def plot(root):
    root = Path(root)
    cfg = json.loads((root/'registration.json').read_text())
    result = json.loads((root/'result.json').read_text())
    if not result.get('complete'):
        raise ValueError('A completed saved result is required')
    audit_path = root/'independent_audit.json'
    audit = json.loads(audit_path.read_text()) if audit_path.exists() else {}
    _validate(cfg, result)
    profile_figure(cfg, result, audit, root)
    effects_figure(cfg, result, audit, root)
    return root


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', required=True)
    args = parser.parse_args()
    print(plot(args.root))
