"""Plot completed saved division-noise/transport controls; no integrations."""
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


ARMS = ['geo_capacity', 'geo_fixed', 'parent_capacity', 'parent_fixed']
COLORS = {'geometric': '#1768ac', 'parent_rate': '#bc5b26'}
BANDS = ['N band', 'G band', 'Coexpressing', 'Other']
CONTRASTS = [
    ('geo_capacity_minus_fixed', 'Noise effect: geometric'),
    ('parent_capacity_minus_fixed', 'Noise effect: parent-rate'),
    ('capacity_geo_minus_parent', 'Transport effect: capacity-scaled noise'),
    ('fixed_geo_minus_parent', 'Transport effect: unit-capacity noise'),
    ('noise_by_transport_interaction', 'Interaction: geometric − parent noise effects')]


def _status(result, audit):
    qualified = bool(result.get('numerical_pass') and audit.get('qualified'))
    return qualified, ('Numerically qualified' if qualified else
                       'PROVISIONAL: numerical qualification incomplete')


def _core(result, arm):
    return result['readouts'][arm]


def _mean_se(value, axis):
    value = np.asarray(value, float)
    return value.mean(axis), value.std(axis, ddof=1)/np.sqrt(value.shape[axis])


def _style(cfg, arm, ri):
    settings = cfg['arm_settings'][arm]
    color = COLORS[settings['transport']]
    return dict(color=color, ls='-' if settings['noise'] == 'capacity' else '--',
                marker='o' if ri == 0 else 's', ms=4.7, lw=1.5,
                markerfacecolor=color if ri == 0 else 'white')


def _legend(raw=False):
    handles = [Line2D([], [], color=COLORS[t], label=l, lw=2)
               for t, l in [('geometric', 'Geometric local ring'),
                            ('parent_rate', 'Parent-rate conservative control')]]
    handles += [Line2D([], [], color='#4a535c', ls='-', label='Capacity-scaled noise'),
                Line2D([], [], color='#4a535c', ls='--', label='Unit-capacity noise'),
                Line2D([], [], color='#4a535c', marker='o', ls='none', label='Fine h'),
                Line2D([], [], color='#4a535c', marker='s', ls='none',
                       markerfacecolor='white', label='Coarse 2h')]
    if raw:
        handles += [Line2D([], [], color='#4a535c', ls='none', marker='x',
                           label='Raw cell fraction: h'),
                    Line2D([], [], color='#4a535c', ls='none', marker='+',
                           label='Raw cell fraction: 2h')]
    return handles


def _decorate(ax):
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(axis='y', color='#dfe3e8', lw=.6, alpha=.8)


def _save(fig, root, name):
    fig.savefig(root/(name+'.png'), dpi=180, bbox_inches='tight')
    fig.savefig(root/(name+'.svg'), bbox_inches='tight')
    plt.close(fig)


def _validate(cfg, result):
    expected = (2, len(cfg['readout_times']), cfg['populations'], 4)
    for arm in ARMS:
        core = _core(result, arm)
        for key in ['capacity_fractions', 'unweighted_fractions']:
            value = np.asarray(core[key], float)
            if value.shape != expected or not np.isfinite(value).all():
                raise ValueError('Unexpected '+arm+'/'+key+' shape or content')
        retained = np.asarray(core['retained_capacity'], bool)
        pre = np.asarray(core['preexisting'], bool)
        if retained.shape != (2, cfg['populations']) or pre.shape != retained.shape:
            raise ValueError('Unexpected preparation flags')
        if not np.array_equal(core['maintenance'], pre & retained):
            raise ValueError('Maintenance does not match registered eligibility')
        if not np.array_equal(core['new_formation'], ~pre & retained):
            raise ValueError('Formation does not match registered eligibility')
        if not np.array_equal(core['preexisting'], _core(result, ARMS[0])['preexisting']):
            raise ValueError('All arms must share exact local pre-event eligibility')
    for name, _ in CONTRASTS:
        if len(result['contrasts'][name]) != 2:
            raise ValueError('Both step contrasts required')


def profile_figure(cfg, result, audit, root):
    fig, axes = plt.subplots(2, 2, figsize=(12.1, 9.2), sharex=True, sharey=True)
    qualified, status = _status(result, audit)
    fig.suptitle('Regulatory profiles after division: noise and transport controls', fontsize=15, y=.994)
    fig.text(.5, .947, status, ha='center', fontsize=11,
             color='#266f53' if qualified else '#a33324')
    for bi, ax in enumerate(axes.ravel()):
        for arm in ARMS:
            core = _core(result, arm)
            mean, se = _mean_se(core['capacity_fractions'], 2)
            raw = np.asarray(core['unweighted_fractions']).mean(2)
            for ri in range(2):
                style = _style(cfg, arm, ri)
                ax.errorbar(cfg['readout_times'], mean[ri, :, bi], yerr=se[ri, :, bi],
                            capsize=2, **style)
                ax.plot(cfg['readout_times'], raw[ri, :, bi], ls='none',
                        color=style['color'], marker='x' if ri == 0 else '+', ms=7, alpha=.6)
        ax.set_title(BANDS[bi], fontsize=11.5, loc='left')
        ax.set_ylim(-.035, 1.035)
        ax.set_yticks([0, .25, .5, .75, 1])
        ax.set_xticks(cfg['readout_times'])
        ax.set_xlabel('Elapsed model time')
        ax.set_ylabel('Mean capacity fraction')
        _decorate(ax)
    fig.legend(handles=_legend(raw=True), loc='lower center', bbox_to_anchor=(.5, .078),
               ncol=3, frameon=False, fontsize=8.3)
    fig.text(.5, .012,
             f"Capacity fractions: mean ± SE over all {cfg['populations']} reused preparations; crosses: mean raw cell fractions. "
             'All four arms divide at 50; total capacity remains 16.\n'
             'Geometric + capacity-scaled noise is a qualified reused arm; the other three continue its exact local prefix. '
             'Coexpressing/Other profiles remain visible.\n'
             'Unit-capacity noise changes daughter and family fluctuation strength; parent-rate transport is a non-geometric control. '
             'These bands are not calibrated identities.', ha='center', fontsize=8.1, va='bottom')
    fig.tight_layout(rect=(0, .205, 1, .925), h_pad=2, w_pad=2.3)
    _save(fig, root, 'division-mechanism-profiles')


def effects_figure(cfg, result, audit, root):
    fig, axes = plt.subplots(2, 2, figsize=(14.7, 11.2))
    qualified, status = _status(result, audit)
    fig.suptitle('Division mechanism controls: paired preparation-level effects', fontsize=16, y=.995)
    fig.text(.5, .950, status, ha='center', fontsize=11,
             color='#266f53' if qualified else '#a33324')
    P = cfg['populations']
    times = np.r_[cfg['division_time'], cfg['readout_times']]
    ax = axes[0, 0]
    for arm in ARMS:
        core = _core(result, arm)
        counts = np.concatenate([np.asarray(core['preexisting'], bool)[:, None].sum(-1),
                                 np.asarray(core['capacity_opposing'], bool).sum(-1)], axis=1)
        for ri in range(2):
            ax.plot(times, counts[ri], **_style(cfg, arm, ri))
    ax.axvline(cfg['noise_stop'], color='#aab2ba', ls=':', lw=.8)
    ax.set_xticks(times)
    ax.set_ylim(0, P+1.5)
    ax.set_ylabel(f'Capacity-opposing preparations / {P}')
    ax.set_xlabel('Registered observations; not exact onset')
    ax.set_title('N and G capacity each ≥ 2 out of total 16\nTime-50 point uses the exact common 40–50 window',
                 loc='left', fontsize=10.5)
    _decorate(ax)

    ax = axes[0, 1]
    outcome_colors = ['#2b9b83', '#9a6eb0', '#c0c6cd']
    labels = ['Geometric\ncapacity', 'Geometric\nunit', 'Parent-rate\ncapacity', 'Parent-rate\nunit']
    pre = np.asarray(_core(result, ARMS[0])['preexisting'], bool).sum(-1)
    for ai, arm in enumerate(ARMS):
        core = _core(result, arm)
        for ri in range(2):
            kept = np.asarray(core['retained_capacity'], bool)[ri]
            counts = [np.asarray(core['maintenance'])[ri].sum(),
                      np.asarray(core['new_formation'])[ri].sum(), (~kept).sum()]
            xpos = ai+(ri-.5)*.37
            bottom = 0
            for count, color in zip(counts, outcome_colors):
                ax.bar(xpos, count, width=.33, bottom=bottom, color=color,
                       edgecolor='white', lw=.6, hatch=None if ri == 0 else '//')
                if count:
                    ax.text(xpos, bottom+count/2, str(count), ha='center', va='center', fontsize=8.1)
                bottom += count
    ax.set_xticks(range(4), labels, fontsize=8.7)
    ax.set_ylim(0, P+1)
    ax.set_ylabel(f'Preparation count / {P}')
    ax.set_title('Retained at all 100/150/200 windows: h left; 2h hatched\n'
                 f'Common pre/non-pre eligibility h: {pre[0]}/{P-pre[0]}; '
                 f'2h: {pre[1]}/{P-pre[1]}', loc='left', fontsize=10.)
    _decorate(ax)

    ax = axes[1, 0]
    for ci, (key, label) in enumerate(CONTRASTS):
        for ri, contrast in enumerate(result['contrasts'][key]):
            y = ci+(ri-.5)*.22
            color = '#1768ac' if ri == 0 else '#bc5b26'
            ax.errorbar(contrast['mean'], y, xerr=contrast['standard_error'],
                        marker='o' if ri == 0 else 's', markerfacecolor=color if ri == 0 else 'white',
                        color=color, ms=5, capsize=3, ls='none')
            ax.text(1.11, y, 'resolved' if contrast['resolved'] else 'unresolved',
                    fontsize=7.8, va='center')
    ax.axvline(0, color='#56616c', lw=.8)
    for x in [-.25, .25]:
        ax.axvline(x, color='#aab2ba', ls=':', lw=.8)
    ax.set_yticks(range(5), [label for _, label in CONTRASTS], fontsize=8.)
    ax.invert_yaxis()
    ax.set_xlim(-2.08, 2.08)
    ax.set_xticks([-2, -1, 0, 1, 2])
    ax.set_xlabel('Paired retention contrast (± SE); h blue, 2h orange')
    ax.set_title('Five fixed contrasts; all preparations paired\nResolved requires |mean| ≥ 0.25 and |mean| > 2 SE',
                 loc='left', fontsize=10.5)
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(axis='x', color='#dfe3e8', lw=.6)

    ax = axes[1, 1]
    for arm in ARMS:
        sd = np.asarray(_core(result, arm)['weighted_cell_GN_sd'], float)
        mean, se = _mean_se(np.sqrt((sd**2).mean(-1)), 2)
        for ri in range(2):
            ax.errorbar(cfg['readout_times'], mean[ri], yerr=se[ri],
                        capsize=2, **_style(cfg, arm, ri))
    ax.set_ylim(bottom=0)
    ax.set_xticks(cfg['readout_times'])
    ax.set_xlabel('Elapsed model time')
    ax.set_ylabel('Within-preparation G/N dispersion (mean ± SE)')
    ax.set_title('Continuous contrast without band thresholds\nRMS of normalized G and N capacity-weighted SDs',
                 loc='left', fontsize=10.5)
    _decorate(ax)
    handles = _legend()+[Patch(facecolor=c, label=l) for c, l in zip(outcome_colors,
                ['Pre-existing + retained', 'Newly observed + retained', 'Not retained at all three windows'])]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.5, .082),
               ncol=3, frameon=False, fontsize=8.4)
    mismatch = result.get('mismatches', {})
    message = ', '.join(f'{len(value)} {key.replace("_", " ")}'
                        for key, value in mismatch.items() if isinstance(value, list))
    fig.text(.5, .012,
             'Cross-step mismatch entries: '+(message or 'see saved audit')+'.\n'
             f'{P} reused preparations; arms, sisters and timesteps are nested. '
             'Reused geometric/capacity results are not a new independent run.\n'
             'Noise and non-geometric transport controls are fixed interventions, not a calibrated biological division model. '
             'Individual cell states can remain timestep-sensitive despite agreement of aggregate retention.',
             ha='center', va='bottom', fontsize=8.1)
    fig.tight_layout(rect=(0, .23, 1, .925), h_pad=2.8, w_pad=3)
    _save(fig, root, 'division-mechanism-effects')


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
