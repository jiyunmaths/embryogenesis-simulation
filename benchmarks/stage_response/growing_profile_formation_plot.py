"""Plot saved profile formation during one capacity-conserving division.

No integrations, fits or new scientific cases. Preparation means precede
cohort summaries; cell-number changes do not change the replication unit.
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


COLORS = {'undivided': '#1768ac', 'divided': '#d06b22'}
LABELS = {'undivided': 'Undivided: 16 cells', 'divided': 'One division: 16 → 32'}
BANDS = ['N band', 'G band', 'Coexpressing', 'Other']


def _status(result, audit):
    qualified = bool(result.get('numerical_pass') and audit.get('qualified'))
    return qualified, ('Numerically qualified' if qualified else
                       'PROVISIONAL: numerical qualification incomplete')


def _mean_se(value, axis):
    value = np.asarray(value, float)
    mean = value.mean(axis)
    n = value.shape[axis]
    se = value.std(axis, ddof=1)/np.sqrt(n) if n > 1 else np.zeros_like(mean)
    return mean, se


def _decorate(ax):
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(axis='y', color='#dfe3e8', lw=.6, alpha=.8)


def _save(fig, root, name):
    fig.savefig(root/(name+'.png'), dpi=180, bbox_inches='tight')
    fig.savefig(root/(name+'.svg'), bbox_inches='tight')
    plt.close(fig)


def _legend(cfg, raw=False):
    handles = [Line2D([], [], color=COLORS[a], lw=2, label=LABELS[a])
               for a in cfg['arms']]
    h = cfg['fine_step']
    handles += [Line2D([], [], color='#4a535c', marker='o',
                       label=f'Fine h = {h:g}'),
                Line2D([], [], color='#4a535c', marker='s', ls='--',
                       markerfacecolor='white', label=f'Coarse 2h = {2*h:g}')]
    if raw:
        handles += [Line2D([], [], color='#4a535c', marker='x', ls='none',
                           label='Raw cell fraction: fine'),
                    Line2D([], [], color='#4a535c', marker='+', ls='none',
                           label='Raw cell fraction: coarse')]
    return handles


def profile_figure(cfg, result, audit, root):
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.9), sharex=True, sharey=True)
    qualified, status = _status(result, audit)
    fig.suptitle('Regulatory profiles forming across one prescribed division', fontsize=16, y=.995)
    fig.text(.5, .946, status, ha='center', fontsize=11,
             color='#266f53' if qualified else '#a33324')
    for band, ax in enumerate(axes.ravel()):
        for arm in cfg['arms']:
            core = result['readouts'][arm]
            capacity = np.asarray(core['capacity_fractions'])
            raw = np.asarray(core['unweighted_fractions'])
            expected = (2, len(cfg['readout_times']), cfg['populations'], 4)
            if capacity.shape != expected or raw.shape != expected:
                raise ValueError('Unexpected saved capacity/cell fraction dimensions')
            mean, se = _mean_se(capacity, 2)
            raw_mean = raw.mean(2)
            for ri in range(2):
                ax.errorbar(cfg['readout_times'], mean[ri, :, band],
                            yerr=se[ri, :, band], color=COLORS[arm],
                            ls='-' if ri == 0 else '--', lw=1.6,
                            marker='o' if ri == 0 else 's', ms=4.7,
                            markerfacecolor=COLORS[arm] if ri == 0 else 'white',
                            capsize=2.)
                ax.plot(cfg['readout_times'], raw_mean[ri, :, band],
                        color=COLORS[arm], ls='none', marker='x' if ri == 0 else '+',
                        ms=7.5, markeredgewidth=.95, alpha=.8)
        ax.set_title(BANDS[band], fontsize=12, loc='left')
        ax.set_ylim(-.035, 1.035)
        ax.set_yticks([0., .25, .5, .75, 1.])
        ax.set_xticks(cfg['readout_times'])
        ax.set_ylabel('Mean fraction of total effective capacity')
        ax.set_xlabel('Elapsed model time')
        _decorate(ax)
    fig.legend(handles=_legend(cfg, raw=True), loc='lower center',
               bbox_to_anchor=(.5, .078), ncol=3, frameon=False, fontsize=8.8)
    fig.text(.5, .015,
             f"Connected markers: capacity fractions, mean ± SE across {cfg['populations']} reused preparations. "
             'Crosses: unweighted cell fractions, also averaged per preparation.\n'
             f"Total capacity stays {cfg['cells']}; daughters have capacities 0.45/0.55. "
             f"Division is at {cfg['division_time']:g}; noise stops at {cfg['noise_stop']:g}.\n"
             'Coexpressing/Other profiles remain visible. Cell counts, arms and timestep copies '
             'are not independent histories or biological identity labels.',
             ha='center', va='bottom', fontsize=8.3)
    fig.tight_layout(rect=(0., .19, 1., .92), h_pad=2., w_pad=2.)
    _save(fig, root, 'growing-profile-formation-profiles')


def effects_figure(cfg, result, audit, root):
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 10.2))
    qualified, status = _status(result, audit)
    fig.suptitle('Formation opportunity, maintenance and persistent contrast', fontsize=16, y=.995)
    fig.text(.5, .946, status, ha='center', fontsize=11,
             color='#266f53' if qualified else '#a33324')
    P = cfg['populations']
    times = np.r_[cfg['division_time'], cfg['readout_times']]
    ax = axes[0, 0]
    for arm in cfg['arms']:
        core = result['readouts'][arm]
        pre = np.asarray(core['preexisting'], bool)
        post = np.asarray(core['capacity_opposing'], bool)
        counts = np.concatenate([pre[:, None].sum(-1), post.sum(-1)], axis=1)
        for ri in range(2):
            ax.plot(times, counts[ri], color=COLORS[arm],
                    ls='-' if ri == 0 else '--', marker='o' if ri == 0 else 's',
                    markerfacecolor=COLORS[arm] if ri == 0 else 'white',
                    ms=5., lw=1.6)
    ax.axvline(cfg['division_time'], color='#747f89', ls=':', lw=.9)
    ax.axvline(cfg['noise_stop'], color='#aab2ba', ls=':', lw=.9)
    ax.set_ylim(0., P+1.5)
    ax.set_xticks(times)
    ax.set_ylabel(f'Capacity-opposing preparations / {P}')
    ax.set_xlabel('Registered observation time; not exact onset')
    ax.set_title('N capacity ≥ 2 and G capacity ≥ 2\nTime-50 point uses pre-event 40–50 means',
                 fontsize=10.5, loc='left')
    _decorate(ax)
    ax = axes[0, 1]
    retention_colors = ['#2b9b83', '#9a6eb0', '#b5bcc4']
    for ai, arm in enumerate(cfg['arms']):
        core = result['readouts'][arm]
        retained = np.asarray(core['retained_capacity'], bool)
        maintenance = np.asarray(core['maintenance'], bool)
        new = np.asarray(core['new_formation'], bool)
        if not np.array_equal(maintenance | new, retained) or (maintenance & new).any():
            raise ValueError('Maintenance/new-formation categories do not partition retention')
        for ri in range(2):
            counts = [int(maintenance[ri].sum()), int(new[ri].sum()),
                      int((~retained[ri]).sum())]
            x = ai+(ri-.5)*.38
            bottom = 0
            for count, color in zip(counts, retention_colors):
                ax.bar(x, count, bottom=bottom, width=.34, color=color,
                       edgecolor='white', lw=.6, hatch=None if ri == 0 else '//')
                if count:
                    ax.text(x, bottom+count/2, str(count), fontsize=8.8,
                            ha='center', va='center')
                bottom += count
    pre = np.asarray(result['readouts']['undivided']['preexisting'], bool).sum(-1)
    not_pre = P-pre
    ax.set_title('Persistent outcome: solid h left; hatched 2h right\n'
                 f'Pre-existing eligible h/2h: {pre[0]}/{pre[1]}; '
                 f'not pre-existing: {not_pre[0]}/{not_pre[1]}',
                 fontsize=10.2, loc='left')
    ax.set_ylim(0., P+1.)
    ax.set_ylabel(f'Preparation count / {P}')
    ax.set_xticks([0, 1], ['Undivided', 'Divided'])
    _decorate(ax)
    ax = axes[1, 0]
    contrasts = result['contrasts']['divided_minus_undivided']
    for ri, contrast in enumerate(contrasts):
        ax.errorbar(ri, contrast['mean'], yerr=contrast['standard_error'],
                    color=COLORS['divided'], marker='o' if ri == 0 else 's',
                    markerfacecolor=COLORS['divided'] if ri == 0 else 'white',
                    ms=6., lw=1.6, capsize=5.)
        ax.annotate('resolved' if contrast['resolved'] else 'unresolved',
                    (ri, contrast['mean']), xytext=(0, 14),
                    textcoords='offset points', ha='center', fontsize=8.5)
    ax.axhline(0., color='#56616c', lw=.8)
    ax.axhline(.25, color='#8d969f', ls=':', lw=.9)
    ax.axhline(-.25, color='#8d969f', ls=':', lw=.9)
    ax.set_ylim(-1.15, 1.15)
    ax.set_xlim(-.5, 1.5)
    ax.set_xticks([0, 1], ['Fine h', 'Coarse 2h'])
    ax.set_ylabel('Paired retention difference (± SE)')
    ax.set_title('Divided minus undivided\nAll preparations paired; bounded effect rule',
                 fontsize=10.5, loc='left')
    _decorate(ax)
    ax = axes[1, 1]
    for arm in cfg['arms']:
        sd = np.asarray(result['readouts'][arm]['weighted_cell_GN_sd'], float)
        per = np.sqrt((sd**2).mean(-1))
        mean, se = _mean_se(per, 2)
        for ri in range(2):
            ax.errorbar(cfg['readout_times'], mean[ri], yerr=se[ri],
                        color=COLORS[arm], ls='-' if ri == 0 else '--',
                        marker='o' if ri == 0 else 's', ms=5.,
                        markerfacecolor=COLORS[arm] if ri == 0 else 'white',
                        lw=1.6, capsize=2.)
    ax.set_ylim(bottom=0.)
    ax.set_xticks(cfg['readout_times'])
    ax.set_xlabel('Elapsed model time')
    ax.set_ylabel('Weighted G/N dispersion (mean ± SE)')
    ax.set_title('Continuous contrast within preparations\nRMS of normalized G and N weighted SDs',
                 loc='left', fontsize=10.5)
    _decorate(ax)
    handles = [Patch(facecolor=c, label=l) for c, l in zip(retention_colors,
               ['Pre-existing + persistent', 'Newly observed + persistent',
                'Not persistent at all three post-event readouts'])]
    handles += _legend(cfg)
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.5, .086),
               ncol=3, frameon=False, fontsize=8.5)
    mismatch = result['mismatches']
    message = (f"Timestep mismatch entries: {len(mismatch['cell_bands'])} cell bands; "
               f"{len(mismatch['capacity_opposing'])} capacity-opposing observations; "
               f"{len(mismatch['retained_preparations'])} retention; "
               f"{len(mismatch['prewindow_bands'])} pre-event bands.")
    fig.text(.5, .012,
             message+'\n'
             f"Persistent means opposing at {', '.join(f'{t:g}' for t in cfg['readout_times'])}; "
             'conditional formation/maintenance uses the pre-event window, with all preparations retained.\n'
             'Same kinetics and total capacity; smaller daughters have stronger concentration fluctuations. '
             'This does not isolate mechanical cleavage or establish autonomous identity.\n'
             'The uniform root remains linearly stable after division; cell-count change alone '
             'does not create a Turing instability in this shared-pool model.',
             ha='center', va='bottom', fontsize=8.1)
    fig.tight_layout(rect=(0., .24, 1., .92), h_pad=2.6, w_pad=2.2)
    _save(fig, root, 'growing-profile-formation-effects')


def plot(root):
    root = Path(root)
    cfg = json.loads((root/'registration.json').read_text())
    result = json.loads((root/'result.json').read_text())
    if not result.get('complete'):
        raise ValueError('A completed saved result is required')
    audit_path = root/'independent_audit.json'
    audit = json.loads(audit_path.read_text()) if audit_path.exists() else {}
    profile_figure(cfg, result, audit, root)
    effects_figure(cfg, result, audit, root)
    return dict(root=str(root), qualified=_status(result, audit)[0],
                figures=['growing-profile-formation-profiles',
                         'growing-profile-formation-effects'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', required=True)
    print(json.dumps(plot(parser.parse_args().root)))
