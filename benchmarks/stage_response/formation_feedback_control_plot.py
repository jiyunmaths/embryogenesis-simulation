"""Plot saved formation feedback controls; no new integration or fitting.

Fractions and dispersion first summarize each preparation. The preparations,
not their cells, treatment arms or timestep copies, are the cohort units.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


ARM_LABELS = {'intact': 'Intact circuit',
              'source_constant': 'Constant secretion',
              'self_activation_constant': 'Constant self-activation terms'}
ARM_COLORS = {'intact': '#1768ac', 'source_constant': '#d06b22',
              'self_activation_constant': '#2b9b83'}
BAND_NAMES = ['N band', 'G band', 'Coexpressing', 'Other']


def _bounds(cfg):
    p = cfg['parameters']
    return np.array([(p['vsg1']+p['vsg2'])/p['kdg'],
                     (p['vsn1']+p['vsn2'])/p['kdn']])


def _status(result, audit):
    qualified = bool(result.get('numerical_pass') and audit.get('qualified'))
    return qualified, ('Numerically qualified' if qualified else
                       'PROVISIONAL: numerical qualification incomplete')


def _mean_se(values, axis):
    mean = values.mean(axis)
    n = values.shape[axis]
    se = values.std(axis, ddof=1)/np.sqrt(n) if n > 1 else np.zeros_like(mean)
    return mean, se


def _decorate(ax):
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(axis='y', color='#dfe3e8', lw=.6, alpha=.8)


def _step_labels(cfg):
    h = cfg['fine_step']
    return [f'Fine h = {h:g}', f'Coarse 2h = {2*h:g}']


def _legend(cfg):
    handles = [Line2D([], [], color=ARM_COLORS[a], lw=2, label=ARM_LABELS[a])
               for a in cfg['arms']]
    labels = _step_labels(cfg)
    handles += [Line2D([], [], color='#4a535c', marker='o', label=labels[0]),
                Line2D([], [], color='#4a535c', ls='--', marker='s',
                       markerfacecolor='white', label=labels[1])]
    return handles


def _save(fig, root, name):
    fig.savefig(root/(name+'.png'), dpi=180, bbox_inches='tight')
    fig.savefig(root/(name+'.svg'), bbox_inches='tight')
    plt.close(fig)


def profile_figure(cfg, result, audit, root):
    codes = np.asarray(result['codes'], int)
    expected = (2, len(cfg['readout_times']), len(cfg['arms']),
                cfg['populations'], cfg['cells'])
    if codes.shape != expected:
        raise ValueError(f'Unexpected saved band-code shape: {codes.shape}')
    fractions = np.stack([(codes == k).mean(-1) for k in range(4)], -1)
    mean, se = _mean_se(fractions, 3)
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.9), sharex=True, sharey=True)
    qualified, status = _status(result, audit)
    fig.suptitle('Which regulatory profiles form when feedback is changed?', fontsize=16, y=.995)
    fig.text(.5, .946, status, ha='center', fontsize=11,
             color='#266f53' if qualified else '#a33324')
    times = np.asarray(cfg['readout_times'])
    for band, ax in enumerate(axes.ravel()):
        for ai, arm in enumerate(cfg['arms']):
            for ri in range(2):
                ax.errorbar(times, mean[ri, :, ai, band],
                            yerr=se[ri, :, ai, band], color=ARM_COLORS[arm],
                            ls='-' if ri == 0 else '--', lw=1.6,
                            marker='o' if ri == 0 else 's', ms=4.,
                            markerfacecolor=ARM_COLORS[arm] if ri == 0 else 'white',
                            capsize=2., alpha=.95)
        ax.set_title(BAND_NAMES[band], fontsize=12, loc='left')
        ax.set_ylim(-.035, 1.035)
        ax.set_yticks([0., .25, .5, .75, 1.])
        ax.set_xticks(times)
        ax.set_ylabel('Mean fraction of cells per preparation')
        ax.set_xlabel('Elapsed model time')
        _decorate(ax)
    fig.legend(handles=_legend(cfg), loc='lower center', bbox_to_anchor=(.5, .075),
               ncol=3, frameon=False, fontsize=9.1)
    fig.text(.5, .015,
             f"Mean ± SE across {cfg['populations']} reused random preparations; "
             f"each contains {cfg['cells']} cells. All arms and timestep copies are paired.\n"
             f"Bands use {cfg['readout_window']:g}-unit G/N means; Other is a complement, not an identity. "
             f"Noise ends at {cfg['noise_stop']:g}; later observations test a noise-free chase.\n"
             'Operational regulatory profiles are not calibrated embryonic lineages. '
             'No new zygote histories are generated.',
             ha='center', va='bottom', fontsize=8.5)
    fig.tight_layout(rect=(0., .19, 1., .92), h_pad=2., w_pad=2.)
    _save(fig, root, 'formation-feedback-control-profiles')


def effects_figure(cfg, result, audit, window_GN, root):
    expected = (2, len(cfg['readout_times']), len(cfg['arms']),
                cfg['populations'], cfg['cells'], 2)
    if window_GN.shape != expected:
        raise ValueError(f'Unexpected saved marker-window shape: {window_GN.shape}')
    normalized = window_GN/_bounds(cfg)
    within_sd = normalized.std(-2)
    sd_mean, sd_se = _mean_se(within_sd, 3)
    retained = np.asarray(result['retained'], bool)
    if retained.shape != (2, len(cfg['arms']), cfg['populations']):
        raise ValueError('Unexpected retained-preparation shape')
    fig, axes = plt.subplots(2, 2, figsize=(12., 9.4))
    qualified, status = _status(result, audit)
    fig.suptitle('Feedback controls: opposing profiles and continuous differences',
                 fontsize=15.5, y=.995)
    fig.text(.5, .946, status, ha='center', fontsize=11,
             color='#266f53' if qualified else '#a33324')
    ax = axes[0, 0]
    for ai, arm in enumerate(cfg['arms']):
        for ri, offset in enumerate([-.17, .17]):
            count = int(retained[ri, ai].sum())
            ax.bar(ai+offset, count, width=.31, color=ARM_COLORS[arm],
                   edgecolor=ARM_COLORS[arm],
                   alpha=.95 if ri == 0 else .4, hatch=None if ri == 0 else '//')
            ax.text(ai+offset, count+.35, str(count), ha='center', fontsize=9)
    ax.set_xticks(np.arange(len(cfg['arms'])),
                  ['Intact', 'Constant\nsecretion', 'Constant\nself-activation'])
    ax.set_ylim(0., cfg['populations']+2.8)
    ax.set_ylabel(f"Retained preparations / {cfg['populations']}")
    ax.set_title('Opposing profiles at all three observations\nSolid: h; hatched: 2h',
                 loc='left', fontsize=10.5)
    _decorate(ax)
    ax = axes[0, 1]
    for ai, arm in enumerate(cfg['arms'][1:]):
        for ri, offset in enumerate([-.10, .10]):
            contrast = result['contrasts'][arm][ri]
            ax.errorbar(ai+offset, contrast['mean'], yerr=contrast['standard_error'],
                        color=ARM_COLORS[arm], marker='o' if ri == 0 else 's',
                        markerfacecolor=ARM_COLORS[arm] if ri == 0 else 'white',
                        capsize=4., ms=6., lw=1.6)
            symbol = 'resolved' if contrast['resolved'] else 'unresolved'
            ax.annotate(symbol, (ai+offset, contrast['mean']),
                        xytext=(0, 13 if ri == 0 else -20), textcoords='offset points',
                        ha='center', fontsize=7.8, color='#4a535c')
    ax.axhline(0., color='#56616c', lw=.8)
    ax.axhline(.25, color='#8d969f', ls=':', lw=.9)
    ax.axhline(-.25, color='#8d969f', ls=':', lw=.9)
    ax.set_xticks([0, 1], ['Intact − constant\nsecretion',
                           'Intact − constant\nself-activation'])
    ax.set_xlim(-.45, 1.45)
    ax.set_ylim(-1.18, 1.18)
    ax.set_ylabel('Paired retention difference (± SE)')
    ax.set_title('Paired preparation-level effects', loc='left', fontsize=11)
    _decorate(ax)
    times = cfg['readout_times']
    for marker, ax in enumerate(axes[1]):
        for ai, arm in enumerate(cfg['arms']):
            for ri in range(2):
                ax.errorbar(times, sd_mean[ri, :, ai, marker],
                            yerr=sd_se[ri, :, ai, marker],
                            color=ARM_COLORS[arm], ls='-' if ri == 0 else '--',
                            marker='o' if ri == 0 else 's', ms=4., lw=1.6,
                            markerfacecolor=ARM_COLORS[arm] if ri == 0 else 'white',
                            capsize=2.)
        ax.set_title(('G' if marker == 0 else 'N')+' dispersion within preparations',
                     loc='left', fontsize=11)
        ax.set_xticks(times)
        ax.set_ylim(bottom=0.)
        ax.set_xlabel('Elapsed model time')
        ax.set_ylabel('Normalized SD (cohort mean ± SE)')
        _decorate(ax)
    bands = len(result['mismatches']['cell_bands'])
    flags = len(result['mismatches']['retained_preparations'])
    fig.legend(handles=_legend(cfg), loc='lower center', bbox_to_anchor=(.5, .088),
               ncol=3, frameon=False, fontsize=9.1)
    fig.text(.5, .018,
             f"Across timesteps: {bands} cell-band/readout mismatch entries; "
             f"{flags} retained-preparation/arm mismatch entries. All remain saved.\n"
             f"All {cfg['populations']} preparations are reused and paired; cells, arms and timesteps "
             'are not additional histories. Retention is a finite-observation criterion.\n'
             'Resolved contrast: absolute mean ≥ 0.25 and greater than 2 paired SE; '
             'numerical qualification is a separate requirement.\n'
             'Interventions match progenitor production, then alter drift and noise intensity. '
             'They are not fitted genetic knockouts.',
             ha='center', va='bottom', fontsize=8.2)
    fig.tight_layout(rect=(0., .21, 1., .92), h_pad=2.5, w_pad=2.5)
    _save(fig, root, 'formation-feedback-control-effects')


def plot(root):
    root = Path(root)
    cfg = json.loads((root/'registration.json').read_text())
    result = json.loads((root/'result.json').read_text())
    if not result.get('complete'):
        raise ValueError('A completed saved result is required before plotting')
    audit_path = root/'independent_audit.json'
    audit = json.loads(audit_path.read_text()) if audit_path.exists() else {}
    with np.load(root/'arrays.npz', allow_pickle=False) as arrays:
        window_GN = arrays['window_GN']
    profile_figure(cfg, result, audit, root)
    effects_figure(cfg, result, audit, window_GN, root)
    return dict(root=str(root), qualified=_status(result, audit)[0],
                figures=['formation-feedback-control-profiles',
                         'formation-feedback-control-effects'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', required=True)
    print(json.dumps(plot(parser.parse_args().root)))
