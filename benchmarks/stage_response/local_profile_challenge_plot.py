"""Plot a completed audited localized cue assay, without new integrations.

Source clocks remain separate. Preparation means precede cohort summaries;
no preparation is selected by response, cue efficacy or sham stability.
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


ARM_COLORS = {'sham': '#65727e', 'withdraw': '#1768ac', 'hold': '#c86a27'}
DIRECTIONS = ['Low cue: original G target', 'High cue: original N target']


def _status(result, audit):
    qualified = bool(result.get('numerical_pass') and audit.get('qualified'))
    return qualified, ('Numerically qualified' if qualified else
                       'PROVISIONAL: numerical qualification incomplete')


def _decorate(ax, pulse=True):
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(axis='y', color='#dfe3e8', lw=.6, alpha=.8)
    if pulse:
        ax.axvspan(0, 50, color='#c9d2db', alpha=.22, lw=0)
        ax.axvline(50, color='#95a1ae', lw=.8, ls=':')


def _style(color, clock):
    return dict(color=color, marker='o' if clock == 0 else 's',
                markerfacecolor=color if clock == 0 else 'white',
                ls='-' if clock == 0 else '--', ms=4.5, lw=1.4)


def _mean_se(value):
    """The final axis contains eligible preparations, never cells/clocks."""
    value = np.asarray(value, float)
    count = value.shape[-1]
    if count == 0:
        return np.full(value.shape[:-1], np.nan), np.full(value.shape[:-1], np.nan)
    return value.mean(-1), (value.std(-1, ddof=1)/np.sqrt(count)
                            if count > 1 else np.zeros(value.shape[:-1]))


def _save(fig, root, name):
    fig.savefig(root/(name+'.png'), dpi=180, bbox_inches='tight')
    fig.savefig(root/(name+'.svg'), bbox_inches='tight')
    plt.close(fig)


def _clock_legend(out):
    return [Line2D([], [], **_style('#4a535c', ci),
                   label=f'Inherited source dt = {dt:g}')
            for ci, dt in enumerate(out['source_dt'])]


def _header(fig, title, result, audit):
    qualified, status = _status(result, audit)
    fig.suptitle(title, fontsize=15, y=.996)
    fig.text(.5, .955, status, ha='center', fontsize=11,
             color='#266f53' if qualified else '#a33324')


def _validate(cfg, out):
    C, M, T, A, P, N = 2, len(cfg['solvers']), len(cfg['readout_times']), len(cfg['arms']), cfg['populations'], cfg['cells']
    for key, shape in [
        ('GN', (C, M, T, A, P, N, 2)),
        ('target_GN', (C, M, T, A, 2, P, 2)),
        ('target_rms_vs_sham', (C, M, T, A, 2, P)),
        ('target_rms_from_source', (C, M, T, A, 2, P)),
        ('target_signal', (C, M, T, A, 2, P)),
        ('source_sensitive', (M, 2, P)),
        ('eligible', (2, P)),
    ]:
        if np.asarray(out[key]).shape != shape:
            raise ValueError('Unexpected saved '+key+' shape')
    for key in ['effective', 'held_sustained', 'sham_stable', 'sham_unstable', 'recovered', 'persisted',
                'coexpressed', 'other', 'unresolved', 'ineffective', 'ineligible']:
        value = np.asarray(out[key], bool)
        if value.shape != (C, M, 2, P):
            raise ValueError('Unexpected response flag '+key)
        if not np.array_equal(value.all(0), out['robust'][key+'_both']):
            raise ValueError('Robust flag is not the two-clock intersection: '+key)


def target_figure(cfg, result, audit, root):
    out = result['readouts'];mi = list(cfg['solvers']).index(cfg['primary_solver'])
    GN = np.asarray(out['target_GN'], float);eligible = np.asarray(out['eligible'], bool)
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 9.2), sharex=True)
    _header(fig, 'Local receptor instruction: complete target G/N profiles', result, audit)
    for di in range(2):
        arms = [('sham', 0), ('withdraw', 1+di), ('hold', 3+di)]
        for ki, marker in enumerate(['Normalized G', 'Normalized N']):
            ax = axes[ki, di]
            for kind, ai in arms:
                values = GN[:, mi, :, ai, di, :, ki][:, :, eligible[di]]
                mean, se = _mean_se(values)
                for ci in range(2):
                    ax.errorbar(cfg['readout_times'], mean[ci], yerr=se[ci], capsize=2,
                                **_style(ARM_COLORS[kind], ci))
            ax.set_title(DIRECTIONS[di]+(' → N instruction' if di == 0 else ' → G instruction')
                         if ki == 0 else marker, fontsize=10.7, loc='left')
            ax.set_xlim(0, cfg['duration']+3)
            ax.set_ylim(-.035, 1.06)
            ax.set_xticks([0, *cfg['readout_times']])
            ax.set_ylabel(marker+' (10-unit mean)')
            ax.set_xlabel('Elapsed challenge time')
            _decorate(ax)
    handles = [Line2D([], [], color=color, lw=2, label=label)
               for (kind, color), label in zip(ARM_COLORS.items(),
                   ['Matched sham', 'Withdraw at 50', 'Maintain cue to 150'])]
    handles += _clock_legend(out)+[Patch(facecolor='#c9d2db', alpha=.4, label='Instruction pulse 0–50')]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.5, .081),
               ncol=3, frameon=False, fontsize=8.7)
    counts = eligible.sum(-1)
    fig.text(.5, .012,
             f"{cfg['populations']} reused preparations; common eligible targets low {counts[0]}/{cfg['populations']}, "
             f"high {counts[1]}/{cfg['populations']}. One target per eligible preparation; mean ± SE within each source clock.\n"
             f"{cfg['primary_solver']} shown for both inherited starts; neither source clock is selected as truth. "
             'No efficacy-based or stable-sham subset selection.\n'
             'Cells remain coupled to unchallenged neighbors and dynamic local ligand. Regulatory profiles are not calibrated lineages or autonomous identities.',
             ha='center', va='bottom', fontsize=8.3)
    fig.tight_layout(rect=(0, .20, 1, .925), h_pad=2, w_pad=2.3)
    _save(fig, root, 'local-profile-challenge-targets')


def outcome_figure(cfg, result, audit, root):
    out = result['readouts'];mi = list(cfg['solvers']).index(cfg['primary_solver'])
    eligible = np.asarray(out['eligible'], bool)
    fig, axes = plt.subplots(2, 2, figsize=(14.3, 12.3), gridspec_kw={'height_ratios': [1.6, 1.]})
    _header(fig, 'Restoration and persistence: both inherited source states retained', result, audit)
    fields = [
        ('eligible', 'Eligible'), ('effective', 'Effective opposite switch'),
        ('sham_stable', 'Matched sham stable'),
        ('effective_and_stable', 'Effective + stable sham'),
        ('sham_unstable', 'Matched sham unstable'), ('recovered', 'Restored to stable sham'),
        ('persisted', 'Opposite-band persistent'), ('coexpressed', 'Persistently coexpressing'),
        ('other', 'Persistent Other'), ('unresolved', 'Mixed / unresolved'),
        ('ineffective', 'Ineffective instruction'), ('ineligible', 'Ineligible'),
        ('held_sustained', 'Held cue sustained'), ('source_sensitive', 'Source-sensitive response')]
    GN = np.asarray(out['target_GN'], float)
    for di in range(2):
        ax = axes[0, di]
        for yi, (field, label) in enumerate(fields):
            if field == 'eligible':
                perclock = np.full(2, eligible[di].sum());robust = perclock[0]
            elif field == 'effective_and_stable':
                joint = (np.asarray(out['effective'], bool)[:, mi, di] &
                         np.asarray(out['sham_stable'], bool)[:, mi, di])
                perclock = joint.sum(-1);robust = joint.all(0).sum()
            elif field == 'source_sensitive':
                robust = np.asarray(out[field], bool)[mi, di].sum();perclock = None
            else:
                perclock = np.asarray(out[field], bool)[:, mi, di].sum(-1)
                robust = np.asarray(out['robust'][field+'_both'], bool)[mi, di].sum()
            ax.barh(yi, robust, height=.5, color='#aeb6bf', alpha=.8)
            ax.text(robust+.23, yi, str(robust), va='center', fontsize=8.2)
            if perclock is not None:
                for ci in range(2):
                    ax.plot(perclock[ci], yi+(ci-.5)*.22, color='#1768ac' if ci == 0 else '#c86a27',
                            marker='o' if ci == 0 else 's', ms=4.6, ls='none',
                            markerfacecolor='#1768ac' if ci == 0 else 'white')
        ax.set_yticks(range(len(fields)), [label for _, label in fields], fontsize=8.4)
        ax.invert_yaxis()
        ax.set_xlim(0, cfg['populations']+1.7)
        ax.set_xticks([0, 6, 12, 18, 24])
        ax.set_xlabel(f'Preparation flags / all {cfg["populations"]}; flags overlap')
        ax.set_title(DIRECTIONS[di], fontsize=11., loc='left')
        ax.spines[['top', 'right']].set_visible(False)
        ax.grid(axis='x', color='#dfe3e8', lw=.6)
        ax = axes[1, di]
        withdraw, hold = 1+di, 3+di
        arrays = [('vs matched sham', '#1768ac', np.asarray(out['target_rms_vs_sham'], float)[:, mi, :, withdraw, di]),
                  ('from source profile', '#8057a4', np.asarray(out['target_rms_from_source'], float)[:, mi, :, withdraw, di]),
                  ('vs maintained cue', '#c86a27', np.sqrt(np.mean((GN[:, mi, :, withdraw, di]-GN[:, mi, :, hold, di])**2, -1)))]
        for _, color, values in arrays:
            mean, se = _mean_se(values[:, :, eligible[di]])
            for ci in range(2):
                ax.errorbar(cfg['readout_times'], mean[ci], yerr=se[ci], capsize=2, **_style(color, ci))
        ax.axhline(.05, color='#8f99a3', ls=':', lw=.9)
        ax.set_xlim(0, cfg['duration']+3)
        ax.set_ylim(bottom=0)
        ax.set_xticks([0, *cfg['readout_times']])
        ax.set_xlabel('Elapsed challenge time')
        ax.set_ylabel('Normalized target G/N RMS distance')
        ax.set_title('Withdrawal-arm distances, all eligible targets\n0.05 threshold applies only to distance from sham',
                     fontsize=9.8, loc='left')
        _decorate(ax)
    handles = [Patch(facecolor='#aeb6bf', label='Intersection across both source clocks (bars)'),
               Line2D([], [], color='#1768ac', marker='o', ls='none', label=f"Source dt={out['source_dt'][0]:g}"),
               Line2D([], [], color='#c86a27', marker='s', markerfacecolor='white', ls='none', label=f"Source dt={out['source_dt'][1]:g}")]
    handles += [Line2D([], [], color=c, lw=2, label=l)
                for l, c in [('Distance vs sham', '#1768ac'), ('Distance from source', '#8057a4'), ('Distance vs held cue', '#c86a27')]]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.5, .077), ncol=3, frameon=False, fontsize=8.5)
    fig.text(.5, .012,
             'Robust bars intersect the two source-clock flags; source-sensitive is instead their disagreement flag. '
             'Effective + stable sham is the restoration-eligible denominator.\n'
             'Coexpressing/Other are subcategories of mixed/unresolved; flags do not form an exclusive partition. '
             'Restoration requires actual switching, stable sham and return at both 100/150.\n'
             'Distance summaries include every eligible target, so ineffective cues are not silently discarded. '
             'The earlier global challenge used different endpoints and is not a matched localization control.',
             ha='center', va='bottom', fontsize=8.1)
    fig.tight_layout(rect=(0, .185, 1, .928), h_pad=2.3, w_pad=3.3)
    _save(fig, root, 'local-profile-challenge-outcomes')


def _endogenous_target_F(cfg, out, mi, di, ai):
    """Invert the audited affine reception law at registered instants only.

    Sampled withdrawal input is right-continuous at 50, hence S=F there.
    G/N observations use time windows; F here is explicitly instantaneous.
    """
    values = np.asarray(out['target_signal'], float)[:, mi, :, ai, di].copy()
    arm = cfg['arms'][ai]
    for ti, time in enumerate(cfg['readout_times']):
        active = arm.endswith('_hold') or (arm.endswith('_withdraw') and time < cfg['pulse_end'])
        if active and arm.startswith('low'):
            values[:, ti] /= cfg['low_gain']
        elif active and arm.startswith('high'):
            values[:, ti] -= cfg['high_offset']
    return values


def network_figure(cfg, result, audit, root):
    out = result['readouts'];mi = list(cfg['solvers']).index(cfg['primary_solver'])
    eligible = np.asarray(out['eligible'], bool)
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 9.7), sharex=True)
    _header(fig, 'Indirect neighborhood response and endogenous ligand', result, audit)
    responses = [('neighbor_rms_vs_sham', '#1768ac', 'Two neighbors: withdrawal'),
                 ('non_target_rms_vs_sham', '#218979', 'All 31 non-targets: withdrawal'),
                 ('held_neighbor_rms_vs_sham', '#c86a27', 'Two neighbors: maintained'),
                 ('held_non_target_rms_vs_sham', '#8057a4', 'All 31 non-targets: maintained')]
    for di in range(2):
        ax = axes[0, di]
        for key, color, _ in responses:
            value = np.asarray(out[key], float)[:, mi, :, di][:, :, eligible[di]]
            mean, se = _mean_se(value)
            for ci in range(2):
                ax.errorbar(cfg['readout_times'], mean[ci], yerr=se[ci], capsize=2, **_style(color, ci))
        ax.set_title(DIRECTIONS[di], loc='left', fontsize=10.8)
        ax.set_ylabel('Unchallenged-cell G/N RMS vs sham')
        ax.set_ylim(bottom=0)
        _decorate(ax)
        ax = axes[1, di]
        for kind, ai in [('sham', 0), ('withdraw', 1+di), ('hold', 3+di)]:
            values = _endogenous_target_F(cfg, out, mi, di, ai)[:, :, eligible[di]]
            mean, se = _mean_se(values)
            for ci in range(2):
                ax.errorbar(cfg['readout_times'], mean[ci], yerr=se[ci], capsize=2,
                            **_style(ARM_COLORS[kind], ci))
        ax.set_ylim(bottom=0)
        ax.set_xlim(0, cfg['duration']+3)
        ax.set_xticks([0, *cfg['readout_times']])
        ax.set_ylabel('Target endogenous F at observation instant')
        ax.set_xlabel('Elapsed challenge time')
        _decorate(ax)
    handles = [Line2D([], [], color=color, lw=2, label=label) for _, color, label in responses]
    handles += [Line2D([], [], color=color, lw=2, label='Target F: '+label)
                for (kind, color), label in zip(ARM_COLORS.items(), ['sham', 'withdrawal', 'maintained'])]
    handles += _clock_legend(out)
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.5, .078), ncol=3, frameon=False, fontsize=8.1)
    fig.text(.5, .012,
             'One neighbor-group RMS per preparation before cohort mean ± SE; cell counts are nested, not extra replicates. '
             'Neighbor RMS gives equal weight to the cells and G/N coordinates in that group.\n'
             'Endogenous F is reconstructed from audited target reception using the declared affine cue, at the sampled instants; '
             'G/N uses 10-unit windows. Withdrawal reception is right-continuous at 50.\n'
             'The receptor cue does not add or remove ligand mass. Network-supported restoration cannot establish autonomous cell identity.',
             ha='center', va='bottom', fontsize=8.1)
    fig.tight_layout(rect=(0, .22, 1, .925), h_pad=2.1, w_pad=2.5)
    _save(fig, root, 'local-profile-challenge-network')


def plot(root):
    root = Path(root)
    cfg = json.loads((root/'registration.json').read_text())
    result = json.loads((root/'result.json').read_text())
    if not result.get('complete'):
        raise ValueError('A completed saved result is required')
    audit_path = root/'independent_audit.json'
    audit = json.loads(audit_path.read_text()) if audit_path.exists() else {}
    _validate(cfg, result['readouts'])
    target_figure(cfg, result, audit, root)
    outcome_figure(cfg, result, audit, root)
    network_figure(cfg, result, audit, root)
    return root


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', required=True)
    args = parser.parse_args()
    print(plot(args.root))
