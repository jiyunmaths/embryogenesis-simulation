"""Plot saved formed-profile challenge readouts, without new integrations.

Cell counts are descriptive observations nested within reused preparations.
Group means weight eligible preparations equally, rather than pooling cells.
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


COLORS = {'low': '#1768ac', 'high': '#d06b22'}
CATEGORY_COLORS = ['#2b9b83', '#9a6eb0', '#e1ab42', '#b5bcc4']
CATEGORY_LABELS = ['Recovered', 'Opposite-band persistence',
                   'Mixed / unresolved', 'Ineffective instruction']


def _save(fig, root, name):
    fig.savefig(root/(name+'.png'), dpi=180, bbox_inches='tight')
    fig.savefig(root/(name+'.svg'), bbox_inches='tight')
    plt.close(fig)


def _status(result, audit):
    qualified = bool(result.get('numerical_pass') and audit.get('qualified'))
    return qualified, ('Numerically qualified' if qualified else
                       'PROVISIONAL: numerical qualification incomplete')


def _group_response(GN, source, code):
    """Return equal-preparation means/SEs and fixed eligibility counts."""
    cells = np.ones_like(source, bool) if code is None else source == code
    sizes = cells.sum(-1)
    eligible = sizes > 0
    delta = GN-GN[:, 0:1]
    if not eligible.any():
        return None, None, eligible, sizes
    mask = cells[eligible]
    per = (delta[:, :, eligible]*mask[None, None, :, :, None]).sum(-2)
    per /= sizes[eligible][None, None, :, None]
    mean = per.mean(2)
    se = per.std(2, ddof=1)/np.sqrt(eligible.sum()) if eligible.sum() > 1 else np.zeros_like(mean)
    return mean, se, eligible, sizes


def response_figure(cfg, result, audit, root):
    readout = result['readouts']
    ri = list(cfg['solvers']).index(cfg['primary_solver'])
    GN = np.asarray(readout['GN'], float)[ri]
    source = np.asarray(readout['source_codes'], int)
    populations = cfg['populations']
    times = np.r_[0., cfg['readout_times']]
    groups = [('All cells', None), ('Source N band', 0), ('Source G band', 1),
              ('Source coexpressing', 2), ('Source Other', 3)]
    fig, axes = plt.subplots(len(groups), 2, figsize=(11.6, 14.), sharex=True)
    qualified, status = _status(result, audit)
    fig.suptitle('Responses to uniform instruction and withdrawal', fontsize=17, y=.995)
    fig.text(.5, .973, status, ha='center', fontsize=11,
             color='#266f53' if qualified else '#a33324')
    for row, (label, code) in enumerate(groups):
        mean, se, eligible, sizes = _group_response(GN, source, code)
        for marker, ax in enumerate(axes[row]):
            ax.axvspan(0., cfg['pulse_end'], color='#cbd4de', alpha=.35, zorder=0)
            ax.axvline(cfg['pulse_end'], color='#75808d', lw=.8)
            ax.axhline(0., color='#56616c', lw=.8, ls=':')
            ax.spines[['top', 'right']].set_visible(False)
            ax.grid(axis='y', color='#dfe3e8', alpha=.7, lw=.5)
            ax.set_xlim(0., cfg['duration'])
            ax.set_xticks(times)
            if mean is None:
                ax.text(.5, .5, 'No eligible source cells', transform=ax.transAxes,
                        ha='center', va='center', color='#65707a')
            else:
                for direction in ['low', 'high']:
                    for branch, style in [('withdraw', '-'), ('hold', '--')]:
                        ai = cfg['arms'].index(direction+'_'+branch)
                        values = np.r_[0., mean[:, ai, marker]]
                        errors = np.r_[0., se[:, ai, marker]]
                        ax.errorbar(times, values, yerr=errors,
                                    color=COLORS[direction], ls=style,
                                    marker='o' if branch == 'withdraw' else 's',
                                    ms=4., lw=1.6, capsize=2., alpha=.95)
            ax.set_title(f'{label}: {int(eligible.sum())}/{populations} eligible preparations',
                         loc='left', fontsize=10)
            ax.set_ylabel(('G' if marker == 0 else 'N')+' change versus sham')
            if row == len(groups)-1:
                ax.set_xlabel('Elapsed model time')
    handles = [Line2D([], [], color=COLORS['low'], lw=2, label='Low reception: S = 0.25 F'),
               Line2D([], [], color=COLORS['high'], lw=2, label='High reception: S = F + 0.12'),
               Line2D([], [], color='#4a535c', marker='o', label=f"Withdraw at {cfg['pulse_end']:g}"),
               Line2D([], [], color='#4a535c', ls='--', marker='s', label=f"Maintain through {cfg['duration']:g}"),
               Patch(facecolor='#cbd4de', alpha=.5, label='Pulse period')]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.5, .038),
               ncol=3, frameon=False, fontsize=9)
    fig.text(.5, .016,
             f"G and N normalized by fixed production bounds; markers are {cfg['readout_window']:g}-unit means. "
             'Mean ± SE across eligible preparations after averaging their cells.\n'
             f'All {populations} reused preparations are the primary units; no new developmental histories. '
             'Uniform cues alter receptor input, not endogenous ligand mass.',
             ha='center', va='bottom', fontsize=8.4)
    fig.tight_layout(rect=(0., .09, 1., .958), h_pad=1.6)
    _save(fig, root, 'formed-profile-challenge-responses')


def categories_figure(cfg, result, audit, root):
    r = result['readouts']
    ri = list(cfg['solvers']).index(cfg['primary_solver'])
    targets = np.asarray(r['targets'], bool)
    categories = [np.asarray(r[key], bool)[ri] for key in
                  ['recovered', 'persisted', 'unresolved', 'ineffective']]
    effective = np.asarray(r['effective'], bool)[ri]
    held = np.asarray(r['held_sustained'], bool)[ri]
    populations = cfg['populations']
    fig, axes = plt.subplots(2, 2, figsize=(12., 8.9),
                             gridspec_kw={'width_ratios': [1., 2.3]})
    qualified, status = _status(result, audit)
    fig.suptitle('What happens after demonstrably opposing instruction?', fontsize=16, y=.995)
    fig.text(.5, .946, status, ha='center', fontsize=11,
             color='#266f53' if qualified else '#a33324')
    for di, direction in enumerate(['low', 'high']):
        sizes = targets[di].sum(-1)
        eligible = sizes > 0
        counts = np.array([a[di].sum() for a in categories], int)
        if counts.sum() != sizes.sum():
            raise ValueError('Saved response categories do not partition fixed source targets')
        label = 'Low reception: source G targets' if di == 0 else 'High reception: source N targets'
        ax = axes[di, 0]
        bottom = 0
        for total, color in zip(counts, CATEGORY_COLORS):
            ax.bar(0, total, bottom=bottom, width=.58, color=color, edgecolor='white', lw=.8)
            if total:
                ax.text(0, bottom+total/2, str(total), ha='center', va='center', fontsize=10)
            bottom += total
        ax.set_xticks([0], ['Pooled target cells'])
        ax.set_ylabel('Cell count (nested observations)')
        ax.set_xlim(-.7, .7)
        ax.set_ylim(0, max(1, sizes.sum()*1.08))
        ax.set_title(label, fontsize=10, loc='left')
        ax.spines[['top', 'right']].set_visible(False)
        ax.text(.5, -.19,
                f'{int(effective[di].sum())}/{int(sizes.sum())} effectively switched at pulse end\n'
                f'{int(held[di].sum())}/{int(sizes.sum())} sustained under maintained cue',
                transform=ax.transAxes, ha='center', va='top', fontsize=8.8)
        ax = axes[di, 1]
        x = np.arange(populations)
        bottom = np.zeros(populations)
        for values, color in zip(categories, CATEGORY_COLORS):
            per = np.divide(values[di].sum(-1), sizes,
                            out=np.zeros(populations), where=eligible)
            ax.bar(x, per, bottom=bottom, width=.82, color=color,
                   edgecolor='white', lw=.35)
            bottom += per
        for p in np.flatnonzero(~eligible):
            ax.text(p, .035, '×', ha='center', va='bottom', color='#5e6975', fontsize=11)
        ax.set_ylim(0., 1.04)
        ax.set_xlim(-.65, populations-.35)
        ax.set_xticks(x)
        ax.set_xticklabels([str(p) for p in x], fontsize=7.6)
        ax.set_yticks([0., .5, 1.], ['0', '0.5', '1'])
        ax.set_ylabel('Fraction of fixed source targets')
        ax.set_xlabel(f'Preparation index (all {populations} retained; × = no eligible target)')
        ax.set_title(f'{int(eligible.sum())}/{populations} preparations have source targets; '
                     f'primary cohort = {populations}', fontsize=10, loc='left')
        ax.spines[['top', 'right']].set_visible(False)
        ax.grid(axis='y', color='#dfe3e8', lw=.5)
    fig.legend(handles=[Patch(facecolor=c, label=l) for c, l in
                        zip(CATEGORY_COLORS, CATEGORY_LABELS)],
               loc='lower center', bbox_to_anchor=(.5, .075), ncol=2,
               frameon=False, fontsize=9.5)
    fig.text(.5, .019,
             'Recovery and opposite-band persistence require both post-withdrawal observations. '
             'Ineffective includes band loss without opposite-profile switching.\n'
             'Counts describe coupled-population regulatory profiles, not autonomous cell identity. '
             'Cells, solver copies and treatment arms are not independent histories.',
             ha='center', va='bottom', fontsize=8.6)
    fig.tight_layout(rect=(0., .17, 1., .945), h_pad=4.)
    _save(fig, root, 'formed-profile-challenge-outcomes')


def plot(root):
    root = Path(root)
    cfg = json.loads((root/'registration.json').read_text())
    result = json.loads((root/'result.json').read_text())
    if not result.get('complete'):
        raise ValueError('A completed saved producer result is required')
    audit_path = root/'independent_audit.json'
    audit = json.loads(audit_path.read_text()) if audit_path.exists() else {}
    response_figure(cfg, result, audit, root)
    categories_figure(cfg, result, audit, root)
    return dict(root=str(root), numerical_pass=bool(result.get('numerical_pass')),
                qualified=bool(result.get('numerical_pass') and audit.get('qualified')),
                figures=['formed-profile-challenge-responses', 'formed-profile-challenge-outcomes'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', required=True)
    print(json.dumps(plot(parser.parse_args().root)))
