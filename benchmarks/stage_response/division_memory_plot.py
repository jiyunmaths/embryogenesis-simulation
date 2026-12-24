"""Qualified, source-separated figures for the bounded 32-to-64 memory assay.

This reader selects no cases, changes no criteria and integrates no equations.
Each denominator is the same 24 reused chemical preparations.  Source clocks,
profiles and daughters are nested observations, never extra replicates.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


COLORS = ['#1775a7', '#d17a12']
MARKERS = ['o', '^']
CONTEXTS = ['common', 'local']
COUNTS = ['undivided', 'divided']
CONTEXT_NAMES = ['Identical supplied receptor input', 'Own evolving local ligand']
COUNT_NAMES = ['32 cells; no division', '32 to 64 cells at 50']


def read(root):
    cfg = json.loads((root/'registration.json').read_text())
    result = json.loads((root/'result.json').read_text())
    audit = json.loads((root/'independent_audit.json').read_text())
    if not result.get('complete') or not result.get('numerical_pass') or not audit.get('qualified'):
        raise ValueError('Complete independently qualified assay required before outcome plots')
    return cfg, result, result['readouts']


def midpulse_signal(root, cfg):
    """Read t=105 right-continuous actual reception, before pulse withdrawal."""
    answer = np.full((2, 2, 2, cfg['populations'], 2, 2), np.nan)
    clock = (cfg['pulse']['start']+cfg['pulse']['end'])/2
    for ci in range(2):
        for hi, context in enumerate(CONTEXTS):
            for ki, count in enumerate(COUNTS):
                for pi in range(cfg['populations']):
                    path = root/'cases'/f'c{ci}-{pi:02d}-{context}-{count}-pulse-{cfg["primary_solver"]}.npz'
                    with np.load(path, allow_pickle=False) as data:
                        marks = np.flatnonzero(data['post_times'] == clock)
                        if len(marks) != 1:
                            raise ValueError('Registered midpulse time must be sampled exactly')
                        indices = data['post_target_indices']
                        profiles = data['post_target_profiles']
                        for j, (index, profile) in enumerate(zip(indices, profiles)):
                            daughter = j % 2 if count == 'divided' else 0
                            answer[ci, hi, ki, pi, profile, daughter] = data['post_signal'][marks[0], index]
    return answer


def save(fig, output, name, notes):
    fig.savefig(output/(name+'.png'), dpi=190, bbox_inches='tight', facecolor='white')
    fig.savefig(output/(name+'.svg'), bbox_inches='tight', facecolor='white')
    plt.close(fig)
    notes['figures'].append(name)


def points(ax, values, position, profile, clock, daughter=0):
    values = np.asarray(values)
    values = values[np.isfinite(values)]
    jitter = np.linspace(-.035, .035, len(values))
    ax.scatter(position+jitter+(-.07 if clock == 0 else .07)+(daughter-.5)*.04,
               values, marker=MARKERS[clock], s=20,
               facecolors=COLORS[profile] if clock == 0 else 'none',
               edgecolors=COLORS[profile], linewidths=.75, alpha=.55, zorder=3)


def plots(cfg, result, out, output, actual_midpulse):
    output.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False,
                         'axes.spines.right': False, 'svg.fonttype': 'none'})
    mi = list(cfg['solvers']).index(cfg['primary_solver'])
    GN = np.asarray(out['GN'], float)
    clocks = np.asarray(out['source_dt'])
    P = cfg['populations']
    if GN.shape != (2, 2, 2, 2, 2, P, len(cfg['readout_times']), 2, 2, 2):
        raise ValueError('Both clocks, eight matched arms and all G/N daughter observations required')
    expected_mask = np.array([[True, False], [True, True]])
    if not np.array_equal(out['member_mask'], expected_mask):
        raise ValueError('One undivided maternal slot and two daughter slots are required')
    handles = [Line2D([], [], color=COLORS[fi], marker='o', ls='none',
               label=f'{profile}-origin family') for fi, profile in enumerate(['G', 'N'])]
    handles += [Line2D([], [], color='#444444', marker=MARKERS[ci], ls='none',
                markerfacecolor='#444444' if ci == 0 else 'none',
                label=f'Source dt={dt:g}') for ci, dt in enumerate(clocks)]
    notes = dict(primary_solver=cfg['primary_solver'], preparations=P,
                 source_clocks=clocks.tolist(), figures=[],
                 scope='The same 24 reused chemical preparations in every panel. Source clocks, solvers, G/N families and daughters are nested; no pooling into an enlarged cohort. Prescribed ring division has no 3D mechanics or physical cell movement.')

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 10.5))
    for hi in range(2):
        for ki in range(2):
            ax = axes[hi, ki]
            for ci in range(2):
                for fi in range(2):
                    for daughter in range(1+ki):
                        sham = GN[ci, mi, hi, ki, 0, :, -1, fi, daughter]
                        pulse = GN[ci, mi, hi, ki, 1, :, -1, fi, daughter]
                        for path in GN[ci, mi, hi, ki, 1, :, :, fi, daughter]:
                            ax.plot(path[:, 0], path[:, 1], color=COLORS[fi], alpha=.12, lw=.65)
                        ax.scatter(sham[:, 0], sham[:, 1], marker='+', color=COLORS[fi],
                                   s=24, lw=.65, alpha=.25)
                        ax.scatter(pulse[:, 0], pulse[:, 1], marker=MARKERS[ci], s=27,
                                   facecolors=COLORS[fi] if ci == 0 else 'none',
                                   edgecolors=COLORS[fi], lw=.8, alpha=.55)
            ax.axvspan(.8, 1.08, ymin=0, ymax=.1/1.08, color=COLORS[0], alpha=.07)
            ax.axhspan(.8, 1.08, xmin=0, xmax=.1/1.08, color=COLORS[1], alpha=.07)
            ax.set(xlim=(-.02, 1.08), ylim=(-.02, 1.08), xlabel='Normalized G activity, g',
                   ylabel='Normalized N activity, n',
                   title=f'{"ABCD"[2*hi+ki]}  {CONTEXT_NAMES[hi]}\n{COUNT_NAMES[ki]}')
            ax.grid(alpha=.15)
    fig.suptitle('Do daughter profiles remain distinct after an adverse pulse?', fontsize=15)
    fig.legend(handles=handles+[Line2D([], [], marker='+', color='#444444', ls='none',
               label='Matched unpulsed sham')], loc='lower center', ncol=3,
               bbox_to_anchor=(.5, .022), frameon=False)
    fig.text(.5, .006, 'Paths: pulse-arm G/N windows ending 100, 110, 150, 200. Symbols: final window; crosses: matched sham. Every family member shown.',
             ha='center', fontsize=9)
    fig.tight_layout(rect=(0, .09, 1, .95))
    save(fig, output, 'division-memory-profiles', notes)

    fig, axes = plt.subplots(2, 2, figsize=(12, 10.5))
    names = ['Sham\nretention', 'Pulse\nretention', 'Pulse\nrecovery',
             'Mother\nagreement', 'Response\ncontrast', 'Combined\nrules']
    all_counts = {}
    for hi in range(2):
        for ki in range(2):
            ax = axes[hi, ki]
            retention = np.asarray(out['paired_retention'], bool)[:, mi, hi, ki]
            recovery = np.asarray(out['paired_recovery'], bool)[:, mi, hi, ki, 1]
            inheritance = np.asarray(out['paired_inheritance'], bool)[:, mi, hi, ki, 1]
            response = np.asarray(out['pulse_resolved'], bool)[:, mi, hi, ki]
            combined = (np.asarray(out['common_memory_with_response'], bool)[:, mi, ki]
                        if hi == 0 else np.asarray(out['memory_with_response'], bool)[:, mi, hi, ki])
            metrics = [retention[:, 0], retention[:, 1], recovery, inheritance, response, combined]
            panel = {}
            for j, flags in enumerate(metrics):
                counts = [int(flags[ci].sum()) for ci in range(2)]+[int(flags.all(0).sum())]
                ax.bar(j+np.array([-.24, 0., .24]), counts, width=.22,
                       color=['#95bace', '#d5e3eb', '#285574'], edgecolor='#285574', lw=.6)
                panel[names[j].replace('\n', ' ')] = dict(source_counts=counts[:2], both_sources=counts[2])
            all_counts[CONTEXTS[hi]+'/'+COUNTS[ki]] = panel
            ax.set(xticks=range(6), xticklabels=names, ylim=(0, P+1), yticks=[0, 6, 12, 18, 24],
                   ylabel='Preparations meeting every required family/cell rule',
                   title=f'{"ABCD"[2*hi+ki]}  {CONTEXT_NAMES[hi]}\n{COUNT_NAMES[ki]}')
            ax.tick_params(axis='x', labelsize=8)
            ax.grid(axis='y', alpha=.15)
    notes['criterion_counts'] = all_counts
    fig.suptitle('Retention, inheritance and recovery are separate requirements', fontsize=15)
    barhandles = [plt.Rectangle((0, 0), 1, 1, color=color, label=label) for color, label in
                  zip(['#95bace', '#d5e3eb', '#285574'],
                      [f'Source dt={clocks[0]:g}', f'Source dt={clocks[1]:g}', 'Both sources'])]
    fig.legend(handles=barhandles, loc='lower center', ncol=3,
               bbox_to_anchor=(.5, .037), frameon=False)
    fig.text(.5, .014, 'All counts use all 24 preparations and require both G/N families. Common combined criterion includes verified intracellular-root matching;',
             ha='center', fontsize=9)
    fig.text(.5, .001, 'local combined criterion is finite-window coupled retention/recovery. Neither establishes ligand-independent biological identity.',
             ha='center', fontsize=9)
    fig.tight_layout(rect=(0, .1, 1, .95))
    save(fig, output, 'division-memory-criteria', notes)

    fig, axes = plt.subplots(3, 2, figsize=(12, 13))
    displacement = np.asarray(out['pulse_window_displacement'], float)[:, mi]
    production = np.asarray(out['production_ratio'], float)[:, mi, :, :, 1]
    actual_midpulse = np.asarray(actual_midpulse, float)/cfg['common_signal']
    if actual_midpulse.shape != (2, 2, 2, P, 2, 2):
        raise ValueError('Midpulse actual reception required for every selected family member')
    groups = ['Supplied\n32', 'Supplied\n64', 'Local\n32', 'Local\n64']
    for fi, profile in enumerate(['G', 'N']):
        for hi in range(2):
            for ki in range(2):
                j = 2*hi+ki
                for ci in range(2):
                    for daughter in range(1+ki):
                        points(axes[0, fi], displacement[ci, hi, ki, :, fi, daughter], j, fi, ci, daughter)
                        points(axes[1, fi], actual_midpulse[ci, hi, ki, :, fi, daughter], j, fi, ci, daughter)
                        points(axes[2, fi], production[ci, hi, ki, :, fi, daughter], j, fi, ci, daughter)
        axes[0, fi].axhline(cfg['limits']['response_floor'], color='black', ls='--', lw=.85)
        axes[0, fi].set(ylabel='Largest normalized G/N pulse displacement\n100–110 window versus sham',
                        title=f'{"AB"[fi]}  {profile}-origin cue efficacy')
        axes[1, fi].axhline(1, color='black', ls=':', lw=.8)
        axes[1, fi].set(ylabel='Actual receptor input at 105 / common S0',
                        title=f'{"CD"[fi]}  {profile}-origin signal during the pulse')
        axes[2, fi].axhline(cfg['limits']['dominant_production_turnover'], color='black', ls='--', lw=.85)
        axes[2, fi].set(yscale='log', ylabel='New dominant-marker production, 50–200\n/ post-50 initial dominant-marker amount',
                        title=f'{"EF"[fi]}  {profile}-origin regeneration')
        for ax in axes[:, fi]:
            ax.set(xticks=range(4), xticklabels=groups)
            ax.grid(axis='y', alpha=.15)
    passive = np.asarray(out['passive_inherited_fraction'], float)
    notes['post_division_passive_stock_fraction_upper_bounds'] = dict(zip(['G', 'N', 'R'], passive.tolist()))
    notes['actual_midpulse_signal_extrema_by_context'] = {
        context: [float(np.nanmin(actual_midpulse[:, hi])), float(np.nanmax(actual_midpulse[:, hi]))]
        for hi, context in enumerate(CONTEXTS)}
    fig.suptitle('Was the cue resolved, and were daughter activities regenerated?', fontsize=15)
    fig.legend(handles=handles, loc='lower center', ncol=4,
               bbox_to_anchor=(.5, .032), frameon=False)
    fig.text(.5, .009, 'Passive post-50 G/N/R stock fractions at 200: '+
             ', '.join(f'{key} ≤ {value:.2e}' for key, value in zip(['G', 'N', 'R'], passive))+
             '. ERK counters measure activity flux.', ha='center', fontsize=9)
    fig.tight_layout(rect=(0, .08, 1, .96))
    save(fig, output, 'division-memory-cue-regeneration', notes)
    return notes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    cfg, result, out = read(args.root)
    output = args.output or args.root
    notes = plots(cfg, result, out, output, midpulse_signal(args.root, cfg))
    notes['input_hashes'] = {name: hashlib.sha256((args.root/name).read_bytes()).hexdigest()
                            for name in ['registration.json', 'result.json', 'independent_audit.json']}
    notes['plotter_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (output/'figure_notes.json').write_text(json.dumps(notes, indent=2, allow_nan=False)+'\n')
    print(json.dumps(dict(figures=notes['figures'], primary_solver=notes['primary_solver'])))


if __name__ == '__main__':
    main()
