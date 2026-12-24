"""Three publication-ready, source-separated views of the bounded identity assay.

This reader does not integrate, select cases, change thresholds or count nested
solver/source repeats as independent preparations. It requires a qualified run.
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
CONTEXTS = ['common', 'autocrine', 'blocked', 'no_auto']
NAMES = {'common': 'Identical supplied signal', 'autocrine': 'Own evolving ligand',
         'blocked': 'Receptor input blocked', 'no_auto': 'Supplied signal; no autoactivation'}
MARKERS = ['o', '^']


def read(root):
    cfg = json.loads((root/'registration.json').read_text())
    result = json.loads((root/'result.json').read_text())
    audit = json.loads((root/'independent_audit.json').read_text())
    if not result.get('complete') or not result.get('numerical_pass') or not audit.get('qualified'):
        raise ValueError('Complete, independently qualified assay required before plotting outcomes')
    return cfg, result, result['readouts']


def save(fig, output, name, notes):
    fig.savefig(output/(name+'.png'), dpi=190, bbox_inches='tight', facecolor='white')
    fig.savefig(output/(name+'.svg'), bbox_inches='tight', facecolor='white')
    plt.close(fig)
    notes['figures'].append(name)


def points(ax, values, position, profile, clock, *, size=17, label=None):
    values = np.asarray(values)
    jitter = np.linspace(-.045, .045, len(values))
    ax.scatter(position+jitter+(-.065 if clock == 0 else .065), values,
               marker=MARKERS[clock], s=size, color=COLORS[profile],
               facecolors=COLORS[profile] if clock == 0 else 'none',
               linewidths=.7, alpha=.6, label=label, zorder=3)


def plots(cfg, result, out, output):
    output.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False,
                         'axes.spines.right': False, 'svg.fonttype': 'none'})
    mi = list(cfg['solvers']).index(cfg['primary_solver'])
    cv = out['context_variants']
    def index(context, variant):
        matches = [i for i, row in enumerate(cv)
                   if row['context'] == context and row['variant'] == variant]
        if len(matches) != 1:
            raise ValueError('One declared context/variant required: '+context+'/'+variant)
        return matches[0]
    GN = np.asarray(out['GN'], dtype=float)
    states = np.asarray(out['normalized_state'], dtype=float)
    roots = np.asarray(out['normalized_root'], dtype=float)
    rootok = np.asarray(out['root_qualified'], dtype=bool)
    turnover = np.asarray(out.get('production_turnover', out.get('turnover')), dtype=float)
    clocks = np.asarray(out['source_dt'])
    P = cfg['populations']
    if GN.shape[:2] != (2, 2) or GN.shape[3:5] != (P, 2):
        raise ValueError('Both source clocks and all paired G/N preparations are required')
    source_handles = [Line2D([], [], color='#444444', marker=MARKERS[ci], ls='none',
                     markerfacecolor='#444444' if ci == 0 else 'none',
                     label=f'Source dt={dt:g}') for ci, dt in enumerate(clocks)]
    profile_handles = [Line2D([], [], color=COLORS[pi], marker='o', ls='none',
                      label=profile+'-origin') for pi, profile in enumerate(cfg['profiles'])]
    notes = dict(primary_solver=cfg['primary_solver'], preparations=P,
                 source_clocks=clocks.tolist(), figures=[],
                 scope='Same 24 paired chemical preparations; source clocks are separate inherited conditions, not independent replicates. No confidence intervals pool sources or solvers.')

    fig, axes = plt.subplots(2, 2, figsize=(11, 10))
    for ax, context, letter in zip(axes.flat, CONTEXTS, 'ABCD'):
        i = index(context, 'native')
        for ci in range(2):
            xy = GN[ci, mi, i, :, :, -1]
            for pi in range(P):
                ax.plot(xy[pi, :, 0], xy[pi, :, 1], color='#a4a4a4', alpha=.18, lw=.6)
            for oi in range(2):
                ax.scatter(xy[:, oi, 0], xy[:, oi, 1], marker=MARKERS[ci], s=27,
                           facecolors=COLORS[oi] if ci == 0 else 'none',
                           edgecolors=COLORS[oi], lw=.8, alpha=.65, zorder=3)
                stable = rootok[ci, mi, i, :, oi]
                rr = roots[ci, mi, i, stable, oi]
                ax.scatter(rr[:, 0], rr[:, 1], marker='+', color='black', s=38,
                           linewidths=.65, alpha=.35, zorder=4)
        ax.axvspan(.8, 1.02, ymin=0, ymax=.1/1.02, color=COLORS[0], alpha=.07)
        ax.axhspan(.8, 1.02, xmin=0, xmax=.1/1.02, color=COLORS[1], alpha=.07)
        ax.set(xlim=(-.02, 1.02), ylim=(-.02, 1.02), xlabel='Normalized G activity, g',
               ylabel='Normalized N activity, n', title=f'{letter}  {NAMES[context]}')
        ax.grid(alpha=.15)
    fig.suptitle('Do distinct source profiles remain distinct without neighbors?', fontsize=15)
    fig.legend(handles=profile_handles+source_handles+[Line2D([], [], marker='+',
               ls='none', color='black', label='Verified stable stationary profile')],
               loc='lower center', ncol=3, bbox_to_anchor=(.5, .025), frameon=False)
    fig.text(.5, .005, 'Final 190–200 G/N means; lines pair the same preparation. Symbols are endpoints, crosses are stable roots.',
             ha='center', fontsize=9)
    fig.tight_layout(rect=(0, .1, 1, .955))
    save(fig, output, 'intrinsic-memory-profiles', notes)

    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    late = [cfg['readout_times'].index(t) for t in [150., 200.]]
    for ax, context, letter in zip(axes[0], ['common', 'no_auto'], 'AB'):
        for vi, variant in enumerate(['mix10', 'RE_reset', 'pulse']):
            i = index(context, variant)
            d = np.asarray(out['recovery_distance'])[:, mi, i]
            for oi in range(2):
                for ci in range(2):
                    points(ax, np.maximum(d[ci, :, oi], 1e-14), vi+(-.12 if oi == 0 else .12), oi, ci)
        ax.axhline(cfg['limits']['perturbed_recovery'], color='black', ls='--', lw=1)
        ax.set(yscale='log', ylim=(1e-14, 2), xticks=range(3),
               xticklabels=['10% progenitor mix', 'R/E reset', 'Brief signal pulse'],
               ylabel='Largest normalized GNRE distance\nfrom matched native at 150 or 200',
               title=f'{letter}  Return after perturbation: {NAMES[context]}')
        ax.grid(axis='y', alpha=.15)
    for ax, oi, letter in zip(axes[1], range(2), 'CD'):
        for ki, context in enumerate(CONTEXTS):
            i = index(context, 'native')
            for ci in range(2):
                points(ax, turnover[ci, mi, i, :, oi], ki, oi, ci)
        ax.axhline(cfg['limits']['dominant_production_turnover'], color='black', ls='--', lw=1)
        ax.set(yscale='log', xticks=range(4), xticklabels=['Supplied', 'Own ligand', 'Blocked', 'No auto'],
               ylabel='Integrated new dominant-marker production\n/ initial dominant-marker amount',
               title=f'{letter}  Regeneration by 200: {cfg["profiles"][oi]}-origin cells')
        ax.grid(axis='y', alpha=.15)
    p = cfg['parameters']
    passive = {key: float(np.exp(-p[loss]*cfg['duration'])) for key, loss in
               [('G', 'kdg'), ('N', 'kdn'), ('R', 'kdfr')]}
    notes['passive_stock_fraction_upper_bounds'] = passive
    fig.suptitle('Restoration and regeneration are separate requirements', fontsize=15)
    fig.legend(handles=profile_handles+source_handles, loc='lower center', ncol=4,
               bbox_to_anchor=(.5, .035), frameon=False)
    fig.text(.5, .01, 'Dashed: registered limits. Passive initial G/N/R stock fractions at 200: '+
             ', '.join(f'{k} ≤ {v:.2e}' for k, v in passive.items())+'. ERK is activity flux.', ha='center', fontsize=9)
    fig.tight_layout(rect=(0, .1, 1, .955))
    save(fig, output, 'intrinsic-memory-restoration', notes)

    fig, axes = plt.subplots(3, 2, figsize=(12, 13))
    ax = axes[0, 0]
    memories = out['context_memory']
    memory_panels = [(context, memories[context]) for context in CONTEXTS]+[
        ('GN_encoded', out['GN_encoded_memory']),
        ('response', out['conditional_memory_with_response']),
        ('GN_encoded_response', out['GN_encoded_memory_with_response'])]
    notes['memory_hierarchy_counts'] = {}
    for ki, (name, memory) in enumerate(memory_panels):
        flags = np.asarray(memory, dtype=bool)[:, mi]
        vals = [int(flags[ci].sum()) for ci in range(2)]+[int(flags.all(0).sum())]
        notes['memory_hierarchy_counts'][name] = dict(source_counts=vals[:2], both_sources=vals[2])
        ax.bar(ki+np.array([-.24, 0, .24]), vals, width=.22,
               color=['#95bace', '#d5e3eb', '#285574'], edgecolor='#285574', lw=.6)
    ax.set(xticks=range(7), xticklabels=['Supplied\ncore', 'Own\nligand', 'Blocked', 'No\nauto',
           'Supplied\n+R/E reset', 'Supplied\n+response', 'Supplied\n+both'],
           ylim=(0, P+1), ylabel='Preparations meeting all memory rules',
           title='A  Support level and additional memory requirements')
    ax.tick_params(axis='x', labelsize=8)
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c, label=l) for c, l in
              zip(['#95bace', '#d5e3eb', '#285574'], [f'Source dt={clocks[0]:g}',
                  f'Source dt={clocks[1]:g}', 'Both sources'])], fontsize=8, frameon=False)
    ax.grid(axis='y', alpha=.15)
    ax = axes[0, 1]
    for ki, context in enumerate(CONTEXTS):
        i = index(context, 'native')
        native = np.take(states[:, mi, i, ..., :4], late, axis=-2)
        separation = abs(native[:, :, 0]-native[:, :, 1]).max((-1, -2))
        for ci in range(2):
            points(ax, np.maximum(separation[ci], 1e-14), ki, 0, ci)
    ax.axhline(cfg['limits']['perturbed_recovery'], color='black', ls='--', lw=1)
    ax.set(yscale='log', ylim=(1e-14, 2), xticks=range(4),
           xticklabels=['Supplied', 'Own ligand', 'Blocked', 'No auto'],
           ylabel='Largest full GNRE origin separation\nat 150 or 200',
           title='B  Continuous separation avoids the ablation band confound')
    ax.grid(axis='y', alpha=.15)
    ax = axes[1, 0]
    t = cfg['readout_times'].index(110.)
    for ki, context in enumerate(['common', 'no_auto']):
        native, pulse = index(context, 'native'), index(context, 'pulse')
        delta = GN[:, mi, pulse, ..., t, :]-GN[:, mi, native, ..., t, :]
        contrast = abs(delta[:, :, 0]-delta[:, :, 1]).max(-1)
        for ci in range(2):
            points(ax, contrast[ci], ki, 0, ci)
    ax.axhline(cfg['limits']['response_floor'], color='black', ls='--', lw=1)
    ax.set(xticks=[0, 1], xticklabels=['Supplied signal', 'No autoactivation'],
           ylabel='Maximum G/N component of\nG-origin minus N-origin pulse response',
           title='C  Response contrast at the same 10% signal pulse')
    ax.grid(axis='y', alpha=.15)
    ax = axes[1, 1]
    merges = {}
    for ki, context in enumerate(CONTEXTS):
        i = index(context, 'native')
        merged = np.asarray(out['pair_merged'], dtype=bool)[:, mi, i]
        vals = [int(merged[ci].sum()) for ci in range(2)]+[int(merged.all(0).sum())]
        merges[context] = dict(source_counts=vals[:2], both_sources=vals[2])
        ax.bar(ki+np.array([-.24, 0, .24]), vals, width=.22,
               color=['#95bace', '#d5e3eb', '#285574'], edgecolor='#285574', lw=.6)
    notes['native_same_stable_root_and_continuous_merge'] = merges
    ax.set(xticks=range(4), xticklabels=['Supplied', 'Own ligand', 'Blocked', 'No auto'],
           ylim=(0, P+1), ylabel='Preparations with same stable root\nand GNRE separation ≤ 0.01',
           title='D  Do G/N-origin paths actually merge?')
    ax.grid(axis='y', alpha=.15)
    for ax, context, letter in zip(axes[2], ['common', 'no_auto'], 'EF'):
        ni, pi = index(context, 'native'), index(context, 'pulse')
        for oi in range(2):
            for ci in range(2):
                for component in range(2):
                    response = GN[ci, mi, pi, :, oi, :, component]-GN[ci, mi, ni, :, oi, :, component]
                    mean = response.mean(0)
                    ax.plot(cfg['readout_times'], mean, color=COLORS[oi],
                            ls='-' if component == 0 else '--',
                            marker=MARKERS[ci], markersize=4, lw=1, alpha=.8,
                            markerfacecolor=COLORS[oi] if ci == 0 else 'white')
        ax.axhline(0, color='black', lw=.65)
        ax.set(xlabel='Elapsed assay time', ylabel='Pulse minus matched native\nnormalized G/N window mean',
               title=f'{letter}  Response and withdrawal: {NAMES[context]}')
        ax.grid(alpha=.15)
    fig.suptitle('Conditional memory, support level and functional response', fontsize=15)
    fig.legend(handles=profile_handles+source_handles+[Line2D([], [], color='black',
               ls='-', label='G response'), Line2D([], [], color='black', ls='--', label='N response')],
               loc='lower center', ncol=3, bbox_to_anchor=(.5, .025), frameon=False)
    fig.text(.5, .005, 'Same 24 preparations throughout. Supplied-signal memory is conditional; it is not ligand independence or a biological lineage.',
             ha='center', fontsize=9)
    fig.tight_layout(rect=(0, .085, 1, .96))
    save(fig, output, 'intrinsic-memory-support-response', notes)
    return notes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    output = args.output or args.root
    cfg, result, out = read(args.root)
    notes = plots(cfg, result, out, output)
    notes['input_hashes'] = {name: hashlib.sha256((args.root/name).read_bytes()).hexdigest()
                            for name in ['registration.json', 'result.json', 'independent_audit.json']}
    notes['plotter_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (output/'figure_notes.json').write_text(json.dumps(notes, indent=2, allow_nan=False)+'\n')
    print(json.dumps(dict(figures=notes['figures'], primary_solver=notes['primary_solver'])))


if __name__ == '__main__':
    main()
