"""Qualified views of identity maintenance with population-generated ligand.

No trajectory is solved here. Every preparation, source clock and descendant
is retained; cells, descendants and repeated numerical methods are not new
experimental replicates. Origin colors are observations, never kinetic labels.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np


COLORS = {1: '#1775a7', 0: '#d17a12', -1: '#a3adb3'}
MARKERS = ['o', '^']
CONTEXT_NAMES = {'common': 'Supplied S0', 'shared': 'Shared endogenous',
                 'local': 'Local endogenous', 'rewired': 'Temporary rewiring'}


def read(root):
    """Gate all scientific array reads on completion and independent audit."""
    root = Path(root)
    cfg = json.loads((root/'registration.json').read_text())
    result = json.loads((root/'result.json').read_text())
    audit = json.loads((root/'independent_audit.json').read_text())
    if not result.get('complete') or not result.get('numerical_pass') or not audit.get('qualified'):
        raise ValueError('Complete independently qualified evidence required before outcome figures')
    result['_plot_independent_audit_qualified'] = True
    with np.load(root/'initial.npz', allow_pickle=False) as z:
        initial = {name: z[name] for name in z.files}
    def case_reader(name):
        with np.load(root/'cases'/(name+'.npz'), allow_pickle=False) as z:
            result = {f'w{wi}_{field}': z[f'w{wi}_{field}'] for wi in [1, 2, 3]
                      for field in ['GN', 'GNRE', 'F', 'signal', 'ancestor', 'capacities',
                                    'state', 'GNR_origin', 'F_origin']}
            result['phase4_state'] = z['phase4_state'][[0, -1]].copy()
            result['phase4_capacities'] = z['phase4_capacities']
            return result
    return cfg, result, initial, case_reader


def _save(fig, output, name, notes):
    fig.savefig(output/(name+'.png'), dpi=190, bbox_inches='tight', facecolor='white')
    fig.savefig(output/(name+'.svg'), bbox_inches='tight', facecolor='white')
    plt.close(fig)
    notes['figures'].append(name)


def plots(cfg, result, initial, output, case_reader):
    if not (result.get('complete') and result.get('numerical_pass')
            and result.get('_plot_independent_audit_qualified')):
        raise ValueError('Independent qualification is required for all outcome plots')
    output = Path(output); output.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False,
                        'axes.spines.right': False, 'svg.fonttype': 'none'})
    P, n = cfg['populations'], cfg['cells']
    contexts, counts, solvers = cfg['contexts'], cfg['counts'], list(cfg['solvers'])
    primary = cfg['primary_solver']; mi = solvers.index(primary)
    clocks = np.asarray(initial['source_dt']); stable = np.asarray(initial['stable_codes'], int)
    if stable.shape != (2, P, n):
        raise ValueError('Both source clocks and every source ancestor required')
    p = cfg['parameters']
    B = np.array([(p['vsg1']+p['vsg2'])/p['kdg'], (p['vsn1']+p['vsn2'])/p['kdn'],
                  (p['vsfr1']+p['vsfr2'])/p['kdfr'], 1.])
    source_gate = (np.asarray(initial['formation_opposing'], bool)
                   & ((stable == 0).sum(-1) >= 2) & ((stable == 1).sum(-1) >= 2))
    eligible_both = source_gate.all(0)
    strong = np.asarray(result['strong_flags'], bool)
    if strong.shape != (2, len(solvers), len(contexts), P):
        raise ValueError('Complete clock/solver/context/preparation classification required')
    records = result['records']
    handles = [Line2D([], [], color='#505b63', marker=MARKERS[ci], ls='none',
                     mfc='#505b63' if ci == 0 else 'white',
                     label=f'Source h={dt:g} (paired)') for ci, dt in enumerate(clocks)]
    origin_handles = [Patch(color=COLORS[c], label=label) for c, label in
                      [(1, 'Measured stable G origin'), (0, 'Measured stable N origin'),
                       (-1, 'C / Other / late strict origin')]]
    notes = dict(figures=[], all_preparations=P, initial_cells=n,
                 primary_solver=primary, source_clocks=clocks.tolist(),
                 source_eligible_both_count=int(eligible_both.sum()),
                 stable_source_origins=[dict(N=int((s == 0).sum()), G=int((s == 1).sum()),
                                            not_stable_strict=int(((s != 0)&(s != 1)).sum())) for s in stable],
                 scope='Existing chemical preparations, zero new zygotes. Clocks, solvers, cells and descendants remain nested. Natural ligand reception is population-supported, not closed-cell independence. Rewiring changes a declared ring adjacency, not physical motion.')
    cache = {}
    def case(ci, pi, context, count):
        name = f'c{ci}-{pi:02d}-{context}-{count}-{primary}'
        if name not in cache: cache[name] = case_reader(name)
        return cache[name]
    def rec(ci, pi, context, count):
        return records[f'c{ci}-{pi:02d}-{context}-{count}-{primary}']
    def summary(ci, context, count):
        rows = [r for r in result['rows'] if r['source_clock'] == ci and r['solver'] == primary
                and r['context'] == context and r['count'] == count]
        if len(rows) != 1: raise ValueError('Exactly one complete summary row per arm required')
        return rows[0]

    fig = plt.figure(figsize=(13, 10))
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 1.05])
    ax = fig.add_subplot(grid[0, 0]); x = np.arange(len(contexts))
    all_pass = strong.all(0).all(0)
    notes['context_all_clock_solver_pass_counts'] = {}
    for si, solver in enumerate(solvers):
        values = strong[:, si].all(0).sum(-1)
        positions = x + (si-.5)*.24
        bars = ax.bar(positions, values, width=.22, color='#285574' if solver == primary else '#cedee7',
                      edgecolor='#285574', lw=.8, label=solver+'; both source clocks')
        for bar, value in zip(bars, values):
            ax.text(bar.get_x()+bar.get_width()/2, value+.3, str(int(value)), ha='center', fontsize=9)
    for xi, context in enumerate(contexts): notes['context_all_clock_solver_pass_counts'][context] = int(all_pass[xi].sum())
    ax.axhline(int(eligible_both.sum()), color='#757575', ls=':', lw=1,
               label=f'Source-eligible bound: {int(eligible_both.sum())}/{P}')
    ax.axhline(cfg['limits']['evidence_preparations'], color='black', ls='--', lw=.8,
               label='Registered condition evidence floor')
    ax.set(xticks=x, xticklabels=[CONTEXT_NAMES[c].replace(' ', '\n', 1) for c in contexts],
           ylim=(0, P+1.8), ylabel=f'Preparations out of all {P}', title='A  Full condition-level conjunction')
    ax.legend(frameon=False, fontsize=8, loc='upper right'); ax.grid(axis='y', alpha=.15)
    ax = fig.add_subplot(grid[0, 1]); values = []
    for ci in range(2):
        s = stable[ci]; amounts = [int((s == 0).sum()), int((s == 1).sum()), int(((s != 0)&(s != 1)).sum())]
        values.append(amounts); bottom = 0
        for amount, color in zip(amounts, [COLORS[0], COLORS[1], COLORS[-1]]):
            ax.bar(ci, amount, bottom=bottom, color=color, width=.6)
            if amount: ax.text(ci, bottom+amount/2, str(amount), ha='center', va='center', color='white' if color != COLORS[-1] else '#25343d')
            bottom += amount
        ax.text(ci, P*n*1.02, f'{amounts[0]+amounts[1]} strict origins', ha='center', fontsize=9)
    ax.set(xticks=[0, 1], xticklabels=[f'h={dt:g}' for dt in clocks], ylim=(0, P*n*1.11),
           ylabel=f'All {P*n} source ancestors', title='B  Conditional origins are a subset of the source')
    ax.grid(axis='y', alpha=.15)
    ax = fig.add_subplot(grid[1, :])
    matrix = np.where(~eligible_both[None, :], 0, np.where(all_pass, 2, 1))
    ax.imshow(matrix, cmap=ListedColormap(['#d7dde0', '#e7baaa', '#3c7c86']), vmin=0, vmax=2, aspect='auto')
    ax.set(xticks=np.arange(P), xticklabels=np.arange(P), yticks=np.arange(len(contexts)),
           yticklabels=[CONTEXT_NAMES[c] for c in contexts], xlabel=f'Preparation ID; all {P} retained',
           title='C  Every preparation; pass requires both source clocks and both solvers')
    ax.set_xticks(np.arange(-.5, P, 1), minor=True); ax.set_yticks(np.arange(-.5, len(contexts), 1), minor=True)
    ax.grid(which='minor', color='white', lw=.8); ax.tick_params(which='minor', length=0)
    fig.suptitle('State-choice memory with population-generated ligand: existing chemical preparations', fontsize=15)
    fig.legend(handles=origin_handles+[Patch(color='#d7dde0', label='Source abundance/formation gate failed'),
        Patch(color='#e7baaa', label='Eligible; condition criterion failed'), Patch(color='#3c7c86', label='Full condition criterion passed')],
        loc='lower center', ncol=3, bbox_to_anchor=(.5, .035), frameon=False, fontsize=8.5)
    fig.text(.5, .008, 'Zero new zygotes. Source eligibility bounds the full criterion; conditional origin counts do not enlarge the cohort.', ha='center', fontsize=9)
    fig.tight_layout(rect=(0, .12, 1, .95)); _save(fig, output, 'endogenous-identity-cohort', notes)

    fig, axes = plt.subplots(2, len(contexts), figsize=(16, 9.5))
    maximum = 1.04
    for xi, context in enumerate(contexts):
        for ki, count in enumerate(counts):
            ax = axes[ki, xi]
            for ci in range(2):
                for pi in range(P):
                    data = case(ci, pi, context, count)
                    xy = np.asarray(data['w3_GN'])/B[:2]
                    origin = stable[ci, pi, np.asarray(data['w3_ancestor'], int)]
                    maximum = max(maximum, float(xy.max())+.025)
                    for code in [-1, 0, 1]:
                        take = (origin == code) if code != -1 else ((origin != 0)&(origin != 1))
                        ax.scatter(xy[take, 0], xy[take, 1], marker=MARKERS[ci], s=12,
                                   facecolors=COLORS[code] if ci == 0 else 'none', edgecolors=COLORS[code],
                                   lw=.45, alpha=.30 if code >= 0 else .18)
            naive = case_reader(f'naive-{context}-{count}-{primary}')
            xy = np.asarray(naive['w3_GN'])/B[:2]
            maximum = max(maximum, float(xy.max())+.025)
            ax.scatter(xy[:, 0], xy[:, 1], marker='*', s=48, color='black', alpha=.55, zorder=6)
    for xi, context in enumerate(contexts):
        for ki, count in enumerate(counts):
            ax = axes[ki, xi]
            ax.add_patch(Rectangle((.8, 0), maximum-.8, .1, color=COLORS[1], alpha=.06, zorder=0))
            ax.add_patch(Rectangle((0, .8), .1, maximum-.8, color=COLORS[0], alpha=.06, zorder=0))
            ax.set(xlim=(-.02, maximum), ylim=(-.02, maximum), xlabel='Normalized G activity, g',
                   ylabel='Normalized N activity, n', title=f'{"ABCDEFGH"[ki*len(contexts)+xi]}  {CONTEXT_NAMES[context]}\n'+
                   (f'Undivided: {n} cells' if count == 'undivided' else f'Two divisions: {n}→{2*n}→{4*n}'))
            ax.grid(alpha=.15)
    fig.suptitle('Every final cell profile: endogenous signals can preserve or change a prior choice', fontsize=15)
    fig.legend(handles=origin_handles+handles+[Line2D([], [], color='black', marker='*', ls='none', label='Canonical naive control')],
               loc='lower center', ncol=3, bbox_to_anchor=(.5, .032), frameon=False, fontsize=9)
    fig.text(.5, .008, f'{cfg["readout_window"]:g}-unit means ending at {cfg["duration"]:g}; each marker is a cell/descendant, not an independent preparation. Colors record source origins, not current identities.', ha='center', fontsize=9)
    fig.tight_layout(rect=(0, .12, 1, .95)); _save(fig, output, 'endogenous-identity-profiles', notes)

    fig, axes = plt.subplots(3, 2, figsize=(14, 14.5))
    for ki, count in enumerate(counts):
        ax = axes[0, ki]
        for ci in range(2):
            for pi in range(P):
                r = rec(ci, pi, 'rewired', count); codes = np.asarray(r['source_codes'])
                delta = np.asarray(r['min_context_displacement']); distance = np.asarray(r['max_return_GNRE'])
                for code in [-1, 0, 1]:
                    take = codes == code if code != -1 else ((codes != 0)&(codes != 1))
                    ax.scatter(delta[take], distance[take], s=17, marker=MARKERS[ci],
                               facecolors=COLORS[code] if ci == 0 else 'none', edgecolors=COLORS[code],
                               lw=.5, alpha=.4 if code >= 0 else .18)
                sham_failed = ((codes == 0)|(codes == 1)) & ~np.asarray(r['local_reference_stable'], bool)
                ax.scatter(delta[sham_failed], distance[sham_failed], color='#333333', marker='x', s=17, lw=.65, alpha=.6)
        ax.axvline(cfg['limits']['response_floor'], color='black', ls='--', lw=.8)
        ax.axhline(cfg['limits']['return_distance'], color='black', ls=':', lw=.8)
        ax.set(xscale='symlog', yscale='symlog', xlabel='Least descendant G/N displacement at 100',
               ylabel='Largest G/N/R/ERK distance from local\nat 150 or 200',
               title=f'{"AB"[ki]}  Rewiring challenge; '+('undivided' if count == 'undivided' else '16→64'))
        ax.set_xscale('symlog', linthresh=1e-4); ax.set_yscale('symlog', linthresh=1e-4); ax.grid(alpha=.15)
        ax.set_xlim(0, max(.015, ax.get_xlim()[1])); ax.set_ylim(0, max(.015, ax.get_ylim()[1]))
    ax = axes[1, 0]
    flags = ['regenerated_retention', 'inheritance', 'effective_context_challenge', 'return_to_local']
    for ci in range(2):
        for ki, count in enumerate(counts):
            row = summary(ci, 'rewired', count)
            for code, label in [(1, 'G'), (0, 'N')]:
                den = row[label+'_stable_source_origins']
                values = [row[label+'_'+f+'_count']/den if den else np.nan for f in flags]
                offset = (ci-.5)*.07+(ki-.5)*.18+(code-.5)*.035
                ax.plot(np.arange(len(flags))+offset, values, color=COLORS[code], marker=MARKERS[ci],
                        ls='-' if ki == 0 else '--', lw=.8, ms=4, mfc=COLORS[code] if ci == 0 else 'white', alpha=.8)
    ax.set(xticks=range(len(flags)), xticklabels=['Regenerated\nretention', 'Maternal-profile\ninheritance',
               'Effective\nrewiring', 'Return to\nlocal reference'], ylim=(-.035, 1.04),
           ylabel='Fraction of measured stable source origins', title='C  Conditional family tests; every descendant required')
    ax.grid(axis='y', alpha=.15)
    ax = axes[1, 1]
    groups = [(context, count) for context in contexts for count in counts]
    short = dict(common='S0', shared='Shared', local='Local', rewired='Rewired')
    labels = [short[c]+'\n'+(str(n) if count == 'undivided' else f'{n}→{4*n}') for c, count in groups]
    production_ranges = {}
    for ci in range(2):
        for j, (context, count) in enumerate(groups):
            for code in [1, 0]:
                values = [value for pi in range(P) for cc, value in zip(rec(ci, pi, context, count)['source_codes'],
                    rec(ci, pi, context, count)['min_actual_last_window_production_ratio']) if cc == code and value is not None]
                a = np.asarray(values, float)
                if len(a):
                    production_ranges[f'{ci}/{context}/{count}/{code}'] = [float(a.min()), float(a.max())]
                    ax.scatter(j+np.linspace(-.035, .035, len(a))+(ci-.5)*.08+(code-.5)*.13, a,
                               color=COLORS[code] if ci == 0 else None, facecolors=COLORS[code] if ci == 0 else 'none',
                               edgecolors=COLORS[code], marker=MARKERS[ci], s=10, lw=.4, alpha=.4)
    ax.set(xticks=range(len(groups)), xticklabels=labels, yscale='log',
           ylabel='New marker production during 125–200\n/ actual marker amount at 125+',
           title='D  Direct production after the final birth (descriptive)')
    ax.tick_params(axis='x', labelsize=8); ax.grid(axis='y', alpha=.15)
    notes['actual_last_window_production_ranges'] = production_ranges
    mass_errors, exchange_ranges = [], []
    for ci in range(2):
        for j, (context, count) in enumerate(groups):
            for pi in range(P):
                d = case(ci, pi, context, count); V = d['w3_capacities']; nn = len(V); y = d['w3_state']
                T = y[15*nn:16*nn]; PF, DF = y[13*nn:14*nn].sum(), y[14*nn:15*nn].sum()
                Q0 = float(initial['initial_total'][pi]); oldP = float(initial['production'][ci, pi]); oldD = float(initial['degradation'][ci, pi])
                current = float(V@y[4*nn:5*nn])
                scale = max(Q0, abs(oldP+PF), abs(oldD+DF), 1e-300)
                error = abs(current-Q0-oldP+oldD-PF+DF)/scale
                mass_errors.append(error); exchange_ranges.extend([float(T.min()), float(T.max())])
                for value in [float(T.min()), float(T.max())]:
                    axes[2, 0].scatter(j+(ci-.5)*.12+(pi-(P-1)/2)*.002, value, marker=MARKERS[ci],
                                       s=10, facecolors='#426f85' if ci == 0 else 'none', edgecolors='#426f85', lw=.45, alpha=.3)
                axes[2, 1].scatter(j+(ci-.5)*.12+(pi-(P-1)/2)*.002, max(error, 1e-18), marker=MARKERS[ci],
                                  s=10, facecolors='#426f85' if ci == 0 else 'none', edgecolors='#426f85', lw=.45, alpha=.4)
    axes[2, 0].axhline(0, color='black', lw=.8)
    axes[2, 0].set(xticks=range(len(groups)), xticklabels=labels, ylabel='Smallest / largest descendant net exchange T',
                  title='E  Signed redistribution is not ligand production')
    axes[2, 0].set_yscale('symlog', linthresh=.001)
    axes[2, 1].axhline(cfg['limits']['relative_ligand_budget'], color='black', ls='--', lw=.8)
    axes[2, 1].set(xticks=range(len(groups)), xticklabels=labels, yscale='log',
                  ylabel='Relative global ligand-budget residual at 200',
                  title='F  Combined formation + continuation ligand balance')
    for ax in axes[2]: ax.tick_params(axis='x', labelsize=8); ax.grid(axis='y', alpha=.15)
    notes['maximum_final_combined_ligand_budget_error'] = float(max(mass_errors))
    notes['final_signed_exchange_range'] = [float(min(exchange_ranges)), float(max(exchange_ranges))]
    notes['rewire_challenge_robust_rows'] = result['rewire_challenge_robust_rows']
    fig.suptitle('Changed neighbors: measure the challenge before interpreting persistence', fontsize=15)
    fig.legend(handles=origin_handles+handles+[Line2D([], [], color='#333333', marker='x', ls='none', label='Stable origin; local reference failed'),
                    Line2D([], [], color='#555555', ls='-', label='Undivided (panel C)'),
                    Line2D([], [], color='#555555', ls='--', label='Divided (panel C)')],
               loc='lower center', ncol=4, bbox_to_anchor=(.5, .036), frameon=False, fontsize=8.5)
    fig.text(.5, .016, 'A/B: right of dashed and below dotted lines is effective and numerically returned; full return also requires retained, regenerated identity and a stable local reference.', ha='center', fontsize=8.5)
    fig.text(.5, .003, 'D: 75-unit production is a post-birth descriptor only for divided arms; undivided arms use the same time window. Full numerical audit covers every accepted state.', ha='center', fontsize=8.5)
    fig.tight_layout(rect=(0, .1, 1, .96)); _save(fig, output, 'endogenous-identity-rewiring', notes)
    return notes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path); parser.add_argument('--output', type=Path)
    args = parser.parse_args(); cfg, result, initial, reader = read(args.root)
    output = args.output or args.root
    notes = plots(cfg, result, initial, output, reader)
    notes['input_hashes'] = {name: hashlib.sha256((args.root/name).read_bytes()).hexdigest()
                           for name in ['registration.json', 'result.json', 'independent_audit.json', 'initial.npz']}
    notes['plotter_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (output/'figure_notes.json').write_text(json.dumps(notes, indent=2, allow_nan=False)+'\n')
    print(json.dumps(dict(figures=notes['figures'], context_counts=notes['context_all_clock_solver_pass_counts'])))


if __name__ == '__main__': main()
