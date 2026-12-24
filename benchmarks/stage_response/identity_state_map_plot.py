"""Plot saved state-map roots; no new root search or classifications."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def plot(root):
    root = Path(root)
    load = lambda name: json.loads((root/name).read_text())
    cfg, singles, mixtures, result, endpoints = [load(name+'.json') for name in ['registration', 'single_cell', 'mixtures', 'result', 'endpoints']]
    p = cfg['parameters']
    B = np.array([(p['vsg1']+p['vsg2'])/p['kdg'], (p['vsn1']+p['vsn2'])/p['kdn']])
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'svg.fonttype': 'none'})
    fig, ax = plt.subplots(2, 2, figsize=(12, 9), constrained_layout=True)
    for ai, gene in enumerate(['G', 'N']):
        for label, color, size in [('stable', '#176b82', 13), ('unstable', '#b45542', 7), ('marginal', '#7e5a99', 12)]:
            points = [(s['signal'], r['state'][ai]/B[ai]) for s in singles for r in s['roots'] if r['stability'] == label]
            if points:
                a = np.array(points)
                ax[0, ai].scatter(a[:, 0], a[:, 1], s=size, color=color, label=label, alpha=.8)
        for fold in result['folds']:
            ax[0, ai].scatter(fold['signal'], fold['state'][ai]/B[ai], marker='D', s=45, facecolors='white', edgecolors='#252525', zorder=5)
        for uniform in result['uniform']:
            if uniform['shared_stability'] == 'stable':
                ax[0, ai].scatter(uniform['ligand'], uniform['state'][ai]/B[ai], marker='*', s=150, c='#d59a20', edgecolors='#252525', zorder=6)
        ax[0, ai].set(xlabel='Imposed ligand input F (model units)', ylabel=f'{gene} / production bound', xlim=(0, .14), ylim=(-.02, 1.02), title=f'{"AB"[ai]}  Single-cell {gene} branches')
    ax[0, 0].legend(loc='lower right', fontsize=9)
    ax[0, 1].text(.98, .68, 'Diamond: verified fold\nStar: stable endogenous uniform state\nFull search extends to F = 0.28', ha='right', va='top', transform=ax[0, 1].transAxes, fontsize=9)
    # Composition points are band descriptions, not estimated biological fractions.
    seen, points = set(), []
    for case in mixtures:
        if case['variant'] != 'reference':
            continue
        counts = np.array(case['counts'])
        for r in case['roots']:
            if r['stability'] != 'stable' or not r['distinct']:
                continue
            code = np.array(r['bands'])
            n, g = counts[code == 0].sum()/16, counts[code == 1].sum()/16
            other = counts[code == 3].sum()/16
            key = (n, g, round(r['ligand'], 7), other)
            if key not in seen:
                seen.add(key)
                points.append([n, g, r['ligand'], other])
    if points:
        a = np.array(points)
        sc = ax[1, 0].scatter(a[:, 0], a[:, 1], c=a[:, 2], cmap='viridis', s=35, edgecolors='white', linewidths=.35)
        fig.colorbar(sc, ax=ax[1, 0], label='Self-consistent common ligand F', shrink=.75)
    ax[1, 0].plot([0, 1], [1, 0], '--', c='#999999', lw=1)
    ax[1, 0].set(xlabel='Fraction in original N-dominant band', ylabel='Fraction in original G-dominant band', xlim=(-.03, 1.03), ylim=(-.03, 1.03), title='C  Stable mixed states at reference coefficients')
    ax[1, 0].text(.04, .96, 'Distinct profile groups; shared pool\nGap to diagonal: coactive/Other cells\nFinite discovery, not exhaustive', transform=ax[1, 0].transAxes, va='top', fontsize=9)
    with np.load(Path(cfg['parent']['root'])/'h4-initial.npz') as parent:
        sites = parent['sites']
    lookup = {(r['branch'], r['scale_index'], r['topology_index'], r['preparation_index']): r for r in endpoints if r['step'] == 'h4'}
    native, restored = [], []
    for li in range(2):
        for bi in range(2):
            for pi in range(24):
                pair = []
                for branch in [0, 2]:
                    r = lookup[(branch, li, bi, pi)]
                    host = r['active_indices'].index(int(sites[li, pi, 0]))
                    pair.append(np.array(r['solvers']['primary']['state'])[host, :2]/B)
                native.append(pair[0]); restored.append(pair[1])
                a = np.array(pair)
                ax[1, 1].plot(a[:, 0], a[:, 1], color='#bbbbbb', alpha=.3, lw=.6)
    for points, color, label in [(native, '#286f9c', 'Native'), (restored, '#bd643e', 'Restored secretion')]:
        a = np.array(points)
        if label == 'Native':
            ax[1, 1].scatter(a[:, 0], a[:, 1], s=55, facecolors='none', edgecolors=color, alpha=.8, label=label)
        else:
            ax[1, 1].scatter(a[:, 0], a[:, 1], s=22, c=color, alpha=.65, label=label)
    ax[1, 1].set(xlabel='Host G / production bound', ylabel='Host N / production bound', xlim=(-.03, 1.03), ylim=(-.03, 1.03), title='D  Roots nearest the actual tissue endpoints')
    ax[1, 1].legend(fontsize=9)
    ax[1, 1].text(.97, .97, 'Same 24 reused preparations\nBoth contexts / inherited scales\nFixed graphs; h/4 endpoints', ha='right', va='top', transform=ax[1, 1].transAxes, fontsize=9)
    fig.suptitle('Stable profiles exist; local stability does not establish their formation or identity', fontsize=14)
    for ext in ['png', 'svg']:
        fig.savefig(root/('state-map.'+ext), dpi=180)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
    for u in result['uniform']:
        label = f"g={u['state'][0]/B[0]:.2f}, n={u['state'][1]/B[1]:.2f} ({u['shared_stability']})"
        for axis, name in zip(axes, ['ring', 'degree_six']):
            row = u['local'][name]
            axis.plot(row['laplacian'], row['mode_max_real'], 'o-', ms=3, label=label)
            axis.set(xlabel='Transport Laplacian eigenvalue', ylabel='Largest growth rate (model time⁻¹)', title=name.replace('_', ' '))
            axis.axhline(0., color='#555555', ls='--', lw=1)
    axes[1].legend(fontsize=8)
    fig.suptitle('Uniform endogenous equilibria: local initiation modes at matched total exchange')
    for ext in ['png', 'svg']:
        fig.savefig(root/('uniform-modes.'+ext), dpi=180)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root')
    plot(parser.parse_args().root)
