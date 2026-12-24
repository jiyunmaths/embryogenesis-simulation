"""Read-only analysis of saved zygote-run trajectories (histories 1311-1315) against the
old pocket pressure law's stability threshold.  No simulation is run, no file is edited.

Old law (zygote-closed-loop/run.py: local_pressure; zygote-cavity-merger/run.py: pressure):
    p(v) = 0.25 + 1.5 v + A [ (v+F)^(-1/3) - F^(-1/3) ],   F = 0.025
    A = gamma (1 + 0.22 rho),  gamma = 45 (0.025+F)^(4/3) = 0.8289   (merger law: no rho term)
dp/dv = 1.5 - (A/3)(v+F)^(-4/3): NEGATIVE below v* (ripening-favourable: larger pocket has
lower pressure), POSITIVE above v* (stabilizing).  v* = (A/4.5)^(3/4) - F.
A set of N equal connected pockets of total W is linearly stable iff W/N > v*.

Run from the repository root:  python reviews/2026-12-05-claude-saved-trajectory-ripening.py
"""
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SR = ROOT / 'archive/study-reviews'
F, KAPPA = 0.025, 1.5
GAMMA = 45.0 * (0.025 + F) ** (4.0 / 3.0)
OUT = ROOT / 'reviews/2026-12-05-claude-saved-trajectory-ripening.json'


def v_star(A):
    return (A / (3.0 * KAPPA)) ** 0.75 - F


def bracket(mult=1.0, rho=True):
    if not rho:
        return (v_star(mult * GAMMA),) * 2
    return v_star(mult * GAMMA * 0.78), v_star(mult * GAMMA * 1.22)   # rho in [-1, 1]


def run_rows(path, mult, rho=True):
    b = json.loads(path.read_text())
    snaps = [s for s in b['snapshots'] if s.get('t', 0) >= 18.0 - 1e-9]
    lo, hi = bracket(mult, rho)
    rows = []
    for s in snaps:
        W, sh, n = s.get('water', 0.0), s.get('share', 0.0), s.get('wet', 0)
        rows.append(dict(t=s['t'], W=W, share=sh, wet=n, L=sh * W,
                         others_mean=(W - sh * W) / (n - 1) if n > 1 else None,
                         mergers=len(s.get('new_wet_pairs', []) or [])))
    end = rows[-1]
    leaders = [tuple(map(tuple, s.get('lead', []))) for s in snaps]
    return dict(file=str(path.relative_to(ROOT)), curvature_multiplier=mult, v_star_bracket=[lo, hi],
                end=end, L_max=max(r['L'] for r in rows),
                L_over_vstar_end=[end['L'] / hi, end['L'] / lo],
                equal_split_per_pocket_end=end['W'] / max(end['wet'], 1),
                equal_split_stable=(end['W'] / max(end['wet'], 1)) > lo,
                merger_events_after_18=sum(r['mergers'] for r in rows),
                leader_changes_after_18=sum(1 for a, c in zip(leaders, leaders[1:]) if a != c),
                n_snapshots=len(rows))


def merger_rows(path):
    d = json.loads(path.read_text())
    lo, hi = bracket(1.0, rho=False)
    out = {}
    for cond, rec in d['records'].items():
        s = rec['snapshots'][-1]
        W, sh, grp = s.get('water', 0.0), s.get('share', 0.0), s.get('groups', 0)
        out[cond] = dict(t=s['t'], W=W, share=sh, groups=grp, L=sh * W, L_over_vstar=sh * W / lo,
                         equal_split_per_group=W / max(grp, 1), equal_split_stable=W / max(grp, 1) > lo)
    return dict(file=str(path.relative_to(ROOT)), v_star=lo, conditions=out)


def contact_turnover(seed):
    """Dry-scaffold cell-cell contacts after t=18: new contacts, lost contacts, and new
    pocket-pocket (shared Plateau border) links between two pockets that both existed before."""
    z = np.load(SR / f'2026-12-04-zygote-closed-loop/branches/scaffold-{seed}.npz')
    times = sorted({float(k.split(':')[0]) for k in z.files})
    def graph(t):
        key = f'{t:g}:g'
        adj = z[key] > 0
        adj = adj | adj.T
        n = len(adj)
        edges = {(i, j) for i in range(n) for j in range(i + 1, n) if adj[i, j]}
        links = set()
        for a in range(n):
            nb = [b for b in range(a + 1, n) if adj[a, b]]
            for x in range(len(nb)):
                for y in range(x + 1, len(nb)):
                    b, c = nb[x], nb[y]
                    if adj[b, c]:
                        e = [(a, b), (a, c), (b, c)]
                        for p in range(3):
                            for q in range(p + 1, 3):
                                links.add(tuple(sorted((e[p], e[q]))))
        return n, edges, links
    late = [t for t in times if t >= 18.0 - 1e-9]
    prev = graph(late[0])
    new_c = lost_c = new_links_between_old = 0
    for t in late[1:]:
        cur = graph(t)
        if cur[0] != prev[0]:
            prev = cur
            continue
        new_c += len(cur[1] - prev[1])
        lost_c += len(prev[1] - cur[1])
        new_links_between_old += sum(1 for l in cur[2] - prev[2] if l[0] in prev[1] and l[1] in prev[1])
        prev = cur
    return dict(seed=seed, interval=[late[0], late[-1]], snapshots=len(late), contacts_at_end=len(prev[1]),
                new_contacts=new_c, lost_contacts=lost_c,
                new_links_between_preexisting_contacts=new_links_between_old)


def main():
    out = dict(gamma=GAMMA, v_star_nominal=bracket(1.0), v_star_4x=bracket(4.0),
               v_star_merger_law=bracket(1.0, rho=False)[0])
    cl = sorted((SR / '2026-12-04-zygote-closed-loop/branches').glob('131[45]-*.json'))
    out['closed_loop'] = [run_rows(p, 1.0) for p in cl if 'dry_scaffold' not in p.name and 'pump_off' not in p.name]
    lc = sorted((SR / '2026-12-04-live-curvature-cavity/branches').glob('*.json'))
    out['live_curvature_4x'] = [run_rows(p, 4.0) for p in lc]
    out['cavity_merger'] = [merger_rows(SR / f'2026-12-04-zygote-cavity-merger/history_{s}.json')
                            for s in (1311, 1312, 1313)]
    out['contact_turnover'] = [contact_turnover(s) for s in (1314, 1315)]
    OUT.write_text(json.dumps(out, indent=1))

    print(f"v* nominal (rho -1..1): {out['v_star_nominal'][0]:.3f}-{out['v_star_nominal'][1]:.3f};"
          f" 4x: {out['v_star_4x'][0]:.3f}-{out['v_star_4x'][1]:.3f}; merger law: {out['v_star_merger_law']:.3f}")
    print('\nrun                                   W     wet  L      L/v*(hi..lo)  W/N   N-split stable  mergers  leader changes')
    for r in out['closed_loop'] + out['live_curvature_4x']:
        e = r['end']
        print(f"{Path(r['file']).stem:36s} {e['W']:.3f} {e['wet']:4d} {e['L']:.3f}  {r['L_over_vstar_end'][0]:.2f}..{r['L_over_vstar_end'][1]:.2f}"
              f"   {r['equal_split_per_pocket_end']:.3f} {str(r['equal_split_stable']):6s}  {r['merger_events_after_18']:4d}  {r['leader_changes_after_18']:4d}")
    print('\ncavity merger (t=120)')
    for m in out['cavity_merger']:
        for c in ('core:0.02', 'core:0.04', 'uniform:0.02'):
            if c in m['conditions']:
                x = m['conditions'][c]
                print(f"  {Path(m['file']).stem} {c:12s} W={x['W']:.3f} groups={x['groups']} L={x['L']:.3f} L/v*={x['L_over_vstar']:.2f} W/N={x['equal_split_per_group']:.3f} stable={x['equal_split_stable']}")
    print('\ncontact turnover (dry scaffold, t>=18)')
    for c in out['contact_turnover']:
        print(' ', c)


if __name__ == '__main__':
    main()
