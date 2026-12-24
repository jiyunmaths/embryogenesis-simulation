"""Post-calculation coverage, pairing and canonical-configuration reader.

No root search and no producer imports. Canonicalization removes redundant
representations of the same shared-pool profile mixture; counts are theoretical
configurations, never histories or estimated biological frequencies.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def coverage(stages, tol):
    a, b = stages['primary']['roots'], stages['refinement']['roots']
    missing = lambda x, y: sum(not any(np.max(abs(np.array(v)-w)) < tol for w in y) for v in x)
    return dict(primary_only=missing(a, b), refinement_only=missing(b, a))


def canonical(counts, states, ligand, B, tol):
    groups = []
    for count, state in zip(counts, states):
        state = np.array(state)
        idx = next((i for i, g in enumerate(groups) if np.max(abs((state-g[1])/B)) < tol), None)
        if idx is None:
            groups.append([count, state])
        else:
            groups[idx][0] += count
    groups.sort(key=lambda g: (g[1][0], g[1][1]))
    return dict(counts=[int(g[0]) for g in groups], state=[g[1].tolist() for g in groups], ligand=ligand)


def verify(path):
    path = Path(path)
    load = lambda name: json.loads((path/name).read_text())
    cfg, result = load('registration.json'), load('result.json')
    singles, mixtures, endpoints = [load(name+'.json') for name in ['single_cell', 'mixtures', 'endpoints']]
    checks = []
    def check(name, passed):
        checks.append(dict(name=name, passed=bool(passed)))
    p = cfg['parameters']
    B = np.array([(p['vsg1']+p['vsg2'])/p['kdg'], (p['vsn1']+p['vsn2'])/p['kdn'], (p['vsfr1']+p['vsfr2'])/p['kdfr'], 1.])
    tol = cfg['limits']['dedup_distance']
    counts = {(16,)}
    counts |= {(a, 16-a) for a in range(1, 16) if a >= 16-a}
    counts |= {(a, b, 16-a-b) for a in range(1, 16) for b in range(1, 16) if a >= b >= 16-a-b > 0}
    check('all_single_signal_points', sorted(s['signal'] for s in singles) == cfg['single_cell']['signals'])
    check('all_mixture_variants_partitions', {(m['variant'], tuple(m['counts'])) for m in mixtures} == {(v, c) for v in cfg['mixtures']['variants'] for c in counts})
    check('no_duplicate_mixture_cases', len(mixtures) == len(counts)*len(cfg['mixtures']['variants']))
    keys = {(r['step'], r['branch'], r['scale_index'], r['topology_index'], r['preparation_index']) for r in endpoints}
    expected = {(step, c, li, bi, pi) for step in ['h2', 'h4'] for c in [0, 2] for li in range(2) for bi in range(2) for pi in range(24)}
    check('all_actual_endpoints', keys == expected and len(endpoints) == len(expected))
    single_coverage = [dict(signal=s['signal'], **coverage(s['stages'], tol)) for s in singles if any(coverage(s['stages'], tol).values())]
    check('single_coverage_summary', len(single_coverage) == result['single_cell']['coverage_disagreements'])
    variants = {}
    for variant, factors in cfg['mixtures']['variants'].items():
        canonical_roots = []
        coverage_rows = []
        for case in mixtures:
            if case['variant'] != variant:
                continue
            cov = coverage(case['stages'], tol)
            if any(cov.values()):
                coverage_rows.append(dict(counts=case['counts'], **cov))
            for r in case['roots']:
                if r['stability'] != 'stable':
                    continue
                v = canonical(case['counts'], r['state'], r['ligand'], B, tol)
                same = lambda u: u['counts'] == v['counts'] and abs(u['ligand']-v['ligand']) < tol and np.max(abs((np.array(u['state'])-v['state'])/B)) < tol
                if not any(same(u) for u in canonical_roots):
                    x = np.array(v['state'])
                    code = []
                    for g, n in x[:, :2]/B[:2]:
                        code.append(0 if n >= .8 and g <= .1 else 1 if g >= .8 and n <= .1 else 2 if g >= .25 and n >= .25 else 3)
                    v['bands'] = code
                    v['band_counts'] = [sum(c for c, b in zip(v['counts'], code) if b == i) for i in range(4)]
                    v['max_real'] = r['max_real']
                    canonical_roots.append(v)
        check(variant+'/coverage_summary', len(coverage_rows) == result['mixtures'][variant]['coverage_disagreements'])
        two_pure = [r for r in canonical_roots if len(r['counts']) == 2 and set(r['bands']) == {0, 1}]
        variants[variant] = dict(canonical_stable_configurations=len(canonical_roots),
                                 canonical_stable_multigroup_configurations=sum(len(r['counts']) >= 2 for r in canonical_roots),
                                 strict_NG_two_profile_counts=sorted(set(tuple(r['band_counts'][:2]) for r in two_pure)),
                                 configurations=canonical_roots, coverage=coverage_rows)
    lookup = {(r['step'], r['branch'], r['scale_index'], r['topology_index'], r['preparation_index']): r for r in endpoints}
    pairrows = []
    for pair in result['native_restored_pairs']:
        key = (pair['step'], 0, pair['scale_index'], pair['topology_index'], pair['preparation_index'])
        a, b = lookup[key], lookup[(key[0], 2)+key[2:]]
        ar, br = a['solvers']['primary'], b['solvers']['primary']
        gap = float(np.max(abs((np.array(ar['state'])-br['state'])[:, :2]/B[:2])))
        stable = ar['valid'] and br['valid'] and ar['nearby'] and br['nearby'] and ar['stability'] == br['stability'] == 'stable' and gap >= cfg['limits']['distinct_gene_profile']
        check('pair/'+str(key), stable == pair['stable_distinct'] and abs(gap-pair['separation']) < 1e-12 and a['K'] == b['K'])
        pairrows.append(dict(pair, separation=gap))
    correspondence = []
    for row in result['timestep_correspondence']:
        key = ('h2', row['branch'], row['scale_index'], row['topology_index'], row['preparation_index'])
        a, b = lookup[key]['solvers']['primary'], lookup[('h4',)+key[1:]]['solvers']['primary']
        n = len(a['state'])
        l = cfg['ligand_parameters']
        Fmax = (l['basal']+l['vsf']*B[1]**l['z']/(l['Kaf']**l['z']+B[1]**l['z']))/l['kdf']
        scales = np.r_[np.tile(B, n), np.full(n, Fmax)]
        gap = float(np.max(abs(np.r_[np.array(a['state']).ravel(), a['ligand']]-np.r_[np.array(b['state']).ravel(), b['ligand']])/scales))
        check('step/'+str(key), abs(gap-row['root_gap']) < 1e-12 and (a['stability'] == b['stability']) == row['stability_agrees'])
        correspondence.append(gap)
    by_context = []
    for li in range(2):
        for bi in range(2):
            r = [v for v in pairrows if v['step'] == 'h4' and v['scale_index'] == li and v['topology_index'] == bi]
            by_context.append(dict(scale_index=li, topology_index=bi, pairs=len(r), stable_distinct=sum(v['stable_distinct'] for v in r),
                                   separation_range=[min(v['separation'] for v in r), max(v['separation'] for v in r)]))
    return dict(passed=all(c['passed'] for c in checks), checks=checks, single_coverage=single_coverage, variants=variants,
                endpoint_pairs=by_context, maximum_timestep_root_gap=max(correspondence), result_sha256=sha(path/'result.json'),
                scope='Saved-state coverage and redundant-group canonicalization; not a new search, complete enumeration proof, cohort or observed composition.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root')
    args = parser.parse_args()
    result = verify(args.root)
    (Path(args.root)/'assessment_metrics.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps(dict(passed=result['passed'], checks=len(result['checks']))))
    raise SystemExit(0 if result['passed'] else 1)
