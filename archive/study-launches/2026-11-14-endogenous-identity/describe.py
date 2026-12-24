"""Describe the qualified fixed endogenous-identity battery without new solves."""
import hashlib
import json
from pathlib import Path

import numpy as np


ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/endogenous-identity-v1')
ARCHIVE = Path(__file__).resolve().parent
FLAGS = ['band_retention', 'regenerated_retention', 'inheritance',
         'local_reference_stable', 'return_to_local', 'effective_context_challenge']


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b''): h.update(block)
    return h.hexdigest()


def stats(values):
    a = np.asarray(values, float)
    if not np.isfinite(a).all(): raise ValueError('Nonfinite qualified measurement')
    return dict(n=int(a.size), min=float(a.min()) if a.size else None,
                median=float(np.median(a)) if a.size else None,
                max=float(a.max()) if a.size else None)


def describe(root=ROOT):
    root = Path(root)
    cfg = json.loads((root/'registration.json').read_text())
    result = json.loads((root/'result.json').read_text())
    audit = json.loads((root/'independent_audit.json').read_text())
    verification = json.loads((root/'verification.json').read_text())
    if not (result['complete'] and result['numerical_pass'] and audit['qualified'] and verification['passed']):
        raise ValueError('Independent qualification and read-only verification required')
    with np.load(root/'initial.npz', allow_pickle=False) as data: initial = dict(data)
    last_birth, endpoint = cfg['division_times'][-1], cfg['duration']
    last_duration = endpoint-last_birth
    slowest_gene_loss = min(cfg['parameters'][name] for name in ['kdg', 'kdn', 'kdfr'])
    groups = []
    for ci in range(2):
      for solver in cfg['solvers']:
       for context in cfg['contexts']:
        for count in cfg['counts']:
            cases = [result['records'][f'c{ci}-{pi:02d}-{context}-{count}-{solver}'] for pi in range(cfg['populations'])]
            family_summary, actual_production, final_codes, transition_capacity = {}, {'N': [], 'G': []}, [], np.zeros((4, 4))
            initial_origin_descendant_codes = {str(i): [] for i in range(4)}
            signals, pooled_ligand = [], []
            max_T_sum = 0.
            for pi, obs in enumerate(cases):
                key = f'c{ci}-{pi:02d}-{context}-{count}-{solver}'
                with np.load(root/'cases'/(key+'.npz'), allow_pickle=False) as data:
                    V = data['w3_capacities']; ancestor = data['w3_ancestor']; n = len(V)
                    x0 = data['phase4_state'][0, :4*n].reshape(n, 4)
                    dp = (data['phase4_state'][-1, 7*n:10*n]-data['phase4_state'][0, 7*n:10*n]).reshape(n, 3)
                    for code, profile, marker in [(0, 'N', 1), (1, 'G', 0)]:
                        take = np.asarray(initial['stable_codes'][ci, pi])[ancestor] == code
                        actual_production[profile].extend((dp[take, marker]/(V[take]*x0[take, marker])).tolist())
                    final = np.asarray(obs['bands_by_window'][3], int)
                    original = initial['source_codes'][ci, -1, pi][ancestor]
                    for old in range(4):
                        initial_origin_descendant_codes[str(old)].extend(final[original == old].tolist())
                        for new in range(4): transition_capacity[old, new] += V[(original == old) & (final == new)].sum()
                    final_codes.extend(final.tolist())
                    signal = data['w3_signal']; signals.extend(signal.tolist())
                    pooled_ligand.append(float(V@data['w3_F']/V.sum()))
                    max_T_sum = max(max_T_sum, float(abs(data['w3_state'][15*n:16*n].sum())))
            for code, profile in [(0, 'N'), (1, 'G')]:
                entries = [(pi, a, obs) for pi, obs in enumerate(cases)
                           for a in np.flatnonzero(np.asarray(obs['source_codes']) == code)]
                family_summary[profile] = dict(stable_source_origins=len(entries),
                    conditional_flags={flag: dict(passed_origins=sum(bool(obs[flag][a]) for pi, a, obs in entries),
                        denominator_origins=len(entries), failed_origins=[dict(preparation=pi, ancestor=int(a))
                            for pi, a, obs in entries if not obs[flag][a]]) for flag in FLAGS},
                    min_cumulative_production=stats([obs['min_marker_production_ratio'][a] for pi, a, obs in entries]),
                    mother_distance=stats([obs['max_mother_GN_RMS'][a] for pi, a, obs in entries]),
                    local_return_distance=stats([obs['max_return_GNRE'][a] for pi, a, obs in entries]),
                    context_displacement=stats([obs['min_context_displacement'][a] for pi, a, obs in entries]),
                    actual_production_since_last_birth=stats(actual_production[profile]))
            failed_preps = []
            mi = list(cfg['solvers']).index(solver); xi = cfg['contexts'].index(context)
            for pi, obs in enumerate(cases):
                if result['strong_flags'][ci][mi][xi][pi]: continue
                source = initial['stable_codes'][ci, pi]
                missing = {profile: int((source == code).sum()) for code, profile in [(0, 'N'), (1, 'G')]}
                bad = {flag: np.flatnonzero(np.asarray(obs['eligible']) & ~np.asarray(obs[flag])).tolist()
                       for flag in ['regenerated_retention', 'inheritance']}
                failed_preps.append(dict(preparation=pi, source_retained_formation=bool(initial['formation_opposing'][ci, pi]),
                    stable_source_counts=missing, failed_families_in_this_count_arm=bad))
            groups.append(dict(source_clock=ci, source_dt=float(initial['source_dt'][ci]), solver=solver,
                context=context, count=count, all_preparations=cfg['populations'], stable_profiles=family_summary,
                production_window_interpretation=(f'Actual last-birth{last_birth}+to{endpoint} production' if count == 'divided'
                    else f'Same{last_birth}to{endpoint} observation window; no birth occurs in this arm'),
                all_final_descendant_counts={str(i): int((np.asarray(final_codes) == i).sum()) for i in range(4)},
                source_endpoint_to_final_capacity=transition_capacity.tolist(),
                source_endpoint_to_final_descendant_counts={old: {str(new): int((np.asarray(codes) == new).sum()) for new in range(4)}
                    for old, codes in initial_origin_descendant_codes.items()},
                endpoint_perceived_signal=stats(signals), endpoint_capacity_weighted_ligand=stats(pooled_ligand),
                max_final_signed_exchange_sum=max_T_sum, strong_preparation_failures=failed_preps))
    return dict(version='endogenous-identity-assessment-v1', qualified=True,
        primary_solver=cfg['primary_solver'], robust_rows=result['robust_rows'],
        rewire_challenge_robust_rows=result['rewire_challenge_robust_rows'], groups=groups,
        canonical_naive=result['canonical_naive'],
        source_family_mismatches=result['source_family_mismatches'],
        source_strong_mismatches=result['source_strong_mismatches'],
        source_challenge_mismatches=result['source_challenge_mismatches'],
        solver_decision_disagreements=result['solver_decision_disagreements'],
        source=dict(all_preparations=cfg['populations'], source_ancestors=cfg['populations']*cfg['cells'],
            stable_N_per_clock=(initial['stable_codes'] == 0).sum((1, 2)).tolist(),
            stable_G_per_clock=(initial['stable_codes'] == 1).sum((1, 2)).tolist(),
            retained_opposing_per_clock=initial['formation_opposing'].sum(1).tolist(),
            new_chemical_preparations=0, new_developmental_histories=0),
        production_accounting=dict(registered='Cumulative transfer-origin ratio includes inherited production counters.',
            descriptive=f'Actual P({endpoint})-P({last_birth}+) divided by actual post-last-birth V*x({last_birth}+); no new acceptance gate.',
            last_window_duration=last_duration,
            passive_transfer_GNR_fraction=float(np.exp(-slowest_gene_loss*endpoint)),
            passive_last_birth_GNR_fraction=float(np.exp(-slowest_gene_loss*last_duration)),
            passive_GNR_bound_uses_slowest_registered_loss=slowest_gene_loss,
            passive_transfer_ligand_fraction=float(np.exp(-cfg['ligand_parameters']['kdf']*cfg['duration']))),
        numerical=dict(producer_checks=len(result['checks']), independent_checks=len(audit['checks']),
            independent_numerical_checks=len(audit['numerical_checks']), independent_maxima=audit['maxima'],
            trajectory_count=result['trajectory_count'], segments=result['segments'],
            producer_elapsed_seconds=result['elapsed_seconds']),
        interpretation='Closed-population support is distinct from isolated-cell independence. All24 reused preparations '
        'remain the denominator. Descendants, input conditions, clocks and solvers are nested. Rewiring without '
        'effective chemical displacement is not a resistance test. The common S0 benchmark also changes initial '
        'perceived signal; matched causal transport comparisons are among shared/local/rewired.',
        input_hashes={name: sha(root/name) for name in ['registration.json', 'result.json', 'independent_audit.json',
            'verification.json', 'initial.npz', 'naive_initial.npz', 'precheck.json']},
        descriptor_sha256=sha(__file__), new_integrations=0, new_root_searches=0)


def main():
    report = describe()
    text = json.dumps(report, indent=2, allow_nan=False)+'\n'
    destinations = [ROOT/'assessment_metrics.json', ARCHIVE/'assessment_metrics.json']
    for path in destinations:
        if path.exists() and path.read_text() != text: raise ValueError('Conflicting assessment receipt')
    for path in destinations:
        if not path.exists():
            with path.open('x') as stream: stream.write(text)
    print(json.dumps(dict(qualified=True, context_results=report['robust_rows'],
                         new_integrations=0, new_root_searches=0)))


if __name__ == '__main__': main()
