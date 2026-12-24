"""Additional descriptive checks on qualified saved observations; no new rules."""
import hashlib
import json
from pathlib import Path
import numpy as np

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/local-profile-challenge-accuracy-v1')
ARCHIVE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    r = json.loads((ROOT/'result.json').read_text())
    a = json.loads((ROOT/'independent_audit.json').read_text())
    assert r['numerical_pass'] and a['qualified']
    o = r['readouts']; mi = 1
    codes, GN, target = (np.asarray(o[k]) for k in ['codes', 'GN', 'target_GN'])
    disagreements = np.argwhere(codes[0, mi] != codes[1, mi])
    bands = ['N', 'G', 'C', 'Other']
    entries = [dict(window_index=int(t), arm_index=int(arm), preparation_id=int(pi), cell_id=int(cell),
                    first_source=bands[codes[0, mi, t, arm, pi, cell]],
                    second_source=bands[codes[1, mi, t, arm, pi, cell]]) for t, arm, pi, cell in disagreements]
    subsets = []
    for ci in range(2):
        for key in ['coexpressed', 'other']:
            ids = np.flatnonzero(np.asarray(o[key])[ci, mi, 1])
            subsets.append(dict(source_clock=ci, high_withdraw_flag=key, preparation_ids=ids.tolist(),
                                final_normalized_GN=target[ci, mi, -1, 2, 1, ids].tolist()))
    report = dict(qualified=True, descriptive_postprocessing=True, new_integrations=0,
                  primary_solver='Radau', all_cell_source_band_disagreements=entries,
                  all_cell_source_window_normalized_GN_max_difference=float(abs(GN[0, mi]-GN[1, mi]).max()),
                  selected_target_source_window_normalized_GN_max_difference=float(abs(target[0, mi]-target[1, mi]).max()),
                  high_withdraw_intermediate_profiles=subsets,
                  adjacent_neighbor_response_max_by_direction=np.asarray(o['neighbor_rms_vs_sham'])[:, mi].max(axis=(0, 1, 3)).tolist(),
                  all_non_target_response_max_by_direction=np.asarray(o['non_target_rms_vs_sham'])[:, mi].max(axis=(0, 1, 3)).tolist(),
                  input_hashes={name: sha(ROOT/name) for name in ['result.json', 'independent_audit.json']},
                  descriptor_sha256=sha(__file__),
                  scope='No new threshold or acceptance criterion. Exact target-response agreement does not imply all-cell selection agreement; Other/coexpressing remain observation bands, not additional identities. Neighbors remain unforced but can change chemically.')
    with (ARCHIVE/'descriptive_details.json').open('x') as stream:
        stream.write(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
