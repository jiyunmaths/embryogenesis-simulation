"""high-both-requalify-v1: high-both-progenitor-v1 rerun with tighter reference tolerances.

Everything comes from the pinned v1 runner (benchmarks/stage_response/high_both_progenitor.py,
imported unchanged). The only change is the reference solver tolerances: v1's `reference`
is called with solve_ivp forced to rtol 1e-12, atol 1e-14 (solve_ivp is used nowhere else
in v1). Added gate: every noisy batch is bitwise equal to v1's saved arrays and rows, and
v1's outputs match the SHA-256 values recorded at registration.

Protocol: docs/high_both_requalify_protocol.json (draft: docs/high_both_requalify_protocol_DRAFT.md).
"""
from __future__ import annotations

import argparse
import json
import platform
import resource
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import scipy

from benchmarks.stage_response import high_both_progenitor as H
from embryo.reporting import write_json

PROTOCOL = H.REPO/'docs/high_both_requalify_protocol.json'
V1_OUT = H.OUTROOT/'high-both-progenitor-v1'
RTOL, ATOL = 1e-12, 1e-14
V1_RTOL, V1_ATOL = 1e-9, 1e-11
FEASIBILITY_TASK = ('abrupt', 0., 'sham', (0, 1), True)
ARRAYS = ('cls', 'GN', 'F', 'histories', 'taus', 'gains', 'delays')
ROW_SKIP = ('seconds', 'sha')          # wall time, and the npz file hash (zip timestamps differ)


def reference_at(case, rtol, atol):
    """v1's reference with solve_ivp forced to the given tolerances."""
    orig = H.solve_ivp

    def forced(*args, **kw):
        kw.update(rtol=rtol, atol=atol)
        return orig(*args, **kw)
    H.solve_ivp = forced
    try:
        out = H.reference(case)
    finally:
        H.solve_ivp = orig
    out['rtol'], out['atol'] = rtol, atol
    return out


def run_task(task, out_dir):
    resource.setrlimit(resource.RLIMIT_AS, (8*2**30, 8*2**30))
    if task[0] == 'reference':
        return dict(reference=reference_at(task[1], RTOL, ATOL))
    arm, tau, op, hs, noise = task
    return dict(rows=H.run_batch(arm, tau, op, hs, out_dir, noise=noise))


def strip(row):
    return {k: v for k, v in row.items() if k not in ROW_SKIP}


def compare_rows(rows, v1_rows):
    """Rows (minus wall time and file hash) equal to v1's, matched by task."""
    by = {tuple(r['task']): strip(r) for r in v1_rows}
    bad = [r['task'] for r in rows if by.get(tuple(r['task'])) != json.loads(json.dumps(strip(r)))]
    return bad


def compare_arrays(new_path, v1_path, index=None):
    """Bitwise equality of the saved arrays; `index` selects v1 history columns for a sub-batch."""
    a, b = np.load(new_path), np.load(v1_path)
    bad = []
    for k in ARRAYS:
        x, y = a[k], b[k]
        if index is not None:
            y = y[:, :, index] if k in ('cls', 'GN', 'F') else y[index]
        if x.shape != y.shape or x.dtype != y.dtype or x.tobytes() != y.tobytes():
            bad.append(k)
    return bad


def v1_integrity(hashes):
    """Current SHA-256 of each registered v1 output against the registered value."""
    return [k for k, v in hashes.items() if H.X.B.digest(V1_OUT/k) != v]


def replication(rows, out_dir):
    v1_rows = json.loads((V1_OUT/'rows.json').read_text())
    bad_rows = compare_rows(rows, v1_rows)
    files = sorted({r['file'] for r in rows})
    bad_arrays = {f: b for f in files if (b := compare_arrays(Path(out_dir)/f, V1_OUT/f))}
    return dict(rows_compared=len(rows), rows_differing=bad_rows, files_compared=len(files), arrays_differing=bad_arrays,
                missing_in_v1=len(rows)-len({tuple(r['task']) for r in v1_rows} & {tuple(r['task']) for r in rows}))


def same_json(a, b):
    return json.loads(json.dumps(a, default=str)) == json.loads(json.dumps(b, default=str))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--mode', choices=('feasibility', 'run'), required=True)
    ap.add_argument('--output', required=True)
    ap.add_argument('--workers', type=int, default=4)
    a = ap.parse_args(argv)
    out = Path(a.output); (out/'cases').mkdir(parents=True, exist_ok=False)
    if a.mode == 'feasibility':     # one small v1 batch; prints only equal / not equal
        rows = H.run_batch(*FEASIBILITY_TASK[:4], out, noise=True)
        name = rows[0]['file']
        bad = compare_arrays(out/name, V1_OUT/name, index=list(FEASIBILITY_TASK[3]))
        v1_rows = {tuple(r['task']): r for r in json.loads((V1_OUT/'rows.json').read_text())}
        same_rows = all(strip(v1_rows[tuple(r['task'])]) | {'index': None, 'units': None} ==
                        json.loads(json.dumps(strip(r))) | {'index': None, 'units': None}
                        for r in rows)
        print('equal' if not bad and same_rows else 'not equal')
        return
    proto = json.loads(PROTOCOL.read_text()) if PROTOCOL.exists() else None
    if proto is None:
        raise SystemExit('not registered')
    hashes = proto['v1_output_sha256']
    integrity_before = v1_integrity(hashes)
    todo = H.tasks(range(H.HISTORIES)) + [('reference', c) for c in H.REFERENCE_CASES]
    started = time.time()
    rows, refs, failures = [], [], []
    with ProcessPoolExecutor(max_workers=a.workers, mp_context=get_context('fork')) as ex:
        futs = {ex.submit(run_task, t, str(out)): t for t in todo}
        for f in as_completed(futs):
            try:
                r = f.result()
                if 'reference' in r:
                    refs.append(r['reference'])
                else:
                    rows.extend(r['rows'])
            except Exception as e:  # preserved, not rescued
                failures.append(dict(task=[str(x) for x in futs[f]], error=repr(e)))
    write_json(out/'rows.json', rows); write_json(out/'references.json', refs)
    p, l = H.params(), H.lig()
    start = H.homogeneous_point(p, l, 1.)
    start = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in start.items()}
    g, values = H.gates(rows, refs, start)
    g['replay_identity'] = H.check_replay(rows, out) == 0.
    ne, td = H.noise_end_agreement(rows, out)
    values['fine_coarse_noise_end_band_fraction'] = ne; values['t_op_level_mismatch_fraction'] = td
    g['fine_coarse_noise_end'] = ne <= H.LIMITS['fine_coarse_band_fraction']
    g['complete'] = not failures
    rep = replication(rows, out)
    rep['v1_integrity_before'] = integrity_before
    rep['v1_integrity_after'] = v1_integrity(hashes)
    g['replication'] = (not rep['rows_differing'] and not rep['arrays_differing'] and rep['missing_in_v1'] == 0
                        and not integrity_before and not rep['v1_integrity_after']
                        and rep['rows_compared'] == H.HISTORIES*len(H.tasks([0])))
    v1_res = json.loads((V1_OUT/'result.json').read_text())
    result = dict(version='high-both-requalify-v1', mode=a.mode, gates=g, gate_values=values, replication=rep,
                  failures=failures, tasks=len(todo), wall_seconds=time.time()-started,
                  cpu_seconds=sum(r['seconds'] for r in rows), reference_tolerances=dict(rtol=RTOL, atol=ATOL),
                  python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__,
                  platform=platform.platform())
    result['qualified'] = all(g.values())
    result['items'] = H.items(rows, out)
    result['part_S'] = H.part_s()
    result['R1_items_equal_v1'] = same_json(result['items'], v1_res['items'])
    result['R1_part_S_equal_v1'] = same_json(result['part_S'], v1_res['part_S'])
    v1_solver = max(r['solver_difference'] for r in json.loads((V1_OUT/'references.json').read_text()))
    result['R2'] = dict(max_solver_difference=values['reference_solver'], v1_max=v1_solver,
                        holds=values['reference_solver'] is not None and values['reference_solver'] <= H.LIMITS['reference_solver']
                        and values['reference_solver'] <= 0.1*v1_solver)
    result['protocol_sha256'] = H.X.B.digest(PROTOCOL)
    write_json(out/'result.json', result)
    return result


if __name__ == '__main__':
    main()
