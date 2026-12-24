"""Centroid-load ramp-and-hold with planar patch remapping applied to the loop state (v2 runner).

centroid-remesh-release-v1 remapped inside the regular step. Near-release
refinement re-integrates from the loop's own un-remapped state, so every remap
was discarded once the reaction fell below the near margin (F4 stopped on the
interface guard at reaction 0.49).

This runner copies benchmarks.load_release_relaxation.run_case (that file is
pinned by earlier registered studies and is not edited) with a loop-state
remap hook: at the top of every loop iteration, before the step, near-release
classification, refinement or bisection, the loop state itself is remapped if
its minimum patch quality is below the trigger. Refinement and bisection then
start from the remapped state. No remap happens inside a step.

The already-computed positive refined chain is reused, avoiding a redundant
second integration of the same substeps. Remap-induced reaction sign changes
stop as unresolved events.

With remeshing disabled (trigger 0) the loop reproduces run_case exactly.
Refuses to run without docs/centroid_remesh_release_v2_protocol.json.
"""
import argparse
import json
import os
import resource
import time
from pathlib import Path

import numpy as np

import benchmarks.load_release_relaxation as base_run
from benchmarks.centroid_load_release import CentroidPath
from benchmarks.deformable_loaded_contact import area
from benchmarks.rim_graded_subdivision import audit, quality
from embryo import release_triage as rt
from embryo.interface_remesh import PlanarPatchRemesher
from embryo.reporting import write_json

PROTOCOL = base_run.ROOT/'docs/centroid_remesh_release_v2_protocol.json'
RAMP, NEAR, SUBSTEPS, BISECT_TOL = base_run.RAMP, base_run.NEAR, base_run.SUBSTEPS, base_run.BISECT_TOL
force, winding_inside, sha = base_run.force, base_run.winding_inside, base_run.sha


def remap_state(P, remesher, state, trigger, log):
    """Remap the loop state in place of the old one; returns the (possibly new) state."""
    if trigger <= 0:
        return state
    y, rep = remesher.apply_if_needed(state['x'], trigger)
    if rep is None:
        return state
    rep.update(time=state['t'], bonded=state['bonded'])
    if rep['applied']:
        g = state['g']
        info = P.solve(y, g, state['t'], state['bonded'])
        rep.update(energy_jump=float(info['energy']-state['info']['energy']),
                   load_jump=float(P.model.load_coordinate(y, g)-P.model.load_coordinate(state['x'], g)),
                   volume_relative_jump=float(np.max(np.abs(info['volumes']/state['info']['volumes']-1))),
                   reaction_before=state['info']['reaction'], reaction_after=info['reaction'])
        state = dict(state, x=y, info=info, mid=info, xm=y)
    log.append(rep)
    return state


def run_case(out, plateau, den, horizon, wall, trigger):
    """Copy of load_release_relaxation.run_case with the loop-state remap hook."""
    label = f'F{int(plateau)}_dt{den}'
    resource.setrlimit(resource.RLIMIT_AS, (6*2**30, 6*2**30))
    started = time.monotonic()
    P = CentroidPath(plateau)
    remesher = PlanarPatchRemesher(P.x0, P.cells, P.patch)
    remaps = []
    model, base, cells, patch, target = P.model, P.base, P.cells, P.patch, P.target
    info = P.solve(P.x0, 0., 0., True)
    state = dict(x=P.x0.copy(), g=0., t=0., bonded=True, info=info, mid=info, xm=P.x0, work=0., diss=0.)
    E0 = info['energy']
    rows, snaps, triage, events = [], [], [], []
    issue = None
    h = 1/den
    nsteps = int(round(horizon*den))

    def rec(st, label_code):
        x, inf = st['x'], st['info']
        v = inf['velocity']
        q = base.quality(x)
        rows.append(dict(time=st['t'], bonded=st['bonded'], force=force(st['t'], plateau), gap=st['g'],
            gap_velocity=float(v[-1]), reaction=inf['reaction'], mid_reaction=st['mid']['reaction'],
            area=area(x, patch), speed_rms=float(np.sqrt(np.mean(np.sum(v[:-1].reshape(-1, 3)**2, axis=1)))),
            q_velocity=float(np.sum(model.b*v[:-1].reshape(x.shape)))+(0. if st['bonded'] else float(v[-1])),
            energy=inf['energy'], work=st['work'], dissipation=st['diss'],
            budget=inf['energy']-E0-st['work']+st['diss'],
            volume_error=float(np.max(np.abs(inf['volumes']/target-1))), kkt=inf['kkt'], tangent=inf['constraint'],
            quality=q['minimum_triangle_quality'], interface_quality=float(np.min(quality(x, patch))),
            triage=label_code))
        if not q['passed'] or rows[-1]['interface_quality'] < .5:
            raise FloatingPointError('sampled mesh quality guard')

    def snap(st, kind):
        x = st['x']
        emb = bool(audit(x, cells, patch)['passed']) if st['bonded'] else None
        sep = None
        if not st['bonded'] and st['g'] > 1e-12:
            pts, faces = model.open_geometry(x, st['g'])
            n0 = len(np.unique(cells[0]))
            sep = float(max(winding_inside(pts[:n0], pts, faces[1]).max(), winding_inside(pts[n0:], pts, faces[0]).max()))
        snaps.append(dict(time=st['t'], x=x.copy(), gap=st['g'], kind=kind, embedded=emb, max_cross_winding=sep))
        if emb is False or (sep is not None and sep > .5):
            raise FloatingPointError('sampled embedding/separation guard')

    codes = {rt.EMPIRICAL_POSITIVE: 0, rt.NEAR_RELEASE: 1, rt.SAMPLED_SIGN_CHANGE: 2, 'open': 3, 'start': -1}
    def save_progress(st, steps):
        # Diagnostic checkpoint only: a restart requires a separately verified
        # restore procedure. Atomic replacement preserves the previous one if
        # a worker is terminated while writing.
        tmp = out/f'.{label}_checkpoint.tmp.npz'
        dest = out/f'{label}_checkpoint.npz'
        np.savez_compressed(tmp, x=st['x'], gap=st['g'], time=st['t'],
                            bonded=st['bonded'], work=st['work'], dissipation=st['diss'],
                            reaction=st['info']['reaction'], energy=st['info']['energy'],
                            steps=steps)
        os.replace(tmp, dest)
        write_json(out/f'{label}_progress.json', dict(label=label, step=steps, total_steps=nsteps,
            time=st['t'], elapsed_seconds=time.monotonic()-started, bonded=st['bonded'],
            reaction=st['info']['reaction'], remap_count=len(remaps), checkpoint_sha256=sha(dest),
            restart_qualified=False))
    try:
        rec(state, -1); snap(state, 'start')
        i = 0
        while i < nsteps:
            if time.monotonic()-started > wall:
                raise TimeoutError('wall limit')
            t_target = (i+1)/den
            s = t_target-state['t']
            if s < 1e-14:
                i += 1
                continue
            state = remap_state(P, remesher, state, trigger, remaps)
            # The discrete drag metric changes during a remap. A reaction
            # sign change across that jump is not a time-resolved release.
            if (state['bonded'] and remaps and remaps[-1].get('applied')
                    and remaps[-1]['time'] == state['t']
                    and remaps[-1]['reaction_before'] > 0
                    and remaps[-1]['reaction_after'] <= 0):
                raise FloatingPointError('remap-induced reaction sign change; release unresolved')
            new = P.step(state, s)
            if state['bonded']:
                cls = rt.classify([state['info']['reaction'], new['mid']['reaction'], new['info']['reaction']], NEAR)
                if cls != rt.EMPIRICAL_POSITIVE:
                    stepfn = lambda st, ss: (lambda n: (n, n['info']['reaction']))(P.step(st, ss))
                    k, sub_start, subr = rt.first_sign_change(stepfn, state, s, SUBSTEPS)
                    entry = dict(time=state['t'], label=cls, substep_reactions=subr, sign_change_substep=k)
                    if k is None:
                        # first_sign_change returns the final chain state when
                        # all substep reactions remain positive.
                        new = sub_start
                        entry['outcome'] = 'refined_positive'
                    else:
                        lo, hi, rlo, rhi, nit = rt.bisect_step(stepfn, sub_start, s/SUBSTEPS, BISECT_TOL)
                        released = P.step(sub_start, hi)
                        entry.update(outcome=rt.NUMERICAL_BRACKET, bracket=[sub_start['t']+lo, sub_start['t']+hi],
                                     reaction_low=rlo, reaction_high=rhi, iterations=nit)
                        triage.append(entry)
                        rec(released, codes[rt.SAMPLED_SIGN_CHANGE]); snap(released, 'release_bonded_side')
                        open_info = P.solve(released['x'], 0., released['t'], False)
                        state = dict(released, bonded=False, info=open_info, mid=open_info)
                        events.append(dict(kind='release', time=state['t'], bracket=entry['bracket'],
                            area=rows[-1]['area'], eightA_minus_F=8*rows[-1]['area']-force(state['t'], plateau),
                            open_gap_velocity=float(open_info['velocity'][-1]), speed_rms=rows[-1]['speed_rms']))
                        rec(state, codes['open']); snap(state, 'release_open_side')
                        continue
                    triage.append(entry)
                rec(new, codes[cls] if new['bonded'] else codes['open'])
            else:
                rec(new, codes['open'])
            state = new
            i += 1
            if i % 1024 == 0:
                save_progress(state, i)
            if i % 128 == 0 or i == nsteps:
                snap(state, 'periodic')
    except Exception as exc:
        issue = f'{type(exc).__name__}: {exc}'
    data = {k: np.asarray([r[k] for r in rows]) for k in rows[0]}
    data.update(snapshot_time=np.asarray([s['time'] for s in snaps]), snapshot_x=np.asarray([s['x'] for s in snaps]),
                snapshot_gap=np.asarray([s['gap'] for s in snaps]),
                cell_faces_0=cells[0], cell_faces_1=cells[1], interface_faces=patch, target_volumes=target,
                load_gradient=model.b)
    np.savez_compressed(out/f'{label}.npz', **data)
    z = data
    plate = min(int(np.searchsorted(z['time'], RAMP-1e-14)), len(z['time'])-1)
    D = float(z['dissipation'][-1])
    applied = [e for e in remaps if e.get('applied')]
    result = dict(label=label, plateau_force=plateau, dt=1/den, horizon=horizon, trigger=trigger, issue=issue,
        runtime=dict(address_space_limit_bytes=resource.getrlimit(resource.RLIMIT_AS),
                     nice=os.nice(0),
                     threads={k: os.environ.get(k) for k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS',
                                                              'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS')}),
        complete=bool(issue is None and abs(z['time'][-1]-horizon) < 1e-12),
        end_time=float(z['time'][-1]), released=bool(events), events=events, triage=triage,
        near_release_intervals=int(len(triage)),
        empirical_positive_intervals=int(np.sum(z['triage'] == 0)),
        max_abs_budget=float(np.max(np.abs(z['budget']))), total_dissipation=D, total_work=float(z['work'][-1]),
        max_volume_error=float(np.max(z['volume_error'])), max_kkt=float(max(z['kkt'].max(), z['tangent'].max())),
        min_quality=float(z['quality'].min()), min_interface_quality=float(z['interface_quality'].min()),
        snapshots=[{k: v for k, v in s.items() if k != 'x'} for s in snaps],
        plateau_start=dict(speed_rms=float(z['speed_rms'][plate]), reaction=float(z['reaction'][plate]),
                           area=float(z['area'][plate])),
        end=dict(speed_rms=float(z['speed_rms'][-1]), reaction=float(z['reaction'][-1]), area=float(z['area'][-1]),
                 eightA_minus_F=float(8*z['area'][-1]-z['force'][-1]), gap=float(z['gap'][-1]),
                 gap_velocity=float(z['gap_velocity'][-1])),
        min_bonded_reaction=float(z['reaction'][z['bonded']].min()) if z['bonded'].any() else None,
        remaps_applied=len(applied), remap_attempts=len(remaps),
        remaps_during_near_release=int(sum(1 for e in applied if any(abs(e['time']-tr['time']) < 1e-12 for tr in triage))),
        max_abs_remap_energy_jump=max((abs(e['energy_jump']) for e in applied), default=0.),
        max_abs_remap_load_jump=max((abs(e['load_jump']) for e in applied), default=0.),
        max_remap_volume_relative_jump=max((e['volume_relative_jump'] for e in applied), default=0.),
        max_abs_remap_reaction_jump=max((abs(e['reaction_after']-e['reaction_before']) for e in applied), default=0.),
        elapsed_seconds=time.monotonic()-started, npz_sha256=sha(out/f'{label}.npz'))
    write_json(out/f'{label}.json', result)
    write_json(out/f'{label}_remesh.json', dict(label=label, trigger=trigger, events=remaps))
    return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--loads', type=float, nargs='+', required=True)
    ap.add_argument('--dens', type=int, nargs='+', required=True)
    a = ap.parse_args()
    if not PROTOCOL.exists():
        raise SystemExit('register docs/centroid_remesh_release_v2_protocol.json before running')
    proto = json.loads(PROTOCOL.read_text())
    cases = {float(c['load']): c for c in proto['cases']}
    for F in a.loads:
        if F not in cases or any(d not in cases[F]['clocks'] for d in a.dens):
            raise SystemExit(f'F={F} with clocks {a.dens} is not registered')
    for F in a.loads:
        c = cases[F]
        sub = Path(a.output)/('F'+f'{F:g}'.replace('.', 'p'))
        sub.mkdir(parents=True, exist_ok=True)
        for d in a.dens:
            if (sub/f'F{int(F)}_dt{d}.json').exists():
                raise FileExistsError('refusing to overwrite')
            r = run_case(sub, F, d, float(c['horizon']), float(c['wall']), float(proto['remesh_policy']['trigger']))
            print(sub.name, r['label'], r['issue'], r['released'], r['end_time'], 'remaps', r['remaps_applied'],
                  'during near-release', r['remaps_during_near_release'], flush=True)


if __name__ == '__main__':
    main()
