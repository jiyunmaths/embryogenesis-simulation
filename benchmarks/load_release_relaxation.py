"""Ramp-and-hold load relaxation with release testing (shared-shape gap doublet).

Registered in docs/load_release_relaxation_protocol.json. Bonded phase until a
near-release interval yields a discrete sign-change bracket of the bonded
reaction, then the unilateral gap is released and the open phase is integrated
with the same projected explicit midpoint. No parameter is changed from the
qualified 16-sector consistent-metric shared-gap model.
"""
import argparse
import hashlib
import resource
import time
from pathlib import Path

import numpy as np

import benchmarks.deformable_gap_midpoint as parent
from benchmarks.deformable_loaded_contact import area
from benchmarks.rim_graded_subdivision import audit, quality
from embryo.fixed_iteration_retraction import retract_two_updates
from embryo import release_triage as rt
from embryo.reporting import write_json

ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = ROOT/'docs/load_release_relaxation_protocol.json'
RAMP = 1/128
HORIZON = 4.0
NEAR = 1.0
SUBSTEPS = 16
BISECT_TOL = 1e-10
LOADS = (0.0, 12.0, 32.0)
DENS = (1024, 2048)
WALL = 900.0


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def make_model():
    model, x, cells, patch, target = parent.make_model(16)
    base = model.model
    base.retract_volumes = lambda v: (retract_two_updates(base, v)[0], {})
    return model, x, cells, patch, target


def force(t, plateau):
    return plateau*min(max(t/RAMP, 0.), 1.)


def winding_inside(points, verts, faces):
    """Sampled containment: generalized winding number of points w.r.t. a closed shell."""
    a = verts[faces[:, 0]][None]-points[:, None]
    b = verts[faces[:, 1]][None]-points[:, None]
    c = verts[faces[:, 2]][None]-points[:, None]
    la, lb, lc = (np.linalg.norm(v, axis=2) for v in (a, b, c))
    num = np.einsum('pfi,pfi->pf', a, np.cross(b, c))
    den = la*lb*lc+np.einsum('pfi,pfi->pf', a, b)*lc+np.einsum('pfi,pfi->pf', b, c)*la+np.einsum('pfi,pfi->pf', c, a)*lb
    return np.abs(2*np.arctan2(num, den).sum(axis=1)/(4*np.pi))


class Path_:
    def __init__(self, plateau):
        self.model, x0, self.cells, self.patch, self.target = make_model()
        self.base = self.model.model
        self.plateau = plateau
        self.x0 = x0

    def solve(self, x, g, t, bonded):
        return self.model.solve(x, g, force(t, self.plateau), bonded)

    def step(self, state, s):
        """One projected explicit midpoint step; returns new state dict."""
        x, g, t, bonded, info0 = state['x'], state['g'], state['t'], state['bonded'], state['info']
        v0 = info0['velocity']
        xm = self.base.retract_volumes(x+.5*s*v0[:-1].reshape(x.shape))[0]
        gm = 0.0 if bonded else g+.5*s*v0[-1]
        if not bonded and gm < 0:
            raise ArithmeticError('open-phase midpoint predictor reached negative gap')
        mid = self.solve(xm, gm, t+.5*s, bonded)
        vm = mid['velocity']
        xe = self.base.retract_volumes(x+s*vm[:-1].reshape(x.shape))[0]
        ge = g+s*vm[-1]
        if bonded:
            ge = 0.0
        elif ge < 0:
            raise ArithmeticError('open-phase step reached negative gap (closure candidate)')
        info = self.solve(xe, ge, t+s, bonded)
        fm = force(t+.5*s, self.plateau)
        work = fm*(float(np.sum(self.model.b*(xe-x)))+(ge-g))
        return dict(x=xe, g=ge, t=t+s, bonded=bonded, info=info, mid=mid, xm=xm,
                    work=state['work']+work, diss=state['diss']+s*mid['dissipation'])


def run_case(out, plateau, den):
    label = f'F{int(plateau)}_dt{den}'
    resource.setrlimit(resource.RLIMIT_AS, (6*2**30, 6*2**30))
    started = time.monotonic()
    P = Path_(plateau)
    model, base, cells, patch, target = P.model, P.base, P.cells, P.patch, P.target
    info = P.solve(P.x0, 0., 0., True)
    state = dict(x=P.x0.copy(), g=0., t=0., bonded=True, info=info, mid=info, xm=P.x0, work=0., diss=0.)
    E0 = info['energy']
    rows, snaps, triage, events = [], [], [], []
    issue = None
    h = 1/den
    nsteps = int(round(HORIZON*den))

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
        if not st['bonded'] and st['g'] > 1e-12:  # sheets coincide by construction at g=0
            pts, faces = model.open_geometry(x, st['g'])
            n0 = len(np.unique(cells[0]))
            sep = float(max(winding_inside(pts[:n0], pts, faces[1]).max(), winding_inside(pts[n0:], pts, faces[0]).max()))
        snaps.append(dict(time=st['t'], x=x.copy(), gap=st['g'], kind=kind, embedded=emb, max_cross_winding=sep))
        if emb is False or (sep is not None and sep > .5):
            raise FloatingPointError('sampled embedding/separation guard')

    codes = {rt.EMPIRICAL_POSITIVE: 0, rt.NEAR_RELEASE: 1, rt.SAMPLED_SIGN_CHANGE: 2, 'open': 3, 'start': -1}
    try:
        rec(state, -1); snap(state, 'start')
        i = 0
        while i < nsteps:
            if time.monotonic()-started > WALL:
                raise TimeoutError('wall limit')
            t_target = (i+1)/den
            s = t_target-state['t']
            if s < 1e-14:
                i += 1
                continue
            new = P.step(state, s)
            if state['bonded']:
                cls = rt.classify([state['info']['reaction'], new['mid']['reaction'], new['info']['reaction']], NEAR)
                if cls != rt.EMPIRICAL_POSITIVE:
                    stepfn = lambda st, ss: (lambda n: (n, n['info']['reaction']))(P.step(st, ss))
                    k, sub_start, subr = rt.first_sign_change(stepfn, state, s, SUBSTEPS)
                    entry = dict(time=state['t'], label=cls, substep_reactions=subr, sign_change_substep=k)
                    if k is None:
                        # continue from the refined chain end (all substep ends positive)
                        chain = state
                        for _ in range(SUBSTEPS):
                            chain = P.step(chain, s/SUBSTEPS)
                        new = chain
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
                        continue  # next step lands on the regular grid point
                    triage.append(entry)
                rec(new, codes[cls] if new['bonded'] else codes['open'])
            else:
                rec(new, codes['open'])
            state = new
            i += 1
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
    result = dict(label=label, plateau_force=plateau, dt=1/den, issue=issue,
        complete=bool(issue is None and abs(z['time'][-1]-HORIZON) < 1e-12),
        end_time=float(z['time'][-1]), released=bool(events), events=events, triage=triage,
        near_release_intervals=int(sum(1 for e in triage)),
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
        elapsed_seconds=time.monotonic()-started, npz_sha256=sha(out/f'{label}.npz'))
    write_json(out/f'{label}.json', result)
    return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--loads', type=float, nargs='+', default=list(LOADS))
    ap.add_argument('--dens', type=int, nargs='+', default=list(DENS))
    a = ap.parse_args()
    out = Path(a.output); out.mkdir(parents=True, exist_ok=True)
    for F in a.loads:
        for d in a.dens:
            if (out/f'F{int(F)}_dt{d}.json').exists():
                raise FileExistsError('refusing to overwrite')
            r = run_case(out, F, d)
            print(r['label'], r['issue'], r['released'], r['end_time'], flush=True)


if __name__ == '__main__':
    main()
