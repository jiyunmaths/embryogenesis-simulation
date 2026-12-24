"""Static checks of the planar contact-patch remap on saved peeled shapes.

Opens only already-assessed outputs (centroid-load-release-v1 and
centroid-small-load-v1): the last saved snapshot of each guard-stopped path.
For each: remap, then compare energy, volumes, centroid load and patch area,
mesh audits, and the instantaneous reaction (which may change, because the
drag metric depends on the parameterization). One zero-load continuation
smoke from a remapped state checks the integrator code path; at zero load the
load does not enter the step.
"""
import argparse
import hashlib
from pathlib import Path

import numpy as np

import benchmarks.centroid_load_release as cr
from benchmarks.rim_graded_subdivision import audit
from embryo.centroid_load import centroid_separation
from embryo.interface_remesh import PlanarPatchRemesher, triangle_quality
from embryo.reporting import write_json

ROOT = Path(__file__).resolve().parents[1]
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
CASES = [('v1_F12', OUT/'centroid-load-release-v1/F12_dt2048.npz', 12.),
         ('v1_F24', OUT/'centroid-load-release-v1/F24_dt2048.npz', 24.),
         ('v1_F40_open', OUT/'centroid-load-release-v1/F40_dt2048.npz', 40.),
         ('small_F0p5', OUT/'centroid-small-load-v1/F0p5/F0_dt1024.npz', .5),
         ('small_F1', OUT/'centroid-small-load-v1/F1/F1_dt1024.npz', 1.),
         ('small_F2', OUT/'centroid-small-load-v1/F2/F2_dt1024.npz', 2.),
         ('small_F4', OUT/'centroid-small-load-v1/F4/F4_dt1024.npz', 4.)]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def affine_residual(x0, x, idx):
    """RMS residual of the best in-plane affine fit of the current rim to the reference rim."""
    P = np.c_[x0[idx, :2], np.ones(len(idx))]
    coef, *_ = np.linalg.lstsq(P, x[idx, :2], rcond=None)
    return float(np.sqrt(np.mean(np.sum((P@coef-x[idx, :2])**2, axis=1))))


def check_case(name, path, F, P, remesher):
    model, base, cells, patch = P.model, P.base, P.cells, P.patch
    z = np.load(path)
    x, t, gap = z['snapshot_x'][-1], float(z['snapshot_time'][-1]), float(z['snapshot_gap'][-1])
    bonded = gap == 0.
    y, rep = remesher.propose(x)
    E0, E1 = model.energy_gradient(x, gap)[0], model.energy_gradient(y, gap)[0]
    V0, V1 = base.volumes_and_gradients(x)[0], base.volumes_and_gradients(y)[0]
    q0, q1 = model.load_coordinate(x, gap), model.load_coordinate(y, gap)
    Fs = F*min(t/(1/128), 1)
    s0, s1 = model.solve(x, gap, Fs, bonded), model.solve(y, gap, Fs, bonded)
    a0, a1 = audit(x, cells, patch), audit(y, cells, patch)
    rim, interior = remesher.topology['rim'], remesher.topology['interior']
    return dict(name=name, source=str(path), source_sha256=sha(path), snapshot_time=t, gap=gap, force=Fs,
                rim_radius=float(np.mean(np.linalg.norm(x[rim, :2], axis=1))),
                rim_affine_residual=affine_residual(P.x0, x, rim), **rep,
                energy_jump=float(E1-E0), energy=float(E0),
                volume_relative_jump=float(np.max(np.abs(V1/V0-1))),
                centroid_load_jump=float(q1-q0),
                mesh_quality_after=base.quality(y)['minimum_triangle_quality'],
                mesh_quality_passed_after=bool(base.quality(y)['passed']),
                embedded_before=bool(a0['passed']), embedded_after=bool(a1['passed']),
                reaction_before=s0['reaction'], reaction_after=s1['reaction'],
                eightA_minus_F=float(8*rep['area_before']-Fs),
                speed_rms_before=float(np.sqrt(np.mean(s0['velocity'][:-1].reshape(-1, 3)**2)*3)),
                speed_rms_after=float(np.sqrt(np.mean(s1['velocity'][:-1].reshape(-1, 3)**2)*3)),
                dissipation_rate_before=s0['dissipation'], dissipation_rate_after=s1['dissipation'],
                interior_vertices=int(len(interior))), y


def zero_load_smoke(P, y, den=1024, steps=64):
    info = P.solve(y, 0., 0., True)
    st = dict(x=y.copy(), g=0., t=0., bonded=True, info=info, mid=info, xm=y, work=0., diss=0.)
    E0, worst = info['energy'], 0.
    for _ in range(steps):
        st = P.step(st, 1/den)
        worst = max(worst, abs(st['info']['energy']-E0-st['work']+st['diss']))
    return dict(steps=steps, dt=1/den, max_abs_budget=worst, total_dissipation=st['diss'],
                end_patch_quality=float(triangle_quality(st['x'], P.patch).min()),
                end_mesh_quality=P.base.quality(st['x'])['minimum_triangle_quality'],
                max_volume_error=float(np.max(np.abs(st['info']['volumes']/P.target-1))),
                kkt=st['info']['kkt'])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    a = ap.parse_args()
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=False)
    P = cr.CentroidPath(0.)
    remesher = PlanarPatchRemesher(P.x0, P.cells, P.patch)
    cases, remapped = [], {}
    for name, path, F in CASES:
        c, y = check_case(name, path, F, P, remesher)
        cases.append(c); remapped[name] = y
        print(name, 'q', round(c['quality_before'], 3), '->', round(c['quality_after'], 3), 'dE', c['energy_jump'],
              'dV', c['volume_relative_jump'], 'dq', c['centroid_load_jump'], 'R', round(c['reaction_before'], 4),
              '->', round(c['reaction_after'], 4), flush=True)
    smoke = zero_load_smoke(P, remapped['small_F4'])
    res = dict(scope='static remap of saved snapshots plus one zero-load continuation smoke; no loaded dynamics',
               reference_patch_quality=remesher.reference_quality, cases=cases, zero_load_smoke_from_small_F4=smoke,
               pins={str(p): sha(p) for p in (ROOT/'embryo/interface_remesh.py', ROOT/'tests/test_interface_remesh.py',
                                              ROOT/'benchmarks/interface_remesh_static.py', ROOT/'embryo/centroid_load.py')})
    tol = lambda c: 1e-12*max(1, abs(c['energy']))
    res['gates'] = dict(
        planar=all(c['plane_deviation'] <= 1e-10 for c in cases),
        no_inversion=all(c['inverted'] == 0 for c in cases),
        energy=all(abs(c['energy_jump']) <= tol(c) for c in cases),
        volume=all(c['volume_relative_jump'] <= 1e-13 for c in cases),
        centroid_load=all(abs(c['centroid_load_jump']) <= 1e-13 for c in cases),
        patch_area=all(abs(c['area_after']-c['area_before']) <= 1e-13*c['area_before'] for c in cases),
        embedded=all(c['embedded_after'] for c in cases),
        quality_restored=all(c['quality_after'] > c['quality_before'] and c['quality_after'] >= .6 for c in cases),
        smoke=smoke['max_abs_budget'] <= 1e-8 and smoke['max_volume_error'] <= 1e-10)
    res['passed'] = all(res['gates'].values())
    write_json(out/'result.json', res)
    print(res['gates'], 'passed', res['passed'])
    print('smoke', smoke)


if __name__ == '__main__':
    main()
