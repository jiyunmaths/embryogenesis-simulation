"""Static checks of the volume-centroid load on the doublet starts.

No dynamics. Checks: shell volumes against the model, finite-difference
gradient of q_c, open-phase identity q(open geometry) = q_c + g, invariance
diagnostics along tangential fields (random and the observed creep field of
load-release-relaxation-v1 F12) compared with the old nodal-mean load, and
the KKT reaction at zero and unit load.
"""
import argparse
import hashlib
from pathlib import Path

import numpy as np

import benchmarks.deformable_gap_midpoint as parent
from embryo.centroid_load import CentroidLoadGap, centroid_separation, centroid_z
from embryo.reporting import write_json

ROOT = Path(__file__).resolve().parents[1]
CREEP = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/load-release-relaxation-v1/F12_dt2048.npz')


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def vertex_normals(x, faces):
    p = x[faces]
    fn = np.cross(p[:, 1]-p[:, 0], p[:, 2]-p[:, 0])
    vn = np.zeros_like(x)
    for k in range(3):
        np.add.at(vn, faces[:, k], fn)
    n = np.linalg.norm(vn, axis=1)
    vn[n > 0] /= n[n > 0][:, None]
    return vn


def tangential(field, normals):
    return field-np.sum(field*normals, axis=1)[:, None]*normals


def check(n, creep=None, seed=91):
    old, x, cells, patch, target = parent.make_model(n)
    base = old.model
    model = CentroidLoadGap(base)
    rng = np.random.default_rng(seed)
    out = dict(sectors=n)
    V, _ = base.volumes_and_gradients(x)
    mine = [centroid_z(x, c) for c in cells]
    from embryo.centroid_load import volume_moment
    Vm = np.array([volume_moment(x, c)[0] for c in cells])
    out['volume_relative_difference'] = float(np.max(abs(Vm/V-1)))
    q, g = centroid_separation(x, cells)
    out['q_centroid'] = q
    d = rng.standard_normal(x.shape)
    h = 1e-6
    fd = (centroid_separation(x+h*d, cells)[0]-centroid_separation(x-h*d, cells)[0])/(2*h)
    out['fd_gradient_relative_error'] = float(abs(np.sum(g*d)-fd)/max(1, abs(fd)))
    # open-phase identity
    errs = []
    for gap in (1e-3, .05, .3):
        pts, faces = model.open_geometry(x, gap)
        qo = centroid_z(pts, faces[0])[0]-centroid_z(pts, faces[1])[0]
        errs.append(abs(qo-(q+gap)))
    out['open_identity_max_error'] = float(max(errs))
    # invariance diagnostics: |grad q . t| / (|grad q| |t|) for tangential t
    allf = np.vstack(cells)
    vn = vertex_normals(x, allf)
    b = old.b
    def ratio(grad, t):
        return float(abs(np.sum(grad*t))/(np.linalg.norm(grad)*np.linalg.norm(t)))
    t_rand = tangential(rng.standard_normal(x.shape), vn)
    out['random_tangential_alignment'] = dict(centroid=ratio(g, t_rand), nodal_mean=ratio(b, t_rand))
    # linearized load change per unit tangential displacement, normalized by the
    # load change for a unit rigid relative translation (=1 for both loads)
    if creep is not None:
        X = creep['snapshot_x']
        dtg = tangential(X[-1]-X[1], vertex_normals(X[1], allf))
        out['observed_creep_tangential_field'] = dict(
            source=str(CREEP), source_sha256=sha(CREEP),
            nodal_mean_dq=float(np.sum(b*dtg)), centroid_dq_linear=float(np.sum(g*dtg)),
            centroid_dq_exact=float(centroid_separation(x+dtg, cells)[0]-q) if n == 16 else None,
            alignment=dict(centroid=ratio(g, dtg), nodal_mean=ratio(b, dtg)))
    # reactions (instantaneous KKT; at rest the g-row gives 8A - F)
    from benchmarks.deformable_loaded_contact import area
    A = area(x, patch)
    r0 = model.solve(x, 0., 0., True)['reaction']
    r1 = model.solve(x, 0., 1., True)['reaction']
    out.update(area=A, eightA=8*A, reaction_F0=r0, reaction_F1=r1, instantaneous_slope=r1-r0,
               instantaneous_zero_reaction_load=float(-r0/(r1-r0)) if r1 != r0 else None)
    s = model.solve(x, 0., 1., True)
    out['kkt_F1'] = s['kkt']
    out['tangency_F1'] = s['constraint']
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    a = ap.parse_args()
    outdir = Path(a.output)
    outdir.mkdir(parents=True, exist_ok=False)
    creep = np.load(CREEP)
    res = dict(scope='static checks only; no dynamics', cases=[check(16, creep), check(32)],
               pins={str(p): sha(p) for p in (ROOT/'embryo/centroid_load.py', ROOT/'benchmarks/centroid_load_static.py',
                                              ROOT/'tests/test_centroid_load.py', ROOT/'embryo/deformable_gap_contact.py')})
    c = res['cases']
    res['gates'] = dict(
        volumes=all(k['volume_relative_difference'] <= 1e-12 for k in c),
        fd_gradient=all(k['fd_gradient_relative_error'] <= 1e-7 for k in c),
        open_identity=all(k['open_identity_max_error'] <= 1e-12 for k in c),
        kkt=all(k['kkt_F1'] <= 1e-10 and k['tangency_F1'] <= 1e-10 for k in c))
    res['passed'] = all(res['gates'].values())
    write_json(outdir/'result.json', res)
    print(open(outdir/'result.json').read())


if __name__ == '__main__':
    main()
