"""Conductance from a lens pocket to the rim of its contact: axisymmetric Stokes flow.

Claude session, 2 December 2026.  Protocol: docs/blastocyst_opening_contact_stokes_protocol.md
(the DRAFT copy until registration).  Self-contained: it uses no other project code.

Subcommands
-----------
verify     gates V1-V4 on fixtures without a lens (pipe, radial disc flow).  No study outcome.
time       wall time of the largest fine grid.  Prints cost only, never a conductance.
register   pin protocol and code; writes registration.json.  Solves nothing.
run        requires a matching registration.json; solves every geometry once and scores H1-H9.

Discretization
--------------
Staggered (MAC) finite volumes on a uniform r-z grid of spacing d, viscosity 1.
u (radial) lives on r-faces at (i d, (j+1/2) d), w (axial) on z-faces at ((i+1/2) d, j d),
p at cell centres.  The viscous operator is d_r[(1/r) d_r(r u)] + d_zz u for u and
(1/r) d_r(r d_r w) + d_zz w for w.  Walls are no-slip; a wall face may carry a prescribed
normal velocity (inflow).  The bottom boundary is a symmetry plane, a wall or a pressure port;
the top is a wall or a pressure port; the outer boundary is a wall or a zero-pressure port.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import multiprocessing as mp
import time
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, cg, splu

ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = ROOT / 'docs/blastocyst_opening_contact_stokes_protocol.md'
STUDY = 'blastocyst-opening-contact-stokes-v1'
BENCH_ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')

FOOTPRINTS = (0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 0.95)
FILMS = (1 / 32, 1 / 16, 1 / 8)
ANGLES = (30.0, 60.0, 90.0)
PRIMARY = (1 / 32, 60.0)
GRID_PRIMARY, GRID_FINE = 640, 1280          # cells per contact radius
QUALIFY = 0.03
APEX_FRACTION = 0.2
CHAMBER_OUTER, CHAMBER_HALF_HEIGHT_FILMS = 1.5, 4.0

FORECASTS = {'H1': 0.75, 'H2': 0.85, 'H3': 0.80, 'H4': 0.75, 'H5': 0.85,
             'H6': 0.35, 'H7': 0.85, 'H8': 0.80, 'H9': 0.75}


# ----------------------------------------------------------------------------- solver
def solve_stokes(fluid: np.ndarray, d: float, presc_u=None, presc_w=None, bottom: str = 'sym',
                 top: str = 'wall', outer: str = 'port', p_bottom: float = 0.0, p_top: float = 0.0) -> dict:
    """Solve axisymmetric Stokes flow on the cell mask ``fluid`` (shape [n_r, n_z])."""
    if bottom not in ('sym', 'wall', 'port') or top not in ('wall', 'port') or outer not in ('wall', 'port'):
        raise ValueError('unknown boundary type')
    n_r, n_z = fluid.shape
    r_f = np.arange(n_r + 1) * d
    r_c = (np.arange(n_r) + 0.5) * d
    presc_u = np.zeros((n_r + 1, n_z)) if presc_u is None else np.asarray(presc_u, float)
    presc_w = np.zeros((n_r, n_z + 1)) if presc_w is None else np.asarray(presc_w, float)

    act_u = np.zeros((n_r + 1, n_z), bool)
    act_u[1:n_r] = fluid[:-1] & fluid[1:]
    if outer == 'port':
        act_u[n_r] = fluid[n_r - 1]
    act_w = np.zeros((n_r, n_z + 1), bool)
    act_w[:, 1:n_z] = fluid[:, :-1] & fluid[:, 1:]
    if bottom == 'port':
        act_w[:, 0] = fluid[:, 0]
    if top == 'port':
        act_w[:, n_z] = fluid[:, n_z - 1]
    n_u, n_w, n_p = int(act_u.sum()), int(act_w.sum()), int(fluid.sum())
    iu = np.full(act_u.shape, -1, np.int64)
    iu[act_u] = np.arange(n_u)
    iw = np.full(act_w.shape, -1, np.int64)
    iw[act_w] = n_u + np.arange(n_w)
    ip = np.full(fluid.shape, -1, np.int64)
    ip[fluid] = n_u + n_w + np.arange(n_p)
    n = n_u + n_w + n_p
    rows, cols, vals = [], [], []
    rhs = np.zeros(n)

    def entry(r, c, v):
        rows.append(r), cols.append(c), vals.append(np.broadcast_to(v, r.shape).astype(float))

    def face(r, coef, index, prescribed, sel):
        """Add coef * (face value): a matrix entry where the face is unknown, else a known term."""
        coef = np.broadcast_to(coef, r.shape).astype(float)
        k = index[sel]
        live = k >= 0
        entry(r[live], k[live], coef[live])
        np.subtract.at(rhs, r[~live], coef[~live] * prescribed[sel][~live])

    # ---- radial momentum, scaled by r_i d^2
    i, j = np.nonzero(act_u)
    row = iu[i, j]
    ri = r_f[i]
    inner = i < n_r                                   # not an outlet face
    # d_r[(1/r) d_r (r u)]
    sel = inner
    cp = ri[sel] / r_c[i[sel]]
    face(row[sel], cp * r_f[i[sel] + 1], iu, presc_u, (i[sel] + 1, j[sel]))
    entry(row[sel], row[sel], -cp * ri[sel])
    cm = ri / r_c[i - 1]
    entry(row, row, -cm * ri)
    face(row, cm * r_f[i - 1], iu, presc_u, (i - 1, j))
    # d_zz u with no-slip (or symmetry / port) closures
    # An outlet face owns half a control volume, so its axial exchange carries half the weight.
    rz = np.where(inner, ri, 0.5 * ri)
    up_in = j + 1 < n_z
    up_live = np.zeros(len(i), bool)
    up_live[up_in] = act_u[i[up_in], j[up_in] + 1]
    entry(row[up_live], iu[i[up_live], j[up_live] + 1], rz[up_live])
    entry(row[up_live], row[up_live], -rz[up_live])
    wall_up = ~up_live & ~((top == 'port') & ~up_in)
    entry(row[wall_up], row[wall_up], -2.0 * rz[wall_up])
    dn_in = j >= 1
    dn_live = np.zeros(len(i), bool)
    dn_live[dn_in] = act_u[i[dn_in], j[dn_in] - 1]
    entry(row[dn_live], iu[i[dn_live], j[dn_live] - 1], rz[dn_live])
    entry(row[dn_live], row[dn_live], -rz[dn_live])
    wall_dn = ~dn_live & ~((bottom in ('sym', 'port')) & ~dn_in)
    entry(row[wall_dn], row[wall_dn], -2.0 * rz[wall_dn])
    # pressure
    sel = inner
    entry(row[sel], ip[i[sel], j[sel]], -ri[sel] * d)
    entry(row[sel], ip[i[sel] - 1, j[sel]], ri[sel] * d)
    sel = ~inner                                       # outlet: p = 0 on the face, half a cell from the centre
    entry(row[sel], ip[i[sel] - 1, j[sel]], ri[sel] * d)

    # ---- axial momentum, scaled by r_{i+1/2} d^2
    i, j = np.nonzero(act_w)
    row = iw[i, j]
    rc = r_c[i]
    half = np.where((j == 0) | (j == n_z), 0.5, 1.0)   # a port face owns half a control volume
    rp, rm = half * r_f[i + 1], half * r_f[i]
    right_in = i + 1 < n_r
    right_live = np.zeros(len(i), bool)
    right_live[right_in] = act_w[i[right_in] + 1, j[right_in]]
    entry(row[right_live], iw[i[right_live] + 1, j[right_live]], rp[right_live])
    entry(row[right_live], row[right_live], -rp[right_live])
    entry(row[~right_live], row[~right_live], -2.0 * rp[~right_live])
    left_in = i >= 1
    left_live = np.zeros(len(i), bool)
    left_live[left_in] = act_w[i[left_in] - 1, j[left_in]]
    entry(row[left_live], iw[i[left_live] - 1, j[left_live]], rm[left_live])
    entry(row[left_live], row[left_live], -rm[left_live])
    wall_left = ~left_live & left_in                   # r = 0 carries no flux
    entry(row[wall_left], row[wall_left], -2.0 * rm[wall_left])
    sel = j < n_z                                      # upper neighbour exists (not a top port face)
    face(row[sel], rc[sel], iw, presc_w, (i[sel], j[sel] + 1))
    entry(row[sel], row[sel], -rc[sel])
    sel = j >= 1
    face(row[sel], rc[sel], iw, presc_w, (i[sel], j[sel] - 1))
    entry(row[sel], row[sel], -rc[sel])
    sel = (j >= 1) & (j < n_z)
    entry(row[sel], ip[i[sel], j[sel]], -rc[sel] * d)
    entry(row[sel], ip[i[sel], j[sel] - 1], rc[sel] * d)
    sel = j == 0                                       # bottom port: p = p_bottom on the face
    entry(row[sel], ip[i[sel], 0], -rc[sel] * d)
    rhs[row[sel]] -= rc[sel] * d * p_bottom
    sel = j == n_z                                     # top port
    entry(row[sel], ip[i[sel], n_z - 1], rc[sel] * d)
    rhs[row[sel]] += rc[sel] * d * p_top

    # ---- continuity: r_{i+1} u_{i+1} - r_i u_i + r_c (w_{j+1} - w_j) = 0
    i, j = np.nonzero(fluid)
    row = ip[i, j]
    face(row, r_f[i + 1], iu, presc_u, (i + 1, j))
    face(row, -r_f[i], iu, presc_u, (i, j))
    face(row, r_c[i], iw, presc_w, (i, j + 1))
    face(row, -r_c[i], iw, presc_w, (i, j))

    mat = sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    # The velocity block is symmetric negative definite and splits into u and w parts; the pressure
    # block of the gradient is d times the transpose of the divergence.  Factor the two velocity
    # parts and solve the pressure Schur complement by conjugate gradients.
    n_v = n_u + n_w
    grad, dive = mat[:n_v, n_v:].tocsr(), mat[n_v:, :n_v].tocsr()
    factors = [splu((-mat[a:b, a:b]).tocsc(), permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.0)
               if b > a else None for a, b in ((0, n_u), (n_u, n_v))]

    def a_inv(v):
        out = np.empty(n_v)
        if n_u:
            out[:n_u] = -factors[0].solve(v[:n_u])
        if n_w:
            out[n_u:] = -factors[1].solve(v[n_u:])
        return out

    weight = np.repeat(r_c[:, None], n_z, axis=1)[fluid]
    schur = LinearOperator((n_p, n_p), matvec=lambda q: -(dive @ a_inv(grad @ q)))
    precond = LinearOperator((n_p, n_p), matvec=lambda q: q / weight)
    target = -(dive @ a_inv(rhs[:n_v]) - rhs[n_v:])
    count = [0]

    def tick(_):
        count[0] += 1

    pressure, code = cg(schur, target, rtol=1e-12, atol=0.0, maxiter=20000, M=precond, callback=tick)
    if code:
        raise RuntimeError(f'pressure iteration did not converge (status {code})')
    x = np.r_[a_inv(rhs[:n_v] - grad @ pressure), pressure]
    residual = float(np.max(np.abs(mat @ x - rhs)) / max(np.max(np.abs(rhs)), 1e-300))
    u = presc_u.copy()
    u[act_u] = x[:n_u]
    w = presc_w.copy()
    w[act_w] = x[n_u:n_u + n_w]
    p = np.full(fluid.shape, np.nan)
    p[fluid] = x[n_u + n_w:]
    div = (r_f[1:, None] * u[1:] - r_f[:-1, None] * u[:-1]) + r_c[:, None] * (w[:, 1:] - w[:, :-1])
    return dict(u=u, w=w, p=p, d=d, r_f=r_f, r_c=r_c, unknowns=n, residual=residual, iterations=count[0],
                max_divergence=float(np.max(np.abs(div[fluid]))) if n_p else 0.0)


def radial_flux(sol: dict, i: int) -> float:
    """Volume flux through the cylinder r = i d (one half-domain when the bottom is a symmetry plane)."""
    return float(2.0 * np.pi * sol['r_f'][i] * sol['d'] * sol['u'][i].sum())


def axial_flux(sol: dict, j: int) -> float:
    return float(2.0 * np.pi * sol['d'] * (sol['r_c'] * sol['w'][:, j]).sum())


# ----------------------------------------------------------------------------- verification fixtures
def verify_pipe(n_r: int = 32, length: float = 2.0) -> dict:
    """V1: Poiseuille flow in a pipe of radius 1 driven by unit pressure drop."""
    d = 1.0 / n_r
    fluid = np.ones((n_r, int(round(length / d))), bool)
    sol = solve_stokes(fluid, d, bottom='port', top='port', outer='wall', p_bottom=1.0, p_top=0.0)
    q = axial_flux(sol, fluid.shape[1] // 2)
    exact = np.pi / (8.0 * length)
    return dict(flux=q, exact=exact, relative_error=abs(q / exact - 1.0), residual=sol['residual'],
                flux_spread=abs(axial_flux(sol, 0) - axial_flux(sol, fluid.shape[1])) / exact)


def verify_discs(n_r: int = GRID_PRIMARY, film: float = 1 / 32, a: float = 0.5) -> dict:
    """V2-V4: exact radial flow u = A (1 - 4 z^2 / h^2) / r between discs, a <= r <= 1."""
    d = 1.0 / n_r
    jf = int(round(film / (2 * d)))
    ia = int(round(a / d))
    fluid = np.zeros((n_r, jf), bool)
    fluid[ia:] = True
    z = (np.arange(jf) + 0.5) * d
    presc_u = np.zeros((n_r + 1, jf))
    presc_u[ia] = (1.0 - 4.0 * z ** 2 / film ** 2) / a           # A = 1
    sol = solve_stokes(fluid, d, presc_u=presc_u)
    q_in, q_mid, q_out = (2.0 * radial_flux(sol, k) for k in (ia, (ia + n_r) // 2, n_r))
    r1 = sol['r_c'][ia]
    p1 = float(sol['p'][ia].mean())
    g = q_out / p1
    exact = np.pi * film ** 3 / (6.0 * np.log(1.0 / r1))
    p_exact = 8.0 / film ** 2 * np.log(1.0 / sol['r_c'][ia:])
    return dict(conductance=g, exact=exact, relative_error=abs(g / exact - 1.0),
                pressure_profile_error=float(np.max(np.abs(sol['p'][ia:].mean(axis=1) / p_exact - 1.0)[:-2])),
                mass_balance=max(abs(q_mid - q_in), abs(q_out - q_in)) / abs(q_in),
                residual=sol['residual'], cells_across_film=2 * jf)


def verification() -> dict:
    pipe, discs = verify_pipe(), verify_discs()
    gates = dict(V1=pipe['relative_error'] < 0.01, V2=discs['relative_error'] < 0.02,
                 V3=discs['mass_balance'] < 1e-10 and pipe['flux_spread'] < 1e-10,
                 V4=max(pipe['residual'], discs['residual']) < 1e-10)
    return dict(pipe=pipe, discs=discs, gates=gates, passed=bool(all(gates.values())))


# ----------------------------------------------------------------------------- lens geometry
def lens_geometry(a: float, film: float, theta_deg: float, n_r: int, drive: str = 'wall', chamber: bool = False):
    """Half-domain mask and prescribed inflow for a lens of footprint ``a`` on a film of thickness ``film``."""
    d = 1.0 / n_r
    jf = film / (2.0 * d)
    if abs(jf - round(jf)) > 1e-9:
        raise ValueError('the film half-thickness must be a whole number of cells')
    jf = int(round(jf))
    theta = np.deg2rad(theta_deg)
    r_s = a / np.sin(theta)
    z0 = film / 2.0 - r_s * np.cos(theta)
    height = a * np.tan(theta / 2.0)
    outer = CHAMBER_OUTER if chamber else 1.0
    n_rr = int(round(outer * n_r))
    jc = int(round(CHAMBER_HALF_HEIGHT_FILMS * film / d)) if chamber else 0
    n_z = max(jf + int(np.ceil(height / d)) + 2, jc + 1)
    r_c = (np.arange(n_rr) + 0.5) * d
    z_c = (np.arange(n_z) + 0.5) * d
    rr, zz = np.meshgrid(r_c, z_c, indexing='ij')
    cap = (zz > film / 2.0) & (rr ** 2 + (zz - z0) ** 2 < r_s ** 2)
    fluid = ((zz < film / 2.0) & (rr < 1.0)) | cap
    if chamber:
        fluid |= (rr > 1.0) & (zz < CHAMBER_HALF_HEIGHT_FILMS * film)
    limit = APEX_FRACTION * a if drive == 'apex' else np.inf
    if drive not in ('wall', 'apex'):
        raise ValueError(drive)
    # Inflow through the stair-stepped cap wall, weighted so the flux per true wall area is uniform.
    presc_u = np.zeros((n_rr + 1, n_z))
    solid_right = np.zeros((n_rr, n_z), bool)
    solid_right[:-1] = ~fluid[1:]
    solid_right[-1] = True
    i, j = np.nonzero(cap & solid_right)
    r_face = (i + 1) * d
    keep = r_face < limit
    presc_u[i[keep] + 1, j[keep]] = -r_face[keep] / r_s
    presc_w = np.zeros((n_rr, n_z + 1))
    solid_above = np.zeros((n_rr, n_z), bool)
    solid_above[:, :-1] = ~fluid[:, 1:]
    solid_above[:, -1] = True
    i, j = np.nonzero(cap & solid_above)
    z_face = (j + 1) * d
    keep = r_c[i] < limit
    presc_w[i[keep], j[keep] + 1] = -(z_face[keep] - z0) / r_s
    info = dict(d=d, n_r=n_rr, n_z=n_z, cells_across_film=2 * jf, fluid_cells=int(fluid.sum()),
                lens_volume=float(np.pi * height * (3 * a * a + height * height) / 3.0))
    return fluid, cap, presc_u, presc_w, info


def lens_conductance(a: float, film: float, theta_deg: float, n_r: int, drive: str = 'wall',
                     chamber: bool = False) -> dict:
    """Conductance of the whole lens (both halves) to the zero-pressure boundary."""
    fluid, cap, presc_u, presc_w, info = lens_geometry(a, film, theta_deg, n_r, drive, chamber)
    t0 = time.time()
    sol = solve_stokes(fluid, info['d'], presc_u=presc_u, presc_w=presc_w)
    d = info['d']
    q_in = -2.0 * np.pi * d * float((sol['r_f'][:, None] * presc_u).sum() + (sol['r_c'][:, None] * presc_w).sum())
    q_out = radial_flux(sol, info['n_r'])
    weight = (sol['r_c'][:, None] * cap)
    p_cap = sol['p'][cap]
    p_bar = float((np.where(cap, sol['p'], 0.0) * weight).sum() / weight.sum())
    g = 2.0 * q_out / p_bar
    lub = np.pi * film ** 3 / (6.0 * np.log(1.0 / a))
    return dict(conductance=float(g), over_lubrication=float(g / lub), over_film_cubed=float(g / film ** 3),
                pressure_nonuniformity=float((p_cap.max() - p_cap.min()) / p_bar),
                mass_balance=float(abs(q_out - q_in) / abs(q_in)), residual=sol['residual'],
                unknowns=sol['unknowns'], iterations=sol['iterations'], seconds=time.time() - t0, **info)


# ----------------------------------------------------------------------------- study
def tasks() -> list:
    out = [('A', a, f, th, 'wall', False) for f in FILMS for th in ANGLES for a in FOOTPRINTS]
    out += [('B', a, f, 60.0, 'apex', False) for f in FILMS for a in FOOTPRINTS]
    out += [('C', a, PRIMARY[0], PRIMARY[1], 'wall', True) for a in FOOTPRINTS]
    return out


def key(arm, a, film, theta) -> str:
    return f'{arm}|a={a:.2f}|film=1/{round(1 / film)}|theta={theta:g}'


def work(task) -> dict:
    arm, a, film, theta, drive, chamber = task
    lo = lens_conductance(a, film, theta, GRID_PRIMARY, drive, chamber)
    hi = lens_conductance(a, film, theta, GRID_FINE, drive, chamber)
    diff = abs(lo['conductance'] / hi['conductance'] - 1.0)
    return dict(key=key(arm, a, film, theta), arm=arm, a=a, film=film, theta=theta, primary_grid=lo, fine_grid=hi,
                grid_difference=float(diff),
                qualified=bool(diff < QUALIFY and hi['mass_balance'] < 1e-8 and hi['residual'] < 1e-8))


def effective_exponents(g_by_a: dict) -> dict:
    """m_eff = (1/3) dlnG/dlna by centred differences; end points have none."""
    a = sorted(g_by_a)
    return {a[k]: float(np.log(g_by_a[a[k + 1]] / g_by_a[a[k - 1]]) / np.log(a[k + 1] / a[k - 1]) / 3.0)
            for k in range(1, len(a) - 1)}


def score(rows: dict) -> dict:
    """Hit/miss/void for H1-H9.  A forecast is void if any geometry it needs is unqualified."""
    out = {}
    g = lambda arm, a, f, th: rows[key(arm, a, f, th)]['fine_grid']
    ok = lambda arm, a, f, th: rows[key(arm, a, f, th)]['qualified']

    def put(name, hit, valid, detail):
        out[name] = dict(probability=FORECASTS[name], outcome=None if not valid else bool(hit), detail=detail)

    pf, pt = PRIMARY
    cases = [(f, th) for f in FILMS for th in ANGLES]
    label = lambda f, th: f'film=1/{round(1 / f)}|theta={th:g}'

    sel = [a for a in FOOTPRINTS if a <= 0.70 + 1e-9]
    ratio = {a: g('A', a, pf, pt)['over_lubrication'] for a in sel}
    put('H1', all(abs(v - 1.0) < 0.15 for v in ratio.values()), all(ok('A', a, pf, pt) for a in sel), ratio)

    m_eff = {label(f, th): effective_exponents({a: g('A', a, f, th)['conductance'] for a in FOOTPRINTS}) for f, th in cases}
    valid_sweep = {label(f, th): all(ok('A', a, f, th) for a in FOOTPRINTS) for f, th in cases}

    def needs(f, th, a_max):
        return all(ok('A', a, f, th) for a in FOOTPRINTS if a <= a_max + 0.10 + 1e-9)

    put('H2', all(m < 0.70 for c in m_eff.values() for a, m in c.items() if a <= 0.50 + 1e-9),
        all(needs(f, th, 0.50) for f, th in cases), {c: {a: m for a, m in v.items() if a <= 0.50 + 1e-9} for c, v in m_eff.items()})
    put('H3', all(c[0.70] < 2.11 for c in m_eff.values()), all(needs(f, th, 0.70) for f, th in cases),
        {c: v[0.70] for c, v in m_eff.items()})
    gain = {label(f, th): g('A', 0.90, f, th)['conductance'] / g('A', 0.10, f, th)['conductance'] for f, th in cases}
    put('H4', all(5.0 <= v <= 40.0 for v in gain.values()),
        all(ok('A', 0.90, f, th) and ok('A', 0.10, f, th) for f, th in cases), gain)

    def film_exponent(f1, f2, th):
        return float(np.log(g('A', 0.50, f2, th)['conductance'] / g('A', 0.50, f1, th)['conductance']) / np.log(f2 / f1))

    thin = {f'theta={th:g}': film_exponent(FILMS[0], FILMS[1], th) for th in ANGLES}
    thick = {f'theta={th:g}': film_exponent(FILMS[1], FILMS[2], th) for th in ANGLES}
    valid_half = all(ok('A', 0.50, f, th) for f, th in cases)
    put('H5', all(2.7 <= v <= 3.1 for v in thin.values()), valid_half, thin)
    put('H6', any(v < 2.7 for v in thick.values()), valid_half, thick)

    nonuni = {a: g('A', a, pf, pt)['pressure_nonuniformity'] for a in FOOTPRINTS}
    put('H7', all(v < 0.05 for v in nonuni.values()), valid_sweep[label(pf, pt)], nonuni)
    apex = {key('B', a, f, 60.0): g('B', a, f, 60.0)['conductance'] / g('A', a, f, 60.0)['conductance']
            for f in FILMS for a in FOOTPRINTS}
    put('H8', all(abs(v - 1.0) < 0.05 for v in apex.values()),
        all(ok('B', a, f, 60.0) and ok('A', a, f, 60.0) for f in FILMS for a in FOOTPRINTS), apex)
    sel = [a for a in FOOTPRINTS if a <= 0.80 + 1e-9]
    rim = {a: g('C', a, pf, pt)['conductance'] / g('A', a, pf, pt)['conductance'] for a in FOOTPRINTS}
    put('H9', all(abs(rim[a] - 1.0) < 0.10 for a in sel), all(ok('C', a, pf, pt) and ok('A', a, pf, pt) for a in sel), rim)

    scored = [(v['probability'], v['outcome']) for v in out.values() if v['outcome'] is not None]
    brier = float(np.mean([(p - float(o)) ** 2 for p, o in scored])) if scored else None
    return dict(forecasts=out, n_scored=len(scored), n_hit=sum(o for _, o in scored), brier=brier,
                effective_exponents=m_eff, total_gain=gain, film_exponent_thin=thin, film_exponent_thick=thick,
                n_qualified=sum(r['qualified'] for r in rows.values()), n_geometries=len(rows))


# ----------------------------------------------------------------------------- commands
def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path: Path, obj) -> None:
    def default(o):
        if isinstance(o, np.bool_):
            return bool(o)
        if isinstance(o, np.integer):
            return int(o)
        if isinstance(o, np.floating):
            return float(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        raise TypeError(type(o))
    path.write_text(json.dumps(obj, indent=1, default=default))


def pins() -> dict:
    return {str(p): sha256_file(p) for p in (Path(__file__).resolve(), PROTOCOL)}


def cmd_register(out_root: Path) -> None:
    if not PROTOCOL.exists():
        raise FileNotFoundError(f'{PROTOCOL} (promote the DRAFT before registering)')
    out_root.mkdir(parents=True, exist_ok=False)
    (out_root / 'protocol.md').write_bytes(PROTOCOL.read_bytes())
    write_json(out_root / 'registration.json', dict(
        study=STUDY, registered_unix=time.time(), pins=pins(), forecasts=FORECASTS, footprints=FOOTPRINTS,
        films=FILMS, angles=ANGLES, primary=PRIMARY, grids=[GRID_PRIMARY, GRID_FINE], qualify=QUALIFY,
        n_geometries=len(tasks())))
    print('registered', out_root)


def cmd_run(out_root: Path, workers: int) -> None:
    reg = json.loads((out_root / 'registration.json').read_text())
    now = pins()
    bad = [k for k, v in reg['pins'].items() if now.get(k) != v]
    if bad:
        raise RuntimeError(f'pins changed since registration: {bad}')
    if (out_root / 'verification.json').exists():
        raise FileExistsError('this study runs once')
    t0 = time.time()
    ver = verification()
    write_json(out_root / 'verification.json', ver)
    if not ver['passed']:
        raise RuntimeError('verification gates failed; see verification.json')
    with mp.Pool(workers) as pool:
        rows = {r['key']: r for r in pool.imap_unordered(work, tasks(), chunksize=1)}
    write_json(out_root / 'geometries.json', rows)
    sc = score(rows)
    write_json(out_root / 'summary.json', dict(study=STUDY, pins=reg['pins'], verification=ver['gates'], score=sc,
                                               elapsed_seconds=time.time() - t0))
    print(json.dumps({k: v['outcome'] for k, v in sc['forecasts'].items()}), 'brier', sc['brier'])


def cmd_time() -> dict:
    """Cost of the largest fine-grid geometry.  The conductance is computed and discarded."""
    r = lens_conductance(0.95, FILMS[0], 90.0, GRID_FINE)
    return dict(seconds=r['seconds'], unknowns=r['unknowns'], fluid_cells=r['fluid_cells'], iterations=r['iterations'])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument('command', choices=['verify', 'time', 'register', 'run'])
    ap.add_argument('--out', type=Path, default=BENCH_ROOT / STUDY)
    ap.add_argument('--workers', type=int, default=4)
    a = ap.parse_args()
    if a.command == 'verify':
        print(json.dumps(verification(), indent=1, default=float))
    elif a.command == 'time':
        print(json.dumps(cmd_time(), indent=1))
    elif a.command == 'register':
        cmd_register(a.out)
    else:
        cmd_run(a.out, a.workers)


if __name__ == '__main__':
    main()
