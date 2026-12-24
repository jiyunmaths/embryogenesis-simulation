"""Equilibrium and full-dynamics stability for the fixed De Mot circuit.

R/E elimination is exact only at equilibrium. All reported stability uses the
unreduced dynamics, including within-group modes of a shared ligand pool.
"""
from itertools import product

import numpy as np
from scipy.optimize import least_squares, root

from embryo.tristable import TristableCircuit, _hill, _hill_derivative


class StateMap:
    def __init__(self, cfg, variant='reference'):
        self.cfg = cfg
        self.cell = TristableCircuit(cfg['parameters'], .06)
        self.B = self.cell.upper_bounds
        self.l = dict(cfg['ligand_parameters'])
        v = cfg.get('mixtures', {}).get('variants', {}).get(variant, dict(source=1., loss=1.))
        self.l['vsf'] *= v['source']
        self.l['basal'] *= v['source']
        self.l['kdf'] *= v['loss']
        self.Fmax = float(self.source(self.B[1]) / self.l['kdf'])

    def source(self, N):
        l = self.l
        return l['basal'] + l['vsf'] * _hill(N, l['Kaf'], l['z'])

    def source_derivative(self, N):
        l = self.l
        return l['vsf'] * _hill_derivative(N, l['Kaf'], l['z'])

    def recover(self, gn, S):
        """Recover the unique physical stationary R/E given physical G,N,S."""
        G, N = np.asarray(gn)
        p = self.cell.parameters
        R = (p['vsfr2']*_hill(G, p['Kafr'], 1) +
             p['vsfr1']*(1-_hill(N, p['Kifr'], 1))) / p['kdfr']
        a = p['va']*R*S/(S+p['Kd'])
        A, b, c = p['vin']-a, a*(1-p['Ki'])-p['vin']*(p['Ka']+1), a*p['Ki']
        E = 2*c/(-b+np.sqrt(b*b-4*A*c))
        return np.array([G, N, R, E])

    def reduced(self, gn, S):
        x = self.recover(gn, S)
        J = self.cell.jacobian(x, S)
        dR = J[2, :2]/self.cell.parameters['kdfr']
        dE_R = -J[3, 2]/J[3, 3]
        dE_S = -self.cell.signal_derivative(x, S)[3]/J[3, 3]
        return (self.cell.rhs(x, S)[:2],
                J[:2, :2]+np.outer(J[:2, 3], dE_R*dR), J[:2, 3]*dE_S)

    def group_scales(self, k):
        return np.r_[np.tile(self.B[:2], k), self.Fmax]

    def group_reduced(self, z, counts):
        k = len(counts)
        b = self.group_scales(k)
        physical = z*b
        S, gn = physical[-1], physical[:-1].reshape(k, 2)
        w = np.array(counts)/sum(counts)
        f, J = np.zeros(2*k+1), np.zeros((2*k+1, 2*k+1))
        for i in range(k):
            f[2*i:2*i+2], J[2*i:2*i+2, 2*i:2*i+2], J[2*i:2*i+2, -1] = self.reduced(gn[i], S)
            J[-1, 2*i+1] = w[i]*self.source_derivative(gn[i, 1])
        f[-1] = w @ self.source(gn[:, 1])-self.l['kdf']*S
        J[-1, -1] = -self.l['kdf']
        return f/b, J*b[None, :]/b[:, None]

    def group_state(self, z, counts):
        y = z*self.group_scales(len(counts))
        return np.stack([self.recover(gn, y[-1]) for gn in y[:-1].reshape(-1, 2)]), float(y[-1])

    def collective(self, x, F, counts):
        k = len(counts)
        J = np.zeros((4*k+1, 4*k+1))
        f = np.zeros(4*k+1)
        for i, c in enumerate(counts):
            f[4*i:4*i+4] = self.cell.rhs(x[i], F)
            J[4*i:4*i+4, 4*i:4*i+4] = self.cell.jacobian(x[i], F)
            J[4*i:4*i+4, -1] = self.cell.signal_derivative(x[i], F)
            J[-1, 4*i+1] = c/sum(counts)*self.source_derivative(x[i, 1])
        f[-1] = np.array(counts) @ self.source(x[:, 1])/sum(counts)-self.l['kdf']*F
        J[-1, -1] = -self.l['kdf']
        return f, J

    def group_eigenvalues(self, x, F, counts):
        collective = np.linalg.eigvals(self.collective(x, F, counts)[1])
        modes = [collective]
        for cell, count in zip(x, counts):
            modes.append(np.tile(np.linalg.eigvals(self.cell.jacobian(cell, F)), count-1))
        return np.concatenate(modes)

    def network(self, y, K):
        n = len(K)
        x, F = y[:4*n].reshape(n, 4), y[4*n:]
        f, J = np.zeros(5*n), np.zeros((5*n, 5*n))
        for i in range(n):
            f[4*i:4*i+4] = self.cell.rhs(x[i], F[i])
            J[4*i:4*i+4, 4*i:4*i+4] = self.cell.jacobian(x[i], F[i])
            J[4*i:4*i+4, 4*n+i] = self.cell.signal_derivative(x[i], F[i])
            J[4*n+i, 4*i+1] = self.source_derivative(x[i, 1])
        f[4*n:] = self.source(x[:, 1])-self.l['kdf']*F-K@F
        J[4*n:, 4*n:] = -self.l['kdf']*np.eye(n)-K
        return f, J

    def network_scales(self, n):
        return np.r_[np.tile(self.B, n), np.full(n, self.Fmax)]


def stability(eigs, margin):
    m = float(np.max(np.real(eigs)))
    return dict(max_real=m, stability='stable' if m < -margin else 'unstable' if m > margin else 'marginal')


def band(x, B):
    g, n = np.array(x)[..., :2].T / np.array(B[:2])[:, None] if np.array(x).ndim == 2 else np.array(x)[:2]/B[:2]
    return np.where((n >= .8) & (g <= .1), 0,
                    np.where((g >= .8) & (n <= .1), 1, np.where((g >= .25) & (n >= .25), 2, 3)))


def partitions(n, kmax=3, maximum=None):
    if n == 0:
        yield ()
    elif kmax:
        for first in range(min(n, maximum or n), 0, -1):
            for rest in partitions(n-first, kmax-1, first):
                yield (first,)+rest


def physical_violation(z):
    return float(max(0., -np.min(z), np.max(z)-1.))


def solve_bounded(fun, jac, seed, cfg, max_nfev):
    """Bounded solve followed by unconstrained polishing; raw roots are audited."""
    opt = least_squares(fun, np.clip(seed, 1e-12, 1-1e-12), jac=jac,
                        bounds=(0., 1.), max_nfev=max_nfev, **cfg['solver'])
    # Bounds may approach a physical face slowly; Newton removes that bias.
    pol = None
    try:
        with np.errstate(invalid='raise', divide='raise', over='raise'):
            pol = root(fun, opt.x, jac=jac, method='hybr', options=dict(xtol=cfg['solver']['xtol'], maxfev=max_nfev))
            z = pol.x if np.isfinite(pol.x).all() and np.max(abs(fun(pol.x))) < np.max(abs(fun(opt.x))) else opt.x
    except (ValueError, FloatingPointError):
        z = opt.x
    residual = float(np.max(abs(fun(z))))
    valid = residual <= cfg['limits']['root_residual'] and physical_violation(z) <= cfg['limits']['physical_violation']
    return z, valid, residual, int(opt.nfev+(0 if pol is None else pol.nfev))


def append_distinct(roots, z, tol):
    if any(np.max(abs(np.array(r)-z)) < tol for r in roots):
        return False
    roots.append(np.array(z).tolist())
    return True


def single_search(cfg, S):
    m = StateMap(cfg)
    fun = lambda z: m.reduced(z*m.B[:2], S)[0]/m.B[:2]
    jac = lambda z: m.reduced(z*m.B[:2], S)[1]*m.B[None, :2]/m.B[:2, None]
    stages = {}
    for label, size in [('primary', cfg['single_cell']['primary_grid']), ('refinement', cfg['single_cell']['refinement_grid'])]:
        found, missed, evaluations = [], 0, 0
        for seed in product(np.linspace(0, 1, size), repeat=2):
            z, ok, _, ne = solve_bounded(fun, jac, seed, cfg, cfg['single_cell']['least_squares_max_nfev'])
            evaluations += ne
            if ok:
                append_distinct(found, z, cfg['limits']['dedup_distance'])
            else:
                missed += 1
        stages[label] = dict(roots=found, unresolved_seeds=missed, evaluations=evaluations)
    merged = []
    for stage in stages.values():
        for z in stage['roots']:
            append_distinct(merged, z, cfg['limits']['dedup_distance'])
    rows = []
    for z in merged:
        x = m.recover(np.array(z)*m.B[:2], S)
        eig = np.linalg.eigvals(m.cell.jacobian(x, S))
        rows.append(dict(state=x.tolist(), eigenvalues=np.c_[eig.real, eig.imag].tolist(),
                         band=int(band(x, m.B)), residual=float(np.max(abs(m.cell.rhs(x, S)/m.B))),
                         **stability(eig, cfg['limits']['stability_margin'])))
    return dict(signal=S, roots=rows, stages=stages)


def mixture_search(cfg, variant, counts, templates):
    m = StateMap(cfg, variant)
    choices = [[r['state'][:2] for r in templates if c == 1 or r['stability'] == 'stable'] for c in counts]
    fun = lambda z: m.group_reduced(z, counts)[0]
    jac = lambda z: m.group_reduced(z, counts)[1]
    merged, stages = [], {}
    for label, signals in [('primary', cfg['mixtures']['primary_signals']), ('refinement', cfg['mixtures']['refinement_signals'])]:
        found, missed, ne = [], 0, 0
        for states in product(*choices):
            for S in signals:
                seed = np.r_[np.array(states).ravel(), S]/m.group_scales(len(counts))
                z, ok, _, calls = solve_bounded(fun, jac, seed, cfg, cfg['mixtures']['least_squares_max_nfev'])
                ne += calls
                if ok:
                    append_distinct(found, z, cfg['limits']['dedup_distance'])
                    append_distinct(merged, z, cfg['limits']['dedup_distance'])
                else:
                    missed += 1
        stages[label] = dict(roots=found, unresolved_seeds=missed, evaluations=ne)
    rows = []
    for z in merged:
        x, F = m.group_state(np.array(z), counts)
        eig = m.group_eigenvalues(x, F, counts)
        normalized = x[:, :2]/m.B[:2]
        separation = max([float(np.max(abs(a-b))) for a in normalized for b in normalized], default=0.)
        rows.append(dict(state=x.tolist(), ligand=F, bands=band(x, m.B).tolist(),
                         residual=float(np.max(abs(fun(np.array(z))))),
                         max_gene_separation=separation, distinct=separation >= cfg['limits']['distinct_gene_profile'],
                         eigenvalues=np.c_[eig.real, eig.imag].tolist(),
                         **stability(eig, cfg['limits']['stability_margin'])))
    return dict(variant=variant, counts=list(counts), roots=rows, stages=stages)


def find_folds(cfg, singles):
    m = StateMap(cfg)
    candidates = []
    for s in singles:
        for r in s['roots']:
            distance = min(abs(complex(*e)) for e in r['eigenvalues'])
            if distance <= cfg['single_cell']['fold_seed_max_abs_eigenvalue']:
                candidates.append((distance, s['signal'], r['state']))
    candidates.sort(key=lambda a: a[0])
    seeds = candidates[:cfg['single_cell']['fold_seed_count']]
    Smax = cfg['single_cell']['fold_search_signal_interval'][1]
    def fun(z):
        f, J, _ = m.reduced(z[:2]*m.B[:2], z[2]*Smax)
        return np.r_[f/m.B[:2], np.linalg.det(J)]
    found, attempts = [], []
    for distance, S, x in seeds:
        start = np.r_[np.array(x[:2])/m.B[:2], S/Smax]
        for method in ('hybr', 'least_squares'):
            try:
                if method == 'hybr':
                    sol = root(fun, start, options=dict(xtol=cfg['solver']['xtol'], maxfev=400))
                else:
                    sol = least_squares(fun, start, bounds=(0., 1.), max_nfev=400, **cfg['solver'])
                z = sol.x
                error = float(np.max(abs(fun(z))))
                valid = error <= cfg['limits']['fold_residual'] and physical_violation(z) <= cfg['limits']['physical_violation']
            except (ValueError, FloatingPointError):
                z, valid, error = start, False, None
            attempts.append(dict(method=method, seed_signal=S, valid=bool(valid), residual=error))
            if valid:
                append_distinct(found, z, cfg['limits']['dedup_distance'])
    rows = []
    for z in found:
        S = z[2]*Smax
        x = m.recover(np.array(z[:2])*m.B[:2], S)
        J = m.cell.jacobian(x, S)*m.B[None, :]/m.B[:, None]
        U, sigma, Vh = np.linalg.svd(J)
        v, w = Vh[-1], U[:, -1]
        w /= w@v
        h = 1e-4
        f = lambda u: m.cell.rhs(u*m.B, S)/m.B
        u = x/m.B
        curvature = float(w @ ((f(u+h*v)-2*f(u)+f(u-h*v))/h**2))
        transversality = float(w @ (m.cell.signal_derivative(x, S)/m.B))
        eig = np.linalg.eigvals(J)
        nearzero = float(min(abs(eig)))
        ordinary = (nearzero <= cfg['limits']['fold_eigenvalue'] and
                    abs(curvature) > cfg['limits']['fold_nondegeneracy'] and
                    abs(transversality) > cfg['limits']['fold_nondegeneracy'] and
                    np.sort(abs(eig))[1] > cfg['limits']['stability_margin'])
        rows.append(dict(signal=float(S), state=x.tolist(), band=int(band(x, m.B)),
                         residual=float(np.max(abs(fun(np.array(z))))), zero_eigenvalue=nearzero,
                         transversality=transversality, curvature=curvature,
                         ordinary_fold=bool(ordinary), eigenvalues=np.c_[eig.real, eig.imag].tolist()))
    return dict(roots=rows, attempts=attempts, selected_seeds=len(seeds))


def endpoint_search(cfg, step, branch, li, bi, pi):
    """Polish one full native/restored population using two root solvers."""
    from pathlib import Path
    parent = Path(cfg['parent']['root'])
    with np.load(parent/(step+'.npz')) as d:
        alive = d['alive'][branch, li, bi, pi]
        indices = np.flatnonzero(alive)
        x = d['state'][-1, branch, li, bi, pi, indices]
        F = d['ligand'][-1, branch, li, bi, pi, indices]
        left = d['left'][branch, li, bi, pi, indices]
        right = d['right'][branch, li, bi, pi, indices]
    mapping = {int(old): new for new, old in enumerate(indices)}
    if any(int(j) not in mapping for j in np.r_[left, right]):
        raise ValueError('Contact map references an inactive cell')
    n = len(indices)
    A = np.zeros((n, n))
    for i, pair in enumerate(zip(left, right)):
        for j in pair:
            A[i, mapping[int(j)]] += cfg['edge_conductance']
    if np.max(abs(A-A.T)) > 1e-12:
        raise ValueError('Parent graph is not conservative/symmetric')
    K = np.diag(A.sum(1))-A
    m = StateMap(cfg)
    B = m.network_scales(n)
    initial = np.r_[x.ravel(), F]/B
    fun = lambda z: m.network(z*B, K)[0]/B
    jac = lambda z: m.network(z*B, K)[1]*B[None, :]/B[:, None]
    primary = root(fun, initial, jac=jac, options=dict(xtol=cfg['solver']['xtol'], maxfev=cfg['actual_endpoints']['max_nfev']))
    reference = least_squares(fun, initial, jac=jac, bounds=(0., 1.), max_nfev=cfg['actual_endpoints']['max_nfev'], **cfg['solver'])
    rows = {}
    for key, sol in [('primary', primary), ('reference', reference)]:
        z = sol.x
        eig = np.linalg.eigvals(jac(z))
        residual = float(np.max(abs(fun(z))))
        movement = float(np.max(abs(z-initial)))
        rows[key] = dict(state=(z[:4*n]*B[:4*n]).reshape(n, 4).tolist(),
                         ligand=(z[4*n:]*B[4*n:]).tolist(), residual=residual,
                         physical_violation=physical_violation(z), movement=movement,
                         nearby=movement <= cfg['actual_endpoints']['endpoint_locality_limit'],
                         valid=residual <= cfg['limits']['root_residual'] and physical_violation(z) <= cfg['limits']['physical_violation'],
                         eigenvalues=np.c_[eig.real, eig.imag].tolist(), **stability(eig, cfg['limits']['stability_margin']))
    return dict(step=step, branch=branch, scale_index=li, topology_index=bi, preparation_index=pi,
                active_indices=indices.tolist(), initial_state=x.tolist(), initial_ligand=F.tolist(),
                K=K.tolist(), solvers=rows, reference_difference=float(np.max(abs(primary.x-reference.x))))


def uniform_modes(cfg, mixture):
    m = StateMap(cfg)
    rows = []
    for row in mixture['roots']:
        x, F = np.array(row['state'])[0], row['ligand']
        J, b = m.cell.jacobian(x, F), m.cell.signal_derivative(x, F)
        c = np.zeros(4)
        c[1] = m.source_derivative(x[1])
        modes = {}
        for name, offsets in [('ring', [1]), ('degree_six', [1, 2, 3])]:
            n = cfg['cells']
            A = np.zeros((n, n))
            for i in range(n):
                for o in offsets:
                    A[i, (i+o) % n] = A[i, (i-o) % n] = cfg['edge_conductance']/len(offsets)
            lambdas = np.linalg.eigvalsh(np.diag(A.sum(1))-A)
            eigs = [np.linalg.eigvals(np.block([[J, b[:, None]], [c[None, :], np.array([[-m.l['kdf']-v]])]])) for v in lambdas]
            modes[name] = dict(laplacian=lambdas.tolist(), mode_max_real=[float(e.real.max()) for e in eigs],
                               **stability(np.concatenate(eigs), cfg['limits']['stability_margin']))
        rows.append(dict(state=x.tolist(), ligand=F, band=int(band(x, m.B)), shared_stability=row['stability'],
                         shared_max_real=row['max_real'], local=modes))
    return rows
