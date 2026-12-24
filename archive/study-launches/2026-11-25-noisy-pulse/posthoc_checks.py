"""Post hoc for noisy-pulse-v1 (written after scoring). Why does the pulsed tissue re-form where a fresh one does not? Growth of cell-to-cell differences along the noise-free path, and the linear-noise size of differences."""
import numpy as np
from scipy.integrate import solve_ivp
from pathlib import Path
from benchmarks.stage_response import noisy_pulse as N
P = N.P; B = P.BOUNDS; OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noisy-pulse-v1')


def cell_rates(c, pool):
    y = np.r_[np.tile(c, 16), pool]; d, dp = P.unpack(N.flat_rhs(y[None])); return d[0, 0], dp[0]


def cell_jac(c, pool):
    h = 1e-6; f0 = cell_rates(c, pool)[0]; return np.array([(cell_rates(c+h*np.eye(4)[j], pool)[0]-f0)/h for j in range(4)]).T


def diffusion(c, pool):
    g, n, r, e = c; t = P.nf.cell_terms(P.P, *[np.array([x]) for x in c], np.array([pool])); pg, dg, pn, dn, pr, dr = [float(q[0]) for q in t[:6]]; return np.diag([pg+dg, pn+dn, pr+dr, 0.])
ids, st, o = N.cohort(); k = 0; x, pool, cue, h = N.start_for('high48', k, st, o)


def path(name):
    """Homogeneous noise-free path after withdrawal: mean cell and pool each 0.25 unit to 120 units, from the saved withdrawal state (fresh: start)."""
    if name == 'fresh': c, p = P.X0.copy(), P.F0
    else:
        w = np.load(N.R.OUT/f'fine_DOP853_native_{name}.npz')['withdrawal'][0]; c, p = w[:-1].reshape(16, 4).mean(0), w[-1]
    f = lambda t, y: np.r_[cell_rates(y[:4], y[4])[0], cell_rates(y[:4], y[4])[1]]; T = np.arange(0, 120.01, .25); return T, solve_ivp(f, (0, 120), np.r_[c, p], t_eval=T, method='LSODA', rtol=1e-9, atol=1e-11, max_step=.5).y.T


for name in ('high48', 'low24', 'fresh'):
    T, Y = path(name); Phi, S, sv, eig, dev = np.eye(4), np.zeros((4, 4)), [], [], []; D = np.diag(1/B)
    for i in range(len(T)-1):
        dt = T[i+1]-T[i]; J = cell_jac(Y[i, :4], Y[i, 4]); Q = diffusion(Y[i, :4], Y[i, 4]); m = 25
        for _ in range(m): Phi = Phi+dt/m*J@Phi; S = S+dt/m*(J@S+S@J.T+Q)
        eig.append(np.linalg.eigvals(J).real.max()); sv.append(np.linalg.svd(D@Phi@np.diag(B))[1][0]); dev.append(np.sqrt(np.diag(S))/B)
    eig, sv, dev = map(np.array, (eig, sv, dev)); print(f'== {name}: time instantaneous growth > 0 (units)', round(float((eig > 0).sum()*.25), 2), 'integrated positive growth', round(float(np.clip(eig, 0, None).sum()*.25), 2), 'peak amplification of a normalised difference', round(float(sv.max()), 1), 'at t', T[int(sv.argmax())])
    for om in (100, 400): print('   Omega', om, 'linear-noise SD of a cell against its neighbours, G and N of the bound: max over path', np.round(dev[:, :2].max(0)/np.sqrt(om), 3), 'at t=20,40,60,90', [np.round(dev[int(t*4)-1, :2]/np.sqrt(om), 3).tolist() for t in (20, 40, 60, 90)])
    print('   path G,N of bound and pool at t=0,10,20,30,40,60,90', [np.round(np.r_[Y[int(t*4), :2]/B[:2], Y[int(t*4), 4]], 3).tolist() for t in (0, 10, 20, 30, 40, 60, 90)])
