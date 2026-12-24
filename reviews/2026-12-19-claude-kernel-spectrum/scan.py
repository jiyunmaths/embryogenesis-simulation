"""Is the positive kernel a parameter choice or a structural property?

Scans the exchange strength over eight decades on the captured 32-cell geometry and reports
the kernel's extreme eigenvalues, the implied cliff, and whether any eigenvalue ever turns
negative.  Also asks the converse question: how far would exchange have to fall for the
model to leave the well-mixed limit, and what happens to symmetry breaking if it does.
"""
from pathlib import Path
import numpy as np
from spectrum import cliff, growth, GAIN_FROZEN

HERE = Path(__file__).resolve().parent
d = np.load(HERE / 'net-032.npz')
cap, lap, R = d['capacities'], d['laplacian'], d['receptor']
loss = d['bulk_decay']*cap + R.T @ d['uptake']
L2 = float(d['length_squared'])
sec = d['secretion']

print(f'32-cell geometry, length_squared = {L2:.6g}, loss {loss.min():.4g}-{loss.max():.4g}, '
      f'Laplacian eigenvalues {np.linalg.eigvalsh(lap)[1]:.4g} (second) to {np.linalg.eigvalsh(lap)[-1]:.4g} (largest)')
print('\n  exchange x      mu_2        mu_min      any<0   cliff(mu_min)   symmetry breaking at gain 1.15?')
for k in range(-4, 5):
    A = np.diag(loss) + (10.**k)*L2*lap
    Kmat = (R @ np.linalg.solve(A, R.T)) * sec[None, :]
    ev = np.sort(np.linalg.eigvals(Kmat).real)[::-1]
    mu = ev/ev[0]
    c = cliff(float(mu[-1]))
    breaks = (c is not None) and (GAIN_FROZEN > c)
    print('  1e%-+3d          %+.5f    %+.5f    %-7s %-15s %s'
          % (k, mu[1], mu[-1], bool((mu < -1e-9).any()),
             f'{c:.4f}' if c else 'none below 1.5', 'yes' if breaks else 'NO'))

print('\nhow far would exchange have to fall to leave the well-mixed limit?')
print('  (mu_min falls as exchange rises; the model runs at exchange x 1)')
for target in (.1, .25, .5, .9):
    lo, hi = 1e-8, 1e4
    for _ in range(200):
        mid = np.sqrt(lo*hi)
        A = np.diag(loss) + mid*L2*lap
        Kmat = (R @ np.linalg.solve(A, R.T)) * sec[None, :]
        ev = np.sort(np.linalg.eigvals(Kmat).real)[::-1]
        if ev[-1]/ev[0] > target:      # mu_min falls as exchange rises, so overshooting means raise it
            lo = mid
        else:
            hi = mid
    c = cliff(target)
    print('  mu_min = %.2f needs exchange x %.3g   -> cliff %s, symmetry breaking at gain 1.15: %s'
          % (target, np.sqrt(lo*hi), f'{c:.4f}' if c else 'none below 1.5',
             'yes' if (c is not None and GAIN_FROZEN > c) else 'NO'))
