import numpy as np, screen_lib as S
from scipy.integrate import solve_ivp
def ours_normal(d, sd, seed, T=100., gain=1.15):
    rng = np.random.default_rng(seed); g0 = np.clip(rng.normal(0, sd, S.n), -.9, None)
    def f(t, y):
        N, G, F = y.reshape(3, S.n); Sg = gain*d*(1+g0)*(S.NB@F); z = Sg*G/S.K**2
        return np.r_[S.alpha/(1+z*z)-N, (Sg/(1+N*N)-G)/S.tg, (N-F)/S.tf]
    y0 = np.r_[np.full(S.n, S.Nu), np.full(S.n, S.GU), np.full(S.n, S.Nu)]
    s = solve_ivp(f, (0, T), y0, method='LSODA', t_eval=[T], rtol=1e-8, atol=1e-11)
    N, G, F = s.y[:, -1].reshape(3, S.n)
    return ((N < .2*S.XM) & (G > S.GU)).mean()
print('normal spread of the signal each cell reads (SD = CV); PrE % at full and half dose, 40 histories')
for sd in (.01, .02, .03, .04, .05, .06, .08, .10):
    a = np.mean([ours_normal(1., sd, s) for s in range(40)]); b = np.mean([ours_normal(.5, sd, s) for s in range(40)])
    print(f'  CV {100*sd:4.1f}%: full {100*a:5.1f}  half {100*b:5.1f}  kept {b/a:.2f}', flush=True)
