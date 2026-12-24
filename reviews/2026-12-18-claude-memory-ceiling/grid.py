"""Check B: 5x5 periodic grid of the frozen circuit with the 3D commitment-memory law and variants (vectorised over seeds)."""
import json, sys, numpy as np
from scipy.optimize import brentq
alpha, K, tg, tf = 10., .9, .1, .1
XM = alpha/(1+(2*K)**-4)
Nu = brentq(lambda x: alpha/(1+(x*x/(K**2*(1+x*x)))**2)-x, 1e-12, alpha); GU = Nu/(1+Nu*Nu)
L = 5; n = L*L
NB = np.zeros((n, n))
for i in range(L):
    for j in range(L):
        k = i*L+j; NB[k, k] = 1
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)): NB[k, ((i+di) % L)*L+(j+dj) % L] = 1
NB /= 5.
GAIN, STRENGTH, CT, CS = 1.15, 3., .5, 1.5
LAWS = {'no memory': dict(strength=0.), 'frozen': {}, 'ceiling .9': dict(ceiling=.9), 'ceiling .8': dict(ceiling=.8),
        'fade 20': dict(fade=20.), 'fade 10': dict(fade=10.), 'fade 6': dict(fade=6.)}

def run(d, gd, law, spread, seeds=20, T=27., dt=.004, sd=.01, tc=3.9):
    strength = law.get('strength', STRENGTH); ceil = law.get('ceiling', 1.); fade = law.get('fade', 0.)
    rng = np.random.default_rng(1000)                       # same draws for every law and arm
    g = rng.normal(0, sd, (seeds, n)); tau = CT*np.exp(CS*rng.normal(size=(seeds, n)))
    N = np.full((seeds, n), Nu); G = np.full((seeds, n), GU); F = N.copy(); M = np.zeros((seeds, n))
    a = np.exp(-dt/tc); b = sd*np.sqrt(1-a*a)
    res = {}
    steps = int(round(T/dt))
    for k in range(steps):
        Sg = GAIN*d*np.clip(1+g, .05, None)*(F@NB.T) + strength*M
        z = Sg*G/K**2
        Nn = N+dt*(alpha/(1+z*z)-N); Gn = G+dt*(gd*Sg/(1+N*N)-G)/tg; Fn = F+dt*(N-F)/tf
        G4 = G**4
        M = M+dt*((ceil*G4/(1+G4)-M)/tau-(M/fade if fade else 0.))
        N, G, F = Nn, Gn, Fn
        if spread == 'ou': g = a*g+b*rng.normal(size=g.shape)
        t = (k+1)*dt
        for rt in (27.,):
            if abs(t-rt) < dt/2: res[rt] = classify(N, G)
    res[T] = classify(N, G)
    return res

def classify(N, G):
    pre = (N < .2*XM) & (G > GU); epi = (N > .8*XM) & (G < GU)
    return dict(pre=float(pre.mean()), epi=float(epi.mean()), und=float(1-pre.mean()-epi.mean()), pre_seed_sd=float(pre.mean(1).std()))

if __name__ == '__main__':
    out = {}
    for spread, sd, tc in (('fixed', .01, 3.9), ('ou', .17, 3.9)):
        for lname, law in LAWS.items():
            for arm, (d, gd) in dict(wt=(1., 1.), fgf4_half=(.5, 1.), gata6_half=(1., .5)).items():
                for T in (27., 60.):
                    out[f'{spread}|{lname}|{arm}|{T}'] = run(d, gd, law, spread, T=T, sd=sd, tc=tc)[T]
        print(spread, 'done', flush=True)
    # grid dose scan (fixed 3D-like spread): PrE share against fgf4 dose
    for lname, law in LAWS.items():
        for d in (.5, .55, .58, .6, .62, .65, .7, .8, 1.):
            out[f'scan|{lname}|{d}'] = run(d, 1., law, 'fixed', T=60., sd=.01)[60.]
    json.dump(out, open('grid.json', 'w'))
