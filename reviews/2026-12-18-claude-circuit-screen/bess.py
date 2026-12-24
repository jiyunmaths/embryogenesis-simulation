"""Bessonnard 2014 / De Mot 2016 ICM network, reconstructed.
Structure: De Mot 2016 main text Eqs 1-5 (equations S1-S5 of Bessonnard 2014 are images in the supplement).
Parameters: Bessonnard 2014 Table S1 (supplement text). Coupling: Eq S6, 5x5 periodic grid, 4 neighbours,
Fp_i = (1+g_i)(Fs_i + sum_j Fs_ij)/5, g_i ~ U[-0.1, 0.1]. Initial: G=N=0, FR=2.8, ERK=0.25, Fs=0.07.
"""
import numpy as np
from scipy.integrate import solve_ivp

P = dict(vsg1=1.202, vsg2=1., vsn1=.856, vsn2=1., vsfr1=2.8, vsfr2=2.8, vex=0., vsf=.6, va=20., vi=3.3,
         kdg=1., kdn=1., kdfr=1., kdf=.077, Kag1=.28, Kag2=.55, Kan=.55, Kafr=.5, Kaf=5., Kig=2., Kin1=.28,
         Kin2=2., Kifr=.5, Ka=.7, Ki=.7, Kd=2., r=3, s=4, q=4, u=3, v=4, w=4, x=1, y=1, z=4)
L = 5; n = L*L
NB = np.zeros((n, n))
for i in range(L):
    for j in range(L):
        k = i*L+j; NB[k, k] = 1
        for di, dj in ((1,0),(-1,0),(0,1),(0,-1)): NB[k, ((i+di)%L)*L+(j+dj)%L] = 1
NB /= 5.

def rhs(t, y, p, gam):
    G, N, FR, E, Fs = y.reshape(5, n)
    Fp = (1+gam)*(NB@Fs)
    h = lambda a, K, m: a**m/(K**m+a**m)
    dG = (p['vsg1']*h(E,p['Kag1'],p['r']) + p['vsg2']*h(G,p['Kag2'],p['s'])) * (1-h(N,p['Kig'],p['q'])) - p['kdg']*G
    dN = (p['vsn1']*(1-h(E,p['Kin1'],p['u'])) + p['vsn2']*h(N,p['Kan'],p['v'])) * (1-h(G,p['Kin2'],p['w'])) - p['kdn']*N
    dFR = p['vsfr1']*(1-h(N,p['Kifr'],p['x'])) + p['vsfr2']*h(G,p['Kafr'],p['y']) - p['kdfr']*FR
    dE = p['va']*FR*Fp/(p['Kd']+Fp)*(1-E)/(p['Ka']+1-E) - p['vi']*E/(p['Ki']+E)
    dFs = p['vsf']*h(N,p['Kaf'],p['z']) - p['kdf']*Fs + p['vex']
    return np.r_[dG, dN, dFR, dE, dFs]

def run(p, seed, T=100., fs0=.07, gamma=.1):
    rng = np.random.default_rng(seed); gam = rng.uniform(-gamma, gamma, n)
    y0 = np.r_[np.zeros(n), np.zeros(n), np.full(n, 2.8), np.full(n, .25), np.full(n, fs0)]
    ts = np.linspace(0, T, 401)
    sol = solve_ivp(rhs, (0, T), y0, args=(p, gam), method='LSODA', t_eval=ts, rtol=1e-7, atol=1e-10)
    return sol.t, sol.y.reshape(5, n, -1)

def classify(G, N):   # Tosenberger 2017 rule
    return np.where(N >= 10*G, 1, np.where(G >= 10*N, -1, 0))
