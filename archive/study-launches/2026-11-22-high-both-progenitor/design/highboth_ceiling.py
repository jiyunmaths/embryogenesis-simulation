"""Design-stage: (1) ceiling with mutual repression removed; (2) best joint ratio min(N_C/N_N, G_C/G_G) per variant."""
import importlib.util, numpy as np
spec = importlib.util.spec_from_file_location('s', '/tmp/claude-1000/-home-sji-Documents-Programming-Python-embryogenesis-simulation/b4ec7005-2b84-40f1-89ce-766c01e83c49/scratchpad/highboth_scan.py')
import sys; argv = sys.argv; sys.argv = ['x']; S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S); sys.argv = argv
base = S.base
Fs = np.round(np.arange(0.030, 0.140, 0.0025), 5)
# reference lineage states in the published circuit at each F
ref = {}
for F in Fs:
    st, ub = S.states(base, F)
    d = {S.classify(x, ub): x for x in st}
    if 'N' in d and 'G' in d: ref[F] = (d['N'][1], d['G'][0])
p = dict(base); p['Kig'] = 1e6; p['Kin2'] = 1e6
best = (0, None)
for F in Fs:
    if F not in ref: continue
    st, ub = S.states(p, F)
    for x in st:
        rN, rG = x[1]/ref[F][0], x[0]/ref[F][1]
        if min(rN, rG) > best[0]: best = (min(rN, rG), (F, round(rN, 3), round(rG, 3), round(x[3], 3)))
print('no mutual repression, vs published lineage states at same F: best min ratio', round(best[0], 3), 'at (F, rN, rG, E)', best[1])
for arg in ['', 'Kig=1.25,Kin2=1.25', 'Kig=1.5,Kin2=1.5', 'Kig=2,Kin2=2', 'Kin2=1.5', 'Kin1=1.5,Kig=1.25,Kin2=1.25', 'Kan=0.85']:
    q = dict(base)
    for kv in filter(None, arg.split(',')):
        k, v = kv.split('='); q[k] = base[k]*float(v)
    b = (0, None)
    for F in Fs:
        st, ub = S.states(q, F); d = {}
        for x in st: d.setdefault(S.classify(x, ub), x)
        if all(k in d for k in 'NGC'):
            rN, rG = d['C'][1]/d['N'][1], d['C'][0]/d['G'][0]
            if min(rN, rG) > b[0]: b = (min(rN, rG), (F, round(rN, 3), round(rG, 3)))
    print(arg or 'published', 'best joint min ratio', round(b[0], 3), b[1])
