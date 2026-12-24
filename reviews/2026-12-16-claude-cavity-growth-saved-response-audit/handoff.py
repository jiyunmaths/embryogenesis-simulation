"""Independent replay of the marker equations on the saved signal (own loop, own solver settings).
Imports model constants only. Usage: replay.py SEED out.json"""
import gzip, json, sys
import numpy as np
from scipy.integrate import solve_ivp
from benchmarks import cavity_growth_rescue as growth
from embryo import lens_hydraulics as lh, live_cavity as lc, reference_model as rm
B = '/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/'
seed = int(sys.argv[1]); DT = .0625; T0 = 9.125
P = rm.params(seed, dt=DT, **growth.MODEL)
A_, K_, TG = lc.CFG['alpha'], lc.CFG['K'], lc.CFG['tau_g'] * P.gene_time_scale
XM = A_ / (1 + (2 * K_) ** -4)
# own threshold for GATA6: uniform fixed point g* solves the symmetric state; take it from archived labels instead (checked below)
def load(arm): return json.load(open(f'{B}cavity-growth-rescue-v1/{seed}-{DT:g}-{arm}.json'))
C, S = load('control'), load('slow')
dense = json.load(gzip.open(B + 'cavity-growth-dense-replay-v1/signal.json.gz', 'rt')) if seed == 1313 else {}
def rate(a):
    tau = P.commit_time * np.exp(P.commit_spread * lh.seed_deviate(f'commit|{seed}', (a, '')))
    return 1 - np.exp(-DT / tau)
# recover g threshold from archive: largest g among label 1 / smallest among label -1 bracket it
gl, gh = 0., 1e9
for s in C['snapshots']:
    st = np.array(s['state']); L = np.array(list(s['labels'].values()))
    n, g = st[:, 0], st[:, 1]
    if (L == 1).any(): gl = max(gl, g[L == 1].max())
    if (L == -1).any(): gh = min(gh, g[L == -1].min())
GS = .5 * (gl + gh)
def classify(n, g): return np.where((n > .8 * XM) & (g < GS), 1, np.where((n < .2 * XM) & (g > GS), -1, 0))

ARMS = {'sham': (0, 0, 0.)}
ARMS['handoff'] = (0, 0, 0.)
SEG = {}
names = list(ARMS) + list(SEG); NA = len(names)

snaps, raws, sraws = C['snapshots'], C['raw'], S['raw']
i0 = next(i for i, s in enumerate(snaps) if abs(s['t'] - T0) < 1e-12)
# memory at T0 from archive: read - raw = strength * inherited memory at the start of... recompute forward from zygote
mem = np.zeros(1); prev_idx = {}; prev_raw = np.zeros(1); prev_sraw = np.zeros(1)
state = None
out_labels = None
for i, (s, r, e, sr) in enumerate(zip(snaps, raws, C['reading'], sraws)):
    addr = r['addresses']; t1 = s['t']; t0 = t1 - DT
    par = np.array([prev_idx.get(a, prev_idx.get(a[:-1], 0)) for a in addr])
    divided = np.array([a not in prev_idx for a in addr]) if prev_idx else np.zeros(len(addr), bool)
    end_raw = np.array(r['raw']); start_raw = prev_raw[par]
    d_end = np.array(sr['raw']) - end_raw; d_start = prev_sraw[par] - start_raw
    rt = np.array([rate(a) for a in addr])
    if i <= i0:   # archive memory bookkeeping up to the start
        inh = mem[par] * np.where(divided, 1 - P.commit_dilution, 1.)
        assert np.abs(np.array(e['read']) - end_raw - P.commit_strength * inh).max() < 1e-10
        g = np.array(s['state'])[:, 1]; mem = inh + rt * (g**4 / (P.commit_threshold**4 + g**4) - inh)
        if i == i0:
            st = np.array(s['state']); state = np.repeat(st[None, :, :2], NA, 0); memA = np.repeat(mem[None], NA, 0)
    else:
        state = state[:, par]; memA = memA[:, par] * np.where(divided, 1 - P.commit_dilution, 1.)
        if abs(t0 - 10.75) < 1e-12:
            assert not divided.any()
            ss = next(x for x in S['snapshots'] if abs(x['t'] - 10.75) < 1e-12); assert list(ss['labels']) == addr
            state[1] = np.array(ss['state'])[:, :2]
            memA[1] = (np.array(S['reading'][i]['read']) - np.array(S['raw'][i]['raw'])) / P.commit_strength
            print('handoff: marker gap', np.abs(state[1] - state[0]).max(), 'memory gap', np.abs(memA[1] - memA[0]).max())
        add = np.array([d if a <= t0 < b else 0. for a, b, d in ARMS.values()] + [0.] * len(SEG))
        sw = np.array([0.] * len(ARMS) + [float(a <= t0 < b) for a, b in SEG.values()])
        off = P.commit_strength * memA + add[:, None]
        key = f'{t0:.9f}'
        if key in dense:
            dt_, ds_ = np.array(dense[key]['time']), np.array(dense[key]['signal']); assert dense[key]['addresses'] == addr
            def sig(t, dt_=dt_, ds_=ds_):
                j = min(max(np.searchsorted(dt_, t) - 1, 0), len(dt_) - 2); w = (t - dt_[j]) / (dt_[j + 1] - dt_[j])
                return ds_[j] + w * (ds_[j + 1] - ds_[j])
        else:
            sig = lambda t: start_raw + (t - t0) / DT * (end_raw - start_raw)
        def rhs(t, y):
            y = y.reshape(NA, -1, 2); n, g = y[..., 0], y[..., 1]
            L = sig(t)[None] + off + sw[:, None] * (d_start + (t - t0) / DT * (d_end - d_start))[None]
            z = L * g / K_**2
            return np.stack([A_ / (1 + z * z) - n, (L / (1 + n * n) - g) / TG], -1).ravel()
        sol = solve_ivp(rhs, (t0, t1), state.ravel(), method='LSODA', rtol=1e-10, atol=1e-12, max_step=DT / 64 if key in dense else DT / 4)
        assert sol.success
        state = sol.y[:, -1].reshape(NA, -1, 2)
        g = state[..., 1]; memA = memA + rt * (g**4 / (P.commit_threshold**4 + g**4) - memA)
    prev_idx = {a: j for j, a in enumerate(addr)}; prev_raw = end_raw; prev_sraw = np.array(sr['raw'])
arch = np.array(list(snaps[-1]['labels'].values())); slow_end = np.array([S['snapshots'][-1]['labels'][a] for a in addr])
lab = classify(state[..., 0], state[..., 1])
res = {'seed': seed, 'gstar': GS, 'sham_endpoint_differences': int((lab[0] != arch).sum()),
       'sham_marker_err': float(np.abs(state[0] - np.array(snaps[-1]['state'])[:, :2]).max()), 'arms': {}}
for k, nm in enumerate(names):
    res['arms'][nm] = dict(counts_N_G_U=[int((lab[k] == v).sum()) for v in (1, -1, 0)], N_to_G=int(((arch == 1) & (lab[k] == -1)).sum()),
                           G_to_N=int(((arch == -1) & (lab[k] == 1)).sum()), native_targets_hit=int(((arch != slow_end) & (lab[k] == slow_end)).sum()),
                           switched=sorted(a for a, x, y in zip(addr, arch, lab[k]) if x != y) if nm == 'handoff' else None)
    print(nm, res['arms'][nm]['counts_N_G_U'], 'N->G', res['arms'][nm]['N_to_G'], 'G->N', res['arms'][nm]['G_to_N'], 'native hit', res['arms'][nm]['native_targets_hit'])
print('sham endpoint differences', res['sham_endpoint_differences'], 'marker err', res['sham_marker_err'], 'gstar', GS)
json.dump(res, open(sys.argv[2], 'w'), indent=1)
