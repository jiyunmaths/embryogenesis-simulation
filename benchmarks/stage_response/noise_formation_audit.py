"""Independent saved-array reader for noise-formation-v1. Imports no assay code and solves nothing."""
import hashlib, json, sys
from pathlib import Path
import numpy as np

root = Path(sys.argv[1])
cfg = json.loads((root/'registration.json').read_text())
res = json.loads((root/'result.json').read_text())
z = np.load(root/'arrays.npz')
p = cfg['parameters']
BG, BN = (p['vsg1']+p['vsg2'])/p['kdg'], (p['vsn1']+p['vsn2'])/p['kdn']
n = cfg['cells']
checks = []
def check(name, ok): checks.append(dict(name=name, passed=bool(ok)))
check('arrays hash', hashlib.sha256((root/'arrays.npz').read_bytes()).hexdigest() == res['arrays_sha256'])
check('protocol hash', hashlib.sha256((root/'registration.json').read_bytes()).hexdigest() == res['protocol_sha256'])
check('source hash', hashlib.sha256((root/'source/noise_formation.py').read_bytes()).hexdigest() == res['source_sha256'])
w = z['window_GN']; g, m = w[..., 0]/BG, w[..., 1]/BN
Nd = (m >= .8) & (g <= .1); Gd = (g >= .8) & (m <= .1); Co = (g >= .25) & (m >= .25) & ~Nd & ~Gd
contexts = ['well_mixed', 'local', 'clamped']
rows = {(r['omega'], r['context']): r for r in res['conditions']}
table = []
for li, omega in enumerate(cfg['omega_levels']):
    for ci, context in enumerate(contexts):
        r = rows[(omega, context)]
        for ti, t in enumerate(cfg['readout_times']):
            mine = [Nd[0, ti, li, ci].mean(), Gd[0, ti, li, ci].mean(), Co[0, ti, li, ci].mean()]
            check(f'fractions {omega} {context} {t}', np.allclose(mine, r['mean_band_fractions'][str(t)][:3], atol=1e-12))
        cnt = Nd[0, -1, li, ci].sum(-1)
        check(f'N count mean {omega} {context}', abs(cnt.mean()-r['N_count_mean']) < 1e-12)
        if context != 'clamped':
            d = cnt-Nd[0, -1, li, 2].sum(-1)
            check(f'paired difference {omega} {context}', abs(d.mean()-r['paired_N_count_minus_clamped']['mean']) < 1e-12)
        table.append(dict(omega=omega, context=context, N=float(Nd[0, -1, li, ci].mean()), G=float(Gd[0, -1, li, ci].mean()),
                          coactive=float(Co[0, -1, li, ci].mean()), coarse_N=float(Nd[1, -1, li, ci].mean())))
check('noise-free rows uniform', np.ptp(z['state'][0, :, 0], axis=(-3, -2)).max() <= cfg['limits']['zero_noise_spread'])
check('fine/coarse fractions', max(abs(Nd[0].mean((-1, -2))-Nd[1].mean((-1, -2))).max(), abs(Gd[0].mean((-1, -2))-Gd[1].mean((-1, -2))).max()) <= cfg['limits']['fine_coarse_fraction'])
check('instantaneous counts within range', z['N_counts'].min() >= 0 and z['N_counts'].max() <= n)
out = dict(check_count=len(checks), failed=[c['name'] for c in checks if not c['passed']], table=table)
(root/'independent_audit.json').write_text(json.dumps(out, indent=2)+'\n')
print(json.dumps(dict(check_count=out['check_count'], failed=out['failed'])))
