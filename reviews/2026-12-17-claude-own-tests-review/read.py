import json, sys, os
import numpy as np
import benchmarks.half_dose as hd
ref = hd.load_reference()
O = '/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/half-dose-v1/runs/'
out = {}
f = lambda v: None if v is None else round(float(v), 3)
def line(tag, r, c=None):
    s = r['stages']; a = r['at128']
    print(f"  {tag:22s} ICM {r['icm']:3d} N/G/U {r['nanog']:2d}/{r['gata6']:2d}/{r['undecided']:2d} PrE {r['pre']:.3f} EPI {r['epi']:.3f} | half-times PrE {f(r['t_pre'])} EPI {f(r['t_epi'])} | water {r['water']:.0f} | at128 strict {f(a['strict']) if a else None} inside {f(a['inside']) if a else None} cos {f(a['cos']) if a else None} | all-cell NANOG {f(r.get('nanog_all'))} clone {r.get('clone')}")
    print('      stages', {k: (None if v is None else [round(x,1) for x in v]) for k, v in s.items()})
for k in hd.SEEDS:
    ctag = hd.CONTROL[k][1]; c = hd.readings(ref[ctag]); print(f'\n== history {k}')
    line('control ' + ctag, c); out[f'control-{k}'] = c
    if k in hd.NOISE:
        n = hd.readings(ref[hd.NOISE[k][1]]); line('noise ' + hd.NOISE[k][1], n); out[f'noise-{k}'] = n
    for arm in hd.ARMS:
        p = O + f'{arm}-{k}.json'
        if not os.path.exists(p): print(f'  {arm}: not finished'); continue
        r = json.load(open(p)); ok = hd.clean(r, arm)
        print(f"  {arm}: clean {ok}; error {r.get('error')}; reached {r.get('reached')}; dose {r.get('dose')}; status {r.get('status')}; ledger {r['checks']['lens_ledger_pl']['residual']:.4f}; ligand {r['checks']['max_ligand_error']:.1e}; rejected {r.get('rejected_steps')}")
        x = hd.readings(r); line(arm, x); out[f'{arm}-{k}'] = x
json.dump(out, open(sys.argv[1], 'w'), indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
