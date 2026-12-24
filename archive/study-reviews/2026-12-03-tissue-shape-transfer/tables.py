"""Generate the numerical tables from assessed outputs; keep failed arms visible."""
import json,sys
from pathlib import Path
def main(root):
    s=json.loads((root/'summary.json').read_text()); groups=s['groups']
    lines=['# Numerical results for the seven histories','',
           'Ranges span histories. Repeated conductances, controls and read times do not increase the number of independent tissues.','',
           '| Conductance | Tension | Time | Water / start | Largest pocket share | Histories with sustained dominance | Qualified shape histories |',
           '|---|---|---:|---:|---:|---:|---:|']
    def span(v,n=2,fac=1):return '—' if v is None else f'{fac*v[0]:.{n}f}–{fac*v[2]:.{n}f}'
    for c in ('low','e2fit','primary','high','reference'):
        for a in ('uniform','mean','native','shuffled','no_pump'):
            for t in (36,90):
                d=groups.get(f'{c}_{a}_{t}')
                if d:lines.append(f"| {c} | {a} | {t} | {span(d['water'])} | {span(d['share'],2,100)}% | {d['dominance']}/{d['nhyd']} | {d['nshape']}/{d['nhyd']} |")
    lines.extend(['','## Per-history markers and shape at the primary conductance','',
             'ΔAR measures the change in exterior axis ratio relative to that history’s elastic reference envelope. An omitted value means the finite-load shape did not qualify. Water displacements compare the centroids of all pocket water with native and uniform tension at the same time.','',
             '| History | Time | Water / start, uniform → native | Largest share, uniform → native | Water centroid shift (radii) | ΔAR, uniform | ΔAR, native |',
             '|---|---:|---:|---:|---:|---:|---:|'])
    import numpy as np
    for f in sorted(root.glob('h*_results.json')):
        h=json.loads(f.read_text());tag=h['history']; z=np.load(root/(tag+'.npz'));e=np.load(root/(tag+'_primary_endpoints.npz'))
        for t in ('36','90'):
            a,b=[h['rows']['primary_'+arm][t] for arm in ('uniform','native')]
            ar=lambda r:f"{r['shape2']['axis_change']:+.5f}" if r['shape_pass'] else '—'
            u,n=[e[arm+'_'+t] for arm in ('uniform','native')];dx=float(np.linalg.norm((u/u.sum()-n/n.sum())@z['positions']))
            lines.append(f"| {tag} | {t} | {a['primary']['total_ratio']:.2f} → {b['primary']['total_ratio']:.2f} | {100*a['primary']['share']:.2f}% → {100*b['primary']['share']:.2f}% | {dx:.4f} | {ar(a)} | {ar(b)} |")
    lines.extend(['','## Sensitivity to the radius over which each pocket deforms the tissue','',
                  '| Load width / radius | Time | Finite loads passing | ΔAR range among passes | Standardized loads passing |','|---:|---:|---:|---:|---:|'])
    for label,d in sorted(s['widths'].items()):
        w,t=label.split('_')
        lines.append(f"| {w} | {t} | {d['n_valid']}/{d['n']} | {span(d['qualified_delta_axis'],5)} | {d['n_small']}/{d['n']} |")
    (root/'tables.md').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':main(Path(sys.argv[1]))
