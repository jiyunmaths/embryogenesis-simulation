from pathlib import Path
import sys,json
import numpy as np
def check(S):
    rows=[]
    for r in json.loads((S/'verification.json').read_text())['levels']:
        k=r['level']; info=json.loads((S/f'level{k}_profile.json').read_text())
        p=np.load(S/f'level{k}_fields.npz')['p']
        # DG pressure variation in cells can exceed the imposed normal tractions.
        vals=dict(level=k,cell_pressure_minmax_Pa=[float(p.min()),float(p.max())],
                signed_pressure_overshoot_cells=int((abs(p)>.5).sum()),
                port_flow_weighted=[info[0]['pressure_flux_over_Q_Pa'],info[-1]['pressure_flux_over_Q_Pa']],
                cuts=[])
        for d in [1.13*2**(-j) for j in [10,6,5,4]]:
            at=lambda pos:min(info,key=lambda a:abs(a['x_um']-pos))
            l,h=at(-1+d),at(1-d)
            assert abs(l['x_um']-(-1+d))<1e-12 and abs(h['x_um']-(1-d))<1e-12
            vals['cuts'].append(dict(distance_um=d,left_flow_weighted_Pa=l['pressure_flux_over_Q_Pa'],
                 right_flow_weighted_Pa=h['pressure_flux_over_Q_Pa'],
                 interior_drop_flow_weighted_Pa=l['pressure_flux_over_Q_Pa']-h['pressure_flux_over_Q_Pa'],
                 interior_drop_area_weighted_Pa=l['area_mean_Pa']-h['area_mean_Pa']))
        rows.append(vals)
    (S/'pressure_audit.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':check(Path(sys.argv[1]))
