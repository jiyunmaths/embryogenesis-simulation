"""Run the registered spatial convergence panel, including its conditional finer grid."""
import argparse
import hashlib
from pathlib import Path
import json
import time

import numpy as np

from benchmarks import blastocyst_channel_stokes as stokes
from embryo.reporting import write_json

PROTOCOL=Path(__file__).resolve().parents[1]/'docs/blastocyst_residual_channel_protocol.md'
KINDS=('duct_narrow','duct_wide','plug','narrow','wide')


def geometry_checks(coarse, fine):
    checks={}
    for row in fine:
        key=row['kind']+('_vent' if row['vent_open'] else '_sealed')
        size=np.max(np.abs(row['port_outward']))
        tol=max(1e-12,1e-8*size)
        for name,v in row['absolute_residuals'].items():
            checks[key+'_'+name]=v<=tol
        height=.5 if 'wide' in row['kind'] else .25
        expected_area=0 if row['kind']=='plug' else .5*height
        checks[key+'_measured_area']=abs(row['area']-expected_area)<1e-12
        if len(row['port_outward'])==3 or row['kind']!='plug':
            prev=next(v for v in coarse if v['vent_open']==row['vent_open'])
            change=np.linalg.norm(np.array(prev['port_outward'])-row['port_outward'])
            checks[key+'_matrix_change']=change < max(1e-12,.08*np.linalg.norm(row['port_outward']))
            if not row['vent_open'] and not row['kind'].startswith('duct_'):
                g=row['cut'][0]
                checks[key+'_conductance_change']=abs(prev['cut'][0]-g)<.08*abs(g)
        if row['kind']=='plug':
            checks[key+'_zero_cut']=max(abs(np.asarray(row['cut'])))<1e-10
            if not row['vent_open']:
                checks[key+'_closed_flow']=row['maximum_absolute_face_flux']<1e-10
        if row['kind'].startswith('duct_'):
            checks[key+'_analytical']=abs(row['cut'][0]/stokes.straight_reference(height)-1)<.05
    return checks


def run(root):
    if (root/'protocol.md').read_bytes()!=PROTOCOL.read_bytes():
        raise ValueError('Protocol differs from its frozen copy')
    folder=root/'fields'
    folder.mkdir(exist_ok=True)
    panel={}
    def measure(kind,n):
        rows=[]
        for vent in ([False] if kind.startswith('duct') else [False,True]):
            key=f'{kind}-{n}-'+('open' if vent else 'sealed')
            record=folder/(key+'.json')
            signature=hashlib.sha256(Path(stokes.__file__).read_bytes()).hexdigest()
            if record.exists():
                row=json.loads(record.read_text())
                if row['stokes_sha256']!=signature:
                    raise ValueError(f'Stale field {key}')
            else:
                tic=time.monotonic()
                row,fields=stokes.solve_field(n,kind,vent,keep_fields=kind=='narrow')
                if fields:
                    np.savez_compressed(folder/(key+'.npz'),**fields)
                row.update(stokes_sha256=signature, seconds=time.monotonic()-tic)
                write_json(record,row)
                print(key,round(row['seconds'],2),row['cut'][0],flush=True)
            rows.append(row)
        panel[kind,n]=rows

    for n in (8,16,24):
        for kind in KINDS:
            measure(kind,n)
    initial={k:geometry_checks(panel[k,16],panel[k,24]) for k in KINDS}
    refine={k for k,c in initial.items() if not all(c.values())}
    for group in [('duct_narrow','narrow','plug'),('duct_wide','wide')]:
        if refine.intersection(group):
            refine.update(group)
    for k in KINDS:
        if k in refine:
            measure(k,32)
    finest={k:32 if k in refine else 24 for k in KINDS}
    final={k:geometry_checks(panel[k,24 if k in refine else 16],panel[k,finest[k]]) for k in KINDS}
    # Check algebraic balances at every grid, independent of truncation error.
    all_grid_checks={}
    for (k,n),rows in panel.items():
        for r in rows:
            name=f'{k}-{n}-{r["vent_open"]}'
            scale=np.max(np.abs(r['port_outward']))
            all_grid_checks[name]=max(r['absolute_residuals'].values())<=max(1e-12,1e-8*scale)
    result=dict(finest=finest,initial=initial,final=final,all_grid_balances=all_grid_checks,
                passed=all(all(c.values()) for c in final.values()) and all(all_grid_checks.values()),
                exact_ducts={'duct_narrow':stokes.straight_reference(.25),'duct_wide':stokes.straight_reference(.5)})
    write_json(folder/'qualification.json',result)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    if not run(parser.parse_args().root)['passed']:
        raise SystemExit(1)
