"""Post-result affine contact-line Young residual; no evolution or intervention."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from benchmarks.rim_young_force_diagnostic import edge_values
from embryo.rim_force_balance import topology

OLD=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-cap-shape-volume-v1')
LOC=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-localization-v1/result.json')
AUDIT=Path('archive/study-reviews/2026-11-15-smooth-young/rim-decomposition-final-independent-audit-20261115.json')
DOC=Path('docs/rim_affine_young_exploratory_protocol.md')

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def theory(a,b):return 1.2-1.2*a/np.sqrt((.6*a)**2+(.8*b)**2)

def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    old=json.loads((OLD/'result.json').read_text()); audit=json.loads(AUDIT.read_text()); loc=json.loads(LOC.read_text())
    if sha(OLD/'result.json')!=audit['producer_sha256'] or not all(audit['checks'].values()):raise ValueError('upstream audit failed')
    paths=[DOC,Path(__file__),Path('benchmarks/rim_young_force_diagnostic.py'),Path('embryo/rim_force_balance.py'),OLD/'result.json',AUDIT,LOC]
    pins={str(p):sha(p) for p in paths}
    for p in ('benchmarks/rim_young_force_diagnostic.py','embryo/rim_force_balance.py'):
        if old['pins'][p]!=pins[p]:raise ValueError('upstream mechanics pin mismatch')
    result={'protocol':'exploratory post-result','pins':pins,'cases':{},'comparisons':{}}
    for n in (16,32,64):
      for c in ('control','shape','volume','combined'):
        name=f'{c}_n{n}_dt1024';path=OLD/(name+'.npz')
        if sha(path)!=old['cases'][name]['states_sha'] or not audit['cases'][name]['audit_passed']:raise ValueError(name+' source failure')
        with np.load(path) as z:
            x=z['states'][0].copy();cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()];base=z['base_vertices'].copy();scale=z['factors'].copy()
        if not np.allclose(x,base*scale,rtol=0,atol=1e-14) or scale[0]!=scale[1]:raise ValueError('affine mismatch')
        edges,lengths,force=edge_values(x,topology(cells),1.2)
        midpoint=(x[edges[:,0]]+x[edges[:,1]])/2
        radial=midpoint.copy();radial[:,2]=0;radial/=np.linalg.norm(radial,axis=1)[:,None]
        tangent=np.column_stack((-radial[:,1],radial[:,0],np.zeros(len(radial))))
        fr=np.einsum('ij,ij->i',force,radial);ft=np.einsum('ij,ij->i',force,tangent);fz=force[:,2]
        analytic=float(theory(scale[0],scale[2]));mean=lambda v:float(np.average(v,weights=lengths))
        err=fr-analytic
        npz=out/(name+'.npz')
        with npz.open('xb') as f:np.savez_compressed(f,edges=edges,lengths=lengths,force=force,radial=radial,radial_force=fr,tangential_force=ft,axial_force=fz)
        result['cases'][name]={'input_sha':sha(path),'npz_sha':sha(npz),'affine':scale.tolist(),'analytic_radial':analytic,
           'mean_radial':mean(fr),'rms_radial':float(np.sqrt(mean(fr**2))),
           'max_abs_tangent':float(np.max(np.abs(ft))),'max_abs_axial':float(np.max(np.abs(fz))),
           'max_deviation_theory':float(np.max(abs(err))),'mean_deviation_theory':mean(err),
           'minimum_edge':float(lengths.min()),'maximum_edge':float(lengths.max())}
      key=f'shape_n{n}'
      result['comparisons'][key]={'initial_area_rate_contrast':sum(loc['paired'][key]['initial']['total']),
       'shape_initial_speed_contrast_context':'See localization arrays for nodal speeds; conormal is not velocity.'}
    result['pins_unchanged']=all(sha(p)==v for p,v in pins.items())
    with (out/'result.json').open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result['cases'],indent=2),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);run(p.parse_args().output)
