"""Compare saved original and refinement, without treating old failed panel as qualified."""
import json,sys,hashlib
from pathlib import Path
import numpy as np
old,new=map(Path,sys.argv[1:]); outdir=Path(__file__).resolve().parent
p=json.loads(Path('docs/fresh_identity_protocol.json').read_text());x=p['parameters'];sc=np.array([(x['vsg1']+x['vsg2'])/x['kdg'],(x['vsn1']+x['vsn2'])/x['kdn'],(x['vsfr1']+x['vsfr2'])/x['kdfr'],1.]);lig=p['ligand_parameters'];fscale=max(p['common_signal'],(lig['vsf'] if 'vsf' in lig else 0)/lig['kdf'])
# Match normalization explicitly to the registered producer's box scale.
from embryo import identity_mode_ramp as M
model,_=M.make_model(p,'shared',1);fscale=model.reference.signal_upper_bound+.008/lig['kdf']
a=json.loads((old/'result.json').read_text());b=json.loads((new/'result.json').read_text()); rows=[]
for rec in b['cases']:
 context,arm,profile,solver=rec['task']; name='-'.join(rec['task'])+'.npz'
 with np.load(old/'cases'/name) as z1,np.load(new/'cases'/name) as z2:
  A=z1['state'];B=z2['state'];ck=np.max(abs((A[:,:64]-B[:,:64]).reshape(-1,16,4)/sc)); fk=np.max(abs(A[:,64:-2]-B[:,64:-2]))/fscale
  rows.append({'case':name,'box_normalized_max':float(max(ck,fk))})
mode=[]
for rec in b['modes']:
 name='-'.join(map(str,rec['task']))+'.npz'
 with np.load(old/'modes'/name) as z1,np.load(new/'modes'/name) as z2:
  mode.append({'mode':name,'max_gain_absolute_difference':float(np.max(abs(z1['gain']-z2['gain']))),'max_growth_absolute_difference':float(np.max(abs(z1['instantaneous']-z2['instantaneous'])))})
result={'old_passed':a['decision']['passed'],'new_passed':b['decision']['passed'],'cases':len(rows),'modes':len(mode),'maximum_box_normalized_difference':max(r['box_normalized_max'] for r in rows),'maximum_gain_difference':max(r['max_gain_absolute_difference'] for r in mode),'maximum_instantaneous_growth_difference':max(r['max_growth_absolute_difference'] for r in mode),'case_details':rows,'mode_details':mode,'scope':'Sensitivity comparison only; initial failed panel is not retroactively qualified.'}
(outdir/'panel-comparison.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({k:v for k,v in result.items() if not isinstance(v,list)},indent=2))
