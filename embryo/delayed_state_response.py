"""Equal-dose challenge after 24 units of finite-neighbor adjustment."""
import argparse
from pathlib import Path
import numpy as np
from .qualify_development_gpu import read,write,pin,digest,verify
from .output_paths import study_output
from .crossed_state_response import run
from .equal_amount_state_response import amount_pulse
ROOT=study_output('delayed-state-response')

def challenge_state(path):
 path=np.asarray(path,dtype=float)
 if path.shape!=(161,2,16) or not np.isfinite(path).all() or np.any(path<=0):raise ValueError('Invalid relaxation path')
 return path[-1].copy()

def prepare(root):
 if root.exists():raise FileExistsError(root)
 ap=Path('docs/crossed_state_response_assessment.json');a=read(ap)
 if not a['scoped_crossed_frozen_response_accepted'] or digest(a['review_path'])!=a['review_sha256']:raise ValueError('Acceptance drift')
 parent=Path(a['root']);p=read(parent/'protocol.json');review=read(a['review_path'])
 if digest(parent/'protocol.json')!=a['protocol_sha256']:raise ValueError('Protocol drift')
 verify(p);contexts=[];inputs=[ap,Path(a['review_path']),parent/'protocol.json',Path('docs/delayed_state_response.md')]
 for c in p['contexts']:
  source=parent/c['key']/'paths.npz'
  if digest(source)!=review['evidence_sha256'][str(source)]:raise ValueError('Relaxation evidence drift')
  inputs.append(source)
  with np.load(source) as z:
   np.testing.assert_array_equal(z['times'],p['times']);initial=challenge_state(z['control_dop']);alternate=challenge_state(z['control_radau'])
  amount_pulse(initial,c['volumes'],c['cell'],-c['dose'])
  contexts.append(dict(c,initial=initial.tolist(),transfer_initial=c['initial'],relaxation_source=str(source),relaxation_endpoint_log_error=float(abs(np.log(initial/alternate)).max())))
 out=dict(contexts=contexts,delay=24.,dose_policy='Unchanged signed absolute dose from the immediate crossed assay',independent_histories=3,trajectories=36,windows=[6.,24.],times=p['times'],source_sha256=pin([Path(__file__),Path('tests/test_delayed_state_response.py'),*map(Path,p['source_sha256'])]),input_sha256=pin(inputs),output_root=str(root.resolve()))
 root.mkdir(parents=True);write(root/'protocol.json',out);write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--root',type=Path,default=ROOT);a=parser.parse_args();globals()[a.action](a.root)
