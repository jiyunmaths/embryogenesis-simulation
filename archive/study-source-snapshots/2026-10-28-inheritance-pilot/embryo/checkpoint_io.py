"""Opt-in single-pass storage for the unchanged optimized numerical backend."""
from dataclasses import asdict
import json,os,tempfile,zipfile
from pathlib import Path
import numpy as np
from .optimized_mature_gpu import OptimizedWithdrawalGpu,BACKEND,provenance
from .development_gpu import METHOD,SCHEMA
from .compensated_moving import validate_correction

WRITER='single-pass-npz-v1'

def write_npz(path,payload,*,compression=1):
 """Atomic NPZ replacement. None stores; 0..9 are lossless DEFLATE levels."""
 if compression is not None and (isinstance(compression,bool) or not isinstance(compression,int) or not 0<=compression<=9):raise ValueError('Invalid compression level')
 arrays={k:np.asarray(v) for k,v in payload.items()}
 if any(not isinstance(k,str) or '/' in k or '\\' in k or not k or a.dtype.hasobject for k,a in arrays.items()):raise ValueError('Invalid field or object array')
 path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);fd,tmp=tempfile.mkstemp(prefix='.'+path.name+'.',suffix='.tmp',dir=path.parent)
 try:
  with os.fdopen(fd,'wb') as stream:
   with zipfile.ZipFile(stream,'w',compression=zipfile.ZIP_STORED if compression is None else zipfile.ZIP_DEFLATED,compresslevel=compression,allowZip64=True) as archive:
    for key,array in arrays.items():
     with archive.open(key+'.npy','w',force_zip64=True) as f:np.lib.format.write_array(f,array,allow_pickle=False)
  os.replace(tmp,path)
 except BaseException:
  Path(tmp).unlink(missing_ok=True);raise

def payload(sim):
 sim.validate_capabilities()
 if sim.withdrawal is None:raise ValueError('Intervention metadata required')
 h=sim.to_cpu()
 if np.any(h.fate!=0):raise ValueError('Unused fate must remain zero')
 meta=dict(config=asdict(h.config),time=h.time,step_number=h.step_number,next_id=h.next_id,initial_volume=h.initial_volume,lineage=h.lineage,rng=h.rng.bit_generator.state,fate_rng=h.fate_rng.bit_generator.state,signal_rng=h.signal_rng.bit_generator.state,schema_version=3,divisions=h.divisions,graph_events=h.graph_events,volume_projection_max=h.volume_projection_max,clipped_fraction=h.clipped_fraction)
 out={key:getattr(h,key) for key in ['phi','target','fate','activator','inhibitor','polarity','ids','parents','due']};correction=sim.chemical_correction.cpu().numpy();validate_correction(np.stack((out['activator'],out['inhibitor'])),correction)
 out.update(metadata=np.array(json.dumps(meta)),attribute_mode=np.array(h.attribute_mode),attribute_schema=np.array(1),phase_carry=sim.phase_carry.cpu().numpy(),rounding=sim.rounding.cpu().numpy(),precision_arm=np.array('phase_carry'),chemical_correction=correction,chemical_method=np.array(METHOD),development_schema=np.array(SCHEMA),event_audits=np.array(json.dumps(sim.event_audits)),withdrawal=np.array(json.dumps(sim.withdrawal)),numerical_backend=np.array(BACKEND),backend_provenance=np.array(json.dumps(provenance())),backend_origin=np.array(json.dumps(sim.backend_origin)))
 return out

class SinglePassOptimizedGpu(OptimizedWithdrawalGpu):
 """Same step/restore/provenance; explicit faster lossless checkpoint storage."""
 checkpoint_compression=1
 def checkpoint(self,path):write_npz(path,payload(self),compression=self.checkpoint_compression)
