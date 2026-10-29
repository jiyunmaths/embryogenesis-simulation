import numpy as np
import pytest
from embryo.checkpoint_io import write_npz,SinglePassOptimizedGpu
from embryo.optimized_mature_gpu import OptimizedWithdrawalGpu

@pytest.mark.parametrize('level',[None,0,1,6,9])
def test_lossless_roundtrip(tmp_path,level):
 data={'phase':np.array([0.,-0.,np.nextafter(1.,2.)]),'ids':np.array([1,2],dtype=np.int64),'metadata':np.array('{"rng": 123}')};p=tmp_path/'checkpoint.npz';write_npz(p,data,compression=level)
 with np.load(p,allow_pickle=False) as z:
  assert set(z.files)==set(data)
  for k,v in data.items():assert z[k].dtype==v.dtype and z[k].tobytes()==v.tobytes()

@pytest.mark.parametrize('level',[-1,10,True,1.5])
def test_reject_bad_level(tmp_path,level):
 with pytest.raises(ValueError):write_npz(tmp_path/'x',{'x':np.ones(2)},compression=level)

def test_atomic_failure_keeps_previous(tmp_path,monkeypatch):
 p=tmp_path/'x.npz';p.write_bytes(b'previous')
 def fail(*a,**k):raise OSError('injected write failure')
 monkeypatch.setattr(np.lib.format,'write_array',fail)
 with pytest.raises(OSError):write_npz(p,{'x':np.ones(3)})
 assert p.read_bytes()==b'previous';assert list(tmp_path.iterdir())==[p]

def test_no_object_arrays(tmp_path):
 with pytest.raises(ValueError):write_npz(tmp_path/'x',{'x':np.array([{}],dtype=object)})

def test_numerical_method_inherited():
 assert SinglePassOptimizedGpu.step is OptimizedWithdrawalGpu.step
 assert SinglePassOptimizedGpu.restore.__func__ is OptimizedWithdrawalGpu.restore.__func__
