from types import SimpleNamespace
import numpy as np
import pytest
from embryo.optimized_mature_gpu import validate_host,OptimizedWithdrawalGpu
from embryo.fresh_moving_neighbors import WithdrawalGpu

def host(**kw):
 c=SimpleNamespace(max_cells=16,feedback=True,fate_adhesion=0.)
 h=SimpleNamespace(ids=list(range(16)),config=c,divisions={})
 for k,v in kw.items():setattr(c,k,v)
 return h

def test_accept_constant_mature():validate_host(host())
@pytest.mark.parametrize('kwargs',[{'max_cells':32},{'fate_adhesion':.1}])
def test_reject_unsupported_config(kwargs):
 with pytest.raises(ValueError):validate_host(host(**kwargs))
def test_reject_division_and_count():
 h=host();h.divisions={0:True}
 with pytest.raises(ValueError):validate_host(h)
 h=host();h.ids.pop()
 with pytest.raises(ValueError):validate_host(h)
def test_legacy_restore_rejects_optimized(tmp_path):
 p=tmp_path/'tag.npz';np.savez(p,numerical_backend='optimized-mature-withdrawal-v1',withdrawal='{}')
 with pytest.raises(ValueError,match='explicitly named'):WithdrawalGpu.restore(p)
def test_explicit_conversion_required(tmp_path):
 p=tmp_path/'old.npz';np.savez(p,placeholder=1)
 with pytest.raises(ValueError,match='from_baseline'):OptimizedWithdrawalGpu.restore(p)
def test_conversion_rejects_already_tagged(tmp_path):
 p=tmp_path/'tag.npz';np.savez(p,numerical_backend='anything')
 with pytest.raises(ValueError,match='original-backend'):OptimizedWithdrawalGpu.from_baseline(p)
def test_integrated_step_matches_benchmark_transform():
 import ast,inspect,textwrap
 from embryo.development_gpu import DevelopmentGpu
 original=textwrap.dedent(inspect.getsource(DevelopmentGpu.step))
 expected=original.replace('(adhesion@self.shell2.flatten(1)).reshape(self.phi.shape)','attraction_sum(self.shell2,c.adhesion)').replace('        force(tensors,','        fast_force(tensors,')
 actual=textwrap.dedent(inspect.getsource(OptimizedWithdrawalGpu.step)).replace('    self.validate_capabilities()\n','')
 assert ast.dump(ast.parse(actual))==ast.dump(ast.parse(expected))
def test_restore_rejects_changed_provenance(tmp_path,monkeypatch):
 import json
 import embryo.optimized_mature_gpu as opt
 monkeypatch.setattr(opt,'provenance',lambda:{'binary_sha256':'current'})
 p=tmp_path/'changed.npz'
 np.savez(p,numerical_backend=opt.BACKEND,backend_provenance=json.dumps({'binary_sha256':'old'}))
 with pytest.raises(ValueError,match='provenance mismatch'):opt.OptimizedWithdrawalGpu.restore(p)

def test_direct_division_rejected():
 sim=object.__new__(OptimizedWithdrawalGpu)
 with pytest.raises(ValueError,match='Division'):sim.divide(0)
