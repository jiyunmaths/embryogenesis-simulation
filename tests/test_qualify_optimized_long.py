import copy
import pytest
from embryo import qualify_optimized_long as q
from embryo.qualify_development_gpu import read

@pytest.fixture
def rows():return read('output/studies/fresh-moving-neighbors-long/h1101_abrupt_low_fine/history.json')

def test_exact_comparison(rows):
 limits=dict(chemical_log_max=1e-5,polarity_abs_max=1e-5,relative_volume_max=1e-5,relative_transport_max=1e-5,unmatched_observations_max=0)
 assert all(x==0 for x in q.compare(rows,rows,limits).values())

@pytest.mark.parametrize('fault',['time','chemistry','identity','length'])
def test_reject_bad_comparison(rows,fault):
 other=copy.deepcopy(rows)
 if fault=='time':other[3]['time']+=.1
 elif fault=='chemistry':other[10]['chemistry'][0][0]*=1.1
 elif fault=='identity':other[10]['ids'][0]=-99
 else:other.pop()
 limits=dict(chemical_log_max=1e-5,polarity_abs_max=1e-5,relative_volume_max=1e-5,relative_transport_max=1e-5,unmatched_observations_max=0)
 with pytest.raises((ValueError,FloatingPointError)):q.compare(rows,other,limits)

def test_adapter_is_local(monkeypatch):
 oldq=q.original.q;oldstart=q.original.start
 def fake(root,j,p):return q,start
 monkeypatch.setattr(q.original,'run_path',fake)
 adapter,startfn=q.run_path(None,None,None)
 assert adapter.WithdrawalGpu is q.OptimizedWithdrawalGpu
 assert startfn is q.start
 assert q.original.q is oldq and q.original.start is oldstart

def test_selected_coverage():
 assert q.SELECTED==((1101,'abrupt'),(1101,'ramp10'),(1103,'abrupt'))
