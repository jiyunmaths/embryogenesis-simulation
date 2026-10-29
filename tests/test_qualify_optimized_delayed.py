import pytest
from embryo.qualify_optimized_delayed import compare_history,start

def test_wrong_clock_count_rejected():
 with pytest.raises(ValueError,match='Clock'):compare_history([],[],{})

def test_clock_shift_rejected():
 a=[dict(time=i*.15) for i in range(161)];b=[dict(time=i*.15+.1) for i in range(161)]
 with pytest.raises(ValueError,match='Clock'):compare_history(a,b,{})

def test_source_checked_before_gpu(tmp_path):
 f=tmp_path/'checkpoint';f.write_text('changed')
 with pytest.raises(ValueError,match='Source drift'):start(dict(source=str(f),source_sha256='wrong'))

def test_thresholds_are_enforced(monkeypatch):
 import embryo.qualify_optimized_delayed as m
 rows=[dict(time=i*.15) for i in range(161)]
 monkeypatch.setattr(m.baseline.old,'homologous_errors',lambda a,b:({'chemical_log_max':2e-5},[]))
 with pytest.raises(FloatingPointError):compare_history(rows,rows,{'chemical_log_max':1e-5})
 monkeypatch.setattr(m.baseline.old,'homologous_errors',lambda a,b:({'chemical_log_max':1e-6},[]))
 assert compare_history(rows,rows,{'chemical_log_max':1e-5})['chemical_log_max']==1e-6
