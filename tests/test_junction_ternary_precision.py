import importlib.util
from pathlib import Path
import numpy as np
import pytest
from embryo import junction_ternary as b
from embryo import moving_junction as m

PATH=Path(__file__).resolve().parents[1]/'archive/study-reviews/2026-11-08-junction-ternary/precision_audit.py'
spec=importlib.util.spec_from_file_location('precision_audit',PATH)
audit=importlib.util.module_from_spec(spec);spec.loader.exec_module(audit)


@pytest.mark.parametrize('index',[(0,0),(0,3),(3,4)])
def test_local_energy_difference_matches_full_energy_and_force(index):
    rng=np.random.default_rng(194)
    u=np.zeros((4,7,8));u[:3]=rng.uniform(.1,.9,(3,7,8));u[:3]/=u[:3].sum(0)
    mp,energy=audit.local_energy(u,index,m.tensions(),.02,.03,1)
    eta=.001;v=u.copy();v[:3,index[0],index[1]]*=1-eta;v[3,index[0],index[1]]=eta
    old,force=b.energy_force(u,m.tensions(),.02,.03,1)
    new,_=b.energy_force(v,m.tensions(),.02,.03,1)
    assert float(energy(mp.mpf(eta))-energy(mp.mpf(0)))==pytest.approx(new-old,abs=1e-14,rel=1e-9)
    expected=(force[3,index[0],index[1]]-np.sum(u[:3,index[0],index[1]]*force[:3,index[0],index[1]]))*.02**2
    assert float(mp.diff(energy,mp.mpf(0)))==pytest.approx(expected,rel=1e-12,abs=1e-14)
