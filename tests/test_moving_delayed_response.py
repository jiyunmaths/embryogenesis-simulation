import numpy as np
import pytest
from embryo.moving_delayed_response import transfer,start,challenge_job
from embryo.moving_equal_amount_response import delivered_amount

def test_transfer_preserves_sham_and_other_cells():
 u=np.arange(32,dtype=float).reshape(2,16)+1;e=np.full_like(u,1e-16);d=u*2;de=e*3
 a,b=transfer(u,e,u,e,3);np.testing.assert_array_equal(a,u);np.testing.assert_array_equal(b,e)
 a,b=transfer(u,e,d,de,3);np.testing.assert_array_equal(a[:,3],d[:,3]);np.testing.assert_array_equal(b[:,3],de[:,3]);np.testing.assert_array_equal(np.delete(a,3,axis=1),np.delete(u,3,axis=1));np.testing.assert_array_equal(np.delete(b,3,axis=1),np.delete(e,3,axis=1))
 change=delivered_amount(u,e,a,b,np.ones(16));assert not np.delete(change,3,axis=1).any()

def test_invalid_transfer():
 u=np.ones((2,16));d=u.copy();d[0,3]=0
 with pytest.raises(ValueError):transfer(u,np.zeros_like(u),d,np.zeros_like(u),3)

def test_source_drift_rejected_before_gpu(tmp_path):
 f=tmp_path/'source';f.write_text('changed')
 with pytest.raises(ValueError,match='Checkpoint drift'):start(dict(source=str(f),source_sha256='wrong'))

def test_challenge_uses_moving_endpoint_and_fixed_amount(tmp_path,monkeypatch):
 import embryo.moving_delayed_response as m
 folder=tmp_path/'wait';folder.mkdir();u=np.ones((2,16));u[:,3]=[2.,4.];e=np.zeros_like(u);np.savez(folder/'final.npz',activator=u[0],inhibitor=u[1],chemical_correction=e)
 m.write(folder/'result.json',dict(passed=True,evidence_sha256={str((folder/'final.npz').resolve()):m.digest(folder/'final.npz')}));m.write(folder/'history.json',[dict(volumes=[2.]*16)])
 j=dict(key='wait',dose=.1,cell=3)
 control=challenge_job(tmp_path,j,0);np.testing.assert_array_equal(control['initial'],u)
 pulse=challenge_job(tmp_path,j,-1);assert pulse['origin']==354.;assert pulse['initial'][0][3]==1.95;assert abs(pulse['delivered'][0][3]+.1)<1e-14
