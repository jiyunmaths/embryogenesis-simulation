import copy
import json
from pathlib import Path

import numpy as np
import pytest

from embryo import growing_identity_challenge as suffix
from embryo.growing_identity_prefix import simulate,checkpoint,_daughter


def config():
    cfg=json.loads(Path('docs/growing_identity_challenge_protocol.json').read_text())
    cfg.update(cells=4,populations=1,fine_step=.025)
    cfg['batches']=[dict(cfg['batches'][0],ids=[0])]
    return cfg


@pytest.fixture(scope='module')
def manufactured():
    cfg=config();return cfg,simulate(cfg,cfg['batches'][0])


def test_spatial_bridge_preserves_maternal_increment():
    maternal=np.arange(18.).reshape(2,3,3);branch=np.cos(maternal)
    child=_daughter(maternal,branch,.45)
    np.testing.assert_allclose(np.sqrt(.45)*child[:,::2]+np.sqrt(.55)*child[:,1::2],maternal,atol=1e-14)
    np.testing.assert_allclose(np.sum(child*child,axis=1),np.sum(maternal*maternal+branch*branch,axis=1),atol=1e-12)


def test_prefix_event_and_full_checkpoint(manufactured):
    cfg,data=manufactured
    for (context,count),d in data.items():
        n=len(d['phase1_capacities'])
        assert n==(8 if count=='growing' else 4)
        assert d['phase1_capacities'].sum()==4
        for ri in range(2):
            c=checkpoint(d,ri,0)
            assert np.array_equal(c['state'],c['accepted_state'])
            assert c['state'].shape==(16*n,)
            suffix.checkpoint(c)
            before=d['phase0_state'][ri,-1,0,0]
            before_meta={k:d['phase0_'+k] for k in ['capacities','ancestor','path','parent_index','generation']}
            before_meta.update({k:d['phase0_'+k][ri,0,0] for k in ['GNR_origin','F_origin']})
            before_meta.update({k:d['phase0_'+k][ri,-1,0,0] for k in ['noise_amount','projection_amount']})
            expected,meta=suffix.divide_concentrations(cfg,before,before_meta) if count=='growing' else(before,before_meta)
            assert np.array_equal(expected,d['phase1_state'][ri,0,0,0])
            assert np.array_equal(meta['capacities'],d['phase1_capacities'])


def test_prefix_amount_budgets_windows_and_noiseoff(manufactured):
    cfg,data=manufactured
    for d in data.values():
      for phase in range(2):
        p=f'phase{phase}_';n=len(d[p+'capacities']);V=d[p+'capacities'];z=d[p+'state']
        x=z[...,:4*n].reshape(z.shape[:-1]+(n,4));P=z[...,7*n:10*n].reshape(z.shape[:-1]+(n,3));D=z[...,10*n:13*n].reshape(z.shape[:-1]+(n,3))
        r=V[:,None]*x[...,:3]-d[p+'GNR_origin'][:,None]-P+D-d[p+'noise_amount']-d[p+'projection_amount']
        assert abs(r).max()<1e-10
        rF=V*z[...,4*n:5*n]-d[p+'F_origin'][:,None]-z[...,13*n:14*n]+z[...,14*n:15*n]-z[...,15*n:16*n]
        assert abs(rF).max()<1e-10
        assert abs(z[...,15*n:16*n].sum(-1)).max()<1e-10
        assert np.array_equal(d[p+'noise_amount'][:,:,1],np.zeros_like(d[p+'noise_amount'][:,:,1]))
        assert np.ptp(x[:,:,1],axis=-2).max()<1e-10
      n=len(d['phase1_capacities']);t=d['phase1_times'];z=d['phase1_state']
      for wi,time in enumerate([90,100]):
        hi=np.flatnonzero(t==time)[0];lo=hi-10
        primitive=((z[:,hi,...,5*n:7*n]-z[:,lo,...,5*n:7*n])/10).reshape(d['window_GN'][:,wi].shape)
        np.testing.assert_allclose(primitive,d['window_GN'][:,wi],atol=1e-11)


def test_registered_rng_receipts_and_context_prefix_equality(manufactured):
    cfg,data=manufactured;batch=cfg['batches'][0];per=round(1/(2*cfg['fine_step']))
    rng=np.random.Generator(np.random.PCG64(batch['noise_seed']));bridge=np.random.Generator(np.random.PCG64(batch['bridge_seed']))
    branch=np.random.Generator(np.random.PCG64(batch['branch_seed']));branchbridge=np.random.Generator(np.random.PCG64(batch['branch_bridge_seed']))
    for phase in range(2):
      for j in range(1,51):
        xi=rng.standard_normal((per,1,4,3));zeta=bridge.standard_normal(xi.shape)
        eta=branch.standard_normal(xi.shape) if phase else np.zeros_like(xi)
        theta=branchbridge.standard_normal(xi.shape) if phase else np.zeros_like(xi)
        for (context,count),d in data.items():
            p=f'phase{phase}_'
            assert np.array_equal(d[p+'coarse_xi'][j],xi[-1])
            assert np.array_equal(d[p+'temporal_bridge'][j],zeta[-1])
            assert np.array_equal(d[p+'branch_xi'][j],eta[-1])
            draw=(xi[-1]-zeta[-1])/np.sqrt(2)
            if phase and count=='growing':draw=_daughter(draw,(eta[-1]-theta[-1])/np.sqrt(2),.45)
            assert np.array_equal(d[p+'last_xi'][0,j],draw)
    for context in cfg['contexts']:
        a,b=[data[(context,count)] for count in cfg['counts']]
        for key in a:
            if key.startswith('phase0_'):assert np.array_equal(a[key],b[key]),key


def test_unregistered_batch_and_unphysical_override_rejected():
    cfg=config();batch=copy.deepcopy(cfg['batches'][0]);batch['branch_seed']+=1
    with pytest.raises(ValueError):simulate(cfg,batch)
    override={'x':np.ones((1,4,4))*2,'shared_F':np.ones((1,4)),'local_F':np.ones((1,4))}
    with pytest.raises(ValueError):simulate(cfg,cfg['batches'][0],initial_override=override)
