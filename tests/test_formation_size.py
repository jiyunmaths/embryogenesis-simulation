"""Size changes population capacity, not kinetics, cue law or replication units."""
import copy
from pathlib import Path
import numpy as np
import pytest
from embryo.formation_assay import VectorReception,cue_vector,plan
from embryo.network_formation import initial,read,ring
from benchmarks.stage_response.formation_size import configurations,paired_sizes
from test_network_formation import complex_jacobian


def inputs():return read(Path('docs/formation_size_protocol.json')),read(Path('docs/random_formation_protocol.json'))


def test_registered_matrix_and_exact_reuse_do_not_mutate_parent():
    spec,base=inputs();old=copy.deepcopy(base);configs=configurations(spec,base)
    assert base==old and set(configs)=={8,16,32}
    fixed=['parameters','ligand_parameters','initial_cell','initial_ligand_concentration','edge_conductance','limits','variants','duration','samples','max_step','late_window','cue']
    for n,c in configs.items():
        assert all(c[k]==base[k] for k in fixed)
        assert len(plan(c,'prefix'))==len(plan(c,'suffix'))==100
        assert sum(t['seed'] is None for t in plan(c,'suffix'))==4
        assert c['capacity_per_cell']==1. and c['execution']['segment_integrations']==200
    assert configs[16]['draws']==base['draws']


def test_noise_families_are_nested_raw_draws_but_recentered_without_sd_normalization():
    spec,base=inputs();configs=configurations(spec,base)
    for seed in spec['seeds']:
        w32,raw32,z32=cue_vector(configs[32],seed,.1)
        for n,c in configs.items():
            w,raw,z=cue_vector(c,seed,.1)
            assert np.array_equal(raw,raw32[:n])
            assert np.array_equal(z,raw-raw.mean()) and np.array_equal(w,1+.1*z)
            assert abs(w.mean()-1)<1e-14 and w.min()>0
    assert not np.array_equal(cue_vector(configs[8],11001,.1)[0],cue_vector(configs[32],11001,.1)[0][:8])


@pytest.mark.parametrize('n',[8,32])
@pytest.mark.parametrize('context',['local','well_mixed'])
def test_size_specific_jacobian_and_ligand_amount_capacity_are_correct(n,context):
    spec,base=inputs();c=configurations(spec,base)[n];w,_,_=cue_vector(c,11001,.1);m=VectorReception(c,context,w)
    y=initial(c,context,'uniform');y[:4*n]=np.tile([.4,.8,2.,.3],n)
    if context=='local':y[4*n:5*n]=np.linspace(.04,.1,n)
    d=m.rhs(0,y)
    amount_rate=d[4*n:5*n].sum() if context=='local' else n*d[4*n]
    assert amount_rate==pytest.approx(d[-2]-d[-1],abs=2e-15)
    assert np.allclose(m.jacobian(0,y),complex_jacobian(lambda z:m.rhs(0,z),y),rtol=2e-11,atol=2e-11)
    assert np.allclose(ring(n,c['edge_conductance']).sum(1),2*c['edge_conductance'])


@pytest.mark.parametrize('field,value',[('cell_counts',[8,16,64]),('amplitudes',[.03,.05]),('seeds',[11001]),('workers',4)])
def test_preparation_cannot_expand_after_outcomes(field,value):
    spec,base=inputs();spec[field]=value
    with pytest.raises(ValueError):configurations(spec,base)


def test_paired_size_effects_keep_seed_units_and_normalize_counts_by_cell_number():
    spec,base=inputs();results={}
    for n in [8,16,32]:
        outcomes=[]
        for v in ['BDF','Radau']:
            for a in spec['amplitudes']:
                for context in ['local','well_mixed']:
                    for seed in spec['seeds']:
                        outcomes.append(dict(variant=v,sigma=a,context=context,seed=seed,formed=(n==32 or seed==11001),final_band_counts=[n//4,0,3*n//4,0]))
        results[n]=dict(outcomes=outcomes)
    rows=paired_sizes(results,spec);assert len(rows)==16
    for row in rows:
        assert len(row['seed_pairs'])==12 and row['mean_band_fraction_difference']==[0.,0.,0.,0.]
        assert row['size_only']==(11 if row['cells']==32 else 0) and row['n16_only']==0
        assert row['mean_formation_difference']==pytest.approx(11/12 if row['cells']==32 else 0.)
