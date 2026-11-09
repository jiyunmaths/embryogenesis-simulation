from pathlib import Path
import sys
import numpy as np
import pytest
from scipy.io import savemat
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks/stage_response'))
import live_reporter_plain as p


def test_division_forest_and_no_native_sampling_guess():
    r=p.validate_nodes_edges(['001_1','002_1','003_1','003_2'],[[1,0],[1,2],[3,1]],{'N':np.arange(4.)})
    assert r['roots']==1 and r['divisions']==1 and r['terminal_nodes']==2
    assert r['temporal_acyclicity'] and not r['native_sampling_qualified']


@pytest.mark.parametrize('names,edges',[
    (['001_1','001_1'],[[0,1]]),
    (['001_1','001_2'],[[0,1]]),
    (['001_1','002_1'],[[0,2]]),
    (['001_1','001_2','002_1'],[[0,2],[1,2]]),
    (['001_1','002_1'],[[0,1],[1,0]]),
])
def test_invalid_ancestry_rejected(names,edges):
    with pytest.raises(ValueError):p.validate_nodes_edges(names,edges,{})


def test_gaps_and_missing_values_remain_visible():
    r=p.validate_nodes_edges(['001_1','003_1'],[[0,1]],{'N':np.array([1.,np.nan])})
    assert r['gap_edges']==1 and r['missing_values']['N']==1


def test_plain_mat_contract(tmp_path):
    f=tmp_path/'fixture.mat'
    savemat(f,dict(schema_version=1,index_base=1,node_count=2,edge_count=1,
        nodes=dict(Name=np.array(['001_1','002_1'],dtype=object),Nanog_norm=np.array([.2,.3]),Gata6_norm=np.array([.8,.7])),
        edge_index=np.array([[1,2]])))
    assert p.inspect_plain(f)['nodes']==2
