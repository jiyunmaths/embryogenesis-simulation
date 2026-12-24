import importlib.util
from pathlib import Path

import numpy as np
import pytest

spec=importlib.util.spec_from_file_location('force_extension_audit',Path(__file__).with_name('audit_saved_extension.py'))
R=importlib.util.module_from_spec(spec);spec.loader.exec_module(R)


def arrays(times):
    t=np.asarray(times)
    return {'times':t,'states':np.broadcast_to(t[:,None,None],(len(t),3,3)).copy(),
            'initial_vertices':np.zeros((3,3)),'cell_faces_0':np.array([[0,1,2]]),
            'cell_faces_1':np.array([[0,2,1]]),'interface_faces':np.array([[0,1,2]]),
            'target_volumes':np.array([1.,1.])}


def test_parent_match_reports_partial_without_inventing_future_samples(tmp_path):
    root=tmp_path/'root';parent=tmp_path/'parent';root.mkdir();parent.mkdir()
    np.savez(parent/'high_dt010.npz',**arrays([0.,.25,.5]))
    np.savez(root/'high_dt010.npz',**arrays([0.,.25]))
    result=R.compare_parent_prefix(root,parent,'high_dt010')
    assert result['all_observation_states_bitwise_equal']
    assert not result['full_parent_observation_coverage']
    assert result['last_time']==.25


def test_parent_mismatch_is_visible(tmp_path):
    root=tmp_path/'root';parent=tmp_path/'parent';root.mkdir();parent.mkdir()
    original=arrays([0.,.25]);edited=arrays([0.,.25]);edited['states'][1,0,0]+=.01
    np.savez(parent/'high_dt010.npz',**original);np.savez(root/'high_dt010.npz',**edited)
    result=R.compare_parent_prefix(root,parent,'high_dt010')
    assert not result['all_observation_states_bitwise_equal']
    assert result['maximum_vertex_distance']>.009


def test_missing_panel_fails_closed(tmp_path):
    with pytest.raises(FileNotFoundError):R.review(tmp_path)
