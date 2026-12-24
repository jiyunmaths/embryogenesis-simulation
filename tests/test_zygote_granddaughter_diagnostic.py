import numpy as np

from benchmarks.stage_response.zygote_granddaughter_diagnostic import component_detail


def test_phase_connectivity_uses_shared_faces_and_includes_cutoff():
    field = np.zeros((5, 5, 5), dtype=np.float32)
    field[1:3, 1, 1] = .8
    field[3, 2, 2] = .5
    detail = component_detail(field)
    assert detail['count'] == 2
    assert [p['voxels'] for p in detail['components']] == [2, 1]
    assert detail['components'][1]['bounds'] == [[3, 3], [2, 2], [2, 2]]
    assert detail['count_26_neighbors'] == 1
    assert detail['nearby_counts']['0.51'] == 1


def test_core_below_cutoff_is_distinguishable_from_fragmentation():
    field = np.full((3, 3, 3), .49)
    detail = component_detail(field)
    assert detail['count'] == 0 and detail['components'] == []
    assert detail['peak'] == .49
    assert detail['nearby_counts']['0.49'] == 1
