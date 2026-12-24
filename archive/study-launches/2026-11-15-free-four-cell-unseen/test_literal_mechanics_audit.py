import copy
import importlib.util
import json
from pathlib import Path
import numpy as np
import pytest

path=Path(__file__).with_name('literal_mechanics_audit.py')
spec=importlib.util.spec_from_file_location('literal_mechanics_audit', path)
audit=importlib.util.module_from_spec(spec);spec.loader.exec_module(audit)
repo=path.parents[3]
parent=json.loads(audit.PARENT_PROTOCOL.read_text())
unseen=json.loads((repo/'docs/free_four_cell_unseen_protocol.json').read_text())


def test_only_declared_reference_physics_change():
    original=copy.deepcopy(parent)
    result=audit.adapted_config(parent, unseen)
    assert parent == original
    old=parent['config']['registered_protocol']['physics']
    new=result['registered_protocol']['physics']
    expected={'gamma_contact','q_target','reference_sphere_radius','reference_free_area_each',
              'reference_interface_area_each','reference_energy','reference_pressure','reference_young_angle'}
    assert {k for k in new if new[k] != old[k]} == expected
    assert new['q_target']==.5 and new['gamma_contact']==1.
    assert new['reference_energy']==unseen['preparation']['reference']['total_energy']
    for key in ('all_path_numerical_gates','late_shape_gates','time_refinement_gates','mesh_refinement_gates'):
        assert result['registered_protocol'][key] == parent['config']['registered_protocol'][key]
    assert result['representation_gates'] == parent['config']['representation_gates']


def test_spec_validation_detects_wrong_clocks_and_preparation():
    good=dict(case_id='n9_refined',subdivisions=9,clock_index=1,dt=.004,energy_fraction=.005)
    audit.verify_spec(unseen,good)
    for key, value in [('dt',.008),('energy_fraction',.01),('case_id','n9_base'),('subdivisions',12)]:
        bad=dict(good);bad[key]=value
        with pytest.raises(ValueError): audit.verify_spec(unseen,bad)


def test_manifest_rejects_missing_map_or_changed_map(tmp_path):
    root=tmp_path/'study';(root/'cases').mkdir(parents=True)
    for name in ('registration.json','resolved_config.json','result.json'):(root/name).write_text('{}')
    for case in audit.CASES:
        np.savez(root/'cases'/f'{case}.npz',complete=True,accepted_maps=1)
        folder=root/'cases'/f'{case}_journal/maps';folder.mkdir(parents=True)
        content=folder/'map_000000.npz';np.savez(content,v=[1.])
        (folder/'index.jsonl').write_text(json.dumps(dict(map_index=0,filename=content.name,sha256=audit.sha(content)))+'\n')
    pins=audit.pin_manifest(root)
    assert len([p for p in pins if p.endswith('map_000000.npz')]) == 6
    altered=root/'cases'/f'{audit.CASES[0]}_journal/maps/map_000000.npz'
    altered.write_bytes(b'altered')
    with pytest.raises(ValueError, match='journal hash'): audit.pin_manifest(root)
