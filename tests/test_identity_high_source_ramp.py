import json
from pathlib import Path

import numpy as np
import pytest

from benchmarks.stage_response import identity_high_source_ramp as high
from embryo import identity_mode_ramp as original


def test_source_has_registered_shape_and_amount():
    cfg = json.loads((high.ROOT / 'docs/identity_high_source_ramp_protocol.json').read_text())
    assert cfg['ramp']['source_max_per_capacity'] == high.PEAK_SOURCE == 0.008
    assert [high.high_source(t, True) for t in (0, 100, 200, 300, 400)] == [0, .008, .008, 0, 0]
    assert high.high_source_integral(400, True) == pytest.approx(1.6)
    assert high.high_source_integral(400, False) == 0


def test_high_source_modifies_dynamic_ligand_without_changing_kinetics(monkeypatch):
    parent = json.loads(high.PARENT.read_text())
    monkeypatch.setattr(original, 'source', high.high_source)
    for context in ('shared', 'ring'):
        model, graph = original.make_model(parent, context, high.N)
        y0 = original.initial(parent, context, 'uniform')
        ramp, _ = original.functions(model, graph, context, True, high.N)
        baseline, _ = original.functions(model, graph, context, False, high.N)
        difference = ramp(100, y0) - baseline(100, y0)
        start = 4 * high.N
        stop = start + (1 if context == 'shared' else high.N)
        assert np.allclose(difference[start:stop], high.PEAK_SOURCE)
        difference[start:stop] = 0
        assert np.allclose(difference, 0)


def test_write_is_strict_and_no_overwrite(tmp_path):
    path = tmp_path / 'a.json'
    high.write(path, {'flag': np.bool_(True)})
    assert json.loads(path.read_text()) == {'flag': True}
    with pytest.raises(FileExistsError):
        high.write(path, {'flag': False})
    with pytest.raises(ValueError):
        high.write(tmp_path / 'nonfinite.json', {'x': np.nan})


def test_spawn_worker_installs_ramp_source():
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing as mp
    with ProcessPoolExecutor(max_workers=1, mp_context=mp.get_context('spawn'),
                             initializer=high.install_high_source) as pool:
        assert pool.submit(high.worker_source_probe).result(timeout=20) == 0.008


def test_empty_reference_branch_is_inconclusive_not_crash(tmp_path):
    from benchmarks.stage_response.identity_high_source_analysis import analyze_one
    parent = json.loads(high.PARENT.read_text())
    t = np.arange(0.,401.,2.)
    y = np.tile(original.initial(parent, 'shared', 'uniform'), (len(t),1))
    y[:,64] = np.linspace(.06,.07,len(t))
    path = tmp_path / 'shared-ramp-uniform-Radau.npz'
    np.savez(path,times=t,state=y)
    row = analyze_one(path,parent,{'rows':[]})
    root = row['first_sampled_above_fixed_input_fold']['prior_fixed_input_root']
    assert root['status'] == 'inconclusive_empty_branch'
    assert not root['nearby']
