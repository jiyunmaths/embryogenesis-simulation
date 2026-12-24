"""Manufactured switch, reference replay and independent-reader tests."""
import json
import os
import subprocess
import sys

import numpy as np
import pytest

from benchmarks.stage_response import noise_host_input_cross as cc
from benchmarks.stage_response import noise_input_window as ww
from benchmarks.stage_response.noise_input_window_audit import audit
from benchmarks.stage_response.noise_enclosure_numerics import initial_state


CFG = json.loads((ww.REPO/'docs/noise_input_window_protocol.json').read_text())


def fixture():
    cfg = dict(CFG, cells=6, populations=3, subset_size=3, insertion_time=0., switch_time=1.,
               duration=2., readout_times=[1., 2.], readout_window=.5)
    x = np.empty((2, 3, 6, 4))
    x[...] = [.8, 1.2, 1., .3]
    x[:, :, 2] = [.01, 1.8, .2, .2]
    original = initial_state(cfg, dict(sites=np.tile([2, 4, 0], (2, 3, 1)), prep_state=x,
                                     prep_ligand=np.full((2, 3, 6), .066)), np.arange(3))
    parent = {'ref_'+k: np.repeat(original[k][:, [1, 2]][None], 2, axis=0)
              for k in ('x', 'F', 'alive', 'left', 'right')}
    parent.update(sites=original['sites'], ids=original['ids'])
    host = cc.reference_host(parent['ref_x'], parent['sites'], vector=True)
    parent['probe_x'] = np.repeat(host[:, None], 2, axis=1)
    return cfg, parent, ww.make_initial(cfg, parent)


def test_window_boundaries_are_integer_and_unambiguous():
    assert ww.signal_indices(79999, 80000).tolist() == [0, 1, 0, 1]
    assert ww.signal_indices(80000, 80000).tolist() == [0, 1, 1, 0]
    ww.validate(CFG)
    with pytest.raises(ValueError, match='midpoint'):
        ww.validate(dict(CFG, switch_time=199.))
    with pytest.raises(ValueError, match='deterministic'):
        ww.validate(dict(CFG, host_noise=['on']))


def test_all_probes_share_exact_original_host_start():
    cfg, parent, initial = fixture()
    assert initial['probe_x'].shape == (4, 2, 2, 3, 4)
    for s in range(4):
        for li in range(2):
            for b in range(2):
                for q in range(3):
                    assert np.array_equal(initial['probe_x'][s, li, b, q], parent['ref_x'][0, li, b, q, initial['sites'][li, q, 0]])
    parent['ref_x'][1] += 1
    with pytest.raises(ValueError, match='starts differ'):
        ww.make_initial(cfg, parent)


def test_exact_prefixes_and_no_reset_at_switch():
    cfg, parent, initial = fixture()
    probe = ww.WindowProbe(cfg, initial, 2)
    probe.switch_step = 3
    signal = np.full((2, 2, 2, 3), .15)
    signal[1] = .025
    for _ in range(3):
        probe.step(signal)
        assert np.array_equal(probe.x[0], probe.x[2])
        assert np.array_equal(probe.x[1], probe.x[3])
    state_at_switch = probe.x.copy()
    probe.step(signal)
    assert np.array_equal(probe.out['switch_state'], state_at_switch)
    assert np.array_equal(probe.out['switch_input_after'][2], signal[1])
    assert np.array_equal(probe.out['switch_input_after'][3], signal[0])
    assert not np.array_equal(probe.x[0], probe.x[2])
    assert probe.max_prefix == 0


def test_complete_short_evolution_replays_parent_and_preserves_reference():
    cfg, parent, initial = fixture()
    ref = cc.new_reference(cfg, initial, 2)
    other = cc.new_reference(cfg, initial, 2)
    legacycfg = dict(cfg, host_noise=['on', 'off'])
    legacy = cc.HostProbe(legacycfg, parent, 2)
    probe = ww.WindowProbe(cfg, initial, 2)
    rng = np.random.default_rng(7)
    for _ in range(round(2/ref.dt)):
        S = cc.reference_host(ref.F, initial['sites'])
        xi = rng.standard_normal((3, 8, 3))
        probe.step(S)
        legacy.step(S, xi[np.arange(3)[None, :], initial['sites'][..., 0]])
        ref.step(xi)
        other.step(xi)
        probe.observe(cc.reference_host(ref.F, initial['sites']))
        legacy.observe(ref, initial['sites'])
    new, old = probe.finish(), legacy.finish()
    for key in ('state', 'window_GN'):
        assert np.array_equal(new[key][:, :2], old[key][:, :, 1])
    assert np.array_equal(ref.x, other.x) and np.array_equal(ref.F, other.F)
    assert np.array_equal(new['switch_state'], new['state'][0])
    assert np.array_equal(new['window_GN'][0, 2], new['window_GN'][0, 0])
    assert np.array_equal(new['window_GN'][0, 3], new['window_GN'][0, 1])
    assert np.array_equal(new['last_step_input'][0, 2], new['last_reference_input'][0, 0])
    assert np.array_equal(new['input'][0, 2], cc.reference_host(ref.out['ligand'][0], initial['sites'])[1])
    assert np.isfinite(new['window_GN']).all()
    assert ref.max_budget < 1e-12


def test_signed_and_null_contrasts():
    cfg, _, _ = fixture()
    loss = np.zeros((4, 2, 3), int)
    loss[2, 0] = 1
    c = ww.contrasts(cfg, loss)
    assert c['enclosed/early_only-minus-noise_free']['mean'] == 1
    assert c['enclosed/early_only-minus-noise_free']['criterion_met']
    assert not c['one_side/early_only-minus-late_only']['criterion_met']
    reverse = ww.contrasts(cfg, 1-loss)
    assert reverse['enclosed/early_only-minus-noise_free']['mean'] == -1
    assert reverse['enclosed/early_only-minus-noise_free']['criterion_met']


def manufactured_archive(tmp_path):
    cfg, parent, initial = fixture()
    root, pr = tmp_path/'study', tmp_path/'parent'
    root.mkdir()
    pr.mkdir()
    (root/'source').mkdir()
    np.savez_compressed(pr/'initial.npz', **parent)
    (pr/'registration.json').write_text('{}')
    (pr/'result.json').write_text('{}')
    outputs, parents = {}, {}
    for name, spec in cfg['variants'].items():
        ref = cc.new_reference(cfg, initial, spec['factor'])
        rd = ref.finish()
        rd['state'][:] = initial['ref_x']
        rd['ligand'][:] = initial['ref_F']
        rd['window_GN'][:] = initial['ref_x'][..., :2]
        rd['production'].fill(0.)
        rd['loss'].fill(0.)
        rd['steps'] = np.array(round(2/ref.dt))
        probe = ww.WindowProbe(cfg, initial, spec['factor'])
        pd = probe.finish()
        pd['state'][:] = initial['probe_x']
        pd['window_GN'][:] = initial['probe_x'][..., :2]
        pd['steps'] = np.array(round(2/ref.dt))
        signal = cc.reference_host(initial['ref_F'], initial['sites'])
        pd['input'][:] = signal[[0, 1, 0, 1]]
        pd['last_step_input'][:] = signal[[0, 1, 0, 1]]
        pd['last_reference_input'][:] = signal
        pd['switch_state'] = initial['probe_x'].copy()
        pd['switch_input_before'] = signal[[0, 1, 0, 1]]
        pd['switch_input_after'] = signal[[0, 1, 1, 0]]
        legacycfg = dict(cfg, host_noise=['on', 'off'])
        old = cc.HostProbe(legacycfg, parent, spec['factor']).finish()
        old['state'][:] = parent['probe_x']
        old['window_GN'][:] = parent['probe_x'][..., :2]
        old['input'][:] = signal
        parents[name] = dict(reference=rd, probe=old)
        outputs[name] = dict(reference=rd, probe=pd)
        np.savez_compressed(pr/(name+'-reference.npz'), **rd)
        np.savez_compressed(pr/(name+'-probe.npz'), **old)
        np.savez_compressed(root/(name+'-reference.npz'), **rd)
        np.savez_compressed(root/(name+'-probe.npz'), **pd)
    cfg['parent'] = dict(root=str(pr), hashes={p.name: ww.sha(p) for p in pr.iterdir()})
    ww.write_json(root/'registration.json', cfg)
    ww.write_json(root/'sources.json', {})
    np.savez_compressed(root/'initial.npz', **initial)
    result = ww.summarize(cfg, initial, outputs, parents)
    result.update(protocol_sha256=ww.sha(root/'registration.json'), artifact_hashes={p.name: ww.sha(p) for p in root.glob('*.npz')})
    ww.write_json(root/'result.json', result)
    return root, result


def test_independent_reader_accepts_null_fixture(tmp_path):
    root, result = manufactured_archive(tmp_path)
    assert result['numerical_pass']
    a = audit(root)
    assert a['passed'], a['failures']


def test_reader_rejects_false_positive_contrast(tmp_path):
    root, result = manufactured_archive(tmp_path)
    result['rows']['h4'][0]['times']['2.0']['contrasts']['enclosed/early_only-minus-noise_free']['criterion_met'] = True
    ww.write_json(root/'result.json', result)
    a = audit(root)
    assert not a['passed']
    assert any('early_only-minus-noise_free' in name for name in a['failures'])


def test_reader_rejects_swapped_switch_inputs_and_artifact(tmp_path):
    root, result = manufactured_archive(tmp_path)
    data = dict(np.load(root/'h4-probe.npz'))
    data['switch_input_after'] += .01
    np.savez_compressed(root/'h4-probe.npz', **data)
    a = audit(root)
    assert not a['passed']
    assert 'artifact/h4-probe.npz' in a['failures']
    assert any('switch inputs' in name for name in a['failures'])


def test_reader_rejects_changed_parent_before_integration(tmp_path):
    root, _ = manufactured_archive(tmp_path)
    cfg = json.loads((root/'registration.json').read_text())
    (tmp_path/'parent'/'result.json').write_text('{"changed":true}')
    with pytest.raises(ValueError, match='Changed parent'):
        ww.run(root/'registration.json', tmp_path/'rejected')
    assert not (tmp_path/'rejected').exists()


def test_complete_driver_preserves_manufactured_parent_failure(tmp_path):
    archive, _ = manufactured_archive(tmp_path)
    root = tmp_path/'smoke'
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    proc = subprocess.run([sys.executable, '-m', 'benchmarks.stage_response.noise_input_window_execute',
                           '--protocol', str(archive/'registration.json'), '--output', str(root)],
                          cwd=ww.REPO, env=env, capture_output=True, text=True, timeout=90)
    assert proc.returncode == 0, proc.stdout+proc.stderr
    receipt = json.loads((root/'verification.json').read_text())
    assert receipt['complete'] and receipt['independent_audit_passed']
    assert not receipt['numerical_pass']
    assert not (root/'failure.json').exists()
    assert (root/'noise-input-window.png').exists()
