"""Manufactured matched-source interventions and independent audit fixtures."""
import json
import os
import subprocess
import sys

import numpy as np
import pytest

from benchmarks.stage_response import host_secretion_feedback as hh
from benchmarks.stage_response.host_secretion_feedback_audit import audit
from benchmarks.stage_response.host_secretion_feedback_execute import execute
from benchmarks.stage_response.noise_host_input_cross import reference_host
from embryo.noise_formation import ligand_production


CFG = json.loads((hh.REPO/'docs/host_secretion_feedback_protocol.json').read_text())


def fixture():
    cfg = dict(CFG, cells=6, subset_size=3, start_time=1., duration=2., readout_times=[2.],
               parent_readout_times=[1., 2.], readout_window=.5)
    x = np.empty((2, 2, 2, 3, 8, 4))
    x[...] = [.01, 1.8, .2, .2]
    F = np.full(x.shape[:-1], .066)
    left = np.broadcast_to((np.arange(8)-1) % 8, F.shape).copy()
    right = np.broadcast_to((np.arange(8)+1) % 8, F.shape).copy()
    parent = dict(ref_x=x, ref_F=F, ref_alive=np.ones(F.shape, bool), ref_left=left, ref_right=right,
                  sites=np.tile([2, 4, 0], (2, 3, 1)), ids=np.arange(3))
    host = reference_host(x, parent['sites'], vector=True)
    ref = dict(times=np.array([1., 2.]), state=np.repeat(x[None], 2, axis=0), ligand=np.repeat(F[None], 2, axis=0))
    probe = dict(times=np.array([1., 2.]), state=np.repeat(np.repeat(host[:1], 4, axis=0)[None], 2, axis=0))
    probe['state'][:, 2] = [1.95, .05, 1.5, .6]
    probe['switch_state'] = probe['state'][0].copy()
    probe['window_GN'] = probe['state'][..., :2].copy()
    return cfg, parent, ref, probe, hh.make_initial(cfg, parent, ref, probe)


def test_transplant_matches_every_experimental_state_and_preserves_ligand():
    cfg, parent, ref, probe, initial = fixture()
    for k in ('x', 'F', 'left', 'right', 'alive'):
        assert np.array_equal(initial[k][1], initial[k][2])
    assert np.array_equal(initial['F'][0], initial['F'][1])
    mask = initial['host_mask']
    assert np.array_equal(initial['x'][1][~mask], initial['x'][0][~mask])
    assert np.array_equal(initial['x'][0], ref['state'][0, 1])
    assert np.array_equal(reference_host(initial['x'], initial['sites'], True)[1], probe['state'][0, 2])


def test_only_replayed_host_source_is_overridden_and_amount_is_accounted():
    cfg, _, _, _, initial = fixture()
    tissue = hh.FeedbackTissue(cfg, initial, 2)
    before = tissue.F.copy()
    q = ligand_production(cfg['ligand_parameters'], tissue.x[..., 1])
    expected = q.copy()
    expected[1] = np.where(initial['host_mask'], q[0], q[1])
    tissue.step()
    exchange = cfg['edge_conductance']*(np.take_along_axis(before, initial['left'], -1)+np.take_along_axis(before, initial['right'], -1)-2*before)
    assert np.array_equal(tissue.F, before+(expected-cfg['ligand_parameters']['kdf']*before+exchange)*tissue.dt)
    assert np.array_equal(tissue.F[0], tissue.F[1])
    assert not np.array_equal(tissue.F[1], tissue.F[2])
    assert tissue.max_environment == 0 and tissue.max_source_mapping == 0
    residual = (tissue.F*initial['alive']).sum(-1)-tissue.reference-tissue.production+tissue.loss
    assert np.abs(residual).max() < 1e-14
    assert (tissue.override[1] > 0).all()
    assert not tissue.override[[0, 2]].any()


def test_source_feedback_propagates_to_neighbor_ligand_and_chemistry():
    cfg, _, _, _, initial = fixture()
    tissue = hh.FeedbackTissue(cfg, initial, 2)
    for _ in range(50):
        tissue.step()
    nonhost = ~initial['host_mask']
    assert (np.abs(tissue.F[2]-tissue.F[1])*nonhost).max() > 0
    assert (np.abs(tissue.x[2]-tissue.x[1])*nonhost[..., None]).max() > 0
    assert tissue.max_environment == 0.
    assert tissue.max_budget < 1e-12
    assert tissue.max_transport < 1e-12


def test_native_profile_transplant_makes_all_three_branches_identical():
    cfg, _, _, _, initial = fixture()
    initial['x'][1:] = initial['x'][0]
    tissue = hh.FeedbackTissue(cfg, initial, 2)
    for _ in range(50):
        tissue.step()
    assert np.array_equal(tissue.x[0], tissue.x[1]) and np.array_equal(tissue.x[1], tissue.x[2])
    assert np.array_equal(tissue.F[0], tissue.F[2])
    assert not tissue.override.any()


def test_signed_contrasts_and_nulls():
    values = np.zeros((3, 3), int)
    values[1] = 1
    assert hh.contrast(CFG, values)['mean'] == -1
    assert hh.contrast(CFG, values)['criterion_met']
    assert hh.contrast(CFG, 1-values)['mean'] == 1
    assert not hh.contrast(CFG, np.zeros_like(values))['criterion_met']


def manufactured_archive(tmp_path):
    cfg, parent, ref, probe, _ = fixture()
    root, pr = tmp_path/'study', tmp_path/'parent'
    root.mkdir()
    (root/'source').mkdir()
    pr.mkdir()
    np.savez_compressed(pr/'initial.npz', **parent)
    hh.write_json(pr/'registration.json', dict(cfg, switch_time=cfg['start_time'], readout_times=cfg['parent_readout_times']))
    hh.write_json(pr/'result.json', dict(numerical_pass=True))
    outputs, initials, parents = {}, {}, {}
    for name, spec in cfg['variants'].items():
        initial = hh.make_initial(cfg, parent, ref, probe)
        tissue = hh.FeedbackTissue(cfg, initial, spec['factor'])
        for _ in range(round((cfg['duration']-cfg['start_time'])/tissue.dt)):
            tissue.step()
        data = tissue.finish()
        oldref = {k: v.copy() for k, v in ref.items()}
        oldprobe = {k: v.copy() for k, v in probe.items()}
        oldref['state'][1] = data['state'][0, 0]
        oldref['ligand'][1] = data['ligand'][0, 0]
        oldprobe['state'][1, 2] = reference_host(data['state'][0], initial['sites'], True)[1]
        oldprobe['window_GN'][1, 2] = reference_host(data['window_GN'][0], initial['sites'], True)[1]
        initials[name], outputs[name] = initial, data
        parents[name] = dict(reference=oldref, probe=oldprobe)
        np.savez_compressed(pr/(name+'-reference.npz'), **oldref)
        np.savez_compressed(pr/(name+'-probe.npz'), **oldprobe)
        np.savez_compressed(root/(name+'-initial.npz'), **initial)
        np.savez_compressed(root/(name+'.npz'), **data)
    cfg['parent'] = dict(root=str(pr), hashes={p.name: hh.sha(p) for p in pr.iterdir()})
    hh.write_json(root/'registration.json', cfg)
    hh.write_json(root/'sources.json', {})
    result = hh.summarize(cfg, initials, outputs, parents)
    result.update(protocol_sha256=hh.sha(root/'registration.json'), artifact_hashes={p.name: hh.sha(p) for p in root.glob('*.npz')})
    hh.write_json(root/'result.json', result)
    return root, result


def test_independent_reader_reconstructs_full_manufactured_study(tmp_path):
    root, result = manufactured_archive(tmp_path)
    assert result['numerical_pass']
    a = audit(root)
    assert a['passed'], a['failures']


def test_reader_rejects_false_profile_contrast(tmp_path):
    root, result = manufactured_archive(tmp_path)
    rec = result['rows']['h4'][0]['times']['2.0']['contrasts']['enclosed/G_dominant']
    rec['criterion_met'] = not rec['criterion_met']
    hh.write_json(root/'result.json', result)
    a = audit(root)
    assert not a['passed'] and any('contrast/enclosed/G_dominant' in f for f in a['failures'])


def test_reader_rejects_changed_source_and_ligand_update(tmp_path):
    root, _ = manufactured_archive(tmp_path)
    data = dict(np.load(root/'h4.npz'))
    data['used_source'][:, 2] += .001
    np.savez_compressed(root/'h4.npz', **data)
    a = audit(root)
    assert not a['passed']
    assert 'artifact/h4.npz' in a['failures'] and 'h4/sampled sources' in a['failures']


def test_changed_parent_rejected_before_output_creation(tmp_path):
    root, _ = manufactured_archive(tmp_path)
    (tmp_path/'parent'/'result.json').write_text('{"numerical_pass":false}')
    with pytest.raises(ValueError, match='Changed parent'):
        hh.run(root/'registration.json', tmp_path/'rejected')
    assert not (tmp_path/'rejected').exists()


def test_driver_completes_exact_parent_and_audit(tmp_path):
    archive, _ = manufactured_archive(tmp_path)
    root = tmp_path/'smoke'
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    p = subprocess.run([sys.executable, '-m', 'benchmarks.stage_response.host_secretion_feedback_execute',
                        '--protocol', str(archive/'registration.json'), '--output', str(root)],
                       cwd=hh.REPO, env=env, capture_output=True, text=True, timeout=90)
    assert p.returncode == 0, p.stdout+p.stderr
    receipt = json.loads((root/'verification.json').read_text())
    assert receipt['complete'] and receipt['numerical_pass'] and receipt['independent_audit_passed']
    assert (root/'host-secretion-feedback.png').exists()
    assert not (root/'failure.json').exists()
    before = {p.name: hh.sha(p) for p in root.iterdir() if p.is_file()}
    with pytest.raises(FileExistsError):
        execute(archive/'registration.json', root)
    assert before == {p.name: hh.sha(p) for p in root.iterdir() if p.is_file()}


def test_driver_retains_registered_numerical_failure(tmp_path):
    archive, _ = manufactured_archive(tmp_path)
    cfg = json.loads((archive/'registration.json').read_text())
    cfg['limits']['relative_ligand_budget'] = 0.
    hh.write_json(archive/'strict.json', cfg)
    root = tmp_path/'strict'
    execute(archive/'strict.json', root)
    receipt = json.loads((root/'verification.json').read_text())
    assert receipt['complete'] and receipt['independent_audit_passed']
    assert not receipt['numerical_pass']
