"""Separate saved-state startup audit; no embryo imports or simulation calls.

Checks exact preparation/clock/carry ancestry and recorded qualification gates.
It does not independently rerun mechanics or establish full-window acceptance.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import time

import numpy as np


def read(path):
    return json.loads(Path(path).read_text())


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def review(root):
    started = time.monotonic()
    p = read(root/'protocol.json'); c = p['config']
    phash = digest(root/'protocol.json')
    for file, expected in {**p['input_sha256'], **p['source_sha256']}.items():
        assert digest(file) == expected, file
    assert digest(p['source']) == p['source_checkpoint_sha256']
    q = read(root/'qualification.json')
    assert q['passed'] and q['protocol_sha256'] == phash
    assert len(q['prefixes']) == len(p['jobs']) == 8
    frozen = read(Path(c['frozen_root'])/'protocol.json')
    assert c['reference_length'] == frozen['reference_length']
    fj = {j['key']: j for j in frozen['jobs']}
    unchanged = ['phi', 'phase_carry', 'rounding', 'target', 'fate', 'polarity',
                 'ids', 'parents', 'due', 'event_audits', 'attribute_mode',
                 'attribute_schema', 'chemical_method', 'development_schema', 'precision_arm']
    results = []; evidence = {}
    with np.load(p['source'], allow_pickle=False) as z:
        source = {name: z[name] for name in unchanged + ['activator','inhibitor','chemical_correction']}
        meta = json.loads(str(z['metadata']))
    for job in p['jobs']:
        folder = root/job['key']; report = read(folder/'prefix.json')
        assert report['passed'] and report['job'] == job['key']
        assert report['protocol_sha256'] == phash
        assert report['exact_restart_steps'] == c['prefix_steps'] == 8
        assert report['polarity_graph_unchanged'] and report['contact_mask_unchanged']
        assert set(report['errors']) == set(p['prefix_limits'])
        assert all(np.isfinite(v) and 0 <= v <= p['prefix_limits'][k] for k,v in report['errors'].items())
        path = folder/'prepared.npz'
        evidence[str(path)] = digest(path)
        assert evidence[str(path)] == report['prepared_sha256']
        f = fj[job['frozen_key']]
        assert job['initial'] == f['initial'] and job['initial_delta'] == f['delta']
        assert (f['history'],f['branch'],f['age'],f['clock'],f['law'],f['start']) == (
            c['history'],c['branch'],c['origin'],'fine',job['law'],job['start'])
        with np.load(path, allow_pickle=False) as z:
            for name in unchanged:
                np.testing.assert_array_equal(z[name], source[name], err_msg=job['key']+':'+name)
            assert str(z['numerical_backend']) == 'optimized-mature-contact-transport-v1'
            assert json.loads(str(z['transport_spec'])) == dict(law=job['law'], reference_length=c['reference_length'])
            assert json.loads(str(z['backend_provenance'])) == p['backend_provenance']
            assert json.loads(str(z['transport_adapter_provenance'])) == p['adapter_provenance']
            assert json.loads(str(z['backend_origin']))['source_sha256'] == p['source_checkpoint_sha256']
            w = json.loads(str(z['withdrawal']))
            assert w['duration'] == 0 and w['final_scale'] == 1 and w['origin'] == c['origin']
            m = json.loads(str(z['metadata']))
            for key in ['time','next_id','initial_volume','lineage','rng','fate_rng','signal_rng','divisions','graph_events']:
                assert m[key] == meta[key], key
            expected = dict(meta['config'], dt=job['dt'],
                steps=round((c['origin']+c['duration'])/job['dt']),
                save_every=round(c['sample_interval']/job['dt']))
            assert m['config'] == expected
            assert m['step_number'] == round(c['origin']/job['dt'])
            np.testing.assert_array_equal(np.stack((z['activator'], z['inhibitor'])), job['initial'])
            if job['start'] == 'inherited':
                for name in ('activator','inhibitor','chemical_correction'):
                    np.testing.assert_array_equal(z[name], source[name])
            else:
                np.testing.assert_array_equal(z['chemical_correction'], np.zeros((2,16)))
                # Independently recreate the registered equal-amount probe.
                v = np.array(f['volumes']); ids = np.array(f['ids'])
                u = np.exp(.001*np.sin((ids[None,:]+1)*np.sqrt(2)+np.array([[0.],[1.]])))
                u *= v.sum()/(u@v)[:,None]
                np.testing.assert_allclose(u, job['initial'], atol=5e-16, rtol=0)
                np.testing.assert_allclose(u@v, np.repeat(v.sum(),2), atol=2e-14, rtol=0)
        evidence[str(folder/'prefix.json')] = digest(folder/'prefix.json')
        results.append(dict(job=job['key'], exact_nonchemical_source=True,
            chemical_preparation_correct=True, same_start_retiming=True, recorded_prefix_passed=True))
    return dict(passed=True, reviewed_utc=datetime.now(timezone.utc).isoformat(),
        protocol_sha256=phash, reviewer_source_sha256=digest(__file__),
        preparations=results, evidence_sha256=evidence, seconds=time.monotonic()-started,
        independent_mechanics_rerun=False, full_window_scientific_acceptance=False,
        scope='Exact saved preparation ancestry and recorded prefix/restart gates only')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    result = review(args.root)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ['passed','seconds','full_window_scientific_acceptance']}))
