"""Source-only registration/provenance checks; no new science or root solves."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import numpy as np

from benchmarks.stage_response.communication_identity import REPO, sha, source_names, stage_config, write


def reference_qualified(label, result, audit, verification):
    if label == 'state_map':
        # This older immutable receipt predates the explicit qualified field.
        # Require its actual root/stability and replay gates, not a fallback
        # that would accept arbitrary missing qualification metadata.
        return bool(result['complete'] and result['numerical_pass'] and audit['passed']
            and verification['passed'] and verification['scientific_replay_exact']
            and verification['live_and_snapshot_hashes_match'])
    return bool(result['complete'] and result['numerical_pass'] and audit['qualified']
                and verification['passed'])


def precheck(protocol, output):
    started = time.perf_counter(); protocol = Path(protocol)
    cfg = json.loads(protocol.read_text()); checks = []
    def check(name, okay, detail=None):
        checks.append(dict(name=name, value=float(not okay), limit=0.,
                           passed=bool(okay), detail=detail))
    inventories = {}
    for label, ref in cfg['references'].items():
        root = Path(ref['root']); pins = dict(ref['hashes'])
        if 'manifest.json' in pins:
            manifest = json.loads((root/'manifest.json').read_text())['files']
            for name, item in manifest.items():
                expected = item['sha256'] if isinstance(item, dict) else item
                if name in pins and pins[name] != expected:
                    raise ValueError('Conflicting registered parent pin: '+label+'/'+name)
                pins[name] = expected
        failures = []
        for name, expected in pins.items():
            relative = Path(name)
            if relative.is_absolute() or '..' in relative.parts:
                raise ValueError('Unsafe parent-relative name')
            path = root/relative
            if not path.is_file() or sha(path) != expected: failures.append(name)
        check('parent_inventory/'+label, not failures, failures)
        inventories[label] = dict(root=str(root), unique_files=len(pins),
            manifest_entries=len(manifest) if 'manifest.json' in ref['hashes'] else 0,
            manifest_sha256=ref['hashes'].get('manifest.json'))
        result = json.loads((root/'result.json').read_text())
        audit = json.loads((root/'independent_audit.json').read_text())
        verification = json.loads((root/'verification.json').read_text())
        check('parent_complete/'+label, result.get('complete', True))
        check('parent_audit/'+label, reference_qualified(label,result,audit,verification))
        check('parent_verified/'+label, verification['passed'])
    fresh_root = Path(cfg['references']['fresh']['root'])
    endogenous_root = Path(cfg['references']['endogenous']['root'])
    old_f = json.loads((fresh_root/'registration.json').read_text())
    old_e = json.loads((endogenous_root/'registration.json').read_text())
    for name in ('parameters','ligand_parameters','initial_cell','common_signal'):
        check('unchanged/'+name, cfg[name] == old_f[name] == old_e[name])
    for name in ('cells','populations','conditions','omega','fine_step','coarse_factor',
                 'noise_stop','duration','sample_interval','readout_times','readout_window',
                 'initial_ligand','batches'):
        check('formation_source_contract/'+name, cfg['formation'][name] == old_f['formation'][name])
    check('four_formation_contexts', cfg['formation']['contexts'] == ['shared','local','autocrine','common'])
    check('undivided_only', cfg['causal']['counts'] == ['undivided'])
    check('fixed_existing_floor', cfg['causal']['signal_floor'] == old_f['garden']['garden_signals']['low'])
    check('constant_transport', cfg['formation']['edge_conductance'] == cfg['causal']['diffusivity'] == old_e['diffusivity'])
    check('four_causal_modes', cfg['causal']['mechanism_modes'] ==
        ['local_replay','local_mean_replay','local_floor_replay','shared_replay'])
    check('maximum_paths', 2*cfg['causal']['populations']*4*len(cfg['causal']['solvers']) == cfg['causal']['maximum_case_paths'] == 384)
    for name in ('cells','populations','segments','duration','readout_times','readout_window','solvers'):
        check('causal_source_contract/'+name, cfg['causal'][name] == old_e[name])
    with np.load(endogenous_root/'initial.npz', allow_pickle=False) as data: initial = dict(data)
    check('source_shape', initial['x'].shape == (2,24,16,4) and initial['F'].shape == (2,24,16))
    check('source_capacities', np.array_equal(initial['capacities'], np.ones(16)))
    check('source_stable_N', np.array_equal((initial['stable_codes'] == 0).sum((1,2)), [143,143]))
    check('source_stable_G', np.array_equal((initial['stable_codes'] == 1).sum((1,2)), [50,50]))
    check('source_no_wash', sha(endogenous_root/'initial.npz') == sha(fresh_root/'initial.npz'))
    old_live = {}
    for label, root in [('fresh',fresh_root),('endogenous',endogenous_root)]:
        frozen = json.loads((root/'sources.json').read_text())
        failures = [name for name, expected in frozen.items() if sha(REPO/name) != expected]
        check('prior_frozen_sources/'+label, not failures, failures)
        old_live[label] = len(frozen)
    from embryo.communication_formation import validate as validate_formation
    from embryo.ligand_context_mechanism import validate as validate_causal
    validate_formation(stage_config(cfg,'formation')); validate_causal(stage_config(cfg,'causal'))
    check('source_structure_validators', True)
    check('single_thread_resource_bound', cfg['resources'] == dict(workers=4,
        threads_per_worker=1,address_space_per_worker_gib=8))
    sources = {name: sha(REPO/name) for name in source_names(include_receipt=False)}
    result = dict(version='communication-identity-precheck-v1', passed=all(x['passed'] for x in checks),
        checks=checks, protocol_sha256=sha(protocol), scientific_source_hashes=sources,
        reference_pins={name: spec['hashes'] for name,spec in cfg['references'].items()},
        parent_inventories=inventories, prior_frozen_source_counts=old_live,
        new_integrations=0,new_root_searches=0,elapsed_seconds=time.perf_counter()-started,
        scope='Source-only inspection of prior qualified endpoints and immutable inventories. No new formation, donor/receiver continuation or root search. Prior low-ligand observations are exploratory design inputs, not blind forecasts.')
    write(output,result)
    if not result['passed']: raise ValueError('Source-only precheck failed')
    return result


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol',default=str(REPO/'docs/communication_identity_protocol.json'))
    parser.add_argument('--output',default=str(REPO/'docs/communication_identity_precheck.json'))
    args=parser.parse_args()
    result=precheck(args.protocol,args.output)
    print(json.dumps(dict(passed=result['passed'],checks=len(result['checks']),
                         seconds=result['elapsed_seconds'],parents=result['parent_inventories'])))
