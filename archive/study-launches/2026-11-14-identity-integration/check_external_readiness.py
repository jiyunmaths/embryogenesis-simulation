"""Check prerequisite guards without opening reserved outcomes or fitting."""
from copy import deepcopy
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from benchmarks.stage_response.identity_observation import comparison_readiness


def sha(path):
    with Path(path).open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def main():
    cfg_path = REPO/'docs/identity_observation_protocol.json'
    config = json.loads(cfg_path.read_text())
    original = comparison_readiness(config)
    expected = ['shared_readout_and_error_law', 'independently_justified_starting_ensemble',
                'physical_time_conversion', 'drug_to_signal_intervention']
    assert original['missing_inputs'] == expected
    assert not original['ready'] and not original['empirical_circuit_scoring_permitted']
    checks = [dict(name='four_missing_inputs_exact', passed=True),
              dict(name='unsupported_empirical_scoring_rejected', passed=True)]
    # Manufactured completeness is not a justified measurement mapping.
    fake = deepcopy(config)
    fake['comparison']['prerequisites'] = {name: 'manufactured placeholder' for name in expected}
    result = comparison_readiness(fake)
    assert not result['ready'] and not result['empirical_circuit_scoring_permitted']
    assert result['status'] == 'requires_concrete_comparison_registration'
    checks.append(dict(name='arbitrary_placeholder_inputs_cannot_authorize_scoring', passed=True))
    source = REPO/'benchmarks/stage_response/identity_observation.py'
    report = dict(version='identity-integration-experimental-readiness-v1',
                  passed=True, prerequisite_guard_passed=True,
                  experimental_prediction_ready=False, missing_inputs=expected,
                  checks=checks, consumed_hashes={str(cfg_path.relative_to(REPO)): sha(cfg_path),
                                                str(source.relative_to(REPO)): sha(source)},
                  experimental_data_files_opened=0, reserved_outcomes_opened=False,
                  new_integrations=0, new_fits=0,
                  scope='Current inputs are absent; guard behavior is verified. No experimental model ranking or prediction is performed.')
    dest = Path(__file__).with_name('experimental_readiness.json')
    with dest.open('x') as handle:
        json.dump(report, handle, indent=2, allow_nan=False); handle.write('\n')
    print(json.dumps(report))


if __name__ == '__main__':
    main()
