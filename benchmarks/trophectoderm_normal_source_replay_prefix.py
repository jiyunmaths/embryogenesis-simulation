"""Audit a matched source replay with native integration before compaction."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from unittest.mock import patch

import torch

from benchmarks import trophectoderm_normal_source_replay as replay


class NativePrefixCavity(replay.NormalSourceCavity):
    def integrate(self, net, y0, t, dt, sample_step, clock):
        if t >= replay.layer.T_C:
            return super().integrate(net, y0, t, dt, sample_step, clock)

        target = self.source[len(self.budget)]
        if (round(t, 8), round(t + dt, 8), list(self.grn_addresses)) != (
                target['start'], target['end'], target['addresses']):
            raise ValueError('Mismatched pre-compaction interval')
        if any(x != 1. for x in target['role_weights']):
            raise ValueError('The two source layouts differ before compaction')
        mode, self.mode = self.mode, 'native'
        try:
            result = super().integrate(net, y0, t, dt, sample_step, clock)
        finally:
            self.mode = mode
        row = self.budget[-1]
        row.pop('source')
        row.pop('role_weights')
        row.update(target=target['amount'], error=abs(row['amount'] - target['amount']))
        return result


def run(donor_path, out, mode, device):
    donor_payload = donor_path.read_bytes()
    donor = json.loads(donor_payload)
    seed = donor['job']['seed']
    dt = replay.FINE_DT
    out.mkdir(parents=True, exist_ok=True)
    files = (Path(__file__), Path(replay.__file__), Path(replay.matched.__file__),
             replay.layer.ROOT / 'docs/trophectoderm_normal_source_replay_prefix_protocol.md')
    pins = {str(p): sha256(p.read_bytes()).hexdigest() for p in files}
    pins[str(donor_path)] = sha256(donor_payload).hexdigest()
    with (out / f'{mode}-registration.json').open('x') as record:
        json.dump(dict(seed=seed, dt=dt, mode=mode, device=device, pins=pins), record, indent=2)
    torch.set_num_threads(1)
    with patch.object(replay, 'NormalSourceCavity', NativePrefixCavity):
        result = replay.simulate(seed, mode, device, donor['budget'], dt)
    with (out / f'{seed}-{mode}.json').open('x') as record:
        json.dump(result, record, allow_nan=False)
    print(dict(seed=seed, mode=mode, clean=replay.clean(result), budget=replay.budget_matches(result),
               sham=replay.sham_matches(donor, result, dt) if mode == 'replay' else None), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('donor_path', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--mode', choices=('replay', 'icm_biased'), required=True)
    parser.add_argument('--device', required=True)
    run(**vars(parser.parse_args()))
