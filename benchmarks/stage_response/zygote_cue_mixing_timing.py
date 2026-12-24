"""Locate the appearance of the full polar reversal during the final 32-cell interval."""
import argparse
import time
import zipfile

import numpy as np

from embryo.regulation import RegulatoryNetwork
from embryo.reporting import write_json
from . import entry_cue_part_b as B
from .entry_cue_native_check import epoch
from .zygote_cue_mixing_fields import OUTPUT


CONDITIONS = (('m8', '0.05'), ('m10', '0.5'))
SAMPLE_SPACING = 0.05


def sampled_amounts(path, amounts, times, volumes, q, u, params, indices):
    """Stream contact matrices in overlapping blocks, keeping the shared RK4 knot."""
    blocks = []
    with zipfile.ZipFile(path) as archive, archive.open('graphs_31.npy') as stream:
        version = np.lib.format.read_magic(stream)
        headers = {(1, 0): np.lib.format.read_array_header_1_0,
                   (2, 0): np.lib.format.read_array_header_2_0}
        shape, fortran_order, dtype = headers[version](stream)
        if shape != (len(times), 32, 32) or fortran_order or dtype.kind != 'f':
            raise ValueError('Unexpected contact matrix format')
        row_bytes = 32 * 32 * dtype.itemsize
        previous = np.frombuffer(stream.read(row_bytes), dtype=dtype).reshape(1, 32, 32)
        for start in range(0, len(times) - 1, 1024):
            stop = min(start + 1024, len(times) - 1)
            raw = stream.read((stop - start) * row_bytes)
            following = np.frombuffer(raw, dtype=dtype).reshape(stop - start, 32, 32)
            graph = np.concatenate((previous, following))
            # Sample internal block edges only when starting the next block.
            end = stop + (stop == len(times) - 1)
            local = indices[(indices >= start) & (indices < end)] - start
            window = slice(start, stop + 1)
            amounts, recorded = epoch(np.ascontiguousarray(amounts), times[window], volumes[window],
                                      graph, q, u, params, local)
            blocks.append(recorded)
            previous = following[-1:].copy()
        if stream.read(1):
            raise ValueError('Unexpected extra data in contact matrices')
    return np.concatenate(blocks)


def timing(case, chemistry):
    folder = OUTPUT / case
    source = B.OUT / case
    result = B.read(folder / 'result.json')['anchors']
    birth, endpoint = result['last_cleavage'], result['t24']
    arm_names = [f'{rate}_pole_{side}_{amplitude}' for rate, amplitude in CONDITIONS
                 for side in ('plus', 'minus')]
    arm_indices = [birth['arm_index'][name] for name in arm_names]
    observation = B.read(sorted((source / 'observations').glob('step-*.json'))[-1])
    if observation['time'] != 24 or len(observation['ids']) != 32:
        raise ValueError('Expected the native 32-cell endpoint')
    params = np.array([chemistry[key] for key in
                       ('eta', 'theta', 'alpha', 'K', 'tau_g', 'tau_f', 'length_squared')])
    model = RegulatoryNetwork(np.eye(32), **{k: chemistry[k] for k in B.CHEM_KEYS})
    geometry_path = source / 'native-geometry.npz'
    with np.load(geometry_path) as geometry:
        times, volumes, ids = [geometry[name] for name in ('times_31', 'volumes_31', 'ids_31')]
        if ids.tolist() != observation['ids'] or times[0] != B.read(source / 'last_cleavage.json')['time']:
            raise ValueError('Native geometry and marker records disagree')
        order = [birth['addresses'].index(address) for address in observation['addresses']]
        first = np.asarray(birth['concentrations'])[arm_indices][:, :, order].transpose(1, 2, 0)
        species_scale = np.array([1., 1., chemistry['eta']])
        amounts = first * species_scale[:, None, None] * volumes[0, :, None]
        samples = np.arange(np.ceil(times[0] / SAMPLE_SPACING), 24 / SAMPLE_SPACING) * SAMPLE_SPACING
        indices = np.unique(np.r_[0, np.searchsorted(times, samples), len(times) - 1])
        records = sampled_amounts(geometry_path, amounts, times, volumes, np.asarray(observation['q']),
                                  np.asarray(observation['u']), params, indices)
    concentrations = records / (species_scale[None, :, None, None] * volumes[indices, None, :, None])
    states = concentrations.transpose(0, 3, 1, 2)
    labels = model.classify(states.reshape(len(indices), len(arm_names), -1), B.A.PRIMARY)
    endpoint_indices = [endpoint['arm_index'][name] for name in arm_names]
    target = np.asarray(endpoint['concentrations'])[endpoint_indices][:, :, order]
    error = float(np.max(abs(np.log(states[-1] / target))))
    for row, observation_index, arm_order in ((birth, 0, arm_indices), (endpoint, -1, endpoint_indices)):
        if not np.array_equal(labels[observation_index], np.asarray(row['labels'])[arm_order][:, order]):
            raise ValueError('Intermediate sample replay differs from the registered labels')
    if error > 1e-5:
        raise ValueError(f'Endpoint concentration discrepancy: {error}')
    plus_expected = np.array([1 if address[0] == '0' else -1 for address in observation['addresses']])
    scored = {}
    for i, (rate, amplitude) in enumerate(CONDITIONS):
        dose = birth['rows'][amplitude][rate]['dose_plus']
        expected = plus_expected * np.sign(dose)
        directed = (labels[:, 2*i] == expected) & (labels[:, 2*i + 1] == -expected)
        counts = directed.sum(axis=1)
        incomplete = np.flatnonzero(counts != 32)
        last_incomplete = int(incomplete[-1]) if len(incomplete) else -1
        first_full = last_incomplete + 1
        scored[f'{rate}_{amplitude}'] = {
            'last_incomplete': float(times[indices[last_incomplete]]) if len(incomplete) else None,
            'first_full_through_t24': float(times[indices[first_full]]) if first_full < len(indices) else None,
            'directional_counts': counts.tolist(),
        }
    return dict(case=case, times=times[indices].tolist(), conditions=scored, endpoint_log_error=error,
                source_sha256=B.sha(folder / 'result.json'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--wait', action='store_true')
    args = parser.parse_args()
    registry = B.read(B.REG)
    pending = [task['name'] for task in registry['tasks']]
    while pending:
        for case in pending.copy():
            folder = OUTPUT / case
            if (folder / 'result.json').is_file():
                target = folder / 'timing.json'
                if not target.exists():
                    data = timing(case, registry['chemistry'])
                    write_json(target, data)
                    print(case, {k: v['first_full_through_t24'] for k, v in data['conditions'].items()}, flush=True)
                pending.remove(case)
        if not args.wait or not pending:
            break
        if (B.OUT / 'failure.json').exists():
            raise RuntimeError('Developmental source failed')
        time.sleep(30)
