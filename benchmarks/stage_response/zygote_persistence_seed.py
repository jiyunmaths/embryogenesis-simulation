"""Reconstruct the original t=24 phase fields and verify the saved endpoint."""
import argparse
import fcntl
import os
import time
import traceback

import numpy as np
import torch

from embryo.entry_cue_gpu import EntryCueGpu
from embryo.reporting import write_json
from . import entry_cue_part_b as B


ROOT = B.ROOT / 'benchmarks/zygote-profile-persistence-v1'
CASES = ('oblique_fine', 'oblique_refined')
PROTOCOL = B.REPO / 'docs/zygote_profile_persistence_protocol.md'


def prepare(case):
    folder = ROOT / case
    folder.mkdir(parents=True, exist_ok=True)
    source = B.OUT / case
    with (folder / 'prepare.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if (folder / 'seed.json').is_file():
            return
        reg = B.read(B.REG)
        if any(B.sha(B.REPO / p) != digest for p, digest in reg['sources'].items()):
            raise ValueError('Original Part B source fingerprint changed')
        sim = EntryCueGpu.restore(source / 'latest.npz')
        stop = round(24 / sim.config.dt)
        if sim.time != 18. or sim.fresh_spec['orientation'] != 'oblique':
            raise ValueError('Unexpected source checkpoint')
        last_update = 0.
        while sim.step_number < stop:
            sim.step()
            if time.monotonic() - last_update > 30:
                write_json(folder / 'prepare-progress.json', dict(time=sim.time, updated=B.now()))
                last_update = time.monotonic()
        sim.audit()
        reference = B.read(source / 'observations' / f'step-{stop:06d}.json')
        if reference['time'] != sim.time or sim.ids.tolist() != reference['ids'] or (
                [sim.addresses[i] for i in sim.ids] != reference['addresses'] or sim.host.divisions):
            raise ValueError('Endpoint schedule differs from saved development')
        r = sim.regulatory
        def distance(array, key):
            return float(np.max(np.abs(array.cpu().numpy() - np.asarray(reference[key]))))
        errors = dict(volume=distance(r.v, 'volumes'), conductance=distance(r.g, 'conductance'),
                      q=distance(r.q, 'q'), u=distance(r.u, 'u'), polarity=distance(sim.polarity, 'polarity'),
                      concentrations=float(np.max(abs(np.log(r.concentrations(2).cpu().numpy() /
                          np.asarray(reference['paths']['2']['concentrations']))))))
        if max(errors.values()) > 1e-8:
            raise ValueError(f'Original t=24 reproduction failed: {errors}')
        file = folder / 't24.npz'
        sim.checkpoint(file)
        write_json(folder / 'seed.json', dict(case=case, time=sim.time, endpoint_errors=errors,
                   checkpoint_sha256=B.sha(file), original_checkpoint=B.sha(source / 'latest.npz'),
                   reference_sha256=B.sha(source / 'observations' / f'step-{stop:06d}.json'),
                   protocol_sha256=B.sha(PROTOCOL), gpu=os.environ.get('CUDA_VISIBLE_DEVICES'), saved=B.now()))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    case = parser.parse_args().case
    try:
        with torch.inference_mode():
            prepare(case)
    except Exception:
        write_json(ROOT / case / 'prepare-failure.json', dict(time=B.now(), error=traceback.format_exc()))
        raise
