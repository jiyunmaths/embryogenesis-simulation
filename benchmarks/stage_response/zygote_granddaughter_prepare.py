"""Reconstruct and verify the 64-cell entry for the next 3D cleavage wave."""
import argparse
import os
import time

import numpy as np

from embryo.reporting import write_json
from . import zygote_persistence_moving as M


ROOT = M.ROOT.parent/'zygote-granddaughter-v1'
PROTOCOL = M.B.REPO/'docs/zygote_granddaughter_protocol.md'


def prepare(case):
    src = M.ROOT/case
    folder = ROOT/case
    folder.mkdir(parents=True, exist_ok=True)
    output = folder/'t36.npz'
    if (folder/'entry.json').is_file():
        if M.B.sha(output) != M.B.read(folder/'entry.json')['sha256']:
            raise ValueError('Reconstruction checksum mismatch')
        return
    sim = M.PersistenceGpu.resume(src/'moving-latest.npz', case)
    if sim.time != 33 or len(sim.ids) != 64 or sim.host.divisions:
        raise ValueError('Expected intact 64-cell source at t=33')
    start = time.monotonic()
    for step in range(sim.step_number+1,round(36/sim.config.dt)+1):
        sim.step()
        if step % round(.075/sim.config.dt) == 0:
            write_json(folder/'entry-progress.json',dict(time=sim.time,elapsed=time.monotonic()-start))
    s = M.B.read(src/'samples/sample-160.json')
    if sim.ids.tolist() != s['ids'] or [sim.addresses[int(i)] for i in sim.ids] != s['addresses']:
        raise ValueError('Changed living lineage order')
    r = sim.regulatory
    errors = {}
    for key, val in [('volumes',r.v),('conductance',r.g),('q',r.q),('u',r.u),('y2',r.concentrations(2))]:
        a,b = val.cpu().numpy(), np.array(s[key])
        errors[key] = float(abs(a-b).max())
        np.testing.assert_allclose(a,b,rtol=1e-10,atol=1e-12)
    sim.checkpoint(output)
    write_json(folder/'entry.json',dict(case=case,time=sim.time,sha256=M.B.sha(output),
               errors=errors,source_sha256=M.B.sha(src/'moving-latest.npz'),protocol=M.B.sha(PROTOCOL)))


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('cases',nargs='+',choices=M.CASES)
    args = p.parse_args()
    if os.environ.get('CUDA_VISIBLE_DEVICES') != M.B.read(M.B.REG)['gpu_uuid']:
        raise ValueError('Use the designated mechanics GPU')
    for case in args.cases:
        prepare(case)
