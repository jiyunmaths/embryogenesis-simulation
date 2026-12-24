"""Bound GPU memory only during the lossless row copy at a division."""
import json
from pathlib import Path
import traceback
from types import FunctionType

import numpy as np
import torch

from embryo.reporting import write_json
from . import zygote_wave_workspace as compact
from . import zygote_wave_workspace_check as checks
from .zygote_granddaughter_width import FOLDER, PROTOCOL, WIDTH, archived_arrays, grid, score

BACKEND = 'granddaughter-streamed-host-staged-birth-v1'
W = compact.W


def provenance():
    return dict(backend=BACKEND, parent=compact.provenance(), source=W.M.B.sha(Path(__file__)))


class HostCarryRows:
    """Provide the original abscission routine's one boolean selection from RAM."""

    def __init__(self, carry):
        self.device = carry.device
        self.rows = carry.cpu()

    def __getitem__(self, mask):
        return self.rows[mask.cpu()].to(self.device)


class StagedWave(compact.CompactWave):
    numerical_backend = BACKEND

    def _complete_division(self, *args, **kwargs):
        # The mother has already partitioned her carry into the two argument rows.
        # Abscission reads the other rows once, then replaces this with a CUDA tensor.
        self.phase_carry = HostCarryRows(self.phase_carry)
        super()._complete_division(*args, **kwargs)
        if not isinstance(self.phase_carry, torch.Tensor) or not self.phase_carry.is_cuda:
            raise RuntimeError('Phase carry did not return to the GPU after division')

    def checkpoint(self, path):
        fn = W.M.memory.MemoryProliferationGpu.checkpoint
        FunctionType(fn.__code__, dict(fn.__globals__, BACKEND=BACKEND, provenance=provenance))(self, path)

    @classmethod
    def load(cls, path, case):
        with np.load(path) as data:
            tag = str(data['numerical_backend'])
        if tag in (compact.BACKEND, W.BACKEND):
            sim = compact.CompactWave.load(path, case)
            sim.__class__ = cls
            return sim
        if tag != BACKEND:
            raise ValueError('Unknown division staging checkpoint')
        fn = W.M.memory.MemoryProliferationGpu.restore.__func__
        sim = FunctionType(fn.__code__, dict(fn.__globals__, BACKEND=BACKEND, provenance=provenance))(cls, path, 'cuda:0')
        sim.frame = W.M.cleavage_frame('oblique')
        if sim.post_spec['case'] != case:
            raise ValueError('Wrong division staging case')
        return sim


@torch.inference_mode()
def check_maximum_copy():
    """Exercise the exact allocation sizes and row order of the final 144³ division."""
    n = 127
    side = grid.GRID
    device = torch.device('cuda:0')
    shape = (n, side, side, side)
    phi = torch.empty(shape, dtype=torch.float32, device=device)
    carry = torch.empty_like(phi, dtype=torch.float64)
    labels = torch.arange(n, device=device)[:, None, None, None]
    phi.copy_(labels)
    carry.copy_(labels)
    daughters = torch.empty_like(phi[:2])
    daughter_carry = torch.empty_like(carry[:2])
    daughters[0].fill_(n)
    daughters[1].fill_(n+1)
    daughter_carry.copy_(daughters)
    mid = n//2
    keep = torch.arange(n, device=device) != mid
    staged = HostCarryRows(carry)
    del carry
    torch.cuda.empty_cache()
    torch.cuda.reset_peak_memory_stats()
    phi = torch.cat((phi[keep], daughters))
    carry = torch.cat((staged[keep], daughter_carry))
    expected = [i for i in range(n) if i != mid] + [n, n+1]
    for i, label in enumerate(expected):
        if not bool(((phi[i] == label) & (carry[i] == label)).all()):
            raise ValueError('Final division copy lost or reordered rows')
    return dict(grid=side, before=n, after=len(carry), every_voxel_equal=True,
                peak_gpu_allocated_bytes=torch.cuda.max_memory_allocated())


def run():
    out = FOLDER/'birth-staging'
    out.mkdir(exist_ok=True)
    proof = out/'qualification.json'
    if not proof.exists():
        checks.run(StagedWave, 'birth-staging/fixture.json')
        torch.cuda.empty_cache()
        max_copy = check_maximum_copy()
        write_json(proof, dict(backend=provenance(), fixture=W.M.B.read(out/'fixture.json'),
                               full_grid_copy=max_copy))
    if W.M.B.read(proof)['backend'] != provenance():
        raise ValueError('Wrong staged division qualification')
    if (FOLDER/'error.json').exists() and not (out/'original-memory-stop.json').exists():
        (FOLDER/'error.json').rename(out/'original-memory-stop.json')
    with np.load(FOLDER/'latest.npz') as z:
        time = json.loads(str(z['metadata']))['time']
    attempt = out/f'from-{time:g}'
    attempt.mkdir(exist_ok=True)
    archive = FOLDER/'geometry'
    before = {p.name:archived_arrays(p) for p in archive.glob('*.npz')}
    write_json(attempt/'start.json', dict(time=time, checkpoint_sha256=W.M.B.sha(FOLDER/'latest.npz'),
               backend=provenance(), previous={k:v for k,v in before.items()}))
    try:
        if not (archive/'complete.json').exists():
            grid.run(FOLDER, PROTOCOL, WIDTH, wave_class=StagedWave)
    finally:
        diff = sorted(name for name, values in before.items() if archived_arrays(archive/name) != values)
        write_json(attempt/'comparison.json', dict(existing_records=len(before), differences=diff))
        if diff:
            raise ValueError('Staged division changed archived geometry or chemistry')
    score.run(FOLDER, PROTOCOL)


if __name__ == '__main__':
    try:
        run()
    except Exception:
        write_json(FOLDER/'birth-staging-error.json', dict(traceback=traceback.format_exc()))
        raise
