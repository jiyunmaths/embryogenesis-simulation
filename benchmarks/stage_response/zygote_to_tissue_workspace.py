"""Tiled force inputs for the registered NANOG-dependent adhesion law."""
import ctypes
from functools import lru_cache
import hashlib
import os
from pathlib import Path
import subprocess
from types import FunctionType

import torch

from embryo.moving_cue_gpu import speed
from . import zygote_wave_workspace as compact


@lru_cache(maxsize=1)
def library():
    source = Path(__file__).with_suffix('.cu')
    key = hashlib.sha256(source.read_bytes() + repr(speed.FLAGS).encode()
                         + subprocess.check_output(['nvcc', '--version'])).hexdigest()[:20]
    cache = compact.W.M.B.REPO/'outputs/cuda-kernel-cache'
    cache.mkdir(parents=True, exist_ok=True)
    binary = cache/f'zygote-to-tissue-workspace-{key}.so'
    if not binary.exists():
        temporary = binary.with_suffix(f'.{os.getpid()}.so')
        subprocess.run(['nvcc', *speed.FLAGS, str(source), '-o', str(temporary)], check=True)
        temporary.replace(binary)
    lib = ctypes.CDLL(str(binary))
    ptr, integer, real = ctypes.c_void_p, ctypes.c_int, ctypes.c_double
    lib.tissue_weighted_sum.argtypes = [ptr]*3 + [integer, integer, ptr]
    lib.tissue_expand_modulated.argtypes = [ptr]*7 + [integer, integer, real, real, ptr]
    for fn in (lib.tissue_weighted_sum, lib.tissue_expand_modulated):
        fn.restype = integer
    return lib


def force_inputs(shell_sum, response, adhesion, beta):
    return shell_sum, adhesion, response, beta


def run_tiles(force, tensors, scalars):
    fields, squares, (shell_sum, adhesion, response, beta) = tensors[:3]
    if beta==0.:
        compact.tile_force(force, [fields, squares, (shell_sum, adhesion), *tensors[3:]], scalars)
        return
    # Use the same float32 shell product as the original workspace.
    weighted = torch.empty_like(shell_sum)
    invoke = compact.invoke
    lib = library()
    size = fields[0].numel()
    invoke(lib.tissue_weighted_sum, (fields, response, weighted), (size, len(fields)))
    excluded = torch.empty_like(fields[:compact.TILE])
    attraction = torch.empty_like(excluded, dtype=torch.float64)
    quality, rounding = tensors[9], tensors[11]
    totals = torch.zeros((2, 2), device=quality.device, dtype=quality.dtype)
    for lo in range(0, len(fields), compact.TILE):
        sl = slice(lo, lo+compact.TILE)
        part = fields[sl]
        count = len(part)
        ex, att = excluded[:count], attraction[:count]
        invoke(lib.tissue_expand_modulated,
               (part, squares, shell_sum, weighted, response[sl], ex, att),
               (size, count, adhesion, beta))
        args = [part, ex, att] + [t if j in (9, 11) else t[:count] if j==7 else t[sl]
                                  for j, t in enumerate(tensors[3:], 3)]
        force(args, (count, *scalars[1:]))
        totals[0] += quality
        totals[1] += rounding
    quality.copy_(totals[0])
    rounding.copy_(totals[1])


def quiet(tensors, scalars):
    run_tiles(compact.W.fresh.spatial_force, tensors, scalars)


def active(tensors, scalars):
    run_tiles(compact.W.ring_force, tensors, scalars)


original = compact.W._candidate
step = torch.inference_mode()(FunctionType(original.__code__, dict(
    original.__globals__, rank2_adhesion=force_inputs, spatial_force=quiet, ring_force=active)))
