import os

import pytest


@pytest.mark.skipif(os.environ.get('EMBRYO_CUDA_TESTS') != '1', reason='Explicit GPU opt-in')
@pytest.mark.parametrize('count', [2, 32, 64])
@pytest.mark.parametrize('ring', [False, True])
def test_modulated_tiles_match_dense_force(count, ring):
    import torch

    from embryo.moving_cue_gpu import speed
    from embryo.proliferation_gpu import spatial_force as whole_generation_force
    from benchmarks.stage_response import zygote_to_tissue_workspace as workspace

    device = 'cuda:0'
    generator = torch.Generator(device=device).manual_seed(7217 + count)
    grid = 12
    shape = (count, grid, grid, grid)
    fields = torch.rand(shape, device=device, generator=generator)
    response = torch.linspace(-.9, .9, count, dtype=torch.float64, device=device)
    h, shell = (torch.empty_like(fields) for _ in range(2))
    occupied, squared = (torch.empty_like(fields[0]) for _ in range(2))
    shell_sum = torch.empty_like(fields[0], dtype=torch.float64)
    compact = workspace.compact
    compact.invoke(compact.library().workspace_summary,
                   (fields, h, shell, occupied, squared, shell_sum), (fields[0].numel(), count))
    exclusion = squared - fields.square()
    attraction = speed.rank2_adhesion(shell.square().double(), response, 4., .35)
    assert bool(torch.isfinite(attraction).all())
    common = [
        torch.zeros((count, 3), dtype=torch.float64, device=device),
        torch.zeros((count, 3), dtype=torch.float64, device=device),
        1. + .25 * response,
        torch.zeros(count, dtype=torch.float64, device=device),
    ]

    def output_buffers(cells):
        return [
            torch.empty_like(fields[:cells], dtype=torch.float64),
            torch.empty_like(fields),
            torch.zeros(2, dtype=torch.int32, device=device),
            torch.zeros_like(fields, dtype=torch.float64),
            torch.zeros(2, dtype=torch.int32, device=device),
        ]

    dense, tiled = output_buffers(count), output_buffers(compact.TILE)
    args = (count, grid, 1, .1, .6, .085, 0., 3., .0001)
    tiled_force = compact.W.fresh.spatial_force
    dense_force = tiled_force if count<=32 else whole_generation_force
    if ring:
        events = torch.zeros((count, 7), dtype=torch.float64, device=device)
        events[::2] = torch.tensor([1., 1., 0., 0., 0., .4, .4], dtype=torch.float64, device=device)
        dense.append(events)
        tiled.append(events)
        dense_force = tiled_force = compact.W.ring_force
        args = (count, grid, .1, .6, .085, 0., 3., .0001, 7.)
    dense_force([fields, exclusion, attraction, *common, *dense], args)
    workspace.run_tiles(tiled_force, [fields, squared, (shell_sum, 4., response, .35),
                                      *common, *tiled], args)
    for a, b in zip(dense[1:5], tiled[1:5], strict=True):
        assert torch.equal(a, b)
