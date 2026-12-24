import numpy as np
import torch

from embryo import power_cell_batch as pcb


def planes(extra=()):
    n = np.vstack((np.eye(3), -np.eye(3), *extra))
    return n/np.linalg.norm(n, axis=1, keepdims=True)


def test_cube_and_cut_cube_measures():
    cube = planes()
    cut = planes(([1., 1., 1.],))
    normals = torch.zeros((2, 7, 3), dtype=torch.float64)
    offsets = torch.ones((2, 7), dtype=torch.float64)
    valid = torch.ones((2, 7), dtype=torch.bool)
    normals[0, :6], valid[0, 6] = torch.as_tensor(cube), False
    normals[1] = torch.as_tensor(cut)
    offsets[1, 6] = 2/np.sqrt(3)                       # x + y + z <= 2 removes a corner tetrahedron of edge 1
    volume, areas = pcb.cell_measures(normals, offsets, valid)
    np.testing.assert_allclose(volume.numpy(), [8., 8. - 1/6], rtol=1e-13)
    np.testing.assert_allclose(areas[0].numpy(), [4.]*6 + [0.], rtol=1e-13)
    np.testing.assert_allclose(areas[1].numpy(), [3.5]*3 + [4.]*3 + [np.sqrt(3)/2], rtol=1e-13)


def test_padding_and_device_do_not_change_measures():
    rng = np.random.default_rng(3)
    n = rng.normal(size=(1, 14, 3))
    n /= np.linalg.norm(n, axis=2, keepdims=True)
    normals = torch.as_tensor(np.concatenate((n, np.zeros((1, 3, 3))), 1))
    offsets = torch.as_tensor(np.concatenate((1. + rng.random((1, 14)), np.full((1, 3), 1e300)), 1))
    valid = torch.arange(17)[None] < 14
    full = pcb.cell_measures(normals, offsets, valid)
    bare = pcb.cell_measures(normals[:, :14], offsets[:, :14], valid[:, :14])
    np.testing.assert_allclose(full[0].numpy(), bare[0].numpy(), rtol=1e-12)
    np.testing.assert_allclose(full[1][:, :14].numpy(), bare[1].numpy(), rtol=1e-12, atol=1e-14)
    assert float(full[0]) > 0. and not full[1][:, 14:].any()
    if torch.cuda.is_available():
        gpu = pcb.cell_measures(normals.cuda(), offsets.cuda(), valid.cuda())
        np.testing.assert_allclose(gpu[0].cpu().numpy(), full[0].numpy(), rtol=1e-12)
