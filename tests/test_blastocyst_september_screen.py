from pathlib import Path
import numpy as np
import pytest

from benchmarks import blastocyst_september_screen as bss


def test_holdout_guard_blocks_november_paths():
    with pytest.raises(PermissionError):
        bss.guard_holdout(Path('/tmp/201123_e1/t0001_Channel_1.tif'))
    bss.guard_holdout(Path('/tmp/200909_e1/t0001_Channel_1.tif'))


def test_enclosed_vs_z_truncated_phantom():
    zz, yy, xx = np.meshgrid(np.arange(41), np.arange(80), np.arange(80), indexing='ij')
    # Centered spherical shell: outer radius 16, inner dark cavity radius 9 around (20, 40, 40)
    dist = np.sqrt(((zz - 20) * 2.0) ** 2 + ((yy - 40) * 0.7) ** 2 + ((xx - 40) * 0.7) ** 2)
    signal = np.zeros((41, 80, 80), dtype=np.float32)
    signal[(dist >= 9.0) & (dist <= 16.0)] = 5.0
    vols, mask = bss.enclosed_cavities(signal, 1.8, 0.7 * 0.7 * 2.0)
    assert len(vols) == 1
    assert abs(vols[0] - (4.0 / 3.0) * np.pi * (9.0 ** 3)) / ((4.0 / 3.0) * np.pi * (9.0 ** 3)) < 0.08
    assert mask[20, 40, 40]

    # Truncated shell shifted to z=0 so dark lumen touches bottom z=0 slice -> rejected as unenclosed
    dist_trunc = np.sqrt(((zz - 3) * 2.0) ** 2 + ((yy - 40) * 0.7) ** 2 + ((xx - 40) * 0.7) ** 2)
    sig_trunc = np.zeros((41, 80, 80), dtype=np.float32)
    sig_trunc[(dist_trunc >= 9.0) & (dist_trunc <= 16.0)] = 5.0
    vols_trunc, _ = bss.enclosed_cavities(sig_trunc, 1.8, 0.7 * 0.7 * 2.0)
    assert vols_trunc == []
