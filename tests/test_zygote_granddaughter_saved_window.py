from types import SimpleNamespace

import numpy as np
import pytest

from benchmarks.stage_response import zygote_granddaughter_saved_window as window


def fixture():
    roots = [format(i, '05b') for i in range(32)]
    live = [root + side for root in roots for side in '01']
    parent = live.pop(0)
    live += [parent + '0', parent + '1']
    addresses = roots + roots
    seen = np.tile([4, 2, 2, 0, 0, 0, 0], (64, 1))
    seen[[0, 32], 3:5] = 1
    last = np.tile([.1, 2.], (64, 7, 1))
    study = SimpleNamespace(addresses=addresses, families=addresses,
        ticks=np.repeat(window.TICKS, 32), seen=seen, minimum=np.ones((64, 7)),
        first_loss=np.full((64, 7), np.inf), last=last, n_cut=1., g_cut=1.)
    return study, live


def test_only_born_members_count_and_a_past_loss_survives_birth():
    study, live = fixture()
    study.minimum[0, 1] = -.01
    study.first_loss[0, 1] = 37.5
    out = window.score(study, live)
    assert out['456']['retained'] == 31
    assert out['456']['endpoint_all_G_high'] == out['457']['retained'] == 32
    family = out['456']['families']['00000']
    assert family['members']['000000']['first_exit'] == 37.5
    assert set(family['live_addresses']) == {'0000000', '0000001', '000001'}
    assert '0000010' not in family['members']


def test_missing_granddaughter_is_rejected():
    study, live = fixture()
    study.seen[0, 3] = 0
    with pytest.raises(ValueError, match='before birth'):
        window.score(study, live)
