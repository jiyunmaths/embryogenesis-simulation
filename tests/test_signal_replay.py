"""signal_replay: a cell given its own control input behaves as in the control; given a high level, it turns GATA6-high."""
import numpy as np
from embryo import reference_model as rm

END, FROM = 12., 9.


def run(**changes):
    m = rm.model(1316, dt=.5, end=END, **changes)
    return m.run(), m


def lineage_rows(model, prefix, level=None):
    return tuple((a, row['t'], v if level is None else level) for row in model.raw_trace if row['t'] > FROM
                 for a, v in zip(row['addresses'], row['raw']) if a.startswith(prefix))


def test_replay_of_control_input_reproduces_control_and_high_level_converts():
    control, cm = run()
    last = control['snapshots'][-1]
    target = last['addresses'][0][:4]
    same, _ = run(signal_replay=lineage_rows(cm, target))
    a, b = last, same['snapshots'][-1]
    assert a['labels'] == b['labels']
    assert np.allclose(np.array(a['state']), np.array(b['state']), rtol=.05, atol=1e-3)
    nanog = next(x for x, lab in zip(last['addresses'], last['labels']) if lab == 1)
    high, _ = run(signal_replay=lineage_rows(cm, nanog, level=10.))
    c = high['snapshots'][-1]
    assert dict(zip(c['addresses'], c['labels']))[nanog] == -1
