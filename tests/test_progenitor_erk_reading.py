import numpy as np
from benchmarks.stage_response import progenitor_erk_reading as s


def test_gain_from_measured_activity_roundtrip():
    p=s.snapshot.parent.model.params()
    m=np.array([[.3,1.7],[.8,.9],[1.2,.1]])
    ligand=.06
    assigned=np.array([.9,1.04,1.12])
    activity=s.snapshot.steady_erk(s.snapshot.receptor(*m.T,p),ligand,assigned,p)
    actual,clipped=s.gain_from_reading(m,ligand,activity,p)
    assert not clipped.any()
    np.testing.assert_allclose(actual,assigned,rtol=1e-12)


def test_sensor_is_paired_and_shuffle_preserves_noisy_classes():
    labels=np.array(['G','N','C','G','C','G'])
    activity=np.arange(1,7)/12
    observation=s.observe(activity,.02,36,1)
    assert np.array_equal(observation,s.observe(activity,.02,36,1))
    assert not np.array_equal(observation,s.observe(activity,.02,36,2))
    assert np.array_equal(activity,s.observe(activity,0,36,2))
    perm=s.permute_within_class(labels,36,1)
    assert np.array_equal(labels,labels[perm])
    assert np.array_equal(np.sort(perm),np.arange(len(perm)))
    assert np.array_equal(perm==np.arange(len(perm)),labels=='N')
