import csv
import hashlib

import numpy as np

from benchmarks.stage_response import progenitor_erk_rank_endpoint as study


def test_rank_uses_unassigned_cells_and_endpoint_requires_same_track(tmp_path, monkeypatch):
    data_path = tmp_path / 'lineage.csv'
    columns = ['TimeM', 'Embryo.Id', 'MtUniqueID', 'TE.ICM', 'Label', 'Value', 'Stage', 'Identity']
    with data_path.open('w', newline='') as f:
        w = csv.writer(f)
        w.writerow(columns)
        for t, track, value, label in [(0,'a',2,'EPI'), (0,'b',3,'ICM'), (0,'c',1,'DP'),
                                      (115,'a',99,'PrE'), (115,'b',0,'ICM'), (115,'cDaughter1',4,'DP')]:
            w.writerow([t, 'emb', track, 'ICM', label, value, '32_64', label])
    monkeypatch.setitem(study.HASHES, 'Lineage_2hr.csv', hashlib.sha256(data_path.read_bytes()).hexdigest())
    r = {v['track']: v for v in study.cohort(data_path)}
    assert r['a']['rank'] == 0 and r['a']['primary'] == 'PrE'
    assert r['b']['rank'] > 0 and r['b']['primary'] is None
    assert r['c']['primary'] is None and r['c']['annotated'] == 'DP'


def test_holdout_labels_never_enter_own_forecasts():
    group = np.repeat(np.arange(6), 4)
    stage = np.repeat([0, 0, 0, 1, 1, 1], 4)
    labels = np.tile([1, 0, 2, 1], 6)
    rank = np.tile([-.75, -.25, .25, .75], 6)
    weights = np.full(len(labels), .25)
    original = study.cv(group, weights, stage, labels, rank)
    labels[group == 0] = 2
    changed = study.cv(group, weights, stage, labels, rank)
    np.testing.assert_allclose(original[:, group == 0], changed[:, group == 0], atol=1e-12)
    np.testing.assert_allclose(original.sum(axis=2), 1)
    expected_base = (np.array([.5, 1., .5]) + .5) / 3.5
    np.testing.assert_allclose(original[0, 0], expected_base)


def test_constant_zero_rank_recovers_the_stage_model():
    stage = np.array([0,0,0,1,1,1])
    labels = np.array([0,1,1,2,2,1])
    base, beta = study.fit(stage, np.zeros(6), labels, np.ones(6), 2)
    np.testing.assert_allclose(study.softmax(beta[:2]), base)
