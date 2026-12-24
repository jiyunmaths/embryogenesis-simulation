import numpy as np

from benchmarks.stage_response import zygote_granddaughter_assay as A


def test_equal_generation_preserves_amounts_and_each_external_flux(monkeypatch):
    addresses = sorted(A.schedule())
    v = 1+np.arange(64)/64
    g = np.eye(64,k=1)+np.eye(64,k=-1)
    monkeypatch.setattr(A,'initial',lambda _: (36.,addresses,v,g,v*.2,v*.1))
    records = A.equal_records('fixture')
    old = next(records)
    births = []
    for record in records:
        t,live,vol,graph,q,u,transfer = record
        if transfer is not None:
            assert t == old[0]
            before = old[1]
            parent = (set(before)-set(live)).pop()
            births.append(parent)
            assert set(live)-set(before)=={parent+'0',parent+'1'}
            np.testing.assert_allclose(vol,transfer@old[2])
            concentration=np.arange(len(before))+1.
            descendants=(transfer@(old[2]*concentration))/vol
            old_flux=old[3]@concentration-old[3].sum(1)*concentration
            np.testing.assert_allclose(graph@descendants-graph.sum(1)*descendants,transfer@old_flux)
            np.testing.assert_allclose(q,transfer@old[4])
            np.testing.assert_allclose(u,transfer@old[5])
        old=record
    assert old[0]==48 and len(set(births))==64
    assert set(old[1])=={format(i,'07b') for i in range(128)}


def test_replay_tracks_four_distinct_granddaughter_shams_in_mixed_generation():
    study=A.FamilyStudy({})
    study.addresses=['00000','00001']
    study.offset=2
    study.sham=np.array([0,1])
    study.ticks=np.array([456,457])
    live=['0000000','0000001','0000010','0000011','000010','000011']
    cells,arms,shams,fractions=study.route_next(live)
    np.testing.assert_array_equal(cells,np.arange(6))
    np.testing.assert_array_equal(arms,[2,2,2,2,3,3])
    np.testing.assert_array_equal(shams,[0,0,0,0,1,1])
    np.testing.assert_allclose(fractions,[.456]*4+[.457]*2)
    np.testing.assert_array_equal(study.part,[3,4,5,6,1,2])
