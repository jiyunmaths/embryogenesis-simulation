import numpy as np

from benchmarks.stage_response import progenitor_erk_shuffle as run
from benchmarks.stage_response.progenitor_erk_shuffle_score import summarize, summarize_assignment
from embryo.reporting import dumps_json


def test_draws_preserve_each_promised_distribution():
    labels = np.array(list('GGNNGNGNCCCCOOGC'))
    draws = list(run.assignments(1, 8, labels))
    assert len(draws) == 49
    assert np.array_equal(draws[0][2], np.arange(16))
    assert all(np.array_equal(a[2], b[2]) for a,b in zip(draws,run.assignments(1,8,labels)))
    for family in run.FAMILIES:
        subset = [perm for name,_,perm in draws if name == family]
        assert len({tuple(perm) for perm in subset}) > 1
        for perm in subset:
            assert np.array_equal(np.sort(perm),np.arange(16))
            if family != 'all':
                assert np.array_equal(perm[:4],np.arange(4))
                for ids in run.operations(labels).values():
                    assert np.array_equal(np.sort(perm[ids]),ids)
            if family == 'within_marker':
                assert np.array_equal(labels[perm],labels)


def test_array_rhs_matches_per_cell_equations_at_distinct_states():
    model = run.parent.model
    gains = np.array([.75, 1.02, 1.25])
    cells = [model.make_cell(v) for v in gains]
    ref = model.X.Pool(cells,model.ligand())
    fast = run.ArrayPool(cells,gains,model.params(),model.ligand())
    y = np.array([.3,.8,.9,.33, .7,.4,1.5,.64, 1.2,.3,1.3,.21, .14,2.,1.])
    states = np.stack([y,.8*y])
    expected = np.stack([ref.rhs(0.,v) for v in states])
    np.testing.assert_allclose(fast.rhs(0.,states),expected,rtol=1e-13,atol=1e-14)
    np.testing.assert_allclose(fast.rhs(0.,y),expected[0],rtol=1e-13,atol=1e-14)
    np.testing.assert_allclose(fast.jac(0.,y),ref.jac(0.,y))


def test_gain_switch_alone_cannot_score_two_way():
    start = np.array(list('GGNNC'))
    ops = run.operations(start)
    sham = np.array(list('GGNNG'))
    ends = {'sham':sham,'G':sham[ops['G']], 'N':np.array(list('GGN'))}
    r = summarize_assignment(start,ops,ends)
    assert r['changed_sham'] and not r['two_way']
    assert not r['depletions']['G']['direction'] and r['depletions']['N']['direction']


def test_spread_counts_are_accepted_by_the_strict_report_writer():
    start = np.array(list('GGNNC'))
    ops = run.operations(start)
    r = summarize_assignment(start,ops,{op:start[ids] for op,ids in ops.items()})
    all_families = {family:[r]*(1 if family=='native' else 16) for family in ('native',*run.FAMILIES)}
    summary = summarize([{'spread':0,'history':0,'outcomes':all_families}])
    assert summary['families']['all']['by_spread'] == {'0':[0,16]}
    assert dumps_json(summary)
