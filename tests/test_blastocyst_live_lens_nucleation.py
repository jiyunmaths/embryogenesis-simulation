"""Fast tests of the live lens nucleation study: jobs, read-outs and scoring."""
from benchmarks import blastocyst_live_lens_nucleation as ll


def run(pair=('a', 'b'), kind=2, t=20.7, share=1., n=1, crossing=21.25, labels=(1, 2), error=None):
    if error:
        return dict(error=error)
    row = dict(t=22., open=n, share=share, crossing=int(crossing is not None))
    return dict(first=dict(t=t, pair=list(pair), kind=kind), opened=n, closures=0, first_crossing=crossing,
                mark=dict(row, t=21.), end=row, budget_error=0., status=[], labels_18=list(labels), labels_end=list(labels))


def table(spec):
    return {(j['seed'], j['config'], j['dt']): spec(j) for j in ll.jobs()}


def test_jobs_and_summarize():
    js = ll.jobs()
    assert len(js) == 30 and len({ll.name(j) for j in js}) == 30
    trace = [dict(t=20.75, open=1, share=1., crossing=0), dict(t=21., open=1, share=1., crossing=0),
             dict(t=22., open=2, share=.9, crossing=1)]
    events = [dict(t=20.7, event='open', pair=['a', 'b'], kind=2, radius=.8), dict(t=21.5, event='open', pair=['c', 'd'], kind=1, radius=.6)]
    result = dict(lens_trace=trace, lens_events=events, water_salt_error=[0., 0.], lens_status=[], lens_dropped_pl=0.,
                  reallocated_pl=0., retaining_remap_events=[],
                  snapshots=[dict(t=18., labels=[1], addresses=['x']), dict(t=22., labels=[2], addresses=['x'])])
    out = ll.summarize(result)
    assert out['first']['pair'] == ['a', 'b'] and out['opened'] == 2 and out['first_crossing'] == 22.
    assert out['mark']['t'] == 21. and out['end']['open'] == 2 and out['labels_18'] == [1] and out['labels_end'] == [2]


def test_score():
    def spec(j):
        if j['config'] == 'narrow':
            return run(n=4, share=.4)
        if j['config'] == 'sealed':
            return run(pair=('c', 'd'), kind=1)
        return run(pair=('a', 'b') if j['dt'] == .25 or j['seed'] > 1312 else ('e', 'f'))
    sc = ll.score(table(spec))
    assert sc['stats']['same_pair'] == dict(base=3, sealed=5, narrow=5)
    assert sc['outcomes'] == dict(L1=True, L2=True, L3=True, L4=True, L5=True, L6=True, L7=True, L8=True, L9=True)

    def bad(j):
        r = spec(j)
        if j['seed'] == 1311 and j['config'] == 'base' and j['dt'] == .125:
            return run(error='x')
        if j['config'] == 'sealed' and j['seed'] < 1313:
            return run(kind=2, t=20.7 if j['dt'] == .25 else 21., share=.5, labels=(1, 2))
        return r
    out = ll.score(table(bad))['outcomes']
    assert out['L1'] is False and out['L5'] is False and out['L8'] is False and out['L4'] is False and out['L2'] is True
