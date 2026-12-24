"""Fast tests of the identity step-convergence study: jobs, comparisons and scoring."""
from benchmarks import blastocyst_identity_step_convergence as ic

ADDR = [format(i, '06b') for i in range(64)]


def run(labels=None, inner=None, shift=0., early=None, order=1):
    labels = [1 if i % 2 else -1 for i in range(64)] if labels is None else labels
    inner = [i < 20 for i in range(64)] if inner is None else inner
    idx = list(range(64))[::order]
    stage = lambda lab: dict(n=64, addresses=[ADDR[i] for i in idx], labels=[lab[i] for i in idx],
                             inner=[inner[i] for i in idx], state=[[1. + shift, 1., 0.] for _ in idx], counts=[0, 0, 0])
    return dict(stages={'12': stage(labels if early is None else early), '18': stage(labels)}, water=0., clock=[])


def flipped(k):
    lab = [1 if i % 2 else -1 for i in range(64)]
    for i in range(k):
        lab[i] = -lab[i]
    return lab


def test_jobs_and_differing_matches_by_address():
    js = ic.jobs()
    assert len(js) == 24 and len({ic.name(j) for j in js}) == 24
    assert ic.differing(run(), run(order=-1)) == []
    assert ic.differing(run(), run(flipped(2))) == ADDR[:2]
    assert ic.contrast_gap(run(), run(shift=.1)) > .09


def test_score():
    def spec(j):
        if j['seed'] != 1315 or j['clock'] != 'default':
            return run(shift=.01 if j['dt'] == .0625 else 0.)
        k = {.25: 3, .125: 2, .0625: 0, .03125: 0}[j['dt']]
        return run(flipped(k), early=flipped(1 if j['dt'] == .25 else 0))
    table = {(j['seed'], j['dt'], j['clock']): spec(j) for j in ic.jobs()}
    table[(1315, .125, 'tight')] = table[(1315, .125, 'radau')] = run(flipped(2))
    sc = ic.score(table)
    assert sc['stats']['label_differences']['1315'] == {'0.25': 3, '0.125': 2, '0.0625': 0}
    assert sc['outcomes'] == dict(C1=True, C2=True, C3=True, C4=True, C5=True, C6=True, C7=True, C8=True)
    table[(1312, .25, 'default')] = run(flipped(1), inner=[i < 21 for i in range(64)])
    table[(1315, .125, 'radau')] = run(flipped(5))
    table[(1311, .0625, 'default')] = dict(error='x')
    out = ic.score(table)['outcomes']
    assert out['C1'] is None and out['C6'] is None and out['C8'] is None and out['C4'] is False and out['C2'] is True
