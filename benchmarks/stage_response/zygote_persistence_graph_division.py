"""Conservative 32-to-64 compartment control with matched or directional daughter contacts."""
import argparse

import numpy as np
from scipy.integrate import solve_ivp

from embryo.checkpoint_io import write_npz
from embryo.entry_cue_gpu import cleavage_frame
from embryo.extracellular_amount import AmountRegulatoryNetwork
from embryo.reporting import write_json
from . import entry_cue_part_b as B
from .zygote_persistence_scores import trace, compare
from .zygote_persistence_seed import CASES, ROOT
from .zygote_profile_persistence import ARMS, categories, source


REG = B.REPO / 'docs/zygote_profile_persistence_division_control.md'
SPLIT = 28.05


def daughter_graph(g, centers, axis, directional):
    n = len(centers)
    if not np.allclose(np.linalg.norm(axis), 1.) or not np.array_equal(g, g.T):
        raise ValueError('Require a unit cleavage axis and symmetric conductances')
    weights = np.zeros((2*n, 2*n))
    for i in range(n):
        sister = np.median(g[i, g[i] > 0])
        if not np.isfinite(sister) or sister <= 0:
            raise ValueError('A mother has no positive contact')
        weights[2*i, 2*i+1] = sister
        weights[2*i+1, 2*i] = sister
        for j in range(i):
            if g[i,j] == 0:
                continue
            e = centers[j] - centers[i]
            dot = np.clip((e @ axis) / np.linalg.norm(e), -1., 1.) if directional else 0.
            w = np.array([(1. + dot)/2., (1. - dot)/2.])
            block = g[i,j] * np.outer(w, w[::-1])
            weights[2*i:2*i+2, 2*j:2*j+2] = block
            weights[2*j:2*j+2, 2*i:2*i+2] = block.T
    contracted = weights.reshape(n, 2, n, 2).sum(axis=(1,3))
    np.fill_diagonal(contracted, 0.)
    np.testing.assert_allclose(contracted, g, atol=1e-14, rtol=1e-14)
    return weights


def prediction(case):
    geometry, c, _, _, _ = source(case)
    folder = ROOT / case
    with np.load(folder/'frozen-series.npz') as saved:
        times, maternal = saved['times'], saved['concentrations']
        addresses = saved['addresses'].tolist()
        assert saved['arms'].tolist() == [list(pair) for pair in ARMS]
    if addresses != geometry['addresses']:
        raise ValueError('Unmatched maternal addresses')
    v, g, q, u, centers = [np.array(geometry[k]) for k in ('volumes','conductance','q','u','centers')]
    children = [a+s for a in addresses for s in '01']
    idx = np.flatnonzero(abs(times-SPLIT) < 1e-10).item()
    at_birth = np.repeat(maternal[:,idx], 2, axis=-1)
    volumes, supply, uptake = [np.repeat(x/2., 2) for x in (v,q,u)]
    before_amounts = maternal[:,idx]*(np.array([1.,1.,c['eta']])[:,None]*v)
    after_amounts = at_birth*(np.array([1.,1.,c['eta']])[:,None]*volumes)
    np.testing.assert_allclose(after_amounts.reshape(len(ARMS),3,32,2).sum(-1), before_amounts, rtol=0., atol=1e-15)
    labels_at_birth = categories(maternal[:,idx], c)
    births = {a:dict(time=float(times[idx]), labels2=labels_at_birth[:,j]) for j,a in enumerate(addresses)}
    outputs = {}
    for law in ('equal', 'directional'):
        graph = daughter_graph(g, centers, cleavage_frame('oblique')[5%3], law=='directional')
        model = AmountRegulatoryNetwork(volumes, c['eta']*volumes, graph, np.arange(64), supply, uptake,
                                        c['theta'], c['length_squared'], **{k:c[k] for k in B.CHEM_KEYS})
        trajectories = []
        max_error = 0.
        for state in at_birth:
            solutions = []
            for method in ('BDF', 'Radau'):
                solution = solve_ivp(lambda t, x: model.rhs(x), (times[idx], times[-1]),
                    model.amounts(state.ravel()), jac=lambda t, x: model.jacobian(x), method=method,
                    t_eval=times[idx:], rtol=1e-9, atol=1e-12, max_step=.075)
                if not solution.success or not np.all(np.isfinite(solution.y) & (solution.y > 0)):
                    raise FloatingPointError(solution.message)
                solutions.append((solution.y.T / model.scale).reshape(-1,3,64))
            a,b = solutions
            max_error = max(max_error, float(np.max(abs(np.log(a/b)))))
            if max_error >= 1e-5 or not np.array_equal(categories(a,c), categories(b,c)):
                raise ValueError('Daughter reference solver mismatch')
            trajectories.append(b)
        y = np.array(trajectories)
        if law == 'equal':
            twin = np.repeat(maternal[:,idx:], 2, axis=-1)
            equal_error = float(np.max(abs(np.log(y/twin))))
            if equal_error >= 1e-5 or not np.array_equal(categories(y,c), categories(twin,c)):
                raise ValueError('Equal daughter contacts failed to reproduce undivided trajectories')
        records = [dict(time=t, addresses=addresses if k<idx else children,
                        y2=maternal[:,k] if k<idx else y[:,k-idx]) for k,t in enumerate(times)]
        report = trace(case, records, births, c)
        child_labels = categories(y,c)
        for arm, (side, condition) in enumerate(ARMS):
            original = categories(maternal[arm,0],c)
            at_off = categories(maternal[arm,40],c)
            for origin, marker in ((1,'N'),(-1,'G')):
                families = np.flatnonzero((original==origin)&(at_off==-origin))
                intact = sum(bool(np.all(child_labels[arm,:,2*i:2*i+2] == -origin)) for i in families)
                report['counts'][f'{side}_{condition}'][marker]['both_always_opposite'] = intact
        report.update(max_solver_log=max_error,
                      max_daughter_NGF_log_gap=float(np.max(abs(np.log(y[:,:,:,::2]/y[:,:,:,1::2])))))
        outputs[law] = report
        write_npz(folder/f'graph-division-{law}.npz',dict(times=times[idx:], concentrations=y,
                   addresses=np.array(children), conductance=graph, maternal_addresses=np.array(addresses), arms=np.array(ARMS)))
    write_json(folder/'graph-division.json',dict(case=case, laws=outputs, equal_vs_undivided_max_log=equal_error,
               protocol_sha256=B.sha(REG), maternal_series_sha256=B.sha(folder/'frozen-series.npz'), ended=B.now()))


def compare_controls():
    files = [ROOT/case/'graph-division.json' for case in CASES]
    if not all(p.is_file() for p in files):
        return
    both = [B.read(p) for p in files]
    checks = {}
    c = B.read(B.REG)['chemistry']
    for law, filename in (('undivided','frozen-series.npz'), ('equal','graph-division-equal.npz'),
                          ('directional','graph-division-directional.npz')):
        with np.load(ROOT/CASES[0]/filename) as first, np.load(ROOT/CASES[1]/filename) as second:
            for key in ('addresses','arms','times'):
                np.testing.assert_array_equal(first[key],second[key])
            a, b = first['concentrations'], second['concentrations']
        result = dict(max_log=float(abs(np.log(a/b)).max()),
                      sample_label_mismatches=int((categories(a,c) != categories(b,c)).sum()))
        if law != 'undivided':
            result['delayed_family_outcomes'] = compare(*(r['laws'][law] for r in both))
        checks[law] = result
    write_json(ROOT/'control-comparison.json', dict(checks=checks, reports=[B.sha(p) for p in files]))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=(*CASES,'compare'))
    case=parser.parse_args().case
    if case != 'compare':
        prediction(case)
    compare_controls()
