"""Follow the 45.6% daughters to equilibrium at their individual final inputs."""
import argparse
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import bmat, eye

from embryo.regulation import RegulatoryNetwork
from embryo.reporting import write_json
from . import zygote_partial_sham_two_variable as replay


S = replay.S
OUTPUT = replay.OUTPUT.with_name('zygote-partial-sham-terminal-hold-v2')
PROTOCOL = S.B.REPO/'docs/zygote_partial_sham_terminal_hold_protocol.md'
FRACTION, END, TOL = .456, 236., 1e-8
TIMES = np.linspace(S.END, END, 4001)
METHODS = ('DOP853', 'BDF')
MAX_STEP, RTOL, ATOL = .25, 2e-11, 2e-13


def equilibrium_branches(ligand, chemistry):
    alpha, K = chemistry['alpha'], chemistry['K']
    roots = np.roots([1, -alpha, 2, -2*alpha, 1+(ligand/K)**4, -alpha])
    n = sorted(x.real for x in roots if abs(x.imag)<1e-10 and 0<x.real<alpha)
    points = np.array([(x, ligand/(1+x*x)) for x in n])
    model = RegulatoryNetwork(np.eye(1), signal=[ligand],
                              **{k:chemistry[k] for k in S.B.CHEM_KEYS})
    branches = []
    for y in points:
        augmented = np.r_[y, ligand]
        residual = S.marker_derivatives(y, 1., ligand, chemistry)
        if np.max(abs(residual))>1e-11:
            raise ValueError('Inaccurate fixed-input equilibrium')
        rate = np.linalg.eigvals(model.jacobian(augmented)[:2, :2]).real.max()
        branches.append(dict(state=y, max_eigenvalue=rate, stable=bool(rate<0),
                             label=int(model.classify(augmented, S.B.A.PRIMARY).item())))
    return branches


def integrate(initial, ligand, chemistry, method):
    def rhs(t, flat):
        return S.marker_derivatives(flat.reshape(2, -1), 1., ligand, chemistry).ravel()

    options = {}
    if method == 'BDF':
        diagonal = eye(len(ligand), format='csc')
        options['jac_sparsity'] = bmat([[diagonal, diagonal], [diagonal, diagonal]], format='csc')
    sol = solve_ivp(rhs, (S.END, END), initial.ravel(), method=method, max_step=MAX_STEP,
                    t_eval=TIMES, rtol=RTOL, atol=ATOL, **options)
    result = sol.y.T.reshape(-1, 2, len(ligand))
    if not sol.success or len(result)!=len(TIMES) or not np.isfinite(result).all() or result.min()<=0:
        raise RuntimeError(f'Invalid frozen-input {method} solution: {sol.message}')
    return result


def score(trajectory, ligand, chemistry, equilibria):
    n = len(ligand)
    model = RegulatoryNetwork(np.eye(n), **{k:chemistry[k] for k in S.B.CHEM_KEYS})
    labels = model.classify(trajectory.reshape(len(TIMES), 2*n), S.B.A.PRIMARY)
    rates = S.marker_derivatives(trajectory.transpose(1, 0, 2), 1., ligand, chemistry).transpose(1, 0, 2)
    rows = []
    for j, branches in enumerate(equilibria):
        end = trajectory[-1, :, j]
        equilibrium = min(branches, key=lambda candidate: np.max(abs(candidate['state']-end)))
        distance = np.max(abs(trajectory[:, :, j]-equilibrium['state']), axis=1)
        speed = np.max(abs(rates[:, :, j]), axis=1)
        out = np.flatnonzero(labels[:, j]!=-1)
        unsettled = np.flatnonzero((distance>TOL)|(speed>TOL))
        first_settled = int(unsettled[-1]+1) if len(unsettled) else 0
        if not equilibrium['stable'] or first_settled==len(TIMES):
            raise ValueError('Endpoint did not converge to a stable equilibrium')
        rows.append(dict(terminal_label=equilibrium['label'], equilibrium=equilibrium['state'],
                         first_exit=None if not len(out) else TIMES[out[0]],
                         t_settled=TIMES[first_settled], endpoint_error=distance[-1],
                         endpoint_rate=speed[-1], equilibrium_eigenvalue=equilibrium['max_eigenvalue']))
    return rows


def run(source, chemistry):
    reduced = S.B.read(source/'assessment.json')
    original_file = Path(reduced['compared_with'])
    if S.B.sha(original_file)!=reduced['compared_sha256']:
        raise ValueError('Original comparison data changed')
    original = S.B.read(original_file)['families']
    keys = {key.split('_')[1]:key for key in reduced['families']}
    with np.load(source/'inputs.npz') as data:
        if data['times_32'][-1] != S.END:
            raise ValueError('Expected the t=36 terminal geometry')
        addresses = data['addresses_32'].tolist()
        ligand = FRACTION*data['ligand_32'][-1]
        volumes = data['volumes_32'][-1]
    if len(addresses)!=64 or set(addresses)!={f'{i:06b}' for i in range(64)} or np.min(volumes)<=0.:
        raise ValueError('Incomplete terminal daughter inputs')
    members = [(keys[a[:5]], int(a[-1])+1) for a in addresses]
    equilibria = [equilibrium_branches(f, chemistry) for f in ligand]
    results, summary = {}, {}
    for name, family in (('original', original), ('reduced', reduced['families'])):
        if not all(family[key]['456']['retained_by_member'][i] for key, i in members):
            raise ValueError('Unretained source daughter')
        initial = np.array([family[key]['456']['last_NG'][i] for key, i in members]).T
        # The fixed-input circuit preserves the order of (-N, G) relative to a saddle.
        saddle = np.array([next(b['state'] for b in rows if not b['stable'])
                           for rows in equilibria]).T
        below_n = (initial[0]<saddle[0]) & (initial[1]>saddle[1])
        above_n = (initial[0]>saddle[0]) & (initial[1]<saddle[1])
        side = np.where(below_n, -1, np.where(above_n, 1, 0))
        trajectories = [integrate(initial, ligand, chemistry, method) for method in METHODS]
        scored = [score(traj, ligand, chemistry, equilibria) for traj in trajectories]
        for j, (a, b) in enumerate(zip(*scored, strict=True)):
            if (a['terminal_label']!=b['terminal_label']
                    or (a['first_exit'] is None)!=(b['first_exit'] is None)):
                raise ValueError(f'Integrator outcomes differ for {addresses[j]}')
            if side[j] and side[j]!=a['terminal_label']:
                raise ValueError(f'Equilibrium contradicts saddle ordering for {addresses[j]}')
        summary[name] = dict(
            stayed_G=sum(row['first_exit'] is None and row['terminal_label']==-1 for row in scored[0]),
            settled_G=sum(row['terminal_label']==-1 for row in scored[0]),
            settled_N=sum(row['terminal_label']==1 for row in scored[0]),
            ordered_relative_to_saddle=int(np.count_nonzero(side)),
            max_pairwise_state_error=float(np.max(abs(trajectories[0]-trajectories[1]))),
            max_t_settled=max(row['t_settled'] for rows in scored for row in rows),
            max_terminal_residual=max(row['endpoint_rate'] for rows in scored for row in rows))
        results[name] = {address:dict(family=key, ligand=ligand[j], volume=volumes[j],
                        initial=initial[:, j], branches=equilibria[j], saddle_side=side[j],
                        methods={method:rows[j] for method, rows in zip(METHODS, scored, strict=True)})
                        for j, (address, (key, _)) in enumerate(zip(addresses, members, strict=True))}
    return dict(inputs={str(p):S.B.sha(p) for p in (source/'inputs.npz', source/'assessment.json', original_file)},
                summary=summary, daughters=results)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, default=OUTPUT)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    chemistry = S.B.read(S.B.REG)['chemistry']
    write_json(args.output/'registration.json', dict(
        protocol_sha256=S.B.sha(PROTOCOL), code_sha256=S.B.sha(Path(__file__)),
        chemistry=chemistry, fraction=FRACTION, methods=METHODS, end=END, tolerance=TOL,
        max_step=MAX_STEP, relative_tolerance=RTOL, absolute_tolerance=ATOL))
    summary = {}
    for case in S.CASES:
        for variant in replay.VARIANTS:
            source = replay.OUTPUT/case/variant
            result = run(source, chemistry)
            key = f'{case}_{variant}'
            write_json(args.output/f'{key}.json', result)
            summary[key] = result['summary']
            print(key, summary[key], flush=True)
    write_json(args.output/'comparison.json', summary)


if __name__ == '__main__':
    main()
