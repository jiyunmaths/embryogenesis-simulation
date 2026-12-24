"""Reproduce the pre-outcome fixed-capacity uniform-spectrum calculation.

Only Jacobians at the declared progenitor are evaluated. There is no root
search, integration, fitting or reading of stochastic study outcomes.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from embryo.profile_partition import Equations


def analyze(cfg):
    x = np.asarray(cfg['initial_cell'], float)
    F = cfg['initial_ligand']
    N = cfg['cells']
    fractions = cfg.get('daughter_fractions', [.45, .55])
    rows = []
    for name, V in [('undivided16', np.ones(N)),
                    ('divided32', np.tile(fractions, N))]:
        n = len(V)
        eq = Equations(cfg, V)
        y = np.r_[np.tile(x, n), V.sum()*F, np.zeros(2*n+2)]
        f, J = eq.evaluate(y)
        eigenvalues = np.linalg.eigvals(J[:4*n+1, :4*n+1])
        A = eq.cell.jacobian(x, F)
        b = eq.cell.signal_derivative(x, F)
        l = cfg['ligand_parameters']
        qprime = (l['vsf']*l['z']*l['Kaf']**l['z']*x[1]**(l['z']-1) /
                  (l['Kaf']**l['z']+x[1]**l['z'])**2)
        collective = np.zeros((5, 5))
        collective[:4, :4] = A
        collective[:4, 4] = b
        collective[4, 1] = qprime
        collective[4, 4] = -l['kdf']
        cell_ev = np.linalg.eigvals(A)
        collective_ev = np.linalg.eigvals(collective)
        expected = np.r_[collective_ev, np.tile(cell_ev, n-1)]
        cost = abs(eigenvalues[:, None]-expected[None, :])
        actual_index, expected_index = linear_sum_assignment(cost)
        rows.append(dict(name=name, cells=n, capacity=float(V.sum()),
            physical_drift_max=float(abs(f[:4*n+1]).max()),
            spectral_max=float(eigenvalues.real.max()),
            collective_spectral_max=float(collective_ev.real.max()),
            transverse_spectral_max=float(cell_ev.real.max()),
            multiset_error=float(cost[actual_index, expected_index].max()),
            physical_modes=len(eigenvalues), collective_modes=5,
            transverse_copies=n-1,
            cell_eigenvalues=[[float(z.real), float(z.imag)] for z in cell_ev],
            collective_eigenvalues=[[float(z.real), float(z.imag)] for z in collective_ev]))
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', default='docs/growing_profile_formation_protocol.json')
    parser.add_argument('--output', help='Optional new receipt path; existing files are not overwritten')
    args = parser.parse_args()
    result = analyze(json.loads(Path(args.protocol).read_text()))
    text = json.dumps(result, indent=2, allow_nan=False)+'\n'
    if args.output:
        with Path(args.output).open('x') as destination:
            destination.write(text)
    print(text, end='')
