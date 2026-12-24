"""Pre-outcome spectrum of a conservative periodic local-ligand model.

The finite-volume operator is independently assembled from the declared widths.
This diagnostic evaluates Jacobians only: no root search, fitting, stochastic
outcomes or trajectory integration is used.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from embryo.tristable import TristableCircuit


def geometry(widths, diffusivity):
    V = np.asarray(widths, float)
    n = len(V)
    distances = (V+np.roll(V, -1))/2.
    conductances = diffusivity/distances
    K = np.zeros((n, n))
    for i, g in enumerate(conductances):
        j = (i+1) % n
        K[i, i] += g
        K[j, j] += g
        K[i, j] -= g
        K[j, i] -= g
    return dict(widths=V, centers=np.cumsum(V)-V/2.,
                distances=distances, conductances=conductances,
                K=K, laplacian=-K/V[:, None])


def analyze(cfg, diffusivity):
    x = np.asarray(cfg['initial_cell'], float)
    F = cfg['initial_ligand']
    circuit = TristableCircuit(cfg['parameters'], F)
    A = circuit.jacobian(x, F)
    b = circuit.signal_derivative(x, F)
    l = cfg['ligand_parameters']
    q = l['basal']+l['vsf']*x[1]**l['z']/(l['Kaf']**l['z']+x[1]**l['z'])
    qprime = (l['vsf']*l['z']*l['Kaf']**l['z']*x[1]**(l['z']-1) /
              (l['Kaf']**l['z']+x[1]**l['z'])**2)
    rows = []
    for name, V in [('undivided16', np.ones(cfg['cells'])),
                    ('divided32', np.tile(cfg['daughter_fractions'], cfg['cells']))]:
        n = len(V)
        g = geometry(V, diffusivity)
        symmetric = g['K']/np.sqrt(V[:, None]*V[None, :])
        transport_eigenvalues = np.linalg.eigvalsh(symmetric)
        J = np.zeros((5*n, 5*n))
        for i in range(n):
            sl = slice(4*i, 4*i+4)
            J[sl, sl] = A
            J[sl, 4*n+i] = b
            J[4*n+i, 4*i+1] = qprime
        J[4*n:, 4*n:] = g['laplacian']-l['kdf']*np.eye(n)
        full_eigenvalues = np.linalg.eigvals(J)
        mode_eigenvalues = []
        for lam in transport_eigenvalues:
            block = np.zeros((5, 5))
            block[:4, :4] = A
            block[:4, 4] = b
            block[4, 1] = qprime
            block[4, 4] = -l['kdf']-lam
            mode_eigenvalues.append(np.linalg.eigvals(block))
        expected = np.concatenate(mode_eigenvalues)
        cost = abs(full_eigenvalues[:, None]-expected[None, :])
        actual_index, expected_index = linear_sum_assignment(cost)
        rows.append(dict(name=name, cells=n, length=float(V.sum()),
            cross_section=1., diffusivity=float(diffusivity),
            widths=V.tolist(), centers=g['centers'].tolist(),
            face_distances=g['distances'].tolist(),
            edge_conductances=g['conductances'].tolist(),
            K_symmetry_error=float(abs(g['K']-g['K'].T).max()),
            constant_null_error=float(abs(g['laplacian'].sum(-1)).max()),
            conservative_mass_error=float(abs(V@g['laplacian']).max()),
            laplacian_negative_eigenvalues=transport_eigenvalues.tolist(),
            spectral_gap=float(transport_eigenvalues[1]),
            maximum_transport_eigenvalue=float(transport_eigenvalues[-1]),
            physical_modes=5*n,
            uniform_rate_residual=max(float(abs(circuit.rhs(x, F)).max()),
                                      float(abs(q-l['kdf']*F))),
            full_spectral_max=float(full_eigenvalues.real.max()),
            modal_spectral_max=float(expected.real.max()),
            modal_growth_rates=[float(e.real.max()) for e in mode_eigenvalues],
            unstable_modes=int(sum(e.real.max() > 1e-10 for e in mode_eigenvalues)),
            multiset_error=float(cost[actual_index, expected_index].max())))
    return dict(version='growing-local-uniform-spectrum-v1', rows=rows,
        scope='Pre-outcome uniform-root physical Jacobians only; no trajectory integration, root search or experimental calibration.',
        kinetic_cell_block_eigenvalues=[[float(z.real), float(z.imag)]
                                       for z in np.linalg.eigvals(A)])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--initial-protocol', default='docs/growing_profile_formation_protocol.json')
    parser.add_argument('--transport-protocol', default='docs/progenitor_formation_protocol.json')
    parser.add_argument('--output', help='Optional new receipt; existing files are not overwritten')
    args = parser.parse_args()
    initial_path = Path(args.initial_protocol)
    transport_path = Path(args.transport_protocol)
    cfg = json.loads(initial_path.read_text())
    transport = json.loads(transport_path.read_text())
    result = analyze(cfg, transport['edge_conductance'])
    result['input_hashes'] = {str(p): hashlib.sha256(p.read_bytes()).hexdigest()
                              for p in [initial_path, transport_path]}
    text = json.dumps(result, indent=2, allow_nan=False)+'\n'
    if args.output:
        with Path(args.output).open('x') as destination:
            destination.write(text)
    print(text, end='')
