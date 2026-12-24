"""Pre-outcome operator, fluctuation and uniform-root checks; no cohort solves."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from embryo.division_transport_control import parent_rate_geometry, control_cfl
from embryo.growing_local_transport import ring_geometry, cfl_number
from embryo.tristable import TristableCircuit, _hill_derivative


def spectral_report(cfg, geometry):
    n = len(geometry['widths'])
    x, F = np.asarray(cfg['initial_cell']), cfg['initial_ligand']
    p, l = cfg['parameters'], cfg['ligand_parameters']
    cell = TristableCircuit(p, F)
    Jcell = cell.jacobian(x, F)
    coupling = cell.signal_derivative(x, F)
    qp = l['vsf'] * _hill_derivative(x[1], l['Kaf'], l['z'])
    J = np.zeros((5*n, 5*n))
    for i in range(n):
        J[4*i:4*i+4, 4*i:4*i+4] = Jcell
        J[4*i:4*i+4, 4*n+i] = coupling
        J[4*n+i, 4*i+1] = qp
    J[4*n:, 4*n:] = geometry['laplacian']-l['kdf']*np.eye(n)
    direct = np.linalg.eigvals(J)
    modal, growth = [], []
    for decay in -geometry['transport_eigenvalues']:
        block = np.zeros((5, 5))
        block[:4, :4] = Jcell
        block[:4, 4] = coupling
        block[4, 1] = qp
        block[4, 4] = -l['kdf']-decay
        eigenvalues = np.linalg.eigvals(block)
        modal.extend(eigenvalues)
        growth.append(float(eigenvalues.real.max()))
    modal = np.asarray(modal)
    rows, cols = linear_sum_assignment(abs(direct[:, None]-modal[None, :]))
    return dict(cells=n, physical_modes=5*n,
                maximum_real_growth=float(direct.real.max()),
                unstable_modes=int(np.sum(direct.real > 1e-12)),
                modal_growth_rates=growth,
                modal_spectrum_error=float(abs(direct[rows]-modal[cols]).max()),
                transport_decay_eigenvalues=np.sort(-geometry['transport_eigenvalues']).tolist())


def report(cfg):
    n, f, D = cfg['cells'], np.asarray(cfg['daughter_fractions']), cfg['diffusivity']
    control = parent_rate_geometry(n, f, D)
    parent = ring_geometry(np.ones(n), D)
    geometric = ring_geometry(np.tile(f, n), D)
    P, R, L = (control[key] for key in ['copy_lift', 'family_average', 'laplacian'])
    eta = control['sibling_decay_rate']
    identity = dict(
        average_after_copy=float(abs(R@P-np.eye(n)).max()),
        copied_parent_flow=float(abs(L@P-P@parent['laplacian']).max()),
        family_average_flow=float(abs(R@L-parent['laplacian']@R).max()),
        modal_decomposition=float(abs(L-P@parent['laplacian']@R+eta*(np.eye(2*n)-P@R)).max()),
        conservative_mass=float(abs(control['widths']@L).max()),
        stiffness_symmetry=float(abs(control['K']-control['K'].T).max()),
        constant_nullspace=float(abs(L.sum(1)).max()),
    )
    expected = np.sort(np.r_[parent['transport_eigenvalues'], np.full(n, -eta)])
    identity['transport_spectrum'] = float(abs(np.sort(control['transport_eigenvalues'])-expected).max())
    spectra = dict(geometric=spectral_report(cfg, geometric),
                   parent_rate=spectral_report(cfg, control))
    cfl = dict(geometric=cfl_number(geometric['widths'], geometric['edge_conductances'],
                                   2*cfg['fine_step'], cfg['ligand_parameters']['kdf']),
               parent_rate=control_cfl(control, 2*cfg['fine_step'], cfg['ligand_parameters']['kdf']))
    return dict(version='division-mechanism-operator-preflight-v1',
                source_protocol='docs/growing_local_formation_protocol.json',
                identities=identity, spectra=spectra, coarse_cfl=cfl,
                parent_rate_sibling_decay=eta,
                family_noise_variance_at_copied_reaction_rates=dict(
                    capacity_scaled=1., unit_capacity=float(np.sum(f*f))),
                passed=bool(max(identity.values()) <= 1e-12
                            and max(cfl.values()) <= 1
                            and max(row['modal_spectrum_error'] for row in spectra.values()) <= 1e-12),
                scope='Pre-outcome algebra and physical uniform-root Jacobians only. No stochastic formation integrations, root searches, fitted rates or assertion about all finite-amplitude states.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    source = Path('docs/growing_local_formation_protocol.json')
    result = report(json.loads(source.read_text()))
    result['input_hashes'] = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in [
        source, Path('embryo/division_transport_control.py'), Path(__file__),
        Path('embryo/tristable.py'),
    ]}
    with Path(args.output).open('x') as stream:
        stream.write(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k: result[k] for k in ['passed', 'identities', 'coarse_cfl', 'parent_rate_sibling_decay', 'family_noise_variance_at_copied_reaction_rates']}))
    raise SystemExit(0 if result['passed'] else 1)


if __name__ == '__main__':
    main()
