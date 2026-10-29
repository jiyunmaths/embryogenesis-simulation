"""Parameterized, instantaneous mechanics screen on saved mature phase fields.

This is a local force/observable derivative calculation, NOT a new integrator,
mechanics surrogate, sorting experiment, or long-time shape prediction.
"""
import argparse
from dataclasses import replace
from datetime import datetime, timezone
import hashlib
import itertools
import json
from pathlib import Path
import time

import numpy as np
from scipy.ndimage import label
from scipy.sparse.csgraph import connected_components

from .model import Config
from .mechanics_float64_reference import flux_divergence, geometry, rhs

BASIS = ('passive', 'tension', 'adhesion', 'polarity', 'tension_polarity')
RATES = ('moran_conductance', 'moran_area', 'axis_ratio', 'segregation',
         'total_conductance', 'total_area')


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024**2), b''):
            h.update(block)
    return h.hexdigest()


def write_json(path, value):
    path = Path(path)
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    tmp.replace(path)


def weights(cg, ca, chi):
    values = np.array([cg, ca, chi], float)
    if not np.isfinite(values).all() or np.any(values < 0) or np.any(values >= 1):
        raise ValueError('This original-law screen requires contrasts in [0,1)')
    return np.array([1., cg, ca, chi, cg * chi])


def force_basis(phi, activator, polarity, target, config):
    """Exact five-term decomposition of the float64 reference at fixed fields.

    gamma = gamma0 (1 + cg*r) (1 - chi*p.radial). No gamma-geometry
    derivative is added: the production model freezes gamma in its force.
    """
    c = config
    x = np.asarray(phi, dtype=np.float64)
    dx = 2*c.extent/c.grid
    volume, center = geometry(x, dx, c.extent)
    r = np.tanh(activator-1.)
    q = (x*(1-x))**2
    sumq = q.sum(0)
    sumrq = np.einsum('i,ijkl->jkl', r, q)
    excluded = (x*x).sum(0)[None] - x*x
    vf = c.volume_stiffness*(target-volume)/target
    coordinate = (np.arange(c.grid)+.5)*dx-c.extent
    fields = np.empty((5, *x.shape), dtype=np.float64)
    for i, u in enumerate(x):
        dq = 2*u-6*u*u+4*u*u*u
        radial = np.array(np.broadcast_arrays(
            coordinate[:, None, None]-center[i, 0],
            coordinate[None, :, None]-center[i, 1],
            coordinate[None, None, :]-center[i, 2]))
        direction = np.einsum('d,dijk->ijk', polarity[i], radial)
        direction /= np.sqrt((radial*radial).sum(0)+c.interface_width**2)
        gamma_p = -c.surface_tension*direction
        surface = c.surface_tension*(c.interface_width**2*
            flux_divergence(u, np.ones_like(u), dx)-dq)
        polar = c.interface_width**2*flux_divergence(u, gamma_p, dx)-gamma_p*dq
        fields[0, i] = (surface+vf[i]*6*u*(1-u)-c.repulsion*u*excluded[i]
                        +dq*c.adhesion*(sumq-q[i]))
        fields[1, i] = r[i]*surface
        fields[2, i] = dq*c.adhesion*r[i]*(sumrq-r[i]*q[i])
        fields[3, i] = polar
        fields[4, i] = r[i]*polar
    return fields


def moran(matrix, scores):
    z = np.asarray(scores)-np.mean(scores, axis=-1, keepdims=True)
    if matrix.sum() <= 0 or np.any((z*z).sum(-1) <= 0):
        raise ValueError('Moran statistic requires edges and nonconstant scores')
    return len(matrix)*np.einsum('...i,ij,...j->...', z, matrix, z)/(
        matrix.sum()*(z*z).sum(-1))


def moran_rate(matrix, matrix_rate, scores):
    z = scores-scores.mean()
    return float(len(z)*(z@matrix_rate@z)/(matrix.sum()*(z@z))
                 -moran(matrix, z)*matrix_rate.sum()/matrix.sum())


class Observables:
    """Geometry and analytic directional derivatives, fixed cell scores.

    Contact cutoff support is piecewise constant. Finite-difference checks
    reject a support crossing. Capped-union changes are checked numerically.
    """
    def __init__(self, phi, scores, config):
        self.phi = x = np.asarray(phi, dtype=np.float64)
        self.scores = np.asarray(scores, float)
        self.c = c = config
        self.dx = dx = 2*c.extent/c.grid
        self.dv = dx**3
        coordinate = (np.arange(c.grid)+.5)*dx-c.extent
        self.xyz = np.stack(np.meshgrid(coordinate, coordinate, coordinate, indexing='ij')).reshape(3, -1)
        self.h = x*x*(3-2*x)
        self.volumes = self.h.sum((1, 2, 3))*self.dv
        self.centers = self.h.reshape(len(x), -1)@self.xyz.T*self.dv/self.volumes[:, None]
        self.shell = x*(1-x)
        w = self.shell.reshape(len(x), -1)@self.shell.reshape(len(x), -1).T*self.dv
        np.fill_diagonal(w, 0.)
        self.support = (w > 0) & (w >= c.graph_contact_cutoff*w.max())
        self.area = np.where(self.support, 6*np.sqrt(2)/c.interface_width*w, 0.)
        self.offset = self.centers[:, None]-self.centers[None, :]
        self.distances = np.linalg.norm(self.offset, axis=-1)
        np.fill_diagonal(self.distances, 1.)
        if np.any(self.distances <= 0):
            raise ValueError('Coincident centers')
        self.g = self.area/self.distances
        self.occupied = self.h.sum(0)
        self.union = np.minimum(self.occupied, 1.)
        u = self.union.ravel()
        self.mass = u.sum()
        self.center = self.xyz@u/self.mass
        self.relative = self.xyz-self.center[:, None]
        self.covariance = (self.relative*u)@self.relative.T/self.mass
        self.eigen, self.vectors = np.linalg.eigh(self.covariance)
        if self.eigen[0] <= 0:
            raise ValueError('Degenerate tissue shape')
        self.axis_ratio = float(np.sqrt(self.eigen[-1]/self.eigen[0]))
        self.z = self.scores-self.scores.mean()
        self.znorm = np.sqrt(len(x)*(self.z@self.z))
        self.dipole = self.z@self.centers/self.znorm
        self.segregation = float(np.linalg.norm(self.dipole))

    def values(self):
        return dict(moran_conductance=float(moran(self.g, self.scores)),
                    moran_area=float(moran(self.area, self.scores)),
                    axis_ratio=self.axis_ratio, segregation=self.segregation,
                    total_conductance=float(self.g.sum()/2), total_area=float(self.area.sum()/2))

    def derivative(self, force):
        hd = 6*self.phi*(1-self.phi)*force
        vd = hd.sum((1, 2, 3))*self.dv
        cd = (hd.reshape(len(hd), -1)@self.xyz.T*self.dv-vd[:, None]*self.centers)/self.volumes[:, None]
        sd = (1-2*self.phi)*force
        wd = sd.reshape(len(sd), -1)@self.shell.reshape(len(sd), -1).T*self.dv
        wd = wd+wd.T
        ad = np.where(self.support, 6*np.sqrt(2)/self.c.interface_width*wd, 0.)
        dd = np.einsum('ijk,ijk->ij', self.offset, cd[:, None]-cd[None, :])/self.distances
        gd = ad/self.distances-self.g*dd/self.distances
        ud = np.where(self.occupied < 1, hd.sum(0), 0.).ravel()
        covd = ((self.relative*ud)@self.relative.T-self.covariance*ud.sum())/self.mass
        ed = np.einsum('ij,ik,kj->j', self.vectors, covd, self.vectors)
        ratio_rate = self.axis_ratio*.5*(ed[-1]/self.eigen[-1]-ed[0]/self.eigen[0])
        pd = self.z@cd/self.znorm
        if self.segregation <= 1e-12:
            raise ValueError('Chemical centroid moment has no differentiable norm')
        result = dict(moran_conductance=moran_rate(self.g, gd, self.scores),
                      moran_area=moran_rate(self.area, ad, self.scores),
                      axis_ratio=float(ratio_rate), segregation=float(self.dipole@pd/self.segregation),
                      total_conductance=float(gd.sum()/2), total_area=float(ad.sum()/2))
        return result, dict(volumes=vd, centers=cd, conductance=gd, area=ad, covariance=covd)


def combined(fields, coefficients):
    # Avoid broadcasting an additional five full-grid buffers.
    result = np.zeros_like(fields[0])
    for field, coefficient in zip(fields, coefficients):
        if coefficient:
            result += coefficient*field
    return result


def analyze_source(source, specification, progress):
    started = time.monotonic()
    path = Path(source['path'])
    if digest(path) != source['sha256']:
        raise ValueError('Source checkpoint hash mismatch')
    with np.load(path, allow_pickle=False) as z:
        meta = json.loads(str(z['metadata']))
        c = Config(**meta['config'])
        phi = z['phi'].astype(np.float64)
        a, p, target = (z[k].copy() for k in ('activator', 'polarity', 'target'))
        if (meta['divisions'] or meta['time'] != 258 or len(a) != 16 or c.feedback
                or c.differentiation or np.any(z['fate'])
                or str(z['chemical_method']) != 'compensated resident progressive development v1'):
            raise ValueError('Expected accepted feedback-off mature carry state')
        carry_max = float(abs(z['phase_carry']).max())
        if not np.isfinite(z['phase_carry']).all() or not np.isfinite(z['chemical_correction']).all():
            raise ValueError('Invalid saved numerical corrections')
        ids = z['ids'].tolist()
    c.validate()
    if np.any(a <= 0) or np.max(np.linalg.norm(p, axis=1)) > 1+1e-12:
        raise ValueError('Invalid activity/polarity')
    o = Observables(phi, np.log(a), c)
    quality = dict(volume_error=float(abs(o.volumes/target-1).max()),
                   radius_voxels=float(np.min((3*o.volumes/(4*np.pi))**(1/3))/o.dx),
                   boundary=float(max(o.union[0].max(), o.union[-1].max(), o.union[:, 0].max(),
                                      o.union[:, -1].max(), o.union[:, :, 0].max(), o.union[:, :, -1].max())),
                   max_cell_components=max(label(v >= .5)[1] for v in phi),
                   graph_components=int(connected_components(o.support, directed=False, return_labels=False)))
    limits = specification['limits']
    if not (quality['volume_error'] < .05 and quality['radius_voxels'] >= 4
            and quality['boundary'] < .01 and quality['max_cell_components'] == 1
            and quality['graph_components'] == 1):
        raise ValueError(f'Invalid source geometry: {quality}')
    fields = force_basis(phi, a, p, target, c)
    rates, tensor_rates = [], []
    for name, field in zip(BASIS, fields):
        progress(f"{source['key']}: {name}")
        rate, arrays = o.derivative(field)
        rates.append(rate)
        tensor_rates.append({key: value.tolist() for key, value in arrays.items()})
    validations = []
    for cg, ca, chi in specification['validation_points']:
        progress(f"{source['key']}: validate {cg}/{ca}/{chi}")
        coeff = weights(cg, ca, chi)
        f = combined(fields, coeff)
        independent_force = rhs(phi, a, p, target, replace(c, feedback=True,
            fate_tension=cg, fate_adhesion=ca, polarity_tension=chi))
        identity_error = float(abs(f-independent_force).max())
        del independent_force
        predicted = {k: float(sum(w*r[k] for w, r in zip(coeff, rates))) for k in RATES}
        checks = []
        for eps in specification['finite_difference_steps']:
            moved = Observables(phi+eps*f, np.log(a), c)
            actual = {k: (v-o.values()[k])/eps for k, v in moved.values().items()}
            errors = {k: abs(actual[k]-predicted[k]) for k in RATES}
            passed = all(errors[k] <= limits['derivative_absolute']+limits['derivative_relative']*abs(predicted[k]) for k in RATES)
            support = bool(np.array_equal(o.support, moved.support))
            checks.append(dict(eps=eps, errors=errors, support_unchanged=support, passed=passed and support))
            del moved
        validations.append(dict(parameters=[cg, ca, chi], force_identity_error=identity_error,
            checks=checks, passed=identity_error <= limits['force_identity'] and all(t['passed'] for t in checks)))
        del f
    rng = np.random.default_rng(specification['permutation_seed']+source['history'])
    shuffled = np.array([rng.permutation(o.scores) for _ in range(specification['permutations'])])
    null = moran(o.g, shuffled)
    observed = o.values()
    permutations = dict(count=len(null), seed=specification['permutation_seed']+source['history'],
        mean=float(null.mean()), sd=float(null.std()),
        clustering_upper_p=float((1+np.count_nonzero(null >= observed['moran_conductance']))/(1+len(null))),
        anticorrelation_lower_p=float((1+np.count_nonzero(null <= observed['moran_conductance']))/(1+len(null))))
    rows = []
    response = np.tanh(a-1)
    for cg, ca, chi in itertools.product(specification['c_gamma'], specification['c_A'], specification['chi']):
        coeff = weights(cg, ca, chi)
        rate = {k: float(sum(w*r[k] for w, r in zip(coeff, rates))) for k in RATES}
        excess = {k: rate[k]-rates[0][k] for k in RATES}
        tension_lower = float(np.min(c.surface_tension*(1+cg*response)*(1-chi*np.linalg.norm(p, axis=1))))
        adhesion = c.adhesion*(1+ca*np.outer(response, response))
        np.fill_diagonal(adhesion, np.inf)
        rows.append(dict(c_gamma=cg, c_A=ca, chi=chi, rate=rate, excess_over_passive=excess,
                         tension_lower_bound=tension_lower, adhesion_min=float(adhesion.min())))
    return dict(source=source, ids=ids, seconds=time.monotonic()-started, carry_max=carry_max,
        quality=quality, initial=observed, eigenvalues=o.eigen.tolist(),
        principal_axis=o.vectors[:, -1].tolist(), long_axis_gap=float((o.eigen[-1]-o.eigen[-2])/o.eigen[-1]),
        permutations=permutations, basis_names=BASIS, basis_rates=rates,
        basis_tensor_rates=tensor_rates, volumes=o.volumes.tolist(), centers=o.centers.tolist(),
        conductance=o.g.tolist(), area=o.area.tolist(), activator=a.tolist(), polarity=p.tolist(),
        validations=validations, rows=rows, passed=all(v['passed'] for v in validations)
        and all(r['tension_lower_bound'] > 0 and r['adhesion_min'] > 0 for r in rows))


def run(config, output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    spec = json.loads(Path(config).read_text())
    snapshot = dict(specification=spec, registered_utc=datetime.now(timezone.utc).isoformat(),
        source_sha256={str(Path(p).resolve()): digest(p) for p in
        (config, spec['design'], __file__, 'embryo/mechanics_float64_reference.py',
         'embryo/model.py', 'tests/test_mechanics_screen.py')})
    write_json(output/'protocol.json', snapshot)
    began = time.monotonic()
    def progress(message):
        write_json(output/'status.json', dict(state='running', current=message,
                   elapsed_seconds=time.monotonic()-began))
        print(message, flush=True)
    results = []
    try:
        for source in spec['sources']:
            progress(f"Loading {source['key']}")
            result = analyze_source(source, spec, progress)
            write_json(output/(source['key']+'.json'), result)
            results.append(result)
            if not result['passed']:
                raise RuntimeError(f"Derivative validation failed: {source['key']}")
        pairs = []
        for history in spec['histories']:
            a, b = [next(r for r in results if r['source']['history'] == history and r['source']['clock'] == clock)
                    for clock in ('coarse', 'fine')]
            errors = {k: max(abs(x['rate'][k]-y['rate'][k]) for x, y in zip(a['rows'], b['rows'])) for k in RATES}
            pairs.append(dict(history=history, maximum_rate_errors=errors,
                              passed=max(errors.values()) <= spec['limits']['source_clock_rate']))
        summary = dict(completed=True, passed=all(p['passed'] for p in pairs),
            independent_histories=len(spec['histories']), source_states=len(results),
            evaluations=sum(len(r['rows']) for r in results), pairs=pairs,
            seconds=time.monotonic()-began, result_files_sha256={
                r['source']['key']+'.json': digest(output/(r['source']['key']+'.json')) for r in results},
            scope='Instantaneous fixed-chemistry forces; no trajectories, new histories, sorting, stable axes or surrogate qualification.')
        write_json(output/'summary.json', summary)
        write_json(output/'status.json', dict(state='completed' if summary['passed'] else 'failed_source_clock_gate', **summary))
        return summary
    except Exception as error:
        write_json(output/'status.json', dict(state='failed', error=repr(error), completed_sources=len(results),
                                             elapsed_seconds=time.monotonic()-began))
        raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    run(args.config, args.output)
