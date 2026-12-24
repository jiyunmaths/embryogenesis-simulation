import json, math
from pathlib import Path
import numpy as np
import pytest
from embryo import rim_force_balance as R
from embryo.vertex_complex import tetrahedral_mesh, SharedVertexComplex
from benchmarks.rim_force_balance import decide, order

L = (3/(4*math.pi))**(1/3)
PROTOCOL = Path(__file__).resolve().parents[1]/'docs/rim_force_balance_protocol.json'


def perturbed(n=6):
    mesh = tetrahedral_mesh(n, 1., .6)
    rng = np.random.default_rng(3)
    c = SharedVertexComplex(mesh['vertices'], mesh['cell_faces'], mesh['interface_faces'], target_volumes=mesh['target_volumes'])
    x, _ = c.retract_volumes(mesh['vertices']+.01*rng.standard_normal(mesh['vertices'].shape))
    return mesh, c, x


@pytest.mark.parametrize('n', [3, 6, 9])
def test_vertex_classes_match_construction(n):
    mesh = tetrahedral_mesh(n, 1., .6)
    classes = R.classify(R.topology(mesh['cell_faces']), len(mesh['vertices']))
    count = {c: int(np.sum(classes == c)) for c in R.CLASSES}
    assert count['quadruple'] == 1 and count['outer_junction'] == 4
    assert count['triple_line'] == 4*(n-1) and count['rim'] == 6*(n-1)
    assert sum(count.values()) == len(mesh['vertices'])


def test_one_facet_reproduces_parent_readout_on_perturbed_mesh():
    mesh, c, x = perturbed()
    ours = R.rim_estimators(x, R.topology(mesh['cell_faces']), 1., 1.2)
    theirs = c.reference_readout(x)
    assert max(v['one_facet_rms'] for v in ours.values()) == pytest.approx(theirs['raw_facet_rim_force_rms_scaled'], rel=1e-13)


def test_constrained_force_matches_mechanics_velocity():
    mesh, c, x = perturbed()
    force = R.constrained_force(x, mesh['cell_faces'], R.topology(mesh['cell_faces']), 1., 1.2)
    velocity, record = c.velocity(x)
    np.testing.assert_allclose(-.05*force['residual']/force['masses'][:, None], velocity, atol=1e-13, rtol=0)
    np.testing.assert_allclose(force['pressures'], record['multipliers'], rtol=1e-12)


def test_quadratic_conormal_is_exact_on_a_quadratic_patch():
    a, b, d = .7, -.4, .3
    grid = [(i*.1, j*.1) for j in range(5) for i in range(-4, 5)]
    x = np.array([(u, w, a*u*u+b*w*w+d*u*w) for u, w in grid])
    k = lambda i, j: j*9+(i+4)  # vertex index of grid point (0.1 i, 0.1 j)
    faces = []
    for j in range(4):
        for i in range(-4, 4):
            p, q, r, s = k(i, j), k(i+1, j), k(i, j+1), k(i+1, j+1)
            faces += [(p, q, r), (q, s, r)]
    faces = np.array(faces)
    edge = (k(0, 0), k(1, 0))  # (0,0)-(0.1,0) on the boundary w=0
    face = next(tuple(f) for f in faces if edge[0] in f and edge[1] in f)
    got = R.quadratic_conormal(x, edge, face, faces, depth=2)
    # analytic: at (0.05, 0): tangent along rim follows the surface curve w=0
    u = .05
    tu = np.array([1, 0, 2*a*u]); tw = np.array([0, 1, d*u])
    expected = tw-(tw@tu)/(tu@tu)*tu
    expected /= np.linalg.norm(expected)
    # the fit is centred on the chord midpoint, so allow the chord sag
    np.testing.assert_allclose(got, expected, atol=2e-3)


def test_normal_field_has_no_reparameterization_part_at_interiors():
    mesh = tetrahedral_mesh(6, 1., .6)
    x = mesh['vertices']
    patches = R.topology(mesh['cell_faces'])
    classes = R.classify(patches, len(x))
    normals = R.vertex_normals(x, patches, len(x))
    remaining, tangential = R.split_velocity(x, normals, patches, classes)
    interior = np.isin(classes, ['free_interior', 'interface_interior'])
    assert np.abs(tangential[interior]).max() < 1e-14
    assert np.allclose(remaining+tangential, normals)


def test_estimators_on_exact_geometry_have_the_registered_orders():
    vals = {}
    for n in (12, 24):
        mesh = tetrahedral_mesh(n, 1., .6)
        s = R.snapshot(mesh['vertices'], mesh['cell_faces'], 1., 1.2, .05, L)
        vals[n] = (s['one_facet_rim_rms_max'], s['quadratic_rim_rms_max'])
    assert order(vals[12][1], vals[24][1], 12, 24) >= 1.8
    assert order(vals[12][0], vals[24][0], 12, 24) <= 1.5


def test_decision_logic():
    protocol = json.loads(PROTOCOL.read_text())
    def case(n, clock, q, disc=1e-4, rem=1e-5):
        return dict(subdivisions=n, clock=clock, quadratic_rim_rms_max=q, discrete_rim_force_max=disc,
                    remaining_rms_speed_max=rem, speed_reproduction_relative=0., one_facet_reproduction_relative=0.)
    controls = dict(quadratic_order_12_24=2.2, one_facet_order_12_24=1.3)
    good = [case(n, c, q) for n, q in ((6, .2), (9, .1), (12, .06)) for c in ('base', 'refined')]
    assert decide(protocol, good, controls)['outcome'] == 'rim_failure_is_estimator_bias'
    flat = [case(n, c, q) for n, q in ((6, .2), (9, .15), (12, .14)) for c in ('base', 'refined')]
    assert decide(protocol, flat, controls)['outcome'] == 'equilibrated_but_rim_geometry_biased'
    imbalance = [dict(c, discrete_rim_force_max=.05) for c in good]
    assert decide(protocol, imbalance, controls)['outcome'] == 'rim_force_imbalance'
    moving = [dict(c, remaining_rms_speed_max=2e-4) for c in good]
    assert decide(protocol, moving, controls)['settling'] == 'shape_still_moving'
    assert decide(protocol, good, dict(controls, quadratic_order_12_24=1.))['outcome'] == 'invalid'
