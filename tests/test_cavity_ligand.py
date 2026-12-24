"""Fast tests of the cavity ligand compartment (cavity_ligand='compartment' in embryo/pocket_body.py)."""
import numpy as np
import pytest

from embryo import live_cavity as lc
from embryo import pocket_body as pb
from tests.test_pocket_body import eight

ref = lc.ref
CLOCK = ("BDF", 1e-10, 1e-12)


def setup(water=30., **changes):
    """Eight equal cells at the uniform state with one central body of ``water`` units."""
    sites, shares, bounds, fit = eight()
    m = pb.BodyCavity(lc.LiveCavityParams.lens(body_fraction=.8, **changes))
    dry = float(fit["v_env"])
    m.cell_vols, m.dry, m.cell_rho = shares, dry, np.zeros(8)
    assert m.add_body(sites, fit, bounds, np.zeros(3), water, 0., sites[[0, 7]], 0., "test", (0, 7))
    vols = np.full(8, ref.V_CELLS_TOT/8)
    rates = np.tile([ref.Q_TOT/8, ref.U_TOT/8], (8, 1))
    unit = dry*lc.VUNIT_FRACTION
    view = pb.cell_view(m.full_fit, 8)
    g, capacity = m.signal(sites, view, vols, None, unit, None) if m.compartment else lc.signal_network(sites, view, vols, None, unit, None)
    net = lc.kinetics(vols, rates, g, capacity)
    y = net.kinetics.uniform()
    amounts = net.amounts(y).reshape(3, 8).T
    return m, vols, rates, g, capacity, amounts, unit


def advance(m, vols, rates, g, capacity, amounts, steps=1, dt=.25):
    reaction, pooled = np.zeros(3), 0.
    for k in range(steps):
        net, amounts, reaction, pooled = m.grn_step(vols, rates, g, capacity, amounts, reaction, k*dt, dt, CLOCK)
    return net, amounts, reaction, pooled


def test_compartment_is_the_default_and_capacity_rule_still_runs():
    assert lc.LiveCavityParams().cavity_ligand == "compartment" and lc.LiveCavityParams().cavity_ligand_decay == 0.
    m, vols, rates, g, capacity, amounts, unit = setup(cavity_ligand="capacity")
    assert not m.compartment
    net, after, reaction, pooled = advance(m, vols, rates, g, capacity, amounts)
    assert pooled == 0. and m.body_ligand.tolist() == [0.] and m.ligand_trace == []


def test_compartment_keeps_cell_capacity_and_couples_facing_cells():
    m, vols, rates, g, capacity, amounts, unit = setup(cavity_ligand="compartment")
    assert capacity == pytest.approx(lc.CFG["eta"]*vols)
    assert m.body_coupling.shape == (8, 1) and (m.body_coupling > 0).all()
    assert m.body_coupling[:, 0] == pytest.approx(np.full(8, m.body_coupling.mean()), rel=.05)


def test_ligand_ledger_closes_with_a_compartment():
    for decay in (0., 1.):
        m, vols, rates, g, capacity, amounts, unit = setup(cavity_ligand="compartment", cavity_ligand_decay=decay)
        start = amounts[:, 2].sum()
        net, after, reaction, pooled = advance(m, vols, rates, g, capacity, amounts, steps=3)
        assert pooled == pytest.approx(m.body_ligand.sum()) and pooled > 0.
        assert after[:, 2].sum()+pooled-start-reaction[0]+reaction[1]+reaction[2] == pytest.approx(0., abs=1e-9)
        assert len(m.ligand_trace) == 3 and m.ligand_trace[-1]["bodies"][0]["concentration"] > 0.


def control(vols, rates, g, capacity, amounts, steps, dt):
    """The same cells with no cavity."""
    m = pb.BodyCavity(lc.LiveCavityParams.lens(body_fraction=.8, cavity_ligand="compartment"))
    return advance(m, vols, rates, g, capacity, amounts, steps, dt)[1][:, 2]/capacity


def test_stable_cavity_fills_to_the_cells_level():
    m, vols, rates, g, capacity, amounts, unit = setup(cavity_ligand="compartment")
    alone = control(vols, rates, g, capacity, amounts, 40, 1.)
    net, after, _, _ = advance(m, vols, rates, g, capacity, amounts, steps=40, dt=1.)
    cells = after[:, 2]/capacity
    cavity = m.body_ligand[0]/(unit*30.)
    # At rest a cavity without decay holds ligand at the level of the cells around it: it is no sink.
    # (The cells themselves need not end where they would without it: the network has several rest states.)
    assert cavity == pytest.approx(cells.mean(), rel=1e-3) and cells.mean() > .95*alone.mean()


def test_decaying_cavity_is_a_sink():
    m, vols, rates, g, capacity, amounts, unit = setup(cavity_ligand="compartment", cavity_ligand_decay=1.)
    alone = control(vols, rates, g, capacity, amounts, 40, 1.)
    net, after, _, _ = advance(m, vols, rates, g, capacity, amounts, steps=40, dt=1.)
    cells = after[:, 2]/capacity
    assert cells.mean() < alone.mean() and m.body_ligand[0]/(unit*30.) < .9*cells.mean()


def test_ligand_of_a_closed_or_merged_body_is_kept():
    m, vols, rates, g, capacity, amounts, unit = setup(cavity_ligand="compartment")
    net, after, reaction, pooled = advance(m, vols, rates, g, capacity, amounts, steps=2)
    held, in_cells = float(m.body_ligand.sum()), after[:, 2].sum()
    m.drop_bodies(np.array([False]))
    assert m.nb == 0 and m.pending_ligand == pytest.approx(held)
    net, final, r2, pooled = m.grn_step(vols, rates, g, capacity, after, np.zeros(3), 0., 1e-6, CLOCK)
    assert pooled == 0. and m.pending_ligand == 0.
    assert final[:, 2].sum()-r2[0]+r2[1]+r2[2] == pytest.approx(in_cells+held, rel=1e-9)


def test_secretion_into_the_cavity_enriches_it_and_keeps_the_ledger():
    plain = setup(cavity_ligand="compartment")
    m, vols, rates, g, capacity, amounts, unit = setup(cavity_ligand="compartment", cavity_secretion=5., cavity_exchange=.1)
    assert m.body_coupling == pytest.approx(.1*plain[0].body_coupling)
    assert (m.body_share > 0).all() and (m.body_share <= 1.).all() and plain[0].body_share.sum() == 0.
    start = amounts[:, 2].sum()
    net, after, reaction, pooled = advance(m, vols, rates, g, capacity, amounts, steps=40, dt=1.)
    assert after[:, 2].sum()+pooled-start-reaction[0]+reaction[1]+reaction[2] == pytest.approx(0., abs=1e-8)
    cells = after[:, 2]/capacity
    assert m.body_ligand[0]/(unit*30.) > 1.05*cells.mean()


def routed(m, vols, rates, g, capacity, unit, uptake=True):
    n = 8
    room = np.array([unit*30.])
    coupling = np.block([[g, m.body_coupling], [m.body_coupling.T, np.zeros((1, 1))]])
    net = pb.RoutedNetwork(vols, np.r_[capacity, room], coupling, np.arange(n), rates[:, 0], rates[:, 1],
                           np.r_[np.full(n, .5), 0.], lc.CFG["length_squared"])
    sense = np.hstack((np.diag(1.-m.body_read.sum(axis=1)), m.body_read))
    return net.with_route(np.vstack((np.diag(1.-m.body_share.sum(axis=1)), m.body_share.T)), sense, sense if uptake else None)


def test_routed_network_jacobian_matches_finite_differences():
    for uptake in (True, False):
        m, vols, rates, g, capacity, amounts, unit = setup(cavity_ligand="compartment", cavity_secretion=2., cavity_sensing=1.5)
        net = routed(m, vols, rates, g, capacity, unit, uptake)
        assert (m.body_read > 0).all() and net.sense[:, -1] == pytest.approx(m.body_read[:, 0])
        y = np.r_[amounts[:, 0], amounts[:, 1], amounts[:, 2], .3*amounts[:, 2].mean()]
        jac = net.jacobian(y)
        for k in (0, 3, 9, 17, 22, 24):
            h = 1e-6*max(abs(y[k]), 1e-3)
            e = np.zeros_like(y); e[k] = h
            assert jac[:, k] == pytest.approx((net.rhs(y+e)-net.rhs(y-e))/(2*h), rel=1e-5, abs=1e-7)
    with pytest.raises(ValueError):
        net.with_route(np.zeros((9, 8)))
    with pytest.raises(ValueError):
        net.with_route(net.route, np.zeros((8, 9)))


def test_without_sensing_the_routed_network_is_the_plain_one():
    m, vols, rates, g, capacity, amounts, unit = setup(cavity_ligand="compartment")
    assert m.body_read.sum() == 0. and m.body_share.sum() == 0.
    net = routed(m, vols, rates, g, capacity, unit)
    coupling = np.block([[g, m.body_coupling], [m.body_coupling.T, np.zeros((1, 1))]])
    plain = lc.AmountRegulatoryNetwork(vols, net.capacities, coupling, np.arange(8), rates[:, 0], rates[:, 1],
                                       net.bulk_decay, lc.CFG["length_squared"])
    y = np.r_[amounts[:, 0], amounts[:, 1], amounts[:, 2], .3*amounts[:, 2].mean()]
    assert net.rhs(y) == pytest.approx(plain.rhs(y), rel=1e-13, abs=0.) and net.jacobian(y) == pytest.approx(plain.jacobian(y), rel=1e-13, abs=1e-300)


def test_cells_read_and_take_from_the_cavity():
    m, vols, rates, g, capacity, amounts, unit = setup(cavity_ligand="compartment", cavity_secretion=5., cavity_exchange=.1,
                                                       cavity_sensing=5.)
    start = amounts[:, 2].sum()
    net, after, reaction, pooled = advance(m, vols, rates, g, capacity, amounts, steps=20, dt=1.)
    assert after[:, 2].sum()+pooled-start-reaction[0]+reaction[1]+reaction[2] == pytest.approx(0., abs=1e-8)
    read = np.array(m.ligand_trace[-1]["read"])
    cavity = m.ligand_trace[-1]["bodies"][0]["concentration"]
    own = after[:, 2]/capacity
    weight = m.body_read[:, 0]
    assert read == pytest.approx((1.-weight)*own+weight*cavity, rel=1e-12)
    # Uptake follows the reading unless switched off: only then does the cavity site lose ligand to cells.
    y = np.r_[after[:, 0]/vols, np.r_[after[:, 2], m.body_ligand]]
    for uptake, positive in ((True, True), (False, False)):
        loss = routed(m, vols, rates, g, capacity, unit, uptake).signal_terms(y[:8], y[8:])["uptake_loss"]
        assert (loss[-1] > 0.) == positive and (loss[:8].sum() > 0.) == (not positive)   # here every cell reads only the cavity
