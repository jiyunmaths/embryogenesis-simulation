"""Exploratory screens of a POSITION GATE on identity and signalling (unregistered; no forecasts; nothing here is a result).

Why: in the current best configuration (`explore_retention` batch k2, arm layer_combo) the NANOG / GATA6 decision and
the ligand source run in every cell, trophectoderm-class cells included (84-92 of 128 cells; deep review of 15 Dec 2026,
`reviews/2026-12-15-claude-unified-model-deep-review.md`).  In the embryo only inner-mass cells choose between the two
fates and secrete FGF4.  The user made the inner-mass-only reading the standard for this work on 15 Dec 2026.

The gate (class `GateCavity`): the passive TE / ICM switch of `benchmarks/trophectoderm_layer.py` gives every cell a
TE-class level u.  With `gate` = kappa > 0 a cell's NANOG and GATA6 are removed at the extra first-order rates

    kappa * r * NANOG            and            kappa * r * GATA6 / tau_g,          r = 1 - 1 / (1 + (u / 0.2)^2)

so both fall by the factor 1 + kappa * r in a TE-class cell and are untouched in an ICM-class cell (r near 0).  The
model's secretion is proportional to NANOG, so the ligand source closes in TE-class cells by the same rule.  The term
is added outside the reaction clock.  Further options:

    q           factor on every cell's secretion capacity (the source shrinks to the inner mass, so the total falls)
    te_uptake   'class': a cell's ligand uptake capacity is multiplied by 1 - r (TE-class cells stop being a sink)
    q_icm       c: a cell's secretion capacity is multiplied by 1 + (c - 1) * s, s = 1 - 1 / (1 + (v / 0.2)^2) with v the
                cell's ICM-class level (no change in outer and unclassed cells).  Why: Fgf4 needs SOX2, which the same
                Hippo switch confines to inner cells; and a uniform q > 1 with a slow gate floods the embryo before
                compaction (smoke3: every cell GATA6-high at 8 cells with q = 2).
                With `gate_lag` the boost matures on the gate's clock: s is passed through the same lag and
                exponent to m, and the factor is 1 + (c - 1) * kappa m / (1 + kappa m) - the mirror image of the
                gate's steady factor 1 / (1 + kappa w^h).  (smoke4: without this, cells with a partial ICM-class
                level boost the source from 16 cells on and every cell turns GATA6-high; with no boost every
                ICM-class cell turns NANOG-high by 52 cells.)
    gate_lag    tau > 0: the gate does not follow r at once.  Each cell carries w with dw/dt = (r - w) / tau (a daughter
                inherits its mother's w; w = 0 in the zygote) and the gate uses w^h in place of r, h = `gate_hill`
                (default 1).  Why: with the instant gate every cell loses NANOG and GATA6 while it is still an outer
                cell at 8-32 cells, so inner cells restart from near zero at about t = 10 and decide within four time
                units (p1, p2); in the embryo outer cells keep both proteins well past the 32-cell stage.

`benchmarks/explore_retention.py` is not edited (it is pinned by coupled-lead-confirmation-v1 once that is registered):
this file swaps the model class in its own worker processes and writes to its own output folder.

    python -m benchmarks.explore_gate run --batch p1 --seeds 1313 1314 --end 27 --workers 1 --max-wall 4000
"""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from unittest.mock import patch

import numpy as np

import benchmarks.explore_retention as x

pb, tl = x.pb, x.tl
OUT = x.OUT.parent / 'explore-gate'


class GateCavity(x.ExploreCavity):
    x_gate = 0                               # network intervals integrated with the gate

    def te_level(self, addresses):
        return 1. - tl.rep(np.array([self.layer[a][1] for a in addresses], float))

    def lagged(self, addresses, r, t, dt, name='x_w'):
        tau = float(self.o.get('gate_lag', 0.))
        if tau <= 0.:
            return r
        store = self.__dict__.setdefault(name, {})
        last = self.__dict__.get(name + '_end')
        assert last is None or abs(t - last) < 1e-9, ('the lag needs one network interval after another', last, t)
        setattr(self, name + '_end', t + dt)

        def prior(a):
            while a not in store and a:
                a = a[:-1]
            return store.get(a, 0.)

        w = r + (np.array([prior(a) for a in addresses]) - r) * np.exp(-dt / tau)
        setattr(self, name, dict(zip(addresses, w)))
        assert np.all((w >= -1e-12) & (w <= 1. + 1e-12))
        return np.clip(w, 0., 1.)**float(self.o.get('gate_hill', 1.))

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        o = self.o
        kappa, q, uptake, icm = float(o.get('gate', 0.)), float(o.get('q', 1.)), o.get('te_uptake'), float(o.get('q_icm', 1.))
        if kappa <= 0. and q == 1. and uptake is None and icm == 1.:
            return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)
        r = self.lagged(self.grn_addresses, self.te_level(self.grn_addresses), t, dt)
        rates = np.array(rates, float)
        assert rates.shape == (len(r), 2)
        rates[:, 0] *= q
        if icm != 1.:
            s = 1. - tl.rep(np.array([self.layer[a][2] for a in self.grn_addresses], float))
            assert np.all((s >= 0.) & (s <= 1.))
            if float(o.get('gate_lag', 0.)) > 0.:            # the boost matures like the gate: kappa m / (1 + kappa m)
                m = max(kappa, 0.) * self.lagged(self.grn_addresses, s, t, dt, 'x_wi')
                s = m / (1. + m)
            rates[:, 0] *= 1. + (icm - 1.) * s
        if uptake == 'class':
            rates[:, 1] *= 1. - r
        elif uptake is not None:
            raise ValueError(f'unknown te_uptake {uptake!r}')
        if kappa <= 0.:
            return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)
        native = pb.ref.integrate_grn_interval

        def integrate(net, *args, **kwargs):
            raw_rhs, raw_jac = net.rhs, net.jacobian
            n = net.n
            assert len(r) == n
            loss = kappa * np.r_[r, r / net.kinetics.tau_g]
            rows = np.arange(2 * n)

            def rhs(a):
                value = np.array(raw_rhs(a), float)
                value[:2 * n] -= loss * np.asarray(a, float)[:2 * n]
                return value

            def jacobian(a):
                value = np.array(raw_jac(a), float)
                value[rows, rows] -= loss
                return value

            self.x_gate += 1
            with patch.object(net, 'rhs', rhs), patch.object(net, 'jacobian', jacobian):
                return native(net, *args, **kwargs)

        # patched first, so the screen's reaction clock (applied in the parent class) wraps the raw rates and the
        # gate term is added to the clocked rates
        with patch.object(pb.ref, 'integrate_grn_interval', integrate):
            return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)


# ----------------------------------------------------------------------------- batches
COMBO = x.BATCHES['k1']['combo115']          # cheap mechanics base (one descent step) + the identity / signalling combination
PLAIN = dict(COMBO, settings=dict(commit_time=.5))                       # the same without the hand-set gain switch at t = 16
LEAD = dict(x.BATCHES['k2']['layer_combo'])
BATCHES = dict(
    # p1: the gate alone, with and without the gain switch, and three ways to make up for the smaller source
    p1=dict(gate30=dict(COMBO, gate=30.),
            gate30_plain=dict(PLAIN, gate=30.),
            gate30_q2=dict(PLAIN, gate=30., q=2.),
            gate30_q3=dict(PLAIN, gate=30., q=3.),
            gate30_nosink=dict(PLAIN, gate=30., te_uptake='class')),
    smoke=dict(gate30=dict(COMBO, gate=30.), gate30_nosink_q2=dict(PLAIN, gate=30., q=2., te_uptake='class')),
)


# p2 (16 Dec): p1 gave both fates in the inner mass only at q = 3 (16:22 and 18:18 NANOG:GATA6 among ICM-class cells;
# q = 3 is about all cells / ICM-class cells, i.e. the old total source), with no gain switch.  Does that variant keep
# the stage-dependent response to a signalling block (control = p1/gate30_q3, read at t = 27 on ICM-class cells), and
# does it keep the layering on the full mechanics of the lead configuration (four descent steps, cavity exponent 3)?
Q3 = dict(PLAIN, gate=30., q=3.)


def _block(base, start):
    return dict(base, settings=dict(base['settings'], signal_treatment=((start, 1e9, 0., 0.),)))


BATCHES['p2'] = {'block_032514_R4_q3': _block(Q3, 19.), 'block_051514_R3_q3': _block(Q3, 18.25),
                 'lead_gate_q3': dict(LEAD, settings=dict(commit_time=.5), gate=30., q=3.),
                 'block_041114_R5_q3': _block(Q3, 10.), 'block_072814_R3P_q3': _block(Q3, 12.125)}
BATCHES['smoke2'] = {'lead_gate_q3': BATCHES['p2']['lead_gate_q3'], 'block_q3': _block(Q3, 4.75)}


# p3 (16 Dec): p2 result - with the instant gate the two fates and the layering hold on the lead mechanics, but inner
# cells decide between t = 13 and 17 (64-89 cells: 0-20% undecided, embryo 48%), an early block converts every cell in
# both early litters, and a late block moves only 2-4 cells.  The instant gate also wipes NANOG and GATA6 in every cell
# at 8 cells (all cells are outer then), so the inner cells restart from near zero.  Controls only, cheap base: a gate
# that closes slowly (lag 4, 8 or 12 time units, exponent 4: at lag 8 a cell's NANOG and GATA6 are halved about 4.5
# units after it turns TE-class and down tenfold after about 11), with the source made up in ICM-class cells only
# (q_icm 3 or 2) or not at all; and, for comparison, the instant gate with a stronger reaction clock.
def _lag(tau, icm=1.):
    return dict(PLAIN, gate=30., gate_lag=tau, gate_hill=4., q_icm=icm)


BATCHES['p3'] = {'lag8h4_icm3': _lag(8., 3.), 'lag12h4_icm3': _lag(12., 3.), 'lag4h4_icm3': _lag(4., 3.), 'lag8h4_icm2': _lag(8., 2.),
                 'q3_c5': dict(Q3, clock=5.), 'lag8h4_icm4': _lag(8., 4.)}
BATCHES['smoke3'] = {'inst_q3': Q3, 'lagtiny_q3': dict(Q3, gate_lag=1e-9), 'lag8h4_q2': dict(PLAIN, gate=30., gate_lag=8., gate_hill=4., q=2.)}
BATCHES['smoke5'] = {'lag8h4_icm3': _lag(8., 3.)}
BATCHES['smoke4'] = {'inst_q3': Q3, 'lag8h4_icm3': _lag(8., 3.), 'lag8h4_q1': _lag(8.)}    # run before the boost was given the lag


# p4 (16 Dec): p3 result - the slow gate with a lagged ICM boost is worse (ICM 70-90% NANOG-high at boost 2-3, fates
# still early, TE-class cells end GATA6-labelled; boost 4 is close to the embryo's table in 1314 and not in 1313).  The
# instant gate with a stronger reaction clock (q3_c5) delays the decision but too far: 64-89 cells 27 / 21 / 53 against
# 17 / 35 / 48, 90-119 cells 27 / 29 / 44 against 38 / 50 / 12.  Clock 3 is too fast and clock 5 too slow late, so: the
# factor in between, and stronger factors over a narrower slow zone (hold near balance, release sooner).
BATCHES['p4'] = {name: dict(Q3, **o) for name, o in dict(
    q3_c4=dict(clock=4.), q3_c4z30=dict(clock=4., clock_z=.3), q3_c5z30=dict(clock=5., clock_z=.3),
    q3_c6z25=dict(clock=6., clock_z=.25), q3_c4z50=dict(clock=4., clock_z=.5), q3_c8z20=dict(clock=8., clock_z=.2)).items()}


# p5, p6 (16 Dec): p4 result - mean absolute distance of the two-history mean ICM-class stage table to the open Saiz
# table, in points: clock 3 11.1, 4 7.7, 4/.3 7.0, 4/.5 6.2, 5 11.0, 5/.3 9.4, 6/.25 4.5, 8/.2 7.5.  The two histories
# differ by 6-16 points within one setting, so only the coarse ranking means anything; 6/.25 (9/5/86, 25/32/43,
# 33/44/23, 45/47/8) and 8/.2 (smallest history gap) go forward.  p5: the four inhibitor blocks on 6/.25 (control =
# p4/q3_c6z25, ICM-class NANOG share at t = 27).  p6: both settings on the three other seen histories (1311, 1312,
# 1315), to see whether the ranking survives.
C6 = dict(Q3, clock=6., clock_z=.25)
BATCHES['p5'] = {'block_041114_R5_c6': _block(C6, 10.), 'block_072814_R3P_c6': _block(C6, 12.125),
                 'block_032514_R4_c6': _block(C6, 19.), 'block_051514_R3_c6': _block(C6, 18.25)}
BATCHES['p6'] = {'q3_c6z25': C6, 'q3_c8z20': dict(Q3, clock=8., clock_z=.2)}


# p7 (16 Dec): p5 result - blocks on 6/.25: ICM-class effect R5 +.54 (embryo +.69), R3P +.54 (+.40), R4 +.26 (+.16),
# R3 +.38 (+.23); error 13.4 points (clock 3: 12.7).  Cell by cell the block follows the embryo's rule (undecided and
# NANOG-labelled cells end NANOG-high, GATA6-labelled cells mostly stay), so the error is the state at the block's start.
# p6 result - on 1311, 1312, 1315 the stage-table distance is 9.8 (6/.25) and 12.0 (8/.2) against 4.5 and 7.5 on the
# tuning histories: fates are decided earlier there (64-89 cells 32/52/16), so the 4.5 was partly luck and the
# history spread is larger than the difference between clock settings.  No further clock tuning on two histories.
# p7: does the layering hold with clock 6/.25 on the lead mechanics (four descent steps, cavity exponent 3)?
BATCHES['p7'] = {'lead_gate_q3_c6': dict(LEAD, settings=dict(commit_time=.5), gate=30., q=3., clock=6., clock_z=.25)}


def run_one(job, device=None):
    x.ExploreCavity, x.OUT = GateCavity, OUT                 # in this process only
    if device is not None:
        x.cs.device = lambda: device
    out = x.run_one(job)
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    r = sub.add_parser('run')
    r.add_argument('--batch', required=True)
    r.add_argument('--end', type=float, default=27.)
    r.add_argument('--seeds', type=int, nargs='+', default=[1313, 1314])
    r.add_argument('--workers', type=int, default=1)
    r.add_argument('--arms', nargs='+', default=None)
    r.add_argument('--max-wall', type=float, required=True)
    r.add_argument('--device', default=None)
    args = parser.parse_args()
    arms = BATCHES[args.batch]
    jobs = [dict(batch=args.batch, arm=a, seed=s, end=arms[a].get('end', args.end), opt=arms[a], max_wall=args.max_wall)
            for a in (args.arms or arms) for s in args.seeds if not (OUT / args.batch / f'{a}-{s}.json').exists()]
    with ProcessPoolExecutor(args.workers) as pool:
        for f in as_completed([pool.submit(run_one, j, args.device) for j in jobs]):
            print('finished', *f.result(), flush=True)
