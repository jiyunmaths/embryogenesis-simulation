"""Fluid-to-cortex mobility scaling and hydro-osmotic pumping in shared 3D prism cells."""
import argparse
from dataclasses import asdict, dataclass
import hashlib
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.blastocyst_coupled_pockets import BASE_VOLUME, depth
from benchmarks.blastocyst_pressurized_doublet import OUTLET, aperture, conductance
from benchmarks.blastocyst_shared_cells import CAPS, hub_flux, linear_analysis, read_geometry
from benchmarks.blastocyst_shared_cell_mesh import readback
from embryo.reporting import write_json

PROTOCOL = Path(__file__).resolve().parents[1] / 'docs/blastocyst_pumped_shared_cells_protocol.md'
HORIZON = 36.
SAMPLE_GRID = np.round(np.arange(0., HORIZON + 1e-12, 0.1), 10)
DOM_GRID = np.round(np.arange(0., HORIZON + 1e-12, 0.5), 10)
CLOCKS = {
    'coarse': ('Radau', 0.25, 24, 1e-8, 1e-11),
    'fine': ('Radau', 0.10, 48, 1e-10, 1e-13),
    'bdf': ('BDF', 0.10, 48, 1e-10, 1e-13),
}


@dataclass(frozen=True)
class Arm:
    name: str
    exterior: str
    fluidity: float
    film: bool
    pumped: bool
    mode: str = 'mobile'
    sign: int = 1
    cycle: int = 0


def build_arms():
    arms = []
    for ext in ('compliant', 'stiff'):
        for lam in (1., 1e3, 1e4, 3e4):
            for sign in (1, -1):
                arms.append(Arm(f'{ext}_closed_nofilm_L{int(lam)}_{sign:+d}', ext, lam, False, False, 'mobile', sign))
                arms.append(Arm(f'{ext}_pumped_film_L{int(lam)}_{sign:+d}', ext, lam, True, True, 'mobile', sign))
        for lam in (1e4, 3e4):
            tag = int(lam)
            for sign in (1, -1):
                arms.append(Arm(f'{ext}_closed_film_L{tag}_{sign:+d}', ext, lam, True, False, 'mobile', sign))
                arms.append(Arm(f'{ext}_pumped_nofilm_L{tag}_{sign:+d}', ext, lam, False, True, 'mobile', sign))
            arms.append(Arm(f'{ext}_pumped_film_L{tag}_equal', ext, lam, True, True, 'mobile', 0))
            arms.append(Arm(f'{ext}_pumped_film_L{tag}_blocked', ext, lam, True, True, 'blocked', 1))
            arms.append(Arm(f'{ext}_pumped_film_L{tag}_fixed', ext, lam, True, True, 'fixed', 1))
    arms.append(Arm('compliant_pumped_film_L10000_+1_cyc1', 'compliant', 1e4, True, True, 'mobile', 1, 1))
    arms.append(Arm('compliant_pumped_film_L30000_+1_cyc1', 'compliant', 3e4, True, True, 'mobile', 1, 1))
    arms.append(Arm('compliant_closed_nofilm_L10000_equal', 'compliant', 1e4, False, False, 'mobile', 0))
    arms.append(Arm('compliant_closed_nofilm_L10000_blocked', 'compliant', 1e4, False, False, 'blocked', 1))
    return arms


def base_conductance():
    d0 = depth(0.55, BASE_VOLUME)
    nodes, weights = np.polynomial.legendre.leggauss(48)
    return conductance(0.55, d0, (nodes + 1) / 2, weights / 2)


G0 = base_conductance()


def branch_conductance(b, d, v, arm, nodes, weights):
    if arm.mode == 'blocked':
        return np.zeros(3)
    g = arm.fluidity * np.array([conductance(float(ri), float(di), nodes, weights) for ri, di in zip(b, d)])
    if arm.film:
        ramp = np.clip((v / BASE_VOLUME - 0.02) / 0.08, 0., 1.)
        g = g + 0.02 * arm.fluidity * G0 * ramp
    return g


def solve_arm(arm: Arm, clock: str):
    method, max_step, order, rtol, atol = CLOCKS[clock]
    nodes, weights = np.polynomial.legendre.leggauss(order)
    nodes, weights = (nodes + 1) / 2, weights / 2
    cap_r = CAPS[arm.exterior]
    _, _, p_eq_vec, _, _ = read_geometry(np.full(3, 0.55), np.full(3, BASE_VOLUME), cap_r)
    c_eq = 1. + float(p_eq_vec[0])
    start_vol = BASE_VOLUME * (1. + np.roll(np.array([1., 0., -1.]), arm.cycle) * 0.01 * arm.sign)
    initial = np.r_[
        np.full(3, 0.55),
        start_vol,
        c_eq * start_vol,
        np.zeros(3),  # cumulative outward hub water per pocket
        np.zeros(3),  # cumulative outward hub solute per pocket
        np.zeros(3),  # cumulative inward transmembrane water per pocket
        np.zeros(3),  # cumulative pumped solute per pocket
        np.zeros(3),  # [wall_dissipation, fluid_dissipation, osmotic_work]
    ]
    mobility = 0. if arm.mode == 'fixed' else 6.
    lp = 0.05 if arm.pumped else 0.
    jpump = 0.0006 if arm.pumped else 0.

    def evaluate(y):
        b, v, m = y[:9].reshape(3, 3)
        d, h, p, grad, energy = read_geometry(b, v, cap_r)
        conc = m / v
        area_wet = 2. * np.pi * (b * b + d * d)
        q_bath = area_wet * lp * (conc - 1. - p)
        j_pump = area_wet * jpump
        g = branch_conductance(b, d, v, arm, nodes, weights)
        q_hub, s_hub, hub_p = hub_flux(g, p, conc)
        return d, h, p, grad, energy, g, q_hub, s_hub, hub_p, q_bath, j_pump

    def rhs(t, y):
        _, _, p, grad, _, _, q_hub, s_hub, hub_p, q_bath, j_pump = evaluate(y)
        fluid_diss = float(np.dot(q_hub, p - hub_p)) if hub_p is not None else 0.
        wall_diss = float(mobility * np.dot(grad, grad))
        osm_work = float(np.dot(p, q_bath))
        return np.r_[
            -mobility * grad,
            q_bath - q_hub,
            j_pump - s_hub,
            q_hub,
            s_hub,
            q_bath,
            j_pump,
            wall_diss,
            fluid_diss,
            osm_work,
        ]

    def limits(t, y):
        b, v = y[:6].reshape(2, 3)
        d, h, *_ = read_geometry(b, v, cap_r)
        return min(
            float(np.min(1.15 - b)),
            float(np.min(b - 0.12)),
            float(np.min(0.2 * b - d)),
            float(np.min(v - 0.02 * BASE_VOLUME)),
            float(np.min(0.5 * cap_r - h)),
        )

    limits.terminal = True
    limits.direction = -1

    def port_event(idx):
        return lambda t, y: y[idx] - OUTLET

    events = [limits] + [port_event(idx) for idx in range(3)]
    sol = solve_ivp(
        rhs, (0., HORIZON), initial, method=method, rtol=rtol, atol=atol,
        max_step=max_step, dense_output=True, events=events,
    )
    if not sol.success:
        raise RuntimeError(f'{arm.name} ({clock}) failed: {sol.message}')

    valid_samples = SAMPLE_GRID[SAMPLE_GRID <= sol.t[-1] + 1e-12]
    t = np.unique(np.r_[valid_samples, sol.t[-1], *sol.t_events])
    y = sol.sol(t).T
    evals = [evaluate(row) for row in y]
    d, h, p, _, energy, g, q_hub, s_hub, _, q_bath, j_pump = [
        np.array([row[k] for row in evals]) for k in range(11)
    ]
    b, v, m = y[:, 0:3], y[:, 3:6], y[:, 6:9]
    cum_q, cum_s, cum_qb, cum_jp = y[:, 9:12], y[:, 12:15], y[:, 15:18], y[:, 18:21]
    wall_d, fluid_d, osm_w = y[:, 21], y[:, 22], y[:, 23]

    gap = np.array([
        [aperture(OUTLET, float(ri), float(di)) if ri > OUTLET else 0. for ri, di in zip(rad, dep)]
        for rad, dep in zip(b, d)
    ])
    total_v = v.sum(axis=1)
    shares = v / total_v[:, None]

    # Score dominance on the 0.5-unit grid up to t_end
    dom_times = DOM_GRID[DOM_GRID <= sol.t[-1] + 1e-12]
    dom_y = sol.sol(dom_times).T
    dom_v = dom_y[:, 3:6]
    dom_tot = dom_v.sum(axis=1)
    dom_shares = dom_v / dom_tot[:, None]
    above = (dom_shares >= 0.80) & ((dom_tot >= total_v[0] - 1e-12)[:, None])
    dom_time, dom_winner = None, None
    if len(dom_times) >= 3:
        triples = above[:-2] & above[1:-1] & above[2:]
        hits = np.argwhere(triples)
        if len(hits):
            dom_time = float(dom_times[hits[0, 0]])
            dom_winner = int(hits[0, 1])

    t12_idx = int(np.searchsorted(t, min(12., t[-1])))
    errors = dict(
        water_global=float(np.max(np.abs(total_v - total_v[0] - cum_qb.sum(axis=1))) / total_v[0]),
        solute_global=float(np.max(np.abs(m.sum(axis=1) - m[0].sum() - cum_jp.sum(axis=1))) / m[0].sum()),
        water_local=float(np.max(np.abs(v - v[0] - cum_qb + cum_q)) / BASE_VOLUME),
        solute_local=float(np.max(np.abs(m - m[0] - cum_jp + cum_s)) / m[0].sum()),
        energy=float(np.max(np.abs(energy - energy[0] + wall_d + fluid_d - osm_w)) / energy[0]),
        min_dissipation=float(min(np.min(wall_d), np.min(fluid_d))),
    )
    track = dict(
        time=t, radius=b, depth=d, exterior_height=h, volume=v, solute=m,
        pressure=p, aperture=gap, conductance=g, share=shares, energy=energy,
        dissipation=np.column_stack((wall_d, fluid_d, osm_w)),
    )
    stats = dict(
        arm=asdict(arm),
        censored_by_geometry=bool(len(sol.t_events[0]) > 0),
        events=[ev.tolist() for ev in sol.t_events],
        time_end=float(t[-1]),
        entry_share=shares[0].tolist(),
        share_12=shares[t12_idx].tolist(),
        end_share=shares[-1].tolist(),
        largest_end_share=float(shares[-1].max()),
        winner_end=int(np.argmax(shares[-1])),
        total_water_ratio=float(total_v[-1] / total_v[0]),
        contrast_ratio=float((v[-1].max() - v[-1].min()) / max(v[0].max() - v[0].min(), 1e-30)),
        dominance_from=dom_time,
        dominance_winner=dom_winner,
        volume_drift=float(np.max(np.abs(v - v[0])) / BASE_VOLUME),
        errors=errors,
    )
    return track, stats


def compare_clocks(a, b):
    shares_ok = all(
        np.max(np.abs(np.asarray(a[k]) - np.asarray(b[k]))) < 1e-3
        for k in ('share_12', 'end_share')
    )
    dom_ok = (a['dominance_from'] is None) == (b['dominance_from'] is None)
    if dom_ok and a['dominance_from'] is not None:
        dom_ok = (
            abs(a['dominance_from'] - b['dominance_from']) <= 0.5 + 1e-9
            and a['dominance_winner'] == b['dominance_winner']
        )
    end_ok = abs(a['time_end'] - b['time_end']) <= 0.1 + 1e-9
    return bool(shares_ok and dom_ok and end_ok)


def plot_summary(root, panel):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    fig = Figure(figsize=(10.2, 4.6), layout='constrained')
    FigureCanvasAgg(fig)
    ax1, ax2 = fig.subplots(1, 2)
    curves = [
        ('compliant_pumped_film_L30000_+1', '#B22222', '-', 'Compliant, pumped + film (Λ=3×10⁴)'),
        ('compliant_pumped_nofilm_L30000_+1', '#E69F00', '--', 'Compliant, pumped, hard port (Λ=3×10⁴)'),
        ('compliant_closed_film_L30000_+1', '#009E73', '-', 'Compliant, closed + film (Λ=3×10⁴)'),
        ('compliant_closed_nofilm_L30000_+1', '#56B4E9', ':', 'Compliant, closed, hard port (Λ=3×10⁴)'),
        ('compliant_pumped_film_L10000_+1', '#CC79A7', '-.', 'Compliant, pumped + film (Λ=10⁴)'),
        ('stiff_pumped_film_L30000_+1', '#0072B2', '-', 'Stiff exterior, pumped + film (Λ=3×10⁴)'),
        ('compliant_pumped_film_L1_+1', '0.45', '-.', 'Compliant, pumped + film (Λ=1)'),
    ]
    for name, color, ls, label in curves:
        with np.load(root / name / 'fine.npz') as tr:
            ax1.plot(tr['time'], 100. * tr['share'].max(axis=1), color=color, ls=ls, lw=1.8, label=label)
            ax2.plot(tr['time'], tr['volume'].sum(axis=1) / tr['volume'][0].sum(), color=color, ls=ls, lw=1.8, label=label)
    ax1.axhline(80., color='0.3', ls='--', lw=1., label='80% dominance')
    ax1.set(xlabel='Model time', ylabel='Largest pocket (% of total lumen water)', ylim=(32, 101))
    ax2.set(xlabel='Model time', ylabel='Total lumen water / initial water')
    ax1.legend(frameon=False, fontsize=7.5, loc='best')
    for ax in (ax1, ax2):
        ax.grid(axis='y', alpha=0.25)
        ax.spines[['top', 'right']].set_visible(False)
    fig.savefig(root / 'pumped_shared_cells.png', dpi=180)


def run(root: Path):
    root.mkdir(parents=True, exist_ok=True)
    frozen_proto = root / 'protocol.md'
    if not frozen_proto.exists():
        frozen_proto.write_bytes(PROTOCOL.read_bytes())
    elif frozen_proto.read_bytes() != PROTOCOL.read_bytes():
        raise ValueError('Protocol differs from frozen copy')
    if (root / 'summary.json').exists():
        raise FileExistsError(root / 'summary.json')

    arms = build_arms()
    panel, checks = {}, {}
    bdf_targets = {
        'compliant_pumped_film_L10000_+1',
        'stiff_pumped_film_L10000_+1',
        'compliant_closed_film_L10000_+1',
        'compliant_pumped_nofilm_L10000_+1',
        'compliant_pumped_film_L30000_+1',
        'stiff_pumped_film_L30000_+1',
        'compliant_closed_film_L30000_+1',
        'compliant_pumped_nofilm_L30000_+1',
    }

    for arm in arms:
        folder = root / arm.name
        folder.mkdir(exist_ok=True)
        clocks = ['coarse', 'fine'] + (['bdf'] if arm.name in bdf_targets else [])
        res = {}
        for clk in clocks:
            track, stats = solve_arm(arm, clk)
            tag = f'{arm.name}_{clk}'
            err = stats['errors']
            checks[tag + '_water_solute_budget'] = max(
                err['water_global'], err['solute_global'], err['water_local'], err['solute_local']
            ) < 1e-8
            checks[tag + '_energy_work_budget'] = err['energy'] < 1e-7
            checks[tag + '_nonnegative_dissipation'] = err['min_dissipation'] >= -1e-14
            if not arm.pumped and (arm.sign == 0 or arm.mode == 'blocked'):
                checks[tag + '_closed_invariance'] = stats['volume_drift'] < 1e-9
            if arm.pumped and arm.sign == 0:
                checks[tag + '_equal_symmetry'] = float(np.max(np.ptp(track['share'], axis=1))) < 1e-10
            if clk == 'fine' and arm.sign in (1, 0) and arm.cycle == 0 and arm.fluidity in (1e4, 3e4):
                stats['mesh'] = readback(folder, track, CAPS[arm.exterior])
                checks[tag + '_mesh'] = all(
                    max(row['48x32'][k] for k in ('cell_error', 'lens_error')) < 0.005
                    for row in stats['mesh'].values()
                )
            np.savez_compressed(folder / f'{clk}.npz', **track)
            res[clk] = stats
        for clk in clocks:
            if clk != 'fine':
                checks[f'{arm.name}_{clk}_vs_fine'] = compare_clocks(res[clk], res['fine'])
        panel[arm.name] = res
        fstats = res['fine']
        print(
            f"{arm.name:38s} t_end={fstats['time_end']:6.2f} "
            f"max_share={100*fstats['largest_end_share']:6.2f}% "
            f"dom={fstats['dominance_from']} water_x={fstats['total_water_ratio']:.3f}",
            flush=True,
        )

    # Reversal & cyclic symmetry checks on fine trajectories
    for base_arm in [a for a in arms if a.sign == 1 and a.mode == 'mobile' and a.cycle == 0]:
        minus_name = base_arm.name.replace('_+1', '_-1')
        with np.load(root / base_arm.name / 'fine.npz') as p_pos, np.load(root / minus_name / 'fine.npz') as p_neg:
            # Reversing sign (+1, 0, -1) -> (-1, 0, +1) reverses indices [0, 1, 2] -> [2, 1, 0]
            rev_err = float(np.max(np.abs(p_pos['volume'] - p_neg['volume'][:, ::-1])) / BASE_VOLUME)
            checks[base_arm.name + '_reversal_symmetry'] = rev_err < 1e-8

    cyc_errs = {}
    for tag in (10000, 30000):
        with (
            np.load(root / f'compliant_pumped_film_L{tag}_+1_cyc1/fine.npz') as rot,
            np.load(root / f'compliant_pumped_film_L{tag}_+1/fine.npz') as orig,
        ):
            err = float(np.max(np.abs(rot['volume'] - np.roll(orig['volume'], 1, axis=1))) / BASE_VOLUME)
            cyc_errs[f'L{tag}'] = err
            checks[f'cyclic_equivariance_L{tag}'] = err < 1e-7
    cyc_err = max(cyc_errs.values())

    sources = [
        PROTOCOL,
        Path(__file__),
        Path(readback.__module__.replace('.', '/') + '.py'),
        Path(read_geometry.__module__.replace('.', '/') + '.py'),
    ]
    summary = dict(
        cases=panel,
        base_conductance_G0=G0,
        linear_analysis={k: linear_analysis(r) for k, r in CAPS.items()},
        checks=checks,
        passed=all(checks.values()),
        n_passed=int(sum(checks.values())),
        n_checks=len(checks),
        cyclic_volume_error=cyc_err,
        hashes={str(p.resolve()): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
    )
    plot_summary(root, panel)
    write_json(root / 'summary.json', summary)
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    out = run(parser.parse_args().output)
    print(f"Passed {out['n_passed']} of {out['n_checks']} checks")
    if not out['passed']:
        raise SystemExit(1)
