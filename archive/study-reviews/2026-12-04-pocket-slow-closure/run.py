"""Screen asymmetric pressure-driven opening and closing on saved contacts."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import importlib.util
from math import expm1
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
EARLY = HERE.parent/"2026-12-04-early-pocket-necks"
SCREEN = HERE.parent/"2026-12-04-zygote-pocket-angle-screen"
PINS = {
    EARLY/"run.py": "a902d1372b6ceabf54699a579a9403988e11709d95dc40fefcabab29422c29a6",
    SCREEN/"checkpoint_1314.npz": "2e5275d896f755e45fc79d6984a42a34160ad8cf88b7112a2b1944085db8e9cb",
    SCREEN/"checkpoint_1315.npz": "6f6a9992efa1ae2e416b9a513cde49687098b38fd9c8c9b8402f3c85edc6038f",
}
TIMES = (.25, 1., 4., 16.)


def load_early():
    spec = importlib.util.spec_from_file_location("early_opening", EARLY/"run.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


early = load_early()
base = early.base


class SlowClosure(base.EdgeNetwork):
    def __init__(self, *args, close_time):
        super().__init__(*args)
        self.close_time = close_time

    def advance(self, free, pressure, area, dt):
        if self.close_time == .25:
            return super().advance(free, pressure, area, dt)
        before = self.lift.copy()
        super().advance(free, pressure, area, dt)
        # The nominal step gives the direction of the affine update. Change
        # its fraction only on unloading, while honoring all eligibility resets.
        falling = self.engaged & (self.lift < before)
        fraction = expm1(-dt/self.close_time)/expm1(-dt/.25)
        self.lift[falling] = before[falling]+fraction*(self.lift[falling]-before[falling])


class ScreenRecorder(early.TimingRecorder):
    def __init__(self):
        super().__init__()
        self.wet_group_peak = 1
        self.wet_potential_three_time = 0.
        self.connected_run = 0.
        self.longest_connected_run = 0.
        self.end_reasons = Counter()
        self.ends = []
        self.edge_index = None
        self.last_graph = None

    def record(self, t, dt, net, owned, free, store, width, open_edge, q, clear, pocket_clear):
        if net is not self.last_graph:
            self.edge_index = {key: k for k, key in enumerate(net.keys)}
            self.last_graph = net
        before = set(self.open)
        super().record(t, dt, net, owned, free, store, width, open_edge, q, clear, pocket_clear)
        wet = free>=net.geo.WET
        available = ((pocket_clear[net.g.edge]>=base.MARGIN).all(axis=1)
                     & wet[net.g.edge].all(axis=1))
        if available.any():
            labels = base.groups(net.g, available)
            potential = int(np.bincount(labels, wet).max())
            self.wet_group_peak = max(potential, self.wet_group_peak)
            if potential>=3:
                self.wet_potential_three_time += dt
        connected = (int(np.bincount(base.groups(net.g, open_edge), wet).max()) if open_edge.sum()>=2 else 1)
        self.connected_run = self.connected_run+dt if connected>=3 else 0.
        self.longest_connected_run = max(self.longest_connected_run, self.connected_run)
        for key in sorted(before-self.open.keys()):
            k = self.edge_index.get(key)
            if k is None:
                reason = "contact disappeared"
            elif not wet[net.g.edge[k]].all():
                reason = "lobe below wet threshold"
            elif clear[k]<base.MARGIN:
                reason = "insufficient clearance"
            else:
                reason = "aperture below geometric threshold"
            self.end_reasons[reason] += 1
            self.ends.append(dict(pockets=key, t=t, reason=reason))


class ReplayMotion(early.TimingMotion):
    def __init__(self, seed, dt, refs, close_time):
        super().__init__(seed, dt, "first_wet", *refs)
        self.close_time = close_time
        self.record = ScreenRecorder()

    def graph(self, g, normals, offsets):
        return SlowClosure(g, self.geo, self.neck, normals, offsets, self.intervals, self.modes, self.blocked,
                           close_time=self.close_time)


def replay(seed, dt, close_time):
    refs = base.load()
    _, pressure, model, geo, _ = refs
    motion = ReplayMotion(seed, dt, refs, close_time)
    stream = pressure.screen.snapshots(geo, seed)
    g = stream[0]["g"]
    fluid = stream[0]["fluid"].copy()
    initial = fluid.sum(axis=0)
    stress = stream[0]["stress"].copy()
    loss = np.zeros(2)
    balance = np.zeros(2)
    water_budget = np.zeros(2)
    peak_crossing = 0
    snapshots = []
    prev_wet, prev_links = set(), set()

    with np.load(SCREEN/f"checkpoint_{seed}.npz") as source:
        for k, row in enumerate(stream):
            current = row["g"]
            if current is not g:
                fluid, drop = geo.remap(g, current, fluid)
                loss += drop
                stress = stress[((current.xyz[:, None]-g.xyz[None, :])**2).sum(axis=2).argmin(axis=1)]
                g = current
            t = row["t"]
            t_end = t + row["dt"]
            normals = source[f"{k:03d}:outer_normals"]
            offsets = (g.outer_base[0]+g.xyz[0]@normals.T)*geo.R0
            if motion.angle_switched:
                motion.activate(g, normals)
            fluid, stress, b, _, crossed = motion.hydraulics(
                g, fluid, stress, row["supply"], row["load"], row["rho"], row["seal"], row["dt"], motion.small,
                model.ARMS["full"])
            water_budget += b
            balance = np.maximum(balance, abs(fluid.sum(axis=0)+loss-initial-water_budget))
            snapshot, prev_wet, prev_links = motion.readout(g, fluid, prev_wet, prev_links)
            snapshots.append(dict(t=t_end, **snapshot))
            peak_crossing = max(peak_crossing, crossed, snapshot["crossing"])
    assert snapshots[-1]["t"] == 36. and max(balance)<1e-8
    ans = dict(history=seed, nominal_dt=dt, hydraulic_dt=motion.small, close_time=close_time,
               snapshots=snapshots, max_crossing=peak_crossing)
    ans.update(base.scores(motion, ans))
    r = motion.record
    assert r.balance<1e-9
    ans.update(first_wet_pair=r.first_wet_pair, first_aperture=r.first_open,
               time_with_multiple_apertures=r.two_at_once, time_with_three_connected=r.three_in_group,
               longest_three_connected=r.longest_connected_run, maximum_connected_pockets=r.max_group,
               largest_available_wet_group=r.wet_group_peak, time_available_three=r.wet_potential_three_time,
               peak_joined_share=r.peak_joined_share, episode_end_reasons=r.end_reasons, episode_ends=r.ends,
               max_water_salt_error=balance.tolist())
    name = f"{seed}-{dt:g}-{close_time:g}"
    early.write(HERE/"branches"/f"{name}.json", ans)
    print(name, "done", r.peak_open, r.max_group, r.longest_connected_run, r.wet_group_peak,
          ans["persistent_cavity"], snapshots[-1]["share"], flush=True)


def main():
    for path, expected in PINS.items():
        if hashlib.sha256(path.read_bytes()).hexdigest()!=expected:
            raise ValueError(f"Input changed: {path}")
    (HERE/"branches").mkdir(exist_ok=True)
    tasks = [(seed, dt, tau) for seed in base.SEEDS for dt in (.5, .25) for tau in TIMES]
    with ProcessPoolExecutor(max_workers=6) as pool:
        for job in as_completed([pool.submit(replay, *args) for args in tasks]):
            job.result()


if __name__ == "__main__":
    main()
