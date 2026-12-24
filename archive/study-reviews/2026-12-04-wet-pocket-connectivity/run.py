"""Give every enclosed wet neighboring pair an ideal hydraulic connection."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import importlib.util
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent/"2026-12-04-pocket-slow-closure"
PINS = {
    "run.py": "d180745d7376c1b080a050b77b350345be3eb3adfe2ce5ab450411adc45203d3",
    "verify.py": "0ebae397ed8c7aaf90474cc1ff4880ad58e4af08d1483dec1b9815402b89f534",
}
BRIDGES = (0., .008, .08, .8)


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


for filename, digest in PINS.items():
    if hashlib.sha256((PRIOR/filename).read_bytes()).hexdigest() != digest:
        raise ValueError(f"Pinned hydraulic replay changed: {filename}")
prior = load("closing_replay", PRIOR/"run.py")
base = prior.base


def describe(g, owned, wet, clear, links):
    labels = base.groups(g, links)
    counts = np.bincount(labels, wet)
    masses = np.bincount(labels, np.where(wet, owned, 0.))
    leading = np.flatnonzero(wet & (labels == masses.argmax()))
    individual = int(np.argmax(np.where(wet, owned, 0.)))
    total = max(owned.sum(), 1e-30)
    return dict(group_size=int(counts.max()), wet=int(wet.sum()), water=float(owned.sum()),
                connected_share=float(masses.max()/total),
                individual_share=float(owned[individual]/total) if wet[individual] else 0.,
                leading=[g.pairs[k] for k in leading], individual=g.pairs[individual] if wet[individual] else None,
                leading_clear=float(clear[leading].min()) if len(leading) else None,
                individual_clear=float(clear[individual]) if wet[individual] else None)


class Network(base.EdgeNetwork):
    def __init__(self, *args, strength, record):
        super().__init__(*args)
        self.strength = strength
        self.record = record

    def recover(self, owned, t):
        free, store, clear, width, area, physical, rim, error = super().recover(owned, t)
        wet = free >= self.geo.WET
        eligible = ((clear[self.g.edge]>=base.MARGIN).all(axis=1) & wet[self.g.edge].all(axis=1))
        self.extra = self.strength*self.g.length/.1 * eligible
        self.physical = physical
        combined = physical+self.extra
        if t==36.:
            exists = ((width>=base.WIDTH)&(area>=base.AREA)&(rim>=base.MARGIN)&wet[self.g.edge].all(axis=1))
            self.record.finish_window(t, self.g, owned, wet, clear, exists|(self.extra>0.))
        return free, store, clear, width, area, combined, rim, error


class Recorder(prior.ScreenRecorder):
    def __init__(self):
        super().__init__()
        self.virtual_gross = 0.
        self.connected_peak = 0
        self.three_time = 0.
        self.after = []
        self.hist = []

    def record(self, t, dt, net, owned, free, store, width, open_edge, q, clear, pocket_clear):
        enabled = net.extra > 0.
        virtual = np.zeros_like(q)
        virtual[enabled] = q[enabled]*net.extra[enabled]/(net.physical[enabled]+net.extra[enabled])
        super().record(t, dt, net, owned, free, store, width, open_edge, q-virtual, clear, pocket_clear)
        self.virtual_gross += float(np.sum(abs(virtual))*dt)
        links = open_edge|enabled
        wet = free>=net.geo.WET
        row = dict(t=t, **describe(net.g, owned, wet, pocket_clear, links))
        self.connected_peak = max(self.connected_peak, row["group_size"])
        if row["group_size"]>=3:
            self.three_time += dt
        if abs(2*t-round(2*t))<1e-10:
            self.hist.append(row)
        if t>=31.-1e-10:
            self.after.append(row)

    def finish_window(self, t, g, owned, wet, clear, links):
        row = dict(t=t, **describe(g, owned, wet, clear, links))
        if self.after and self.after[-1]["t"] == t:
            self.hist[-1] = self.after[-1] = row
        else:
            self.hist.append(row)
            self.after.append(row)


class Motion(prior.ReplayMotion):
    def __init__(self, seed, dt, refs, strength):
        super().__init__(seed, dt, refs, .25)
        self.strength = strength
        self.record = Recorder()

    def graph(self, g, normals, offsets):
        return Network(g, self.geo, self.neck, normals, offsets, self.intervals, self.modes, self.blocked,
                       strength=self.strength, record=self.record)


def replay(seed, dt, strength):
    captured = None
    output = prior.early.write

    def factory(h, step, refs, bridge):
        nonlocal captured
        captured = Motion(h, step, refs, bridge)
        return captured

    def save(path, row):
        assert row.pop("close_time") == strength
        r = captured.record
        assert len(r.after) == round(5./captured.small)+1
        output(path, dict(row, close_time=.25, bridge_strength=strength, virtual_gross=r.virtual_gross,
                          maximum_exchange_group=r.connected_peak, time_exchange_group_three=r.three_time,
                          exchange_trace=r.hist, exchange_tail=r.after))

    with patch.multiple(prior, ReplayMotion=factory, HERE=HERE), patch.object(prior.early, "write", save):
        prior.replay(seed, dt, strength)


def main():
    for path, digest in prior.PINS.items():
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Pinned geometry input changed: {path}")
    (HERE/"branches").mkdir(exist_ok=True)
    tasks = [(seed, step, strength) for seed in base.SEEDS for step in (.5, .25) for strength in BRIDGES]
    with ProcessPoolExecutor(max_workers=6) as pool:
        for job in as_completed([pool.submit(replay, *task) for task in tasks]):
            job.result()


if __name__=="__main__":
    main()
