"""Pressure-to-displacement sensitivity on the same developmental replay."""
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
FACTORS = (1., 1.5, 2., 3., 4., 6.)


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


for filename, digest in PINS.items():
    if hashlib.sha256((PRIOR/filename).read_bytes()).hexdigest() != digest:
        raise ValueError(f"Pinned closing-time source changed: {filename}")
prior = load("closure_replay", PRIOR/"run.py")
base = prior.base
resistance = sys.modules["neck_network"].RESISTANCE


class ComplianceNetwork(base.EdgeNetwork):
    def __init__(self, *args, factor, observations):
        super().__init__(*args)
        self.factor = factor
        self.observations = observations

    def advance(self, free, pressure, area, dt):
        if self.factor != 1.:
            # Only the solid sees the scaled pressure above its threshold.
            pressure = resistance + self.factor*(pressure-resistance)
        super().advance(free, pressure, area, dt)

    def recover(self, owned, t):
        result = super().recover(owned, t)
        free, _, _, width, area, _, rim, _ = result
        qualified = ((width>=base.WIDTH)&(area>=base.AREA)&(rim>=base.MARGIN)
                     &(free[self.g.edge]>=self.geo.WET).all(axis=1))
        mean_gap = np.divide(area[qualified], width[qualified])
        self.observations["peak_gap_to_length"] = max(
            self.observations["peak_gap_to_length"], float(mean_gap.max(initial=0.)/self.neck.LENGTH))
        self.observations["peak_lift"] = max(self.observations["peak_lift"], float(self.lift.max(initial=0.)))
        return result


class Motion(prior.ReplayMotion):
    def __init__(self, seed, dt, refs, factor, observations):
        super().__init__(seed, dt, refs, .25)
        self.factor = factor
        self.observations = observations

    def graph(self, g, normals, offsets):
        return ComplianceNetwork(g, self.geo, self.neck, normals, offsets, self.intervals, self.modes, self.blocked,
                                 factor=self.factor, observations=self.observations)


def replay(seed, dt, factor):
    observations = dict(peak_gap_to_length=0., peak_lift=0.)
    factory = lambda h, step, refs, multiplier: Motion(h, step, refs, multiplier, observations)
    output = prior.early.write

    def save(path, row):
        assert row.pop("close_time") == factor
        output(path, dict(row, close_time=.25, compliance_factor=factor, **observations))

    try:
        with patch.multiple(prior, ReplayMotion=factory, HERE=HERE), patch.object(prior.early, "write", save):
            prior.replay(seed, dt, factor)
    except ValueError as exc:
        if "Coupled neck storage solver did not converge" not in str(exc):
            raise
        output(HERE/"branches"/f"{seed}-{dt:g}-{factor:g}.json",
               dict(history=seed, nominal_dt=dt, compliance_factor=factor, numerical_failure=str(exc), **observations))
        print(seed, dt, factor, "storage solver did not converge", flush=True)


def main():
    for path, digest in prior.PINS.items():
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Pinned geometry input changed: {path}")
    (HERE/"branches").mkdir(exist_ok=True)
    tasks = [(seed, dt, factor) for seed in base.SEEDS for dt in (.5, .25) for factor in FACTORS]
    with ProcessPoolExecutor(max_workers=6) as pool:
        for f in as_completed([pool.submit(replay, *task) for task in tasks]):
            f.result()


if __name__=="__main__":
    main()
