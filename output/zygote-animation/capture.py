"""Record display geometry from the untreated 128-cell reference history."""
from pathlib import Path
import json
import sys

import numpy as np
import torch

from embryo import live_cavity as lc, pocket_body as pb, reference_model as rm

SEED = 1313
OUT = Path(__file__).resolve().parent


class GeometryCapture(pb.BodyCavity):
    def __init__(self, params):
        super().__init__(params)
        self.geometry = []

    def move(self, *args, **kwargs):
        result = super().move(*args, **kwargs)
        self.frame_bounds = result[2]
        return result

    def signal(self, sites, fit, vols, graph, unit, fluids):
        native_sites, native_fit = sites, fit
        if self.nb:
            sites = np.vstack((sites, self.body_sites))
            fit = self.full_fit
        normals, offsets = self.frame_bounds
        self.geometry.append(dict(sites=sites.tolist(), weights=fit["weights"].tolist(),
                                  normals=normals.tolist(), offsets=offsets.tolist(),
                                  hints=np.asarray(fit["hints"]).tolist(),
                                  body_ids=list(self.body_ids)))
        return super().signal(native_sites, native_fit, vols, graph, unit, fluids)

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        result = super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)
        row = self.geometry[-1]
        row["t"] = round(t + dt, 8)
        row["signal"] = self.raw_trace[-1]["raw"]
        if len(self.geometry) % 60 == 0:
            print(f"Captured t={row['t']:.3f}, {len(vols)} cells", flush=True)
        return result


if __name__ == "__main__":
    device = sys.argv[1]
    torch.set_num_threads(1)
    model = GeometryCapture(rm.params(SEED, gradient_device=device, extra_division_rounds=1))
    result = model.run()
    assert len(model.geometry) == len(result["snapshots"])
    for g, s in zip(model.geometry, result["snapshots"], strict=True):
        assert g["t"] == s["t"] and len(g["signal"]) == len(s["labels"])
        g.update(addresses=s["addresses"], labels=s["labels"], water_pl=s["water"] * model.water_pl,
                 share=s["share"])
    assert len(model.geometry[-1]["labels"]) == 128
    assert not result["lens_status"] and result["body_surface_area_max"] == 0.
    (OUT / "trajectory.json").write_text(json.dumps(dict(seed=SEED, frames=model.geometry, ledger=result["lens_ledger_pl"])))
    print("Capture finished", flush=True)
