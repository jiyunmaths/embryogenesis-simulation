"""Read-only compact observation of the qualified one-generation GPU adapter."""
import torch
from .inheritance_gpu import InheritanceGpu


def compact_geometry(sim):
    """Copy small state arrays; no changes to fields, RNGs or material laws."""
    geometry = sim.geometry.detach().cpu().numpy()
    return dict(time=float(sim.time), ids=sim.ids.tolist(),
        volumes=geometry[:, 0].tolist(), centers=geometry[:, 1:4].tolist(),
        delta=sim.matrices()[1].detach().cpu().numpy().tolist(),
        chemistry=torch.stack((sim.activator, sim.inhibitor)).detach().cpu().numpy().tolist(),
        polarity=sim.polarity.detach().cpu().numpy().tolist())


class RecordedInheritanceGpu(InheritanceGpu):
    """Observe both sides of abscission, leaving its numerical implementation intact."""
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.recorded_divisions = []

    def _complete_division(self, *args, **kwargs):
        before = compact_geometry(self)
        super()._complete_division(*args, **kwargs)
        self.recorded_divisions.append(dict(parent=self.event_audits[-1]['parent'],
            time=float(self.time), before=before, after=compact_geometry(self)))
