"""One-way online regulatory amounts on unchanged inheritance mechanics.

Legacy GM state remains intact solely to reproduce the accepted geometry/RNG
trajectory. Regulatory amounts are separate; this adapter grants no feedback
capability and does not change the inherited checkpoint format.
"""
import torch
from .geometry_recording import RecordedInheritanceGpu
from .regulatory_torch import OnlineRegulatoryState


class OnlineRegulatoryInheritanceGpu(RecordedInheritanceGpu):
    def regulatory_geometry(self):
        v = self.geometry[:, 0].clone()
        # Match the accepted V*Delta reconstruction and its symmetric average.
        g = v[:, None]*self.matrices()[1]
        g.fill_diagonal_(0.)
        return v, (g+g.T)/2

    def attach_regulation(self, preparations, config):
        if hasattr(self, 'regulatory'):
            raise ValueError('Regulation already attached')
        v, g = self.regulatory_geometry()
        y = torch.as_tensor(preparations, dtype=torch.float64, device=self.device)
        self.regulatory = OnlineRegulatoryState(self.time, self.ids.tolist(), v, g, y, config)
        self.native_epochs = [[]]
        self._record_native()

    def _record_native(self):
        r = self.regulatory
        self.native_epochs[-1].append((r.time, r.ids.copy(), r.v.cpu().numpy(), r.g.cpu().numpy()))

    @torch.inference_mode()
    def _advance_regulation(self):
        if self.time > self.regulatory.time+1e-12:
            self.regulatory.advance_to(self.time, *self.regulatory_geometry())
            self._record_native()

    def _complete_division(self, *args, **kwargs):
        if hasattr(self, 'regulatory'):
            self._advance_regulation()
        super()._complete_division(*args, **kwargs)
        if hasattr(self, 'regulatory'):
            self.regulatory.divide(self.event_audits[-1], *self.regulatory_geometry())
            self.native_epochs.append([])
            self._record_native()

    @torch.inference_mode()
    def step(self):
        if not hasattr(self, 'regulatory'):
            raise ValueError('Attach an explicit regulatory preparation before stepping')
        super().step()
        self._advance_regulation()

    def checkpoint(self, path):
        raise ValueError('Regulatory state is not included in historical checkpoints; use study output')
