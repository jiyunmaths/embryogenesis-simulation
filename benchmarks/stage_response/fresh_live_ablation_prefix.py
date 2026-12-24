"""Restore the mechanical intervention state from an intact 3D zygote run."""
import argparse
from pathlib import Path
import time

from embryo.fresh_regulatory_assays import event_gate
from . import fresh_depletion_matched_schedule as holdout
from . import fresh_spatial_cue_inheritance as wave


E = wave.E
OUT = holdout.OUT.with_name('fresh-live-ablation-v1')
PROTOCOL = E.REPO/'docs/fresh_live_ablation_protocol.md'
CASES = ((1305,'3e-05_favor0','0','G_high'),
         (1305,'3e-05_favor0','0','N_high'),
         (1304,'3e-05_favor0','0','N_high'),
         (1306,'3e-05_favor1','1','G_high'))


def selection(case):
    history,cue,bit,arm = case
    result = E.R.read(holdout.OUT/f'h{history}-0.0009375.json')
    row, = (r for r in result['rows'] if (r['cue'],r['lineage'],r['arm'])==(cue,bit,arm))
    return row


def register():
    OUT.mkdir(exist_ok=True)
    sources = [PROTOCOL,Path(__file__),Path(wave.__file__),holdout.OUT/'comparison.json',
               holdout.OUT/'predictions-before-depletion.json',holdout.OUT/'replay-inputs.json']
    data = dict(cases=[list(case) for case in CASES],
                sources={str(p):E.sha(p) for p in sources},
                interventions=[{k:selection(case)[k] for k in ('time','targets','intermediate')}
                               for case in CASES])
    path = OUT/'registration.json'
    if path.exists() and E.R.read(path)!=data:
        raise ValueError('Registered pilot inputs changed')
    E.write_json(path,data)


def prefix_path(history, step):
    return OUT/f'h{history}'/f'entry-{step:06d}.npz'


@wave.torch.inference_mode()
def prepare(history):
    register()
    points = sorted({round(selection(case)['time']/wave.DT) for case in CASES if case[0]==history})
    for stop in points:
        entry = prefix_path(history,stop)
        if entry.exists():
            continue
        folder = entry.parent
        folder.mkdir(exist_ok=True)
        recovery = folder/'prefix-latest.npz'
        sim = wave.FreshWave.restore(recovery) if recovery.exists() else wave.start(history)
        if sim.step_number>=stop:
            raise ValueError('Prefix checkpoint is past the intervention')
        checked = len(sim.event_audits)
        last = 0.
        for step in range(sim.step_number+1,stop+1):
            sim.step()
            for event in sim.event_audits[checked:]:
                event_gate(event)
            checked = len(sim.event_audits)
            if step%round(3/wave.DT)==0 and step<stop and sim.fresh_spec['cue']:
                sim.checkpoint(recovery)
            if time.monotonic()-last>=30 or step==stop:
                E.write_json(folder/'prefix-progress.json',dict(time=sim.time,cells=len(sim.ids),
                             births=checked, target=stop*wave.DT,step=step))
                print(history,'prefix',sim.time,len(sim.ids),flush=True)
                last = time.monotonic()
        if len(sim.ids)!=32 or len(sim.event_audits)!=31 or sim.host.divisions:
            raise ValueError('Intervention must start in the quiet 32-cell epoch')
        if sim.native_epochs[-1][-1][0]!=sim.time:
            from embryo.regulatory_online_gpu import OnlineRegulatoryInheritanceGpu
            OnlineRegulatoryInheritanceGpu._record_native(sim)
        sim.checkpoint(entry)
        E.write_json(folder/'prefix-complete.json',dict(time=sim.time,checkpoint=str(entry),sha256=E.sha(entry)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('history',type=int,choices=sorted({case[0] for case in CASES}))
    wave.torch.set_num_threads(1)
    prepare(p.parse_args().history)


if __name__=='__main__':
    main()
