"""Dose brackets for maintenance under address-matched, partial ligand reception."""
import argparse
from pathlib import Path

import numpy as np

from embryo.regulation import RegulatoryNetwork
from embryo.reporting import write_json
from . import zygote_single_cell_pulse as S
from .zygote_ligand_sensing_off import OUTPUT as ZERO
from .zygote_sham_ligand_replay import OUTPUT as FULL, audit_ordinary


OUTPUT = S.OUTPUT.parent / 'zygote-single-cell-partial-sham-v1'
PROTOCOL = S.B.REPO / 'docs/zygote_partial_sham_ligand_protocol.md'
STEPS = (100, 10, 1)  # integer thousandths of matched sham concentration


class DoseStudy:
    def __init__(self, doses):
        self.doses = doses

    def prepare(self, initial, levels, names, targets, chemistry):
        self.c = chemistry
        model = RegulatoryNetwork(np.eye(1), **{k:chemistry[k] for k in S.B.CHEM_KEYS})
        self.n_cut = S.B.A.PRIMARY[0] * model.alpha / (1+(2*model.K)**-4)
        self.g_cut = model.uniform()[1]
        self.families, self.addresses, copy, sham, ticks = [], [], [], [], []
        for arm, side, address, origin, donor in targets:
            if origin != 1:
                continue
            key = f'{side}_{address}'
            for tick in self.doses[key]:
                self.families.append(key)
                self.addresses.append(address)
                copy.append(arm)
                sham.append(donor)
                ticks.append(tick)
        if len(set(self.families)) != 32 or len(set(self.addresses)) != 32:
            raise ValueError('Require one N-origin challenge per address')
        self.ordinary = np.array(copy)
        self.sham = np.array(sham)
        self.ticks = np.array(ticks)
        self.offset = len(names)
        size = len(copy)
        self.minimum = np.full((size,3),np.inf)
        self.first_loss = np.full((size,3), np.inf)
        self.last = np.full((size,3,2),np.nan)
        self.seen = np.zeros((size,3),int)
        self.started = False
        return (np.concatenate((initial, initial[copy])), np.column_stack((levels,levels[:,copy])),
                names + [f'{k}_dose_{d:04d}' for k,d in zip(self.families,ticks,strict=True)])

    def route(self, live):
        by_address = {a:i for i,a in enumerate(live)}
        indices = [(i,p,by_address[cell]) for i,addr in enumerate(self.addresses)
                   for p,cell in enumerate((addr,addr+'0',addr+'1')) if cell in by_address]
        self.index, self.part, self.cell = np.array(indices).T
        self.arm = self.offset+self.index
        return self.cell, self.arm, self.sham[self.index], self.ticks[self.index]/1000

    def check_withdrawal(self, amounts):
        self.withdrawal_error = S.maxlog(amounts[:,:,self.offset:], amounts[:,:,self.ordinary])
        if self.started or np.any(self.minimum[:,0] <= 0) or self.withdrawal_error > 1e-10:
            raise ValueError('Missing paired, switched mother at withdrawal')
        self.started = True

    def observe(self, amounts, volumes, time):
        pairs = (self.index,self.part)
        n = amounts[0,self.cell,self.arm]/volumes[self.cell]
        g = amounts[1,self.cell,self.arm]/volumes[self.cell]
        margin = np.minimum(1-n/self.n_cut,g/self.g_cut-1)
        self.minimum[pairs] = np.minimum(margin,self.minimum[pairs])
        self.first_loss[pairs] = np.where((margin <= 0) & np.isinf(self.first_loss[pairs]),
                                          time,self.first_loss[pairs])
        self.seen[pairs] += 1
        self.last[self.index,self.part,0] = n
        self.last[self.index,self.part,1] = g

    def finish(self, native, readouts):
        if not self.started or (self.seen == 0).any() or not np.isfinite(self.minimum).all():
            raise ValueError('Incomplete score for a mother or daughter')
        case, variant = native['case'], native['variant']
        check = audit_ordinary(case,variant,native,readouts)
        if any(check['disagreements'].values()) or max(check['max_daughter_log'],
                check.get('max_log_all_ordinary_and_sham',0.)) >= 1e-10:
            raise ValueError('Changed ordinary-sensing controls')
        audit = native['audit']
        if (audit['ligand_budget'] > 1e-8 or any(v for k,v in audit.items() if k.endswith('disagreements'))
                or max(v for k,v in audit.items() if k.endswith('max_log')) >= .01):
            raise ValueError('Geometry or ligand reference failed')
        previous = {tick:S.B.read(root/case/f'{variant}.json')['families'] for tick,root in
                    ((0,ZERO),(1000,FULL)) if tick in self.ticks}
        rows = {}
        control_error = 0.
        for i,(key,tick) in enumerate(zip(self.families,self.ticks,strict=True)):
            keep = self.minimum[i]>0
            end_ng = self.last[i,1:]
            if tick in previous:
                ref = previous[tick][key]
                prior_ng = np.array(ref['daughter_NGF'])[-1,:2,:].T
                # At zero reception G decays toward numerical zero. Normalize absolute
                # errors by the classifier scales so its tiny tail has no undue weight.
                error = np.max(np.abs(end_ng-prior_ng)/[self.n_cut,self.g_cut])
                control_error = max(control_error,float(error))
                if error > 1e-8 or (bool(keep.all()) != (tick == 1000)):
                    raise ValueError('Zero/full sensing control mismatch')
            rows.setdefault(key,{})[str(tick)] = dict(
                retained=bool(keep.all()), retained_by_member=keep,
                min_band_margin=self.minimum[i], last_NG=self.last[i],
                first_exit=[None if np.isinf(t) else t for t in self.first_loss[i]])
        return dict(case=case, variant=variant, families=rows, controls=check,
                    audit=audit, withdrawal_error=self.withdrawal_error,
                    anchor_scaled_error=control_error, protocol_sha256=S.B.sha(PROTOCOL),
                    solver_sha256=S.B.sha(Path(S.__file__)),driver_sha256=S.B.sha(Path(__file__)))


def bracket(rows):
    bounds = {}
    for key, entries in rows.items():
        tested = sorted((int(k),v['retained']) for k,v in entries.items())
        if tested[0][1] or not tested[-1][1] or any(p and not q for (_,p),(_,q) in zip(tested,tested[1:])):
            raise ValueError(f'Unbracketed or nonmonotone outcomes in {key}')
        bounds[key] = [max(k for k,p in tested if not p), min(k for k,p in tested if p)]
    return bounds


def run(case, root, confirm=False):
    eligible = S.preparations(case)[-1]
    keys = [f'{s}_{a}' for _,s,a,o,_ in eligible if o == 1]
    for v in S.VARIANTS:
        folder = root/case/v
        folder.mkdir(exist_ok=True,parents=True)
        if confirm:
            pair = S.B.read(root/'confirm-doses.json')['doses']
            report = S.replay(case,v,folder,dose_study=DoseStudy({k:pair for k in keys}))
            write_json(folder/'confirm.json',report)
            continue
        bounds = {k:[0,1000] for k in keys}
        for step in STEPS:
            doses = {k:list(range(lo,hi+1,step)) for k,(lo,hi) in bounds.items()}
            report = S.replay(case,v,folder,dose_study=DoseStudy(doses))
            bounds = bracket(report['families'])
            report['brackets'] = bounds
            write_json(folder/f'step-{step}.json',report)
            print(case,v,step,'universal bracket',max(b[0] for b in bounds.values()),
                  max(b[1] for b in bounds.values()),flush=True)


def assess(root, final):
    sources = [(case,v,root/case/v) for case in S.CASES for v in S.VARIANTS]
    bounds = {f'{case}_{v}':S.B.read(folder/'step-1.json')['brackets'] for case,v,folder in sources}
    universal = max(hi for b in bounds.values() for _,hi in b.values())
    pair = [universal-1,universal]
    if not final:
        write_json(root/'confirm-doses.json',dict(doses=pair,units='thousandths of sham ligand'))
        return
    if pair != S.B.read(root/'confirm-doses.json')['doses']:
        raise ValueError('Changed bracket before confirmation')
    results, partial = {}, {}
    for case,v,folder in sources:
        rows = S.B.read(folder/'confirm.json')['families']
        results[f'{case}_{v}'] = {str(t):[k for k, r in rows.items() if not r[str(t)]['retained']]
                                  for t in pair}
        partial[f'{case}_{v}'] = {str(t):sum(r[str(t)]['retained'] for r in
                  S.B.read(folder/'step-100.json')['families'].values()) for t in range(0,1001,100)}
    if any(r[str(universal)] for r in results.values()) or not any(r[str(universal-1)] for r in results.values()):
        raise ValueError('Common minimum was not confirmed')
    write_json(root/'comparison.json',dict(confirmed=True,units='thousandths of sham ligand',
               common_bracket=pair, per_family_brackets=bounds, failed_at_common_doses=results,
               coarse_counts=partial, protocol_sha256=S.B.sha(PROTOCOL)))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('case',choices=[*S.CASES,'select','assess'])
    p.add_argument('--confirm',action='store_true')
    p.add_argument('--output',type=Path,default=OUTPUT)
    args = p.parse_args()
    if args.case in S.CASES:
        run(args.case,args.output,args.confirm)
    else:
        assess(args.output,args.case=='assess')
