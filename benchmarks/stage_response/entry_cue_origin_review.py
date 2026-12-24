"""Summarize completed origin and spatial interventions by five-bit lineage address."""
import argparse
from pathlib import Path
import time

import numpy as np

from embryo.reporting import write_json
from . import entry_cue_part_b as B
from .entry_cue_zygote_projection import OUTPUT


def overview(directory):
    summary = {}
    if (directory/'origin.json').exists():
        origin = B.read(directory/'origin.json')
        native = origin['conditions']['native']['anchors']['t24']
        baseline = np.array(native['arms']['zero']['labels'])
        comparisons = {}
        for k,condition in origin['conditions'].items():
            anchor = condition['anchors']['t24']
            if anchor['addresses']!=native['addresses']:
                raise ValueError('Unmatched terminal addresses')
            z = anchor['arms']['zero']
            comparisons[k] = dict(counts_N_G_intermediate=z['counts'],
                                  addresses_matching_native=int((z['labels']==baseline).sum()),
                                  first_gap=condition['first'].get('population'))
        summary['origin']=dict(reference_passed=origin['reference_passed'],conditions=comparisons)
    if (directory/'spatial.json').exists():
        spatial = B.read(directory/'spatial.json')
        proj = B.read(directory/'projection.json')
        predictions = B.read(directory/'spatial-forecast.json')
        checks = {}
        for anchor, val in spatial['conditions']['spatial']['anchors'].items():
            labels={k:np.array(a['labels']) for k,a in val['arms'].items()}
            signs=np.array([1 if a[0]=='0' else -1 for a in val['addresses']])
            if len(signs)!=32 or len(set(val['addresses']))!=32:
                raise ValueError('Incomplete final lineage labels')
            rows={}
            for pair,forecast in predictions.items():
                where,amp=pair.split('_')
                keys=[f'{where}_{s}_{amp}' for s in ('plus','minus')]
                plus,minus=[labels[k] for k in keys]
                cutoff='predicted_full_t24' if anchor=='t24' else 'predicted_full_cleavage'
                dose=[proj['arms'][k]['signed_dose'] for k in keys]
                if dose!=forecast['signed_doses']:
                    raise ValueError('Projection and forecast disagree')
                flips=int((plus*minus==-1).sum())
                rows[pair]=dict(signed_doses=dose,direct_flips=flips,
                    changes_from_zero=[int((labels[k]!=labels['zero']).sum()) for k in keys],
                    all_labels_follow_receiving_lineage=bool(all(
                        np.array_equal(labels[k],signs*np.sign(d)) for k,d in zip(keys,dose))),
                    predicted_complete=forecast[cutoff],
                    prediction_correct=(flips==32) if forecast[cutoff] else None)
            checks[anchor]=rows
        summary['spatial']=dict(reference_passed=spatial['reference_passed'],anchors=checks)
    return summary


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUTPUT)
    parser.add_argument('--follow',action='store_true')
    args=parser.parse_args()
    cases=[s['name'] for s in B.read(B.REG)['tasks']]
    previous=None
    while True:
        data={case:overview(args.output/case) for case in cases}
        if data!=previous:
            complete=all('spatial' in v and 'origin' in v for v in data.values())
            write_json(args.output/'overview.json', dict(updated=B.now(),all_four_complete=complete,cases=data))
            if complete:
                break
            previous=data
        if not args.follow:
            break
        if (B.OUT/'failure.json').exists():
            raise RuntimeError('Primary study reports a failure')
        time.sleep(45)


if __name__=='__main__':
    main()
