"""Reconstruct held-litter marker decisions and nested summaries independently."""
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import numpy as np

BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
ROOT=BASE/'endpoint-observation-v1'


def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    reg=read(ROOT/'registration.json');result=read(ROOT/'result.json')
    assert all(sha(Path(p))==h for p,h in reg['source_hashes'].items())
    metadata={r['Embryo_ID']:r for r in read(BASE/'prepared/split.json')['records'] if r['split']=='calibration'}
    raw=[r for r in read(BASE/'prepared/calibration_cells.json') if r['Embryo_ID'] in metadata and r['TE_ICM']=='ICM']
    unique=list({(r['Embryo_ID'],r['Cell_ID']):r for r in raw}.values())
    reports={}
    for version,rows in [('primary',raw),('deduplicated',unique)]:
        outputs={};checks=0
        for fold in result[version]['folds'][1:]:
            omitted=fold['omitted'];assert omitted not in fold['rectangle']['training_litters']
            model=fold['centroid'];labels=[c for c in ['EPI','PRE','DP','DN'] if c in model['centers']]
            expected=[r for r in rows if r['Experiment']==omitted]
            assert len(expected)==len(fold['cells'])
            for r,saved in zip(expected,fold['cells']):
                assert (r['Embryo_ID'],r['Cell_ID'],r['Identity.km'])==(saved['embryo'],saved['cell_id'],saved['author_class'])
                x=np.array([float(r['CH5.ebLogCor']),float(r['CH4.ebLogCor'])])
                tn,tg=fold['rectangle']['thresholds'];rect='EPI' if x[0]>tn and x[1]<tg else 'non-EPI'
                distance=[sum(((x-np.array(model['centers'][c]))/model['scale'])**2) for c in labels]
                cent=labels[int(np.argmin(distance))]
                assert rect==saved['rectangle'] and cent==saved['centroid']
                outputs[(r['Embryo_ID'],r['Cell_ID'])]=(rect,cent);checks+=1
        methods={}
        for index,name in enumerate(['rectangle','centroid']):
            arm_report={}
            for arm in ['Control','PD03_1']:
                groups=defaultdict(list)
                for r in rows:
                    if r['Treatment']==arm:groups[(r['Experiment'],r['Embryo_ID'])].append(r)
                per_litter=defaultdict(list);p=neg=tp=tn=0.
                for (e,embryo),rr in groups.items():
                    embryos=sum(key[0]==e for key in groups);weight=1/(4*embryos*len(rr))
                    truth=[r['Identity.km']=='EPI' for r in rr]
                    prediction=[outputs[(r['Embryo_ID'],r['Cell_ID'])][index]=='EPI' for r in rr]
                    per_litter[e].append((sum(truth)/len(rr),sum(prediction)/len(rr)))
                    for y,z in zip(truth,prediction):
                        p+=weight*y;neg+=weight*(not y);tp+=weight*(y and z);tn+=weight*(not y and not z)
                ba=(tp/p+tn/neg)/2
                saved=result[version]['out_of_fold'][name]['arms'][arm]
                assert abs(ba-saved['balanced_accuracy'])<1e-12
                fractions={e:np.mean(v,axis=0).tolist() for e,v in per_litter.items()}
                for row in saved['litters']:
                    obs,pred=fractions[row['experiment']]
                    assert abs(obs-row['observed'])<1e-12 and abs(pred-row['predicted'])<1e-12
                arm_report[arm]=dict(balanced_accuracy=ba,fractions=fractions,
                                    max_fraction_error=max(abs(v[1]-v[0]) for v in fractions.values()))
            errors=[]
            for e in arm_report['Control']['fractions']:
                c=arm_report['Control']['fractions'][e];t=arm_report['PD03_1']['fractions'][e]
                errors.append((t[1]-c[1])-(t[0]-c[0]))
            passed=(all(a['balanced_accuracy']>=.8 and a['max_fraction_error']<=.1 for a in arm_report.values()) and max(map(abs,errors))<=.1)
            assert passed==result[version]['out_of_fold'][name]['measurement_passed']
            methods[name]=dict(arms=arm_report,max_effect_error=max(map(abs,errors)),measurement_passed=passed)
        reports[version]=dict(classification_rows_checked=checks,methods=methods)
    review=dict(result_sha256=sha(ROOT/'result.json'),source_pins_verified=len(reg['source_hashes']),
                reconstruction=reports,late_outcomes_opened=False,
                limitation='Observed-marker reconstruction, not a simulated response prediction or concentration calibration.')
    with (ROOT/'review.json').open('x') as f:json.dump(review,f,indent=2);f.write('\n')
    print(json.dumps(dict(result_sha256=review['result_sha256'],source_pins_verified=review['source_pins_verified'],
          rows_checked={k:v['classification_rows_checked'] for k,v in reports.items()},
          primary_gates={k:v['measurement_passed'] for k,v in reports['primary']['methods'].items()}),indent=2))


if __name__=='__main__':main()
