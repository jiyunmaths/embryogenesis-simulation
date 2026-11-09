"""Independent scipy reconstruction of the frozen joint-marker comparison."""
from pathlib import Path
import hashlib
import json
import numpy as np
from scipy.stats import spearmanr

BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
ROOT=BASE/'joint-marker-v1'


def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def correlation(pair):
    if len(pair[0])<5 or any(np.ptp(v)==0 for v in pair):return None
    return float(spearmanr(*pair).statistic)


def collapsed(pair,tol):
    transformed=[]
    for channel in pair:
        order=np.argsort(channel);labels=np.empty(len(channel));current=[];anchor=None;label=0
        for index in order:
            if anchor is None or channel[index]-anchor>tol:
                for member in current:labels[member]=label
                current=[];label+=1;anchor=channel[index]
            current.append(index)
        for member in current:labels[member]=label
        transformed.append(labels)
    return correlation(transformed)


def main():
    r=read(ROOT/'result.json');reg=read(ROOT/'registration.json')
    assert r['status']=='complete'
    assert all(sha(Path(p))==h for p,h in reg['source_hashes'].items())
    assert sha(ROOT/'profiles.npz')==r['profiles_sha256']
    observed={};predicted={};qualified={};checked=0
    with np.load(ROOT/'profiles.npz') as arrays:
        for row in r['experimental']:
            pair=arrays['experiment_'+row['embryo']];value=correlation(pair)
            assert abs(value-row['rho'])<1e-12
            assert row['qualified']==(len(pair[0])>=5 and min(np.ptp(pair,axis=1))>1e-12)
            observed[row['embryo']]=value;checked+=1
        for row in r['model']:
            values={};tied={};ranges=[]
            for method in ['Radau','LSODA','BDF']:
                pair=arrays['model_'+row['embryo']+'_'+row['arm']+'_'+method]
                values[method]=correlation(pair);tied[method]=collapsed(pair,1e-6)
                assert abs(values[method]-row['solver_rhos'][method])<1e-12
                assert abs(tied[method]-row['collapsed_rhos'][method])<1e-12
                ranges.extend(np.ptp(pair,axis=1)/10);checked+=1
            ok=(row['cells']>=5 and min(ranges)>1e-5 and max(values.values())-min(values.values())<=.02 and
                max(abs(values[m]-tied[m]) for m in values)<=.05)
            assert ok==row['qualified'];key=row['embryo'],row['arm']
            qualified[key]=bool(ok);predicted[key]=values['Radau']
    table=[]
    for saved in r['comparisons']:
        e,a=saved['experiment'],saved['arm']
        mm=[row for row in r['model'] if row['experiment']==e and row['arm']==a]
        oo=[row for row in r['experimental'] if row['experiment']==e and row['arm']==a]
        obs=float(np.mean([observed[row['embryo']] for row in oo]))
        pred=float(np.mean([predicted[(row['embryo'],a)] for row in mm])) if all(qualified[(row['embryo'],a)] for row in mm) else None
        assert abs(obs-saved['observed_mean'])<1e-12
        if pred is None:assert saved['model_mean'] is None and not saved['evaluable']
        else:
            assert abs(pred-saved['model_mean'])<1e-12
            assert abs(pred-obs-saved['error'])<1e-12
            assert (abs(pred-obs)<=.20)==saved['within_budget']
        table.append(dict(experiment=e,arm=a,observed=obs,model=pred,error=None if pred is None else pred-obs))
    report=dict(result_sha256=sha(ROOT/'result.json'),source_pins_verified=len(reg['source_hashes']),
        profile_correlations_reconstructed=checked,model_profiles_qualified=sum(qualified.values()),
        model_profiles_total=len(qualified),comparisons=table,
        evaluable_comparisons=sum(row['model'] is not None for row in table),
        passing_evaluable_comparisons=sum(row['error'] is not None and abs(row['error'])<=.20 for row in table),
        registered_global_status=r['assessment']['status'],late_outcomes_opened=False)
    with (ROOT/'review.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({k:v for k,v in report.items() if k!='comparisons'},indent=2))


if __name__=='__main__':main()
