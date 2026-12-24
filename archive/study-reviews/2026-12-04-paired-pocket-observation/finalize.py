"""Freeze the observed eligibility map; construct an auditable, per-embryo results table."""
from pathlib import Path
from collections import Counter
import json,csv,sys
import numpy as np
from prepare import put,sha,SP
from stage import IDS
from phantoms import volume
from summarize import counts
from datetime import datetime,timezone
H=Path(__file__).resolve().parent
def read(p):return json.loads(p.read_text())
def writecsv(p,rows):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def rows(p):
    with p.open() as f:return list(csv.DictReader(f))
def summary(S,mode):
    gg=counts(S/f'{mode}_primary.csv'); a=rows(S/f'{mode}_primary.csv');ex=rows(S/f'{mode}_trajectories.csv');un=rows(S/f'{mode}_negative.csv');native=read(S/f'{mode}_native.json')
    if (S/f'{mode}_stress.csv').exists():sv=counts(S/f'{mode}_stress.csv')
    else:sv={}
    gt=[];by_emb={n:0 for n in IDS};by_bin=[]
    for (r,d,g,k),rec in gg.items():
        allgood=rec['passes'] and sv[(r,d,g,k)]['passes']
        single=[];pn=[];nn=[];pc=[];nc=[]
        for name,v in rec['embryos'].items():
            positive=v['cross'];negative=v['no_cross']
            ok=positive['joint']>=11 and negative['joint']>=11 and negative['reported']==0
            by_emb[name]+=int(ok);single.append(int(ok))
            gt.append(dict(cadence=mode,embryo=name,radius_um=r,depth_um=d,reference_volume_um3=round(volume(r,d),3),gap_um=g,axis=k,centre_spacing_um=round((2*r if k=='lateral' else d)+g,3),positive_joint=positive['joint'],positive_correct_tracks=positive['complete'],positive_n=12,negative_joint=negative['joint'],negative_correct_tracks=negative['complete'],false_crossings=negative['reported'],negative_n=12,embryo_pass=ok,primary_all_four=rec['passes'],eligible=allgood))
            pn.append(positive['joint']);nn.append(negative['joint']);pc.append(positive['complete']);nc.append(negative['complete'])
        by_bin.append(dict(radius=r,depth=d,gap=g,axis=k,volume_um3=volume(r,d),centres=(2*r if k=='lateral' else d)+g,cross_per_embryo=pn,no_cross_per_embryo=nn,track_per_embryo=pc,no_cross_tracks_per_embryo=nc,tracking_only_all_four=bool(min(pc+nc)>=11),embryos_pass=sum(single),pass_primary=rec['passes'],eligible=allgood))
    pos=[x for x in a if x['arm']=='cross'];xp=[x for x in ex if x['arm']=='cross']
    failures=Counter()
    for x in xp:
        if x['seated']=='0':failures['initial_pair_or_rank']+=1
        elif x['all_correct']=='0':failures['later_identity_loss']+=1
        elif x['agree']=='0':failures['rank_or_timing_after_correct_tracks']+=1
        else:failures['exact']+=1
    assert failures['exact']==sum(int(x['joint']) for x in pos)
    null={}
    for kind in ['blank','single']:
        v=[x for x in un if x['kind']==kind];null[kind]=dict(n=len(v),full=sum(int(x['frames'])==6 for x in v),cross=sum(int(x['reported'])>0 for x in v))
    by_axis={}
    for axis in ['lateral','axial']:
        vv=[b for b in by_bin if b['axis']==axis]
        by_axis[axis]=sorted(vv,key=lambda b:(-sum(b['cross_per_embryo']),-sum(b['no_cross_per_embryo']),b['radius'],b['depth'],b['gap']))[0]
    neg=[x for x in a if x['arm']=='no_cross']
    first=Counter('correct_pair_and_rank' if int(t['seated']) else ('no_pair' if not t['valid_frames'] else ('either_identity_incorrect' if t['valid_frames'][0]=='0' else 'rank_incorrect_or_tied')) for t in xp)
    assert sum(first.values())==len(pos) and len(pos)-first['correct_pair_and_rank']==failures['initial_pair_or_rank']
    ret=dict(initial_diagnostic=dict(first),embryo_order=list(IDS),bins=by_bin,qualified=sum(r['eligible'] for r in by_bin),primary_pass=sum(r['pass_primary'] for r in by_bin),individual_embryo_bins=by_emb,best_by_axis=by_axis,n_cross=len(pos),n_no_cross=len(neg),correct_positive=failures['exact'],correct_negative=sum(int(r['joint']) for r in neg),spurious_negative=sum(int(r['reported'])>0 for r in neg),failure_counts=dict(failures),conditional_initial_n=sum(int(x['seated']) for x in xp),conditional_complete_n=sum(int(x['all_correct']) for x in xp),null=null,native=dict(windows=len(native),complete=sum(x['frames']==6 for x in native),events=sum(bool(x['events']) for x in native),initial_pairs=sum(x['frames']>0 for x in native),longest=max(x['frames'] for x in native)))
    return gt,ret
def final(S):
    lock=read(H/'registration.json');assert all(sha(H/x)==y for x,y in lock['code_and_protocol'].items())
    table=[];summary_={}
    for m in ['minute','half_hour']:
        gt,d=summary(S,m);table+=gt;summary_[m]=d
    controls=read(S/'independent_controls.json');summary_['clean_controls']=controls
    writecsv(H/'calibration_grid.csv',table);put(H/'summary.json',summary_)
    dependencies=['registration.json','protocol.md','observe.py','calibration_grid.csv','summary.json']
    release={m:[x for x in summary_[m]['bins'] if x['eligible']] for m in ['minute','half_hour']}
    fn=H/'frozen_observation_rule.json'
    receipt=dict(frozen_utc=datetime.now(timezone.utc).isoformat(),pre_score=sha(H/'registration.json'),rule_files={n:sha(H/n) for n in dependencies},input_manifests={m:sha(S/(m+'_inputs.json')) for m in release},eligible_calibration_bins=release,evaluation_embryos_opened=[],release_for_one_minute=bool(release['minute']),future_use='Require matching acquisition, first-frame seeding, rank contrast and independently supported physical geometry. A negative calibration blocks transfer.')
    if fn.exists():
        old=read(fn);assert all(old[k]==v for k,v in receipt.items() if k!='frozen_utc')
    else:put(fn,receipt)
    for m in release:
        assert len(summary_[m]['bins'])==66 and len([w for w in table if w['cadence']==m])==264
    print({m:(v['qualified'],v['best_by_axis']) for m,v in summary_.items() if m in release})
if __name__=='__main__':final(Path(sys.argv[1]))
