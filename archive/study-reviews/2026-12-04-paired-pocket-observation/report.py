from finalize import *
def fig(s):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from phantoms import GEOMS,GAPS,AXES
    fig,axes=plt.subplots(1,4,figsize=(12.3,6.3),sharey=True)
    for i,(mode,ax) in enumerate((m,ax) for m in ('minute','half_hour') for ax in AXES):
        art=axes[i];grid=s[mode]['bins'];Mat=np.array([[sum(next(b for b in grid if (b['radius'],b['depth'],b['gap'],b['axis'])==(r,d,g,ax))['cross_per_embryo']) for g in GAPS] for r,d in GEOMS])
        art.imshow(Mat,vmin=0,vmax=48,cmap='Blues',aspect='auto')
        for j,k in np.ndindex(Mat.shape):
            art.text(k,j,str(int(Mat[j,k])),ha='center',va='center',color='white' if Mat[j,k]>26 else '#143049',fontsize=9)
        art.set_xticks(range(3),['0.5','2','5']);art.set_yticks(range(11),[f'{r:g} / {d:g}' for r,d in GEOMS]);art.set_xlabel('Edge gap (µm)')
        art.set_title(('1-min' if mode=='minute' else '30-min')+' readings\n'+('Side by side' if ax=='lateral' else 'Along optical axis'))
    axes[0].set_ylabel('Reference radius / full depth (µm)');fig.suptitle('Correctly tracked crossings out of 48 known exchanges per condition',fontsize=15)
    fig.text(.5,.025,'Counts pool repeated trials in four calibration embryos. Qualification also requires each embryo and the no-cross controls to pass.',ha='center',fontsize=10)
    fig.tight_layout(rect=[0,.06,1,.93]);fig.savefig(H/'crossing_map.png',dpi=150);plt.close(fig)
def write_report(S):
    s=read(H/'summary.json');one=s['minute'];hal=s['half_hour'];ideal=read(S/'ideal_summary.json'); opt=s['clean_controls'];decision=read(H/'frozen_observation_rule.json')
    rows=['# When can two pockets be tracked through a change of lead?','',f"**{one['qualified']}/66 conditions qualified at one-minute sampling in all four September calibration embryos.** At half-hour sampling {hal['qualified']}/66 qualified. Each condition specifies reference footprint radius, full axial thickness, edge gap and separation direction. The first two approximate centers were supplied in the first frame only. The strongest pooled examples below describe performance on these backgrounds. Each embryo had to yield at least 11/12 exact crossings and 11/12 correctly tracked unchanged orders, with zero false crossings. No condition reached this primary threshold, so the registered lower-contrast retest was unnecessary.",'','![Number of correct, continuously tracked crossing intervals](crossing_map.png)','','## What could actually be recovered','',
    '| Frame spacing | Direction between pockets | Radius / full depth | Edge gap / center spacing | Correct crossings in e4, e1, e2, e3 | Pooled crossings | Correct no-cross controls |','|---|---|---:|---:|---|---:|---:|']
    for mode,dt in [('minute','1 min'),('half_hour','30 min')]:
        for a in ['lateral','axial']:
            b=s[mode]['best_by_axis'][a];cp=b['cross_per_embryo'];cn=b['no_cross_per_embryo']
            rows.append(f"| {dt} | {'Side by side' if a=='lateral' else 'Along optical axis'} | {b['radius']:g} / {b['depth']:g} µm | {b['gap']:g} / {b['centres']:g} µm | {', '.join(str(x) for x in cp)} of 12 each | {sum(cp)}/48 | {sum(cn)}/48 |")
    rows+=['','These are the highest pooled crossing counts within each direction, with correct no-cross counts as the first tie-break. The embryo order is 200907_e4, 200909_e1, 200909_e2, 200909_e3. A trajectory counted only if the same two objects were correctly identified on all six frames and the predicted change had the correct direction and exact sampling interval. Ambiguous or missing observations remained failures. An unchanged rank required two correctly tracked pockets throughout.','',
    'The panel spans radii of 1.6–12 µm, full depths of 2–14 µm, and nominal equal-size gaps of 0.5, 2 and 5 µm. The tested lens volumes at equality span %.2f–%.2f µm³. Depth is the lens thickness along the optical axis. The initial pair midpoints sampled six central sites, approximately 33–49 µm from the first optical plane. The full grid includes only the listed combinations. No spacing between tested values has been inferred. The distance below the local tissue surface was not measured independently, so these data give no maximum tissue penetration depth.'%(volume(1.6,2),volume(12,14)),'','## Where the crossings were lost','',
    '| Sampling | Known exchanges | First pair or initial rank incorrect | Subsequent identity loss | Two correct tracks, but event missed or mistimed | Exact event |','|---|---:|---:|---:|---:|---:|']
    for m,dt in [('minute','1 min'),('half_hour','30 min')]:
        z=s[m];f=z['failure_counts']
        rows.append(f"| {dt} | {z['n_cross']:,} | {f.get('initial_pair_or_rank',0):,} | {f.get('later_identity_loss',0):,} | {f.get('rank_or_timing_after_correct_tracks',0):,} | {f.get('exact',0):,} |")
    rows+=['', f"Counting continuous tracking alone, {sum(b['tracking_only_all_four'] for b in one['bins'])}/66 one-minute conditions and {sum(b['tracking_only_all_four'] for b in hal['bins'])}/66 half-hour conditions correctly identified both pockets on every frame in at least 11/12 trials of each type in each embryo. This descriptive count drops the rank and event requirements. The eligibility rule is unchanged.",'']
    for m,dt in [('minute','one-minute'),('half_hour','half-hour')]:
        v=s[m];nn=v['native'];cc=v['null']
        fd=v['initial_diagnostic']
        rows.append(f"At {dt} spacing, {fd.get('no_pair',0):,} known-exchange trials yielded no starting pair, {fd.get('either_identity_incorrect',0):,} yielded a pair that missed at least one true pocket, and {fd.get('rank_incorrect_or_tied',0):,} had the correct pair with a wrong or ambiguous initial leader.\n")
        rows.append(f"Among {v['conditional_initial_n']:,} crossing trials that began with two truth-matched objects and the correct measured leader, {v['correct_positive']:,} yielded the exact interval. The no-cross arms produced {v['spurious_negative']} apparent exchanges in {v['n_no_cross']:,} trials. The scorer correctly tracked {v['correct_negative']:,} of those {v['n_no_cross']:,} stable-order pairs. On the {nn['windows']} unaltered site windows the native candidate proposal gave {nn['initial_pairs']} initial pairs, {nn['complete']} complete tracks and {nn['events']} windows with confirmed exchanges. Overlapping windows do not identify independent natural events. The {cc['blank']['n']} no-added and {cc['single']['n']} single-added checks produced {cc['blank']['cross']} and {cc['single']['cross']} apparent exchanges, respectively. These backgrounds have no microscopic labels.\n")
    natural=read(S/'all_bursts_native.json');available=sum(x['frames']>0 for x in natural);complete=sum(x['frames']==6 for x in natural);events=sum(bool(x['events']) for x in natural)
    rows+=['## Unaltered calibration movies','',f'The broader retrospective native screen covered all 62 September half-hour volumes. In {len(natural)} overlapping six-frame site windows, {available} had an initial pair, {complete} had both tracks through 150 minutes and {events} yielded a confirmed rank change. The same event can fall in more than one site or starting window. No independent biological label is available for apparent pairs.','']
    tracks=read(S/'minute_native.json')
    unique={}
    for t in tracks:
        if t['frames']!=6:continue
        ix=sorted(range(2),key=lambda i:t['initial_seeds_um'][i])
        key=(t['embryo'],tuple(tuple(t['initial_seeds_um'][i]) for i in ix))
        v=np.array(t['volumes_um3'])[:,ix]
        if key in unique:
            np.testing.assert_allclose(unique[key][0],v)
            continue
        base=next(b for b in natural if b['start_min']==0 and (b['embryo'],b['site'])==(t['embryo'],t['site']))
        np.testing.assert_allclose(np.asarray(base['volumes_um3'])[0,ix],v[0])
        unique[key]=(v,base)
    rows+= [f"After matching the two initial centers and all six measured volume pairs, the {one['native']['complete']} complete one-minute windows reduce to {len(unique)} distinct candidate pair{'' if len(unique)==1 else 's'}."]
    for (emb,_),(v,base) in unique.items():
        rows+= [f"In {emb}, the two objects initially measured {v[0,0]:.0f} and {v[0,1]:.0f} µm³, with full optical-axis spans of {min(base['initial_axial_extents_um']):g} and {max(base['initial_axial_extents_um']):g} µm across the pair and {base['initial_spacing_um']:.1f} µm between centers. The same two masks could be followed for five minutes. Independent pocket labels are unavailable."]
    rows+=['']
    rows+=['## Measurement controls and limits','',f"On the uniform, noiseless background, {sum(i['passes'] for i in ideal)}/66 geometry conditions passed both directions, the no-cross test and the false-call criterion with exactly the same optics and tracking. This is useful for distinguishing optical sampling from additional tissue-background and tracking limitations. It does not add any embryos. In the separate ellipsoid control the scorer recovered the interval 2–3, retained the stable order, and censored a merger, boundary loss and singleton. Increasing lateral forward-model quadrature from 2× to 6× changed the blurred signal by at most {100*max(x['l2'] for x in opt['forward']):.2f}% in relative norm on the checked lenses. The sixfold integrated deficit differed from analytic lens volume by at most {100*max(x['integrated_signal_relative'] for x in opt['forward']):.2f}%.",'',
    'A known optical perturbation on real chronological frames supplies a correct answer for both identities and time. Natural pockets in these movies have neither an independent mask nor a verified time of exchange. The test assumes symmetric, aligned two-cap lenses, 75% contrast, assigned optical blur, modest translation, and about a 1.44-fold volume ratio directly on either side of the event. It does not establish a performance limit for other microscopes, orientations, fusing objects, a faster reversal, or an unseeded whole-embryo search. A smaller interval than the sampling cadence was never scored.','',
    '## Frozen decision','']
    admissible=[b for b in ideal if b['passes']]
    bydir={a:sorted({b['gap'] for b in admissible if b['axis']==a}) for a in ('lateral','axial')}
    shapes=sorted({(b['r'],b['d']) for b in admissible})
    rows[-2:-2]=['In the favorable uniform-background control, the passing radius/depth combinations were '+', '.join(f'{r:g}/{d:g} µm' for r,d in shapes)+'. Passing lateral gaps were '+', '.join(f'{g:g}' for g in bydir['lateral'])+' µm and passing axial gaps were '+', '.join(f'{g:g}' for g in bydir['axial'])+' µm. These are limits of this particular observation procedure on its simulated optics.','']
    if decision['release_for_one_minute']:rows.append('Only the one-minute bins listed in the frozen decision passed both the primary and lower-contrast, broader-blur conditions. Future use requires compatible acquisition and independent geometry bounds.')
    else:rows.append('The minute-spaced test does not authorize opening another embryo for a crossover forecast. The next useful comparison would be a calibration-only revision that improves separation of dark cavities from native tissue, checked against independent frame-by-frame annotations and known crossings. Retain this version as the baseline.')
    rows+=['','[Full grid with denominators](calibration_grid.csv) · [Frozen rule and release decision](frozen_observation_rule.json) · [Pre-score registration](registration.json) · [Protocol](protocol.md) · [Descriptive diagnostic](diagnostic_protocol.md) · [Numerical results](summary.json) · [Public calibration movies](https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD1193)']
    (H/'assessment.md').write_text('\n'.join(rows)+'\n');fig(s)
if __name__=='__main__':write_report(Path(sys.argv[1]))
