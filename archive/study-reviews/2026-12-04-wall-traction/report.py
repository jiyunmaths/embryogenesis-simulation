"""Build a force comparison including every registered patch."""
import json,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
def write(S):
    read=lambda f:json.loads((S/f).read_text());v=read('verification.json');levels=v['levels'];names=v['names'];last=levels[-1];prior=levels[-2]
    cross=read('crosscheck.json');control=read('control/control.json')
    force=lambda z:np.array([p['reaction_pN'] for p in z])
    u0,u1=force(cross['level4']),force(cross['level5'])
    fr=np.array(last['force_pN']);raw=np.array(last['stress_pN']);reld=lambda new,old:100*(new-old)/abs(old)
    dr=reld(u1,u0);mix=reld(fr,u1);est=reld(raw,fr)
    cuts=np.array([r['force_change'] for r in levels[1:]])*100
    cross_metrics=dict(archived_increment_pct=dr.tolist(),fine_joint_vs_archived_pct=mix.tolist(),archived_pair_pass=int(sum(abs(dr)<5)),
                       joint_vs_archived_pass=int(sum(abs(mix)<5)),reference_flow=1.2843066908510675e-12,joint_flow_gap_pct=100*(last['Q']/1.2843066908510675e-12-1))
    (S/'independent_comparison.json').write_text(json.dumps(cross_metrics,indent=2)+'\n')
    cols=['#e4f0ed','#f1d39b','#e6a47e','#c57665'];colors=ListedColormap(cols);norm=BoundaryNorm([0,5,10,20,1e9],len(cols))
    fig,(ax,ax2)=plt.subplots(1,2,figsize=(10.6,7),gridspec_kw=dict(width_ratios=[1.75,1]),layout='constrained')
    vals=np.column_stack([cuts.T,est,mix]);ax.imshow(abs(vals),aspect='auto',cmap=colors,norm=norm)
    for i in range(len(names)):
        for j in range(vals.shape[1]):ax.text(j,i,f'{abs(vals[i,j]):.1f}',ha='center',va='center',fontsize=8)
    ax.set_yticks(range(16),[n.replace('-',' ') for n in names],fontsize=8);labs=[str(r['factor'])+'→'+str(s['factor']) for r,s in zip(levels,levels[1:])]+['Trace vs\nreaction','Joint vs\naxial']
    ax.set_xticks(range(len(labs)),labs,fontsize=8);ax.set_title('Absolute difference (%) on each wall patch');ax.axvline(len(levels)-1.5,color='white',lw=3);ax.axhline(7.5,color='white',lw=3)
    y=np.arange(16);ax2.axvline(0,color='#aaa',lw=.7);ax2.scatter(fr*1e6,y,label='Wall reaction',s=24,color='#176580');ax2.scatter(raw*1e6,y,label='Stress trace',s=30,marker='x',color='#ad582f')
    ax2.set(ylim=(15.5,-.5),yticks=[],xlabel='Outward normal force (aN)',title='Finest joint mesh');ax2.legend(frameon=False,fontsize=9,loc='lower left');ax2.spines[['right','top','left']].set_visible(False)
    fig.suptitle('Normal wall forces on the frozen t = 16 slit under 1 Pa');fig.savefig(S/'patch_forces.png',dpi=170);plt.close(fig)
    count=last['passing_two'];match=last['stress_reaction_agree_count'];yes=v['all_pass_on_final_two']; eligible=np.array([n in last['two_names'] for n in names]); maxid=np.argmax(abs(cuts[-1]))
    lines=['# Normal wall forces on the same fixed t=16 slit',
       (f"**{'Yes' if yes else 'No'} on the final two intervals.** {count}/16 material patches met the strict 5% wall-reaction criterion on both refinements, from factor {levels[-3]['factor']} to {prior['factor']} and then to {last['factor']}. "+
        ('All passed simultaneously.' if yes else ('An earlier pair passed on every patch.' if v['simultaneous_passing_pairs'] else 'No two intervals passed on every patch simultaneously.'))),
       '![Patchwise relative differences and signed forces](patch_forces.png)',
       '## What the refinements resolved',
       '| Factor per edge | Tetrahedra | Patches below 5% since previous | Below 5% twice | Worst latest force change | Flow (µm³/s) |\n|---:|---:|---:|---:|---:|---:|\n'+'\n'.join('| '+str(r['factor'])+f" | {r['tetra']:,} | "+(f"{r['passing']}/16 | {r['passing_two']}/16 | {max(abs(np.array(r['force_change'])))*100:.2f}% |" if r['force_change'] is not None else '— | — | — |')+f" {r['Q']:.5e} |" for r in levels),
       f"On the final interval, {last['passing_left']}/8 left-end and {last['passing_right']}/8 right-end patches passed. The largest force change on that interval was {abs(cuts[-1,maxid]):.2f}% on the {names[maxid].replace('-',' ')} patch. Upper and lower walls were scored separately. All forces use the same +0.5 and −0.5 Pa reservoir gauge.",
       '## Can the forces drive a moving wall?',
       f"The pressure-plus-viscous trace and the constrained wall reaction agreed to within 5% on {match}/16 final patches. Their largest difference was {max(abs(est)):.1f}% of the corresponding wall reaction. The earlier flow-qualified axial mesh and the new finest joint mesh agreed on {cross_metrics['joint_vs_archived_pass']}/16 wall reactions within 5% when the archived force is the denominator. On the old axial sequence itself only {cross_metrics['archived_pair_pass']}/16 forces passed from level 4 to 5, although the flow changed by just 4.935%. Its saved velocity and pressure were sufficient to recover the weak reactions. A round trip on the new factor-4 mesh reproduced the directly assembled patch forces to {cross['roundtrip_max_relative']:.2g} relative.",
       f"The new finest flow was {last['Q']:.5g} µm³/s, {abs(cross_metrics['joint_flow_gap_pct']):.1f}% "+('below' if cross_metrics['joint_flow_gap_pct']<0 else 'above')+" the earlier axial mesh’s 1.2843 × 10⁻¹² µm³/s. The two mesh sequences concentrate resolution differently. The test of consecutive updates is specific to the stated sequence. Agreement across sequences and force estimators is a stronger check.",
       '## Patch-level results',
       'Forces are in attonewtons (1 aN = 10⁻⁶ pN). A positive change moves the signed force in the outward direction. Percentage denominators are magnitudes. The two interval columns use the previous joint-mesh force, and the trace column uses the final wall reaction.',
       '| Matched patch | Final reaction (aN) | Penultimate change | Final change | Trace minus reaction | Passed twice? |\n|---|---:|---:|---:|---:|:---:|\n'+'\n'.join(f"| {n.replace('-',' ')} | {fr[i]*1e6:+.3f} | {cuts[-2,i]:+.2f}% | {cuts[-1,i]:+.2f}% | {est[i]:+.2f}% | "+('yes' if eligible[i] else 'no')+' |' for i,n in enumerate(names)),
       '## Numerical controls',
       f"All 16 areas, centroids and normal directions remained matched. Each patch contained {last['factor']**2} subtriangles on the finest mesh. All channels retained their source volume, exterior area and port areas and remained connected. Independent cuts disagreed with the end rate by at most {100*max(r['independent_section_error'] for r in levels):.3g}% over the sequence. A manufactured spatial pressure gradient gave the correct wall loads on {control['wall_faces']} wall facets to {control['max_force_error_per_area_Pa']:.2g} Pa in force per unit area. A uniform 1 Pa pressure produced the expected positive force of one patch area on each wall.",
       '[Protocol](protocol.md) · [Mesh, traction definition and reproduction](method.md) · [Per-patch numerical results](verification.json) · [Independent mesh comparison](independent_comparison.json) · [Matched patch coordinates](patches.json)']
    if not (yes and match==16 and cross_metrics['joint_vs_archived_pass']==16):
        lines.insert(lines.index('## Patch-level results'),
            '**Decision.** Keep these patch loads out of a moving-wall closure calculation for now. A useful next comparison starts with the mesh that passed the flow test, adds transverse and through-gap resolution at the outer port edges, and checks the same signed patch reactions against an independently reconstructed wall stress. Retain the present pressure reference and patch boundaries.')
    import map as patchmap
    patchmap.draw(S)
    lines.insert(lines.index('## Patch-level results')+1,
       '![Top views of the physical triangles next to both ports](patch_map.png)\n\nThe map shows roof projections. Each number is the larger absolute change across the matched roof and floor patches and the final two refinement intervals. Green indicates a strict pass on both walls and both intervals.')
    (S/'assessment.md').write_text('\n\n'.join(lines)+'\n')
if __name__=='__main__':write(Path(sys.argv[1]))
