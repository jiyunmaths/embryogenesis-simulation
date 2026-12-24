from pathlib import Path
import json,sys
from make import HERE,PRE,WALL
from study import read,write
def pct(x):return f'{100*x:.2f}%'
def span(v):return f'{min(v)*100:.2f}–{max(v)*100:.2f}%'
def main(S,D):
    scr=read(S/'comparison.json');j=read(S/'join_checks.json');o=read(S/'overlay/comparison.json');r=o['reaction'];t=o['stress']
    baseline=read(PRE/'r2_flow.json')['results'][0]['Q'];bq=read(WALL/'n10_flow.json')['results'][0]['Q']
    summary={'primary':scr,'join_controls':j,'direct_interface':o}
    for case in ['wide','fine_join','wide2']:
        if (S/case/'comparison.json').exists():summary[case]=read(S/case/'comparison.json')
    write(D/'results.json',summary)
    checks={}; mesh_table=[]
    for case,names in [('', ['r0','r1']),('wide',['r0','r1']),('fine_join',['r0','r1']),('wide2',['r0','r1']),('overlay',['ra','rb','rh'])]:
        for n in names:
            w=S/case
            if not (w/f'{n}_verification.json').exists():continue
            u=read(w/f'{n}_verification.json');checks[(case or 'primary')+'/'+n]=u
            mesh_table.append((case or 'primary',n,u))
    write(D/'per_solve_checks.json',checks)
    good=sum(r['passed']);trace=sum(t['passed']);control=o['controls_pass']
    raw='met' if good==4 else 'missed'
    text=f'''# Does matching the local slit mesh reconcile the wall forces?

On the fixed t=16 slit at 1 Pa, **{good}/4 outer-edge wall reactions** {raw if good==4 else "fell within"} the 5% cross-route {"criterion" if good==4 else "tolerance"}. The cleanest comparison matches all {sum(o['local_identical_tetra']):,} tetrahedra under the four triangles and preserves the original surrounding elements through a shared interface subdivision. There are {o['hybrid_elements_distinct_from_R2']:,} tetrahedra on the hybrid grid that differ from the R2 grid. The direct normal-stress integral agrees across routes on **{trace}/4** patches.

## Signed force under the same load

A positive force points from the fluid into the wall along the outward normal. Forces are in attonewtons. R2 means the pressure-refined mesh. The matched joint column uses the same local R2 mesh on the joint-grid background. Both have the common interface subdivision. Each percentage uses the magnitude on the matched joint route as its denominator.

| Patch | Original joint reaction | Original R2 reaction | Matched R2 reaction | Matched joint reaction | Reaction difference | Direct stress, matched R2 / joint | Stress difference |
|---|---:|---:|---:|---:|---:|---:|---:|
'''
    for i,n in enumerate(o['patch_names']):
        name=n.replace('-outer-edge','').replace('-',' ')
        text+=f"| {name} | {scr['reaction']['original_joint'][i]:+.3f} | {scr['reaction']['R2'][i]:+.3f} | {r['R2'][i]:+.3f} | {r['matched_joint'][i]:+.3f} | {pct(r['cross'][i])} | {t['R2'][i]:+.3f} / {t['matched_joint'][i]:+.3f} | {pct(t['cross'][i])} |\n"
    f=o['flow']
    text+=f'''
## What the controls establish

The original gap was {span(scr['reaction']['old_relative'])}. Adding only the common interface subdivision changed the four reactions by {span(r['R2_control'])} on R2 and {span(r['joint_control_change'])} on the original joint grid. The corresponding flow changes were {100*f['change_R2_control']:+.2f}% and {100*f['change_joint_control']:+.2f}%. The untransplanted controls **{"passed" if control else "did not pass"}** the combined 5% force and flow safeguard.

Flow in µm³/s was {f['R2']:.5e} on the subdivided R2 grid and {f['matched_joint']:.5e} on the matched joint background ({100*f['cross']:+.2f}% relative to R2). These are whole-channel flow rates. Across the three interface solves the largest imbalance among the two ports and 48 cuts was {pct(max(checks['overlay/'+n]['cut_relative'] for n in ['ra','rb','rh']))} (unrounded values in the audit). The maximum relative discrepancy between pressure work and dissipation was {max(checks['overlay/'+n]['power_relative'] for n in ['ra','rb','rh']):.2e}.

## Why the first join was insufficient

The first reconstruction already matched all 91,295 original R2 tetrahedra in the wedges. It coarsened the elements that join those wedges to the rest of the slit. The signed forces differed by {span(scr['reaction']['matched_relative'])}, and reconstructing the original joint mesh this way changed its flow by {100*(scr['flow']['control']/bq-1):+.2f}%. This example shows why conserving flow on an individual grid is insufficient to establish its hydraulic resistance.

| Join | Worst control reaction change | Control flow change | Matched reaction differences | Matched flow change versus R2 |
|---|---:|---:|---:|---:|
| Original parent-center join | {pct(max(scr['reaction']['control_relative']))} | {100*(scr['flow']['control']/bq-1):+.2f}% | {span(scr['reaction']['matched_relative'])} | {100*(scr['flow']['matched_joint']/baseline-1):+.2f}% |
'''
    labels={'wide':'Outermost radial strip','wide2':'Full original end-refinement region','fine_join':'Thin shell around retained elements'}
    for k,v in j.items():
        if (S/k/'comparison.json').exists():
            c=read(S/k/'comparison.json');res=span(c['reaction']['matched_relative']);flow=f"{100*v['matched_flow_change']:+.2f}%"
        else:res='Stopped at control';flow='—'
        text+=f"| {labels[k]} | {pct(v['control_force_worst'])} | {v['control_flow_change']*100:+.2f}% | {res} | {flow} |\n"
    if 'wide2' in summary:
        q=read(S/'wide2/r1_overlap.json')
        text+=f"\nThe widest graft shares {q['same_as_R2']:,}/{q['mesh_cells']:,} tetrahedra with R2. It serves as a limiting-case check and provides little independent evidence about the surrounding discretization.\n"
    text+='\n## Numerical checks and scope\n\n'
    for k in ['ra','rb','rh']:
        u=checks['overlay/'+k];text+=f"- {dict(ra='R2 interface control',rb='Joint interface control',rh='Matched joint background')[k]} used {u['tetra']:,} tetrahedra. Its largest section error was {u['cut_relative']:.2e} relative to port flow. The maximum difference between the direct stress integral and weak reaction on that grid was {pct(max(u['disagreement']))}.\n"
    text+='\nThese measurements concern integrated normal loads on four patches of one stationary slit. They do not establish pointwise stress, a moving-wall force law, slit closure, or a blastocyst shape change. The two routes deliberately share their local discretization. The test does not separate the individual contributions of axial, width and thickness spacing.\n\n[Protocol and decision rules](protocol.md) · [Geometry and reproduction](method.md) · [Numerical comparisons](results.json) · [Per-solve audit](per_solve_checks.json)\n'
    (D/'assessment.md').write_text(text)
if __name__=='__main__':main(Path(sys.argv[1]),HERE)
