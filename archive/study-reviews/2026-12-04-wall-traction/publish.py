"""Write compact evidence and update the dated notebook/roadmap after the final mesh."""
from pathlib import Path
import numpy as np
import json,sys,shutil
from score import score
from report import write
def finish(S):
    d=Path(__file__).resolve().parent;v=score(S);assert v['status']=='completed declared sequence'
    write(S)
    r=v['levels'][-1];prev=v['levels'][-2];xr=json.loads((S/'independent_comparison.json').read_text())
    assert [a['factor'] for a in v['levels']]==[1,2,4,6,8,10]
    rec=json.loads((S/'recovery.json').read_text());disk=json.loads((S/'storage_control.json').read_text())
    note=f"The in-memory factor-8 process ended before it saved its result. Its termination signal was recorded, but its cause was not established. The matched disk-backed solve reproduced every factor-4 force within {disk['max_force_relative']:.2g} relative difference. Factors 8 and 10 were then completed one at a time with identical equations and meshes. The largest run used {rec['n10']['peak_GiB']:.2f} GiB resident memory and {rec['n10']['factors_GiB']:.2f} GiB of temporary disk storage."
    a=S/'assessment.md';s=a.read_text();a.write_text(s.replace('[Protocol](protocol.md)',note+'\n\n[Protocol](protocol.md)'))
    for key in ['assessment.md','verification.json','independent_comparison.json','patches.json','patch_forces.png','patch_map.png','recovery.json','storage_control.json']:
        shutil.copyfile(S/key,d/key)
    shutil.copyfile(S/'control/control.json',d/'manufactured_control.json')
    repo=d.parents[2];link=f'../archive/study-reviews/{d.name}/assessment.md'
    book=repo/'docs/lab_notebook.md';s=book.read_text()
    names=[n for n in v['names'] if n not in r['two_names']]
    why=' The outstanding patches lie on the roof and floor of the outer port edges at both ends.' if (len(names)==4 and all(n.endswith('outer-edge') for n in names)) else ''
    entry=(f"**4 December 2026.** On the saved t=16 slit under 1 Pa, {r['passing_two']}/16 matched wall patches changed their signed normal reaction by less than 5% on both final axial, transverse and through-gap refinements.{why} The worst changes over the two steps were {100*max(abs(np.array(prev['force_change']))):.2f}% and {100*max(abs(np.array(r['force_change']))):.2f}%. On the final mesh the direct stress and weak reaction agreed within 5% on {r['stress_reaction_agree_count']}/16 patches. "
           f"[Patch maps, force table and controls]({link})")
    if link not in s: book.write_text(s.replace('## Entries\n','## Entries\n\n'+entry+'\n',1))
    road=repo/'docs/blastocyst_shape_roadmap.md';s=road.read_text()
    before='Before coupling flow to freely moving walls, check the integrated normal traction on the same physical wall patches across axial and transverse refinements.'
    after=f"The [matched wall-traction experiment]({link}) found that {r['passing_two']}/16 patches met the 5% normal-force criterion on both final joint refinements.{why} Two independent force estimates agreed on {r['stress_reaction_agree_count']}/16 patches. Keep wall-force coupling gated until the two mesh sequences and the reconstructed stresses agree at the rim."
    if link not in s:
        assert before in s;road.write_text(s.replace(before,after,1))
if __name__=='__main__':finish(Path(sys.argv[1]))
