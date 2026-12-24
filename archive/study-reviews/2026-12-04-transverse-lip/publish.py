from pathlib import Path
import json,shutil,sys
import numpy as np
from audit import audit
from report import output
def publish(S):
    d=Path(__file__).resolve().parent;repo=d.parents[2];audit(S);output(S)
    data=json.loads((S/'summary.json').read_text());dec=json.loads((S/'decisions.json').read_text())
    n=sum(dec['two_reaction']);m=sum(dec['final_agreement']);b=sum(dec['both'])
    rr=np.abs(np.array(dec['reaction_change_pct'])).max(axis=1)
    diff=max(dec['final_mismatch_pct'])
    for f in ['assessment.md','independent_audit.json','decisions.json','summary.json','four_patches.png','patches.json','control.json','r3_budget.json']:shutil.copyfile(S/f,d/f)
    link=f'../archive/study-reviews/{d.name}/assessment.md'
    book=repo/'docs/lab_notebook.md';s=book.read_text()
    entry=f'**4 December 2026.** Starting at the 303,823-element mesh that passed the 1 Pa flow test, halved the maximum width and depth spans twice under the four outer port-edge triangles. {n}/4 signed wall reactions passed both refinements (largest changes {rr[0]:.2f}% and {rr[1]:.2f}%). Direct stress and wall reaction agreed within 5% on {m}/4 finest patches (largest discrepancy {diff:.2f}%). The earlier joint-mesh force estimates still differ on the same surfaces. Physical closure remains untested. [Patch forces, methods and checks]({link})'
    if link not in s:book.write_text(s.replace('## Entries\n','## Entries\n\n'+entry+'\n',1))
    road=repo/'docs/blastocyst_shape_roadmap.md';s=road.read_text();old='Keep wall-force coupling gated until the two mesh sequences and the reconstructed stresses agree at the rim.'
    if link not in s:
        new=f'The [transverse follow-up from the flow-qualified mesh]({link}) found that {b}/4 outer-edge patches passed both the two-refinement reaction test and the 5% local force-estimator comparison. The older joint-mesh loads still require reconciliation before coupling the wall forces to rim motion.'
        assert old in s;road.write_text(s.replace(old,new,1))
if __name__=='__main__':publish(Path(sys.argv[1]))
