"""Publish scoped maintenance claims after the saved-array acceptance exists."""
from pathlib import Path
import json,hashlib
HERE=Path(__file__).resolve().parent
BACKUP=Path('archive/study-document-snapshots/2026-10-14-before-completed-maintenance-review')
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 data=json.loads(Path('docs/fresh_zygote_maintenance_assessment.json').read_text());assert data['scoped_maintenance_timestep_accepted']
 before=json.loads((BACKUP/'manifest.json').read_text())
 assert all(digest(p)==h for p,h in before.items()), 'Document changed since pre-review snapshot'
 p=Path('README.md');s=p.read_text()
 old='Long maintenance and identity behavior in the fresh-history cohort remain open tests.'
 new='The fresh-history cohort retains developed chemical contrast through the qualified long maintenance window, including after polarity-associated networks lose their growing uniform-state modes. Individual-cell identity behavior and endpoint coexistence in this cohort remain open tests.'
 assert s.count(old)==1;s=s.replace(old,new)
 row='| Fresh developmental patterns persist as onset modes disappear | All three histories 1101–1103 retain contrast in all four contexts over t=78–258, completing 240 elapsed post-cleavage units since t=18. Both timesteps agree at thresholds 0.05/0.1/0.2, without sampled losses. Polarity/full-feedback branches lose all growing frozen-uniform modes in 3/3 histories while contrasts persist; feedback-off and tension/adhesion branches retain 1–2 modes. This supports finite-window chemical maintenance, not fixed cell identities or fresh-endpoint bistability. | [Long-maintenance assessment](docs/fresh_zygote_maintenance_assessment.md) |\n'
 needle='\nThese findings explain conditional organization'
 assert s.count(needle)==1;s=s.replace(needle,'\n'+row+needle)
 # Keep the table contiguous.
 s=s.replace('|\n\n'+row,'|\n'+row)
 s=s.replace('**General developmental convergence and long maintenance remain unestablished.**','**General developmental convergence remains unestablished.**')
 old='The 240-total-unit maintenance continuation still requires its own assessment.'
 new='The separately audited t=78–258 continuation also passes all twelve timestep comparisons, with maximum native-field/spectral discrepancies of 0.00084%/0.09969% and two retained contact-support mismatches. Together these windows cover 240 elapsed post-cleavage units, while general spatial/temporal convergence and individual-cell identity remain unestablished. [Maintenance acceptance](docs/fresh_zygote_maintenance_assessment.md).'
 assert s.count(old)==1;s=s.replace(old,new);p.write_text(s)
 p=Path('docs/lab_notebook.md');s=p.read_text()
 entry='| 2026-10-14 | [Completed fresh-history maintenance assessment](fresh_zygote_maintenance_assessment.md), [independent saved-array review](../archive/study-reviews/2026-10-14-fresh-zygote-maintenance/independent_review.json) | All 24 paths and 12 timestep comparisons accepted within three histories. Contrast is retained in all contexts; polarity/full networks lose growing uniform modes in 3/3 histories without erasing developed differences. All 144 checkpoint states and 288,024 dense graphs reconstructed. Next: separately registered frozen-endpoint coexistence, then cellwise behavior. No new job launched; production provisional records, manuscript and ledger unchanged. |\n'
 s=s.replace('| --- | --- | --- |\n','| --- | --- | --- |\n'+entry,1)
 marker='Latest observation: October 13 at 21:00 local'
 start=s.index(marker);end=s.index('\n\n',start)
 s=s[:start]+'Latest completed assessment: **October 14** — all 24 maintenance paths and 12 paired comparisons pass the independent saved-array review. There is no active simulation or automatically launched follow-up. Scoped acceptance is recorded in the [maintenance assessment](fresh_zygote_maintenance_assessment.md); original production provisional flags remain preserved. Next: separately register the frozen-endpoint coexistence assay. Earlier observations below are retained as dated history.'+s[end:]
 p.write_text(s)
 preserved={p:digest(p)==h for p,h in before.items() if p not in ['README.md','docs/lab_notebook.md']}
 assert all(preserved.values())
 (HERE/'document-update-verification.json').write_text(json.dumps({'passed':True,'changed_existing_documents':['README.md','docs/lab_notebook.md'],'preserved_documents':preserved,'new_assessment':'docs/fresh_zygote_maintenance_assessment.md','production_records_unchanged':True},indent=2)+'\n')
 print('Updated README scientific scope and dated lab notebook; manuscript, ledger and plan unchanged')
if __name__=='__main__':main()
