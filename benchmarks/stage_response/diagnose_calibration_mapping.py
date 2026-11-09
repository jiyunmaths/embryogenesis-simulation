"""Post-fit diagnostic of the initial observation bridge; no fitting or late data."""
import sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import calibrate as c

cfg=c.bench.read(c.CONFIG);root=Path(cfg['root']);result=c.bench.read(root/'result.json')
cells,records,experiments=c.load_inputs(cfg);full=result['full_fit'];groups=c.build_groups(cells,records,experiments,full['bridge'])
alpha=cfg['parameters']['alpha'];values=[];rows=[]
for group in groups:
    y=c.initial(group,full['best']['log_parameters'],1.);n=len(group['N']);N=y[:n]/alpha;values.extend(N)
    rows.append(dict(embryo=group['embryo'],N_over_alpha_min=float(N.min()),N_over_alpha_max=float(N.max()),
                     cells=int(n),cells_above_alpha=int(np.sum(N>1)),mean_ligand_over_alpha=float(y[-1]/alpha)))
ceiling=float(1/(1+np.exp(-np.log(alpha/full['bridge']['N_cut'])/cfg['observation_log_width'])))
report=dict(posthoc=True,result_sha256=c.bench.digest(root/'result.json'),
    input_N_over_alpha_quantiles=dict(zip(['min','median','p95','max'],np.quantile(values,[0,.5,.95,1]).tolist())),
    cells_above_alpha=sum(r['cells_above_alpha'] for r in rows),total_starting_cells=sum(r['cells'] for r in rows),
    embryo_equal_mean_fraction_above_alpha=float(np.mean([r['cells_above_alpha']/r['cells'] for r in rows])),
    rows=rows,soft_EPI_ceiling_for_N_le_alpha=ceiling,
    full_N_log_intensity_slope=full['bridge']['N_slope'],
    fold_N_log_intensity_slopes={e:c.bench.read(root/('fold_'+e+'.json'))['bridge']['N_slope'] for e in experiments},
    interpretation='For the fixed kinetics, dN/dt <= alpha-N. Starting N<=alpha cannot develop N>alpha. The fitted bridge creates many states outside that reachable set; no proof against the intracellular mechanism follows. The soft readout also has an imposed ceiling for bounded N.',
    heldout_outcomes_opened=False)
c.bench.write_new(root/'mapping_diagnostic.json',report)
print({k:v for k,v in report.items() if k!='rows'})
