"""Population-level removal readouts and standalone figures; no new solves."""
import argparse,csv,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def report(root):
    root=Path(root);read=lambda p:json.loads(Path(p).read_text());r=read(root/'result.json');a=read(root/'independent_audit.json');cfg=read(root/'registration.json')['configuration'];rows=[v for v in r['outcomes'] if v['seed'] is not None and v['variant']=='BDF'];policies=['retained','withdrawn'];colors=['#cf7138','#3478a2'];fig,axes=plt.subplots(1,3,figsize=(12,4),layout='constrained')
    chosen=[v for v in rows if v['arm']=='remove_N']
    for seed in cfg['seeds']:
        pair=[next(v for v in chosen if v['seed']==seed and v['policy']==p) for p in policies]
        for ax,field in zip(axes,['new_N_count','replacement_ratio','final_fraction_error']):
            values=[v[field] for v in pair]
            if all(x is not None for x in values):ax.plot([0,1],values,alpha=.4,color='#707070',marker='o',lw=.8)
    for ax,title in zip(axes,['New stable N-dominant cells','New / removed N-dominant','Final fraction error']):ax.set(title=title,xticks=[0,1],xticklabels=['Cue retained','Cue withdrawn'],xlim=(-.15,1.15));ax.grid(alpha=.2)
    fig.suptitle('Selective N-dominant removal from the same preparation; twelve paired families')
    for ext in ['png','pdf']:fig.savefig(root/f'persistent-removal.{ext}',dpi=170)
    plt.close(fig)
    scalar=['key','seed','variant','policy','arm','original_N_count','initial_N_count','stable_N_count','new_N_count','lost_N_count','excess_new_N_count','replacement_ratio','nearest_count_restored','original_N_fraction','initial_N_fraction','final_stable_N_fraction','initial_fraction_error','final_fraction_error','removed_ligand_amount']
    with (root/'preparations.csv').open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=scalar);w.writeheader()
        for row in r['outcomes']:w.writerow({k:row[k] for k in scalar})
    with (root/'cells.csv').open('x',newline='') as f:
        w=csv.writer(f);w.writerow(['key','seed','variant','policy','arm','original_cell_id','G','N','R','E','ligand','active_gain','original_gain','final_band','stable_N','new_N'])
        for row in r['outcomes']:
            for i,cell_id in enumerate(row['original_ids']):w.writerow([row['key'],row['seed'],row['variant'],row['policy'],row['arm'],cell_id,*row['final_GNRE'][i],row['final_ligand'],row['active_weights'][i],row['full_weights'][cell_id],row['final_band_codes'][i],cell_id in row['stable_N_ids'],cell_id in row['new_N_ids']])
    status='Numerically qualified' if r['numerical_checks_passed'] and a['passed'] else 'NOT numerically qualified; inspect all failures'
    text=['# Persistent heterogeneity and selective removal','',status+'.','',f"170 new integrations, two reused zero endpoints;26 preparations and146 follow-ups. {len(r['checks'])} numerical gates; {a['check_count']} independent checks. Elapsed {r['elapsed_seconds']:.2f} seconds.",'','Both cue policies start from the same maintained-cue time100 preparation. Each has matched N-dominant removal, equal-number coactive removal and untouched continuations. No surviving gains are recentered. Counts use stable activity bands throughout280–300.','', '| Cue after100 | Removal | Families | Eligible | Any new N | Positive excess over untouched | Nearest-count restored | Mean new N | Mean excess N | Mean replacement ratio |','|---|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    for v in r['group_summary']:
        if v['variant']!='BDF':continue
        ratio='NA' if v['mean_replacement_ratio'] is None else f"{v['mean_replacement_ratio']:.4f}"
        text.append(f"| {v['policy']} | {v['arm']} | {v['preparations']} | {v['eligible_preparations']} | {v['any_new_N']} | {v['positive_excess_conversion']} | {v['nearest_count_restored']} | {v['mean_new_N']:.4f} | {v['mean_excess_new_N']:.4f} | {ratio} |")
    text+=['','Restoration is a descriptive nearest-integer comparison with the original fraction, not a biological regulation claim. Untouched restoration is a control and does not establish recovery. Replacement ratio is only defined for eligible N-dominant removal preparations. Cell/solver counts are nested within twelve random families. No developmental history, experimental fate map, mechanics or division is added.','', '![Replacement and fraction response](persistent-removal.png)','']
    (root/'assessment.md').write_text('\n'.join(text));print(json.dumps(dict(status=status,followup_rows=len(r['outcomes']),cell_rows=sum(len(o['original_ids']) for o in r['outcomes']))))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);report(p.parse_args().root)
