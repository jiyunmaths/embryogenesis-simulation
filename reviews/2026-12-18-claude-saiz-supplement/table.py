import json,re
d=json.load(open('bars-raw.json'))
rows=[]
for i,b in enumerate(d['bars']):
    cond=d['order'][i//5]; reg=d['regimes'][i%5]
    toks=b.split()[2:]          # drop leading border 'N1 .5'
    c={'P':0,'D':0,'E':0,'N':0}
    for t in toks:
        if t[0] in c: c[t[0]]+=int(t[1:])
    tot=sum(c.values())
    rows.append((cond,reg,{k:100*v/tot for k,v in c.items()},tot))
print("Fig 2d stacked bars, % of ICM (pixel read, +-1.5 points; bar height ~81 px)")
print(f"{'condition':8s} {'regime':13s} {'PRE':>5s} {'DP':>5s} {'EPI':>5s} {'DN':>5s}")
for cond,reg,f,t in rows:
    print(f"{cond:8s} {reg:13s} {f['P']:5.1f} {f['D']:5.1f} {f['E']:5.1f} {f['N']:5.1f}")
print()
print("MEKi minus Control, points (same regime)")
ctl={r[1]:r[2] for r in rows if r[0]=='Control'}; mk={r[1]:r[2] for r in rows if r[0]=='MEKi'}
for reg in d['regimes']:
    print(f"{reg:13s} dPRE {mk[reg]['P']-ctl[reg]['P']:6.1f}  dDP {mk[reg]['D']-ctl[reg]['D']:5.1f}  dEPI {mk[reg]['E']-ctl[reg]['E']:6.1f}  dDN {mk[reg]['N']-ctl[reg]['N']:6.1f}")
