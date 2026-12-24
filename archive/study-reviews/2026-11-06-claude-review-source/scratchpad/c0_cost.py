import json,glob,os
S='/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies'
rows=[]
for p in glob.glob(S+'/*/status.json')+glob.glob(S+'/*/*/status.json'):
    try:d=json.load(open(p))
    except Exception:continue
    if isinstance(d,dict) and 'seconds' in d and isinstance(d['seconds'],(int,float)):
        rows.append((p.replace(S+'/',''),d['seconds']/3600,os.path.getmtime(p),d.get('state')))
rows.sort(key=lambda r:r[2])
top=[r for r in rows if r[0].count('/')==1]
print(len(rows),'status files;',len(top),'top-level; sum top-level hours %.0f'%sum(r[1] for r in top))
for r in top[-25:]:print('%8.1f h  %s  %s'%(r[1],r[0],r[3]))
