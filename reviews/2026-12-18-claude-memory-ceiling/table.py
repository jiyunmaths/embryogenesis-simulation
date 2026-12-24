import json
R = json.load(open('grid.json'))
laws = ['no memory', 'frozen', 'ceiling .9', 'ceiling .8', 'fade 20', 'fade 10', 'fade 6']
for spread in ('fixed', 'ou'):
    print(f'\nspread {spread}: PrE share  (WT | half Fgf4 | half Gata6 | Gata6 kept ratio | Fgf4 kept ratio)  at t=27 then t=60')
    for lname in laws:
        row = []
        for T in ('27.0', '60.0'):
            w, f, g = (R[f'{spread}|{lname}|{a}|{T}']['pre'] for a in ('wt', 'fgf4_half', 'gata6_half'))
            row.append(f'{100*w:5.1f} | {100*f:5.1f} | {100*g:5.1f} | {g/w if w else float("nan"):.2f} | {f/w if w else float("nan"):.2f}')
        print(f'  {lname:11s} t27: {row[0]}      t60: {row[1]}')
print('\ncliff in the grid: PrE share (%) at t=60 against fgf4 dose (dose x gain = 1.15 x dose; analytic cliff at dose 0.603)')
doses = [.5, .55, .58, .6, .62, .65, .7, .8, 1.]
print('  law          ' + ' '.join(f'{d:6.2f}' for d in doses))
for lname in laws:
    print(f'  {lname:11s}  ' + ' '.join(f'{100*R[f"scan|{lname}|{d}"]["pre"]:6.1f}' for d in doses))
