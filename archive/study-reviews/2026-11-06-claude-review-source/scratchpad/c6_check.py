import numpy as np
exec(open('c1_panel.py').read().split("t=time.time()")[0])
for h,d in D.items():
    N,G=sim(d['W'],d['N0'],d['G0'],40.);L=lab(N,G)
    print(h,'frozen run vs saved t=24, same class per cell:',int((L==d['saved']).sum()),'/32')
