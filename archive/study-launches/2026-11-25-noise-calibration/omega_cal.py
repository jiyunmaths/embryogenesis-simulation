"""Effective Omega from published Nanog numbers (Ochiai 2014; Nanog protein half-life). Desk calculation for docs/noise_strength_calibration.md; no simulation."""
import itertools, numpy as np
tp = 2.1                        # Nanog protein half-life, h
tm = np.log(2)/0.00245/60       # parental Nanog mRNA, delta 0.00245 per min (Ochiai 2014)
gp, gm = np.log(2)/tp, np.log(2)/tm
f = gp/(gp+gm)
print(f"mRNA half-life {tm:.2f} h, protein {tp} h, filter f={f:.3f}, gm/gp={gm/gp:.3f}")
rows=[]
for m, F, x in itertools.product((100,133,250,400),(4.5,7.7,20),(1.5,1.7)):
    var = m/(F*x*f)            # match open-loop stationary CV^2 = 1/(Omega x)
    low = m*(gm/gp)/(F*x)      # match zero-frequency relative power (model k=1)
    rows.append((m,F,x,var,low))
    print(f"m={m:3d} F={F:4.1f} x={x}: Omega_var={var:6.1f}  Omega_lowfreq={low:6.1f}")
v=np.array([r[3] for r in rows]); l=np.array([r[4] for r in rows])
print("var-match range", v.min().round(1), v.max().round(1), "median", np.median(v).round(1))
print("lowfreq range", l.min().round(1), l.max().round(1), "median", np.median(l).round(1))
for om in (25,100,400):
    for x in (1.5,):
        print(f"Omega {om}: open-loop CV at x={x}: {1/np.sqrt(om*x):.3f}")
for cv in (0.1,0.15,0.2,0.3):
    print(cv, [round(cv*np.sqrt(o),2) for o in (18,30,76,100,400)])
