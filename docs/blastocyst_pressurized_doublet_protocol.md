# Pressure loading and release at a moving doublet contact

Start from the dry Young-balanced spherical-cap doublet with cell volume $4\pi/3$, exterior tension 1 and bonded-contact tension 1.2. Use two mirror-related cell surfaces in three dimensions and a circular fluid lens within the contact disk. The outer contact radius $a$, delamination radius $b$, and indentation depth per cell $d$ can all move. The two cell-fluid interfaces are spherical caps. The dry starter patch has radius $b_0=0.20$ and zero initial gap. Mobility and pressure use dimensionless units.

The two indentations have joint volume $V_f=\pi d(3b^2+d^2)/3$. The exterior cap on each cell encloses $4\pi/3+V_f/2$. Subtracting the indentation preserves the cellular volume. Its height $h$ therefore satisfies $\pi h(3a^2+h^2)/6=4\pi/3+V_f/2$. The surface energy is

$$
E_s=2\pi(a^2+h^2)+1.2\pi(a^2-b^2)+2\gamma_f\pi(b^2+d^2),
\qquad \gamma_f=0.6025 .
$$

The wet interface costs $2\gamma_f-1.2=0.005$ more per unit projected area than the bond. This small positive cost defines a weak-adhesion numerical fixture. The load contributes $240 V_f^2/2-p_{\rm drive}(t)V_f$, representing an effective pressure $p_{\rm drive}-240V_f$ from a compliant loader. Use diagonal mobilities $(0.05,6,0.1)$ in $(a,b,d)$ and overdamped descent. Prevent motion through $b=b_0$ or $d=0$ using the corresponding unilateral reaction. Reject any trajectory in which $b\ge a$ or $d\ge b$ so the assumed lens geometry remains valid. Include work from the effective pressure and dissipation in the energy audit. Pressure source accounts for change in lens volume.

At $t=0$ every drive is zero. Ramp linearly to the registered peak over 2 units. Run the following arms through $t=36$.

| Arm | Peak drive | Hold ends | Release |
|---|---:|---:|---|
| Sham | 0 | 10 | No drive |
| Low pulse | 4 | 10 | Linear return to zero over 1 unit |
| Short pulse | 12 | 3 | Linear return to zero over 1 unit |
| Long pulse | 12 | 10 | Linear return to zero over 1 unit |
| Held load | 12 | 36 | Hold through endpoint |

## Transport and outputs

Measure the full aperture profile $H(r)$ and the minimum gap between annular ports at radii 0.15 and 0.45. The path conducts only when the lens covers both ports and its aperture stays positive between them. Use the no-slip radial lubrication conductance $G=\pi/[6\mu\int_{0.15}^{0.45} dr/(r H^3)]$ with $\mu=1$. Report gap, maximum aperture relative to path length and largest surface slope over each conducting window. Keep the loader prescribed and treat exchange as a conservative diagnostic on both archived survivor pairs from the residual-channel test. The mean loading pressure acts on the lens while the difference of the two saved spherical Laplace pressures drives exchange. The exchange does not alter the pressure loader. There is no exterior vent in this preparation. Report signed transfer, share change, cumulative $\int G\,dt$, and exposure required to reach 80% of all six retained volumes. Measure connectivity duration from outlet crossing to closure, and report any time connected after full unloading. Use dense event timing along the computed paths. Also report how much exchange occurred after full unloading.

Integrate DOP853 at maximum steps 0.1 and 0.025, relative tolerances $10^{-9}$ and $10^{-11}$, absolute tolerances $10^{-11}$ and $10^{-13}$. Refine conductance quadrature from 24 to 48 nodes and independently compare the fine rule to adaptive quadrature around the opening and at the peak. Require energy balance below $10^{-7}$ relative to starting surface energy and cellular volumes to $10^{-10}$ analytically. Require <0.5% difference across clocks in peak minimum gap and cumulative exposure when nonzero, and agreement of opening/closing times to 0.01 units. Check exact zero flux with blocked geometry and invariant shape in the sham. Save triangulated closed cell surfaces at entry, peak opening (or peak lens volume if disconnected), and final time. Refine surfaces from 24 polar by 64 azimuthal intervals to 48 by 128. Require <0.5% difference between finest triangulated and analytic cell volumes. Confirm water conservation of the paired exchange diagnostic and record resolved or censored path crossings.
