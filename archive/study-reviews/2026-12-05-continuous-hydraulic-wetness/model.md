# Continuous hydraulic wetness and one compartment pressure

This is a proposed constitutive model for the recorded 1314 maintenance replay. Its mathematical checks establish continuity, conservation and passivity of exchange. They do not calibrate its wetting or pressure law against an embryo.

## Reporting and hydraulic variables

The reported-pocket cutoff is 0.001 model water units. It decides which small pockets are counted in the displayed wet-pocket number. The cavity score divides the largest free bulk compartment by **all** liquid, including water held in films and native slits. Reporting does not turn hydraulic pressure or flow on and off.

Hydraulic wetness instead depends on a geometric volume scale. Let `A_i` be a contact's dimensionless area, `l` the physical length per geometry unit, `h_c = 0.005 micrometres` the existing 5 nm capture length, and `V_unit` the physical water per model unit. Define

$$
v_{0,i}=\frac{A_i l^2h_c}{V_{\mathrm{unit}}},
\qquad
s_i=\frac{v_i}{v_i+v_{0,i}}.
$$

Here `v_i` is free bulk water after subtracting water stored in films and native slits. The scale `v0_i` is the volume of a thin layer over the contact. It regularizes the law and adds no water to the inventory. `s_i` changes smoothly from zero at exact dryness toward one in a filled pocket. A disappearing contact's independent cavity retains the inherited area proxy already used for its wall model.

Compartment retention when contacts disappear still uses its separate fixed 0.001 representation parameter. Changing the reporting cutoff does not change that retention rule.

## Shared pressure

At every hydraulic evaluation use

$$
P_i=(1+0.22\rho_i)\Lambda
\frac{v_i}{(v_i+v_{0,i})^{4/3}}.
$$

`Lambda` is the previous physical Laplace coefficient at the working embryo radius of 40 micrometres and wall tension of 0.5 mN/m. `rho_i` is the recorded identity-activity contrast averaged over the contact's supporting cells. Its 0.22 tension modulation is inherited from the previous native pressure driver.

Pressure tends continuously to zero at exact dryness. For `v_i` much larger than `v0_i`, it approaches the usual inverse-cube-root Laplace scaling with the identity-dependent tension factor. The small-volume turnover is a modeling assumption representing incomplete hydraulic wetting. The layer scale and wetting mobility remain uncalibrated.

Thin-film ports and wall opening use `P_i` in Pa. Ordinary membrane/slit fluxes and native slit forces use exactly `P_i / 50 Pa`, matching their existing unit convention. The previous additive native pressure/compliance/crowding proxy is absent from this shared-pressure hypothesis. This is a constitutive replacement, not an equivalent reparameterization of the earlier pressure law. In this test the cell geometry is prescribed, so no new cell mechanics is inferred from the replacement.

For fixed geometry and fixed `rho`, pressure is the derivative of a regularized reservoir energy

$$
F_i(v)= (1+0.22\rho_i)\Lambda\left[
\frac32(v+v_{0,i})^{2/3}
+3v_{0,i}(v+v_{0,i})^{-1/3}
-\frac92v_{0,i}^{2/3}\right].
$$

This expression makes `F_i(0)=0` and `dF_i/dv=P_i`. Pumping, membrane exchange, moving geometry and wall work remain additional terms; the full forced model is not claimed to dissipate this reservoir energy monotonically.

## Finite hydraulic ports

An actual film of aperture `h_e` has conductance proportional to `h_e^3` at every positive aperture, including heights below 5 nm. Each reservoir connects to its film junction through a finite port with conductance

$$
k_i=s_i\sum_{e\ni i} C_e(h_c).
$$

The sum uses the incident safe strip geometries at the reference aperture. It is a declared contact-resistance assumption. It removes the hard choice between a fixed-pressure wet terminal and an eliminated dry relay.

If `L_f` is the film conductance Laplacian and `p` the junction pressures, solve

$$
(L_f+\operatorname{diag}k)p=\operatorname{diag}k\,P.
$$

The corresponding reservoir-to-reservoir conductances are obtained by eliminating junction pressures. They are symmetric and nonnegative. Pairwise water transfer follows pressure differences; salt follows the donor concentration. The common donor limiter bounds withdrawal by available free water. Exchange conserves both amounts. With fixed geometry, its pressure work is nonpositive, as checked independently on a passive network fixture.

The eight-route policy is evaluated only at the recorded half-unit interval boundaries, using nominal-tension head to rank paths. All actual hydraulic circuits use the shared identity-modulated pressure. Route changes release obsolete film water before free water is reconstructed for flux evaluation. The route policy remains an imposed computational reduction, not an experimentally inferred drainage network.

## Finite-time film opening and water accounting

Replace instantaneous creation of a 5 nm film by regularized contact-line mobility. With the current pressure and mobility frozen over a substep, the update is

$$
a_e=\frac{\Delta t\,T_{\mathrm{unit}}(h_e+h_c)^3}
{3\mu L_e^2},
\qquad
h_e^{\mathrm{new}}=
\max\!\left(0,
\frac{h_e+a_e(\bar p_e-p_{\mathrm{close},e})}
{1+a_e K_e}\right).
$$

`mu` is viscosity, `L_e` the path length, `K_e` the existing wall stiffness, and `p_close,e` the existing closing-load proxy. The maximum aperture also respects the existing outer-envelope bound. The mobility offset `h_c` allows finite-rate invasion from zero aperture. It represents unresolved microscopic wetting; it is not a prefilled water reserve.

The new film volume is width times length times aperture. Every increase is withdrawn from actual reservoir water and salt, with supply shared according to the finite-port pressure contributions. Withdrawal is limited by donor inventory. Closure releases its stored liquid to its owners. At zero elapsed time this update creates exactly zero water and zero film volume.

## Continuous donor replenishment

Let `E_i` be net film water exported during a substep and `L_i` its concurrent ordinary native water loss, both clipped below at zero. External replacement is

$$
S_i=E_i+\frac{L_iE_i}{E_i+L_i},
$$

with the fraction set to zero when both amounts vanish. It replaces actual export and a continuously varying share of ordinary losses. It is bounded by `E_i + L_i` and approaches that stronger replacement as export dominates loss. It tends continuously to zero as export vanishes. Solute enters at the donor's modeled concentration. The external inventory remains unlimited and is separately counted.

This replaces the previous binary rule that supplied all concurrent losses as soon as any export was detected. It is part of the tested constitutive bundle, so its effect cannot be separated from the other changes without additional controls.
