# Rayleigh Batch Distillation: Mathematical Model, Numerical Method, and Results

Advanced Numerical Methods in Chemical Engineering, Fall 2026.

These notes explain the supplied Python implementation and its verified
baseline results. They include the mathematical derivations and engineering
interpretation needed for the later submission report. Numerical values below
refer to the supplied feeds and ChemSep property snapshot.

## 1. Assumptions, pressure interpretation, and units

The pot is perfectly mixed. Vapor leaves in equilibrium with the instantaneous
pot liquid. There is no reflux, reaction, material loss, or significant vapor
holdup. The withdrawn vapor is assumed completely condensed into the receiver.
Still and receiver pressures are equal and constant for each feed. Volumes are
evaluated at 15 C and the applicable case pressure. The temperature plotted on
the recovery curve is the pot bubble temperature, not the receiver temperature.

| Feed | Absolute pressure / bar | Active species | Stage unknowns |
|---|---:|---:|---:|
| Natural gasoline | 1.01325 | 9 | 27 |
| Naphtha | 1.01325 | 10 | 30 |
| LPG | 15.00 | 4 | 12 |
| Kerosene, Case D | 1.01325 | 10 | 30 |

The atmospheric-pressure instruction in the additional run conditions is
interpreted as applying to Case D; LPG retains the explicit 15 bar pressure
specified in the feed/operating-conditions section.

Use kelvin, bar, mol, and cm3 consistently, with

\[
R_g=83.1446261815324\;\mathrm{bar\,cm^3\,mol^{-1}\,K^{-1}},
\qquad T_r=288.15\;\mathrm K.
\]

The initial measured charge and recovery definition are

\[
V_0=100/0.95=105.2631578947\;\mathrm{cm^3},\qquad
\mathcal R=100V/V_0.
\]

Thus 1 cm3 corresponds to 0.95 percentage points of recovery. The coarse
endpoints are 0, 0.95, 1.90, ..., 95 percent. A 95 percent volume recovery is
not a 95 percent mole recovery.

## 2. Peng-Robinson equation and mixing rules

The original, non-translated PR equation is used throughout:

\[
P=\frac{R_gT}{v-b}-\frac{a}{v^2+2bv-b^2}.
\]

For each component,

\[
a_i(T)=0.45724\frac{R_g^2T_{c,i}^2}{P_{c,i}}\alpha_i(T),\qquad
b_i=0.07780\frac{R_gT_{c,i}}{P_{c,i}},
\]

\[
\alpha_i(T)=\left[1+\kappa_i\left(1-\sqrt{T/T_{c,i}}\right)\right]^2,
\]

\[
\kappa_i=0.37464+1.54226\omega_i-0.26992\omega_i^2.
\]

For a normalized phase composition q,

\[
a_{ij}=\sqrt{a_i a_j}(1-k_{ij}),\quad k_{ij}=0,\qquad
a=\sum_i\sum_jq_iq_ja_{ij},\qquad b=\sum_iq_ib_i.
\]

Define

\[
A=\frac{aP}{R_g^2T^2},\qquad B=\frac{bP}{R_gT},\qquad Z=\frac{Pv}{R_gT}.
\]

The compressibility polynomial is

\[
C(Z,A,B)=Z^3-(1-B)Z^2+(A-2B-3B^2)Z-AB+B^2+B^3=0.
\]

The molar volume is v = Z Rg T / P. Admissible roots must satisfy Z > B and
negative isothermal dP/dv. In a three-real-root region, the smallest admissible
root represents the liquid branch and the largest represents the vapor branch.
Root selection alone does not establish global phase stability.

The component fugacity coefficient is

\[
\begin{aligned}
\ln\phi_i={}&\frac{b_i}{b}(Z-1)-\ln(Z-B)\\
&-\frac{A}{2\sqrt2B}
\left[\frac{2\sum_jq_ja_{ij}}a-\frac{b_i}b\right]
\ln\frac{Z+(1+\sqrt2)B}{Z+(1-\sqrt2)B}.
\end{aligned}
\]

The same constants, mixing rules, and algebra are used in liquid properties,
vapor properties, receiver volumes, and every derivative.

## 3. Bubble-point equations and the inner Newton solve

For a specified pot-liquid composition x and pressure P, the unknowns are T and
the n equilibrium vapor fractions. Equality of component fugacities and vapor
closure give n+1 equations:

\[
x_i\phi_i^L=y_i\phi_i^V,\qquad \sum_i y_i=1.
\]

Positive variables are enforced by T = exp(tau) and eta_i = exp(u_i). During
Newton trials, let S = sum(eta_i) and use the normalized composition
tilde(y)_i = eta_i/S inside the vapor EOS. The residual extension is

\[
r_i^{eq}=\ln x_i+\ln\phi_i^L-u_i-\ln\phi_i^V(\widetilde{\boldsymbol y}),
\qquad r_{n+1}^{eq}=S-1.
\]

At convergence, S = 1 and eta = y, recovering the original equations exactly.
The normalized EOS composition is not substituted for eta in the fugacity
residual during unconverged trials.

The softmax Jacobian is diag(y) - y y^T. It is used with analytic PR
temperature/composition derivatives to assemble the inner Newton Jacobian.
A Wilson correlation supplies an initial guess only; it does not replace the
PR equilibrium calculation. Nearby converged states supply warm starts, with
the Wilson guess retained as a fallback.

For these four subcritical feeds, a nominal solution is rejected if it collapses
to the same phase: a vapor/liquid molar-volume ratio below 1.5 or virtually
identical compositions triggers rejection. These safeguards are intended for
the assigned feeds, not for a general near-critical solver.

## 4. Inventory balances and the volume coordinate

Let F be the initial feed moles, z its composition, d_i the cumulative receiver
inventory, N = sum(d_i), and L the remaining pot moles. The feed molar volume
is evaluated at the measurement conditions:

\[
F=\frac{V_0}{v^L(T_r,P,\boldsymbol z)}.
\]

Component and total balances give

\[
L=F-N,\qquad Lx_i+d_i=Fz_i,\qquad
x_i=\frac{Fz_i-d_i}{F-\sum_jd_j}.
\]

For N > 0, the cumulative receiver composition and extensive volume are

\[
q_i=d_i/N,\qquad V(\boldsymbol d)=N v^L(T_r,P,\boldsymbol q).
\]

At the empty receiver, V(0) = 0 is assigned directly; division by N is avoided.
Nonphysical trial inventories are rejected.

The differential Rayleigh balance is dd_i = y_i* dN. Define the receiver
partial molar volumes at fixed Tr, P, and all other component amounts:

\[
\bar v_i=\left(\frac{\partial V}{\partial d_i}\right)_{T_r,P,d_{j\ne i}}.
\]

Then

\[
dV=\sum_i\bar v_i\,dd_i
=\left(\sum_i\bar v_i y_i^*\right)dN.
\]

Therefore the required receiver-volume ODE is

\[
\boxed{g_i(\boldsymbol d)=\frac{dd_i}{dV}
=\frac{y_i^*}{\sum_m\bar v_m y_m^*}.}
\]

Partial volumes have units cm3/mol and g has units mol/cm3. Partial volumes use
the cumulative receiver composition; the equilibrium vapor uses the current pot
composition. These are generally different mixtures.

## 5. Analytic partial molar volumes

At fixed receiver temperature and pressure, implicit differentiation of C = 0
gives Z_A = -C_A/C_Z and Z_B = -C_B/C_Z, with

\[
C_A=Z-B,\qquad
C_B=Z^2-(2+6B)Z-A+2B+3B^2,
\]

\[
C_Z=3Z^2-2(1-B)Z+A-2B-3B^2.
\]

Writing s_i = sum_j(q_j a_ij), differentiation of the normalized mixing rules
with respect to component moles gives

\[
N\frac{\partial a}{\partial d_i}=2(s_i-a),\qquad
N\frac{\partial b}{\partial d_i}=b_i-b.
\]

Since V = N Rg Tr Z/P,

\[
\boxed{\bar v_i=\frac{R_gT_r}{P}
\left[Z+2A Z_A\left(\frac{s_i}a-1\right)
+B Z_B\left(\frac{b_i}b-1\right)\right].}
\]

Euler homogeneity requires sum_i(q_i partial(v)_i) = v. The implementation
checks this identity and compares the analytic result against central numerical
differences of the extensive volume, using a sequence of perturbation sizes.

## 6. Three-interior-stage Gauss collocation

The mapped Gauss nodes are

\[
\boldsymbol c=\left(\frac12-\frac{\sqrt{15}}{10},\frac12,
\frac12+\frac{\sqrt{15}}{10}\right).
\]

With Lagrange basis polynomials ell_k through these nodes,

\[
\ell_k(t)=\prod_{m\ne k}\frac{t-c_m}{c_k-c_m},\qquad
\mathsf A_{jk}=\int_0^{c_j}\ell_k(t)\,dt.
\]

Explicit integration gives

\[
\mathsf A=\begin{bmatrix}
5/36 & 2/9-\sqrt{15}/15 & 5/36-\sqrt{15}/30\\
5/36+\sqrt{15}/24 & 2/9 & 5/36-\sqrt{15}/24\\
5/36+\sqrt{15}/30 & 2/9+\sqrt{15}/15 & 5/36
\end{bmatrix},
\quad \boldsymbol b=(5/18,4/9,5/18).
\]

For inlet inventory d0, all three receiver stages are solved simultaneously:

\[
r_{i,j}=d_i^{(j)}-d_i^0-\Delta V\sum_{k=1}^3\mathsf A_{jk}g_i(\boldsymbol d^{(k)})=0.
\]

The endpoint is

\[
d_i^{end}=d_i^0+\Delta V\sum_{k=1}^3b_k g_i(\boldsymbol d^{(k)}).
\]

The block Jacobian is

\[
\frac{\partial r_{i,j}}{\partial d_\ell^{(m)}}
=\delta_{jm}\delta_{i\ell}-\Delta V\mathsf A_{jm}
\frac{\partial g_i(\boldsymbol d^{(m)})}{\partial d_\ell^{(m)}}.
\]

Pot compositions, bubble equilibria, and receiver density factors are recomputed
at every trial. No linear interpolation of pot compositions is used. The formal
Gauss order is six for sufficiently smooth problems; achieved accuracy is
measured by refinement and an independent integration rather than assumed.

All stages lie inside a step. For the empty receiver, a physical initial guess is

\[
\boldsymbol d^{(j)}_{guess}=c_j\Delta V\,
\frac{\boldsymbol y^0}{v^L(T_r,P,\boldsymbol y^0)}.
\]

No partial molar volume at zero inventory is needed.

### Inventory scaling and trace components

To avoid catastrophic cancellation when volatile species are almost exhausted,
the stage unknowns are represented as

\[
H_{j,i}=\frac{d_i^{(j)}-d_i^0}{m_i^0},\qquad
d_i^{(j)}=d_i^0+m_i^0H_{j,i},\qquad
m_i^{(j)}=m_i^0(1-H_{j,i}).
\]

Here m_i is the remaining pot inventory. This is an invertible affine
reparameterization of the required 3n receiver-stage unknowns. Pot and receiver
amounts are carried separately and updated with the same withdrawal. Tiny pot
amounts are not reconstructed by subtracting nearly equal cumulative numbers.

An exponential-depletion approximation initializes H. It is only a Newton
guess; the accepted result solves the Gauss residuals. No automatic subdivision
of the prescribed main grids was needed in the recorded runs.

## 7. Analytic stage Jacobians and solver settings

Let w contain the inner equilibrium variables. Implicit sensitivities satisfy

\[
J_{eq}\frac{\partial\boldsymbol w}{\partial\boldsymbol x}
=-\frac{\partial\boldsymbol r_{eq}}{\partial\boldsymbol x}.
\]

The vapor sensitivity follows from the softmax Jacobian. Also,

\[
\frac{\partial x_i}{\partial d_j}=(x_i-\delta_{ij})/L.
\]

If D = partial(v)^T y and H_V is the extensive receiver-volume Hessian,

\[
G=\frac{\partial\boldsymbol g}{\partial\boldsymbol d}
=\frac{Y_d}{D}-\frac{\boldsymbol y}{D^2}
\left(\bar{\boldsymbol v}^{\mathsf T}Y_d+
\boldsymbol y^{\mathsf T}H_V\right).
\]

The receiver Hessian is analytic as well. Further implicit derivatives are

\[
Z_{AA}=-\frac{C_{ZZ}Z_A^2+2Z_A}{C_Z},
\]

\[
Z_{AB}=-\frac{C_{ZZ}Z_AZ_B+Z_B+C_{ZB}Z_A-1}{C_Z},
\]

\[
Z_{BB}=-\frac{C_{ZZ}Z_B^2+2C_{ZB}Z_B+C_{BB}}{C_Z},
\]

where C_ZZ = 6Z - 2(1-B), C_ZB = 2Z - 2 - 6B, and C_BB = -6Z + 2 + 6B.
For M(a,b) = Rg Tr Z(A(a),B(b))/P, alpha_i = 2(s_i-a), beta_i = b_i-b,

\[
\frac{\partial^2V}{\partial d_i\partial d_j}=
\frac1N\left[M_{aa}\alpha_i\alpha_j
+M_{ab}(\alpha_i\beta_j+\beta_i\alpha_j)
+M_{bb}\beta_i\beta_j+2M_a(a_{ij}-s_i-s_j+a)\right].
\]

Hessian symmetry, H_V d = 0, and numerical-difference comparisons are checked.

| Solver setting | Value |
|---|---:|
| Inner Newton maximum iterations | 35 |
| Inner log-fugacity/closure stopping threshold | 3e-12 |
| Maximum trial change in log(T) | 0.12 |
| Maximum trial change in each u_i | 3 |
| Outer Newton maximum iterations | 25 |
| Maximum scaled outer residual at stopping | 2e-11 |
| Independent DOP853 relative tolerance on log inventories | 2e-12 |
| Independent DOP853 absolute tolerance on log inventories | 2e-13 |

Both Newton solvers use residual-decreasing line searches. Outer damping is
limited to keep 0 <= H < 1. Invalid inventories, inadmissible roots, and
nonphysical endpoints are rejected rather than silently clipped. Actual final
fugacity residuals are measured again using normalized y; they can be slightly
above the inner stopping threshold because of finite closure/roundoff errors.

## 8. Derivation of the centered seven-point derivative

Let Dcal = d/dRcal and let the shift E satisfy E T(Rcal) = T(Rcal+h).
Then E = exp(h Dcal), so h Dcal = ln(E). Define

\[
\mathcal A=\frac{E-E^{-1}}2=\sinh(h\mathcal D).
\]

The inverse series is

\[
h\mathcal D=\operatorname{asinh}(\mathcal A)
=\mathcal A-\frac{\mathcal A^3}{6}
+\frac{3\mathcal A^5}{40}-\frac{5\mathcal A^7}{112}+\cdots.
\]

Truncating directly after Acal^5 would introduce shifts through E^(+/-5),
rather than the required seven-point stencil. Introduce instead

\[
\mathcal B=E+E^{-1}-2,\qquad
\mathcal A^2=\mathcal B+\mathcal B^2/4.
\]

Substituting and collecting powers gives

\[
h\mathcal D=\mathcal A\left(1-\frac{\mathcal B}{6}
+\frac{\mathcal B^2}{30}-\frac{\mathcal B^3}{140}+\cdots\right).
\]

Since Bcal is O(h^2), the sixth-order approximation is

\[
\mathcal D_6=\frac{\mathcal A}{h}
\left(1-\frac{\mathcal B}{6}+\frac{\mathcal B^2}{30}\right).
\]

Expanding in powers of E yields

\[
\boxed{\mathcal D_6T(\mathcal R)=\frac{
-T(\mathcal R-3h)+9T(\mathcal R-2h)-45T(\mathcal R-h)
+45T(\mathcal R+h)-9T(\mathcal R+2h)+T(\mathcal R+3h)}{60h}.}
\]

The central coefficient is zero. The stencil still spans the seven positions
-3h, -2h, -h, 0, h, 2h, 3h. Its leading truncation error is

\[
\mathcal D_6T-T'=\frac{h^6}{140}T^{(7)}+O(h^8).
\]

The code checks polynomial moments through degree seven, including the
positive coefficient 1/140.

### Off-grid stencil temperatures

For each center Rcal = 10, 30, 50, 70, or 85 percent and h = 1.0 or 0.5
percentage points, the needed receiver coordinate is

\[
V_k=V_0(\mathcal R+kh)/100.
\]

From the preceding main-grid endpoint, a shortened Gauss step reaches this
exact coordinate. Pot equilibrium is solved again there. Neither pot
composition nor temperature is linearly interpolated. The main 100/200-step
grids remain unchanged. Slope units are degrees C per percentage point.

## 9. Independent integration and validation results

An independent calculation uses t = ln(F/L) and logarithmic pot amounts:

\[
\frac{d\ln m_i}{dt}=-\frac{y_i}{x_i}.
\]

It uses DOP853 and stops at the event V(receiver) = 100 cm3. This changes both
the integration method and the independent coordinate. PR properties remain
shared, so this comparison does not independently validate the EOS itself.

### Final results on the 200-step grid

| Feed | Final pot temperature / C | Final pot amount / mol |
|---|---:|---:|
| Natural gasoline, formal liquid-root model | 107.564237396845 | 0.0355153978175 |
| Naphtha | 154.246335510534 | 0.0272221282435 |
| LPG | 91.902295531529 | 0.0554523297387 |
| Kerosene | 259.529164353832 | 0.0163952193124 |

Every active endpoint mole fraction is in `endpoints.csv` and `results.json`.

### Refinement and equilibrium checks

| Feed | T200 - T100 / C | Max absolute endpoint mole-fraction change | Maximum log-fugacity residual | Maximum fugacity difference / bar |
|---|---:|---:|---:|---:|
| Natural gasoline | -5.09763e-8 | 1.34935e-9 | 2.98939e-12 | 9.82461e-13 |
| Naphtha | 5.26830e-8 | 9.99702e-10 | 3.08843e-12 | 9.12546e-13 |
| LPG | -1.48547e-8 | 1.73218e-10 | 2.99821e-12 | 2.11348e-11 |
| Kerosene | -3.59807e-9 | 4.49173e-10 | 3.13476e-12 | 6.80135e-13 |

The maximum final-temperature difference from the independent DOP853 solution
is approximately 8.44e-10 C for the 200-step runs. The numerical agreement is
strong evidence for integration accuracy under the specified model, not proof
that every possible implementation error is absent.

The maximum component molar-balance discrepancy over the 200-step runs is
approximately 3.33e-16 mol. A separate total mass-balance check at the recorded
main-grid endpoints weights each component residual by its molecular weight:

\[
e_{mass}=\sum_i M_i\left(m_i+d_i-Fz_i\right).
\]

Here molecular weights M_i are in g/mol, so this error is in grams. Computing
it from the saved inventory columns gives the following values. Molar residuals
are not presented as mass-unit errors.

| Feed | Maximum absolute total mass-balance error at 200-step main endpoints / g | Endpoint V(d_end) - 100 / cm3 |
|---|---:|---:|
| Natural gasoline | 3.17462e-14 | 5.68434e-14 |
| Naphtha | 1.04031e-14 | 1.42109e-14 |
| LPG | 2.38654e-14 | 5.68434e-14 |
| Kerosene | 1.57048e-14 | 1.42109e-14 |

At the endpoint, the error V(d_end)-100 cm3 is at the floating-point roundoff
scale. Across all endpoints and off-grid samples, the largest absolute volume
coordinate discrepancy on the 200-step runs is below 9e-14 cm3. This small
volume defect alone does not establish small temperature/composition error;
the grid and reference comparisons provide that additional evidence.

### Example outer Newton history

For natural gasoline, the last 0.5 cm3 step starts at V = 99.5 cm3:

| Iteration | Maximum scaled stage residual | Damping |
|---:|---:|---:|
| 0 | 2.448932345e-2 | 1.0 |
| 1 | 2.219861181e-5 | 1.0 |
| 2 | 1.951772077e-13 | converged |

All step histories are retained in the per-feed Newton JSON files. The inlet
and outlet material balances are partly enforced algebraically, so their tiny
residuals are consistency checks rather than an independent error bound.

## 10. Receiver stability and the natural-gasoline inconsistency

For a reference liquid composition q at the measurement conditions, the
dimensionless tangent-plane distance for a trial composition w is

\[
\mathrm{TPD}(\boldsymbol w)=\sum_iw_i\left[
\ln(w_i\phi_i(T_r,P,\boldsymbol w))
-\ln(q_i\phi_i^L(T_r,P,\boldsymbol q))\right].
\]

A significantly negative TPD gives a direct counterexample to homogeneous
liquid stability. The code performs multi-start searches on both PR branches
for the feed and representative receiver compositions. Unconverged searches
are reported. A finite search without a negative result is numerical evidence,
not a proof of a global minimum.

Receiver bubble temperatures are also checked at all accepted stages and
endpoints, including the limiting first condensate: 401 states on the 100-step
grid and 801 on the 200-step grid, per feed.

| Natural-gasoline receiver state | Bubble temperature / C | Minimum TPD found at 15 C |
|---|---:|---:|
| Limiting first condensate | 12.781519 | -0.072619 |
| First cumulative 1 cm3 | 12.969589 | -0.066468 |

At 15 C these mixtures are not stable homogeneous liquids. Along the formal
liquid-root continuation, the receiver bubble temperature reaches 15 C at
V approximately 11.213207 cm3, or recovery approximately 10.652546 percent.

The original feed, pressure, and volume basis are retained, as instructed.
Consequently the **entire natural-gasoline result is conditional on the
liquid-root receiver model**. The later bubble-temperature crossing does not
retroactively make the preceding liquid-only volume path physically valid.

For the other feeds, the minimum receiver bubble temperatures found were
50.325765 C for naphtha, 54.404353 C for LPG, and 190.087341 C for kerosene.
Representative TPD searches did not find significant negative values for those
liquids. This stability assessment addresses fluid phases within the specified
EOS model; no separate solid-phase model is introduced.

## 11. Slopes and local composition interpretation

The sampled slopes from the 200-step grid with h = 0.5 percentage points are:

| Recovery / percent | Natural gasoline, formal model | Naphtha | LPG | Kerosene |
|---:|---:|---:|---:|---:|
| 10 | 0.436932 | 0.611004 | 0.099728 | 0.281943 |
| 30 | 0.506241 | 0.607438 | 0.137759 | 0.337680 |
| 50 | 0.675812 | 0.554951 | 0.207492 | 0.422658 |
| 70 | 1.036864 | 0.728742 | 0.364249 | 0.590217 |
| 85 | 1.056054 | 1.245040 | 0.690455 | 0.939315 |

All values are C per percentage point. Both h intervals and both integration
grids are included in `slopes.csv`. On these five sampling centers, the largest
slope occurs at 85 percent for every feed. This does not establish the maximum
over the full continuous recovery curve.

The composition dynamics give a more precise explanation than simply saying
that the remaining liquid becomes heavier. With D = sum_i(partial(v)_i y_i),

\[
\frac{dx_i}{dV}=\frac{x_i-y_i}{LD},\qquad
\frac{dT}{d\mathcal R}=\frac{V_0}{100LD}
\boldsymbol\nabla_xT\cdot(\boldsymbol x-\boldsymbol y).
\]

Thus the slope depends jointly on liquid-vapor composition differences, bubble
temperature sensitivity, receiver volume factors, and the shrinking pot amount.
No discontinuous composition jump is required.

### Natural gasoline

At 85 percent, n-heptane and n-octane constitute approximately 36.62 and
26.33 mol percent of the pot, while the two pentanes together are only
0.755 mol percent. Butanes are essentially depleted. Vapor remains enriched in
n-hexane: approximately 30.53 percent in vapor versus 14.81 percent in the pot.
Continued preferential removal of the remaining lighter material shifts the
small pot inventory toward the heavier retained species. The 85-percent slope
is only slightly above the 70-percent value; the sampled data indicate a broad
steep region rather than an abrupt jump. The receiver-model caveat applies.

### Naphtha

At 85 percent, n-nonane and n-decane together account for approximately
56.42 percent of pot liquid but only 30.62 percent of vapor. The pentanes are
nearly exhausted, while vapor is still relatively enriched in octane, toluene,
and heptane. Removing those relatively volatile species from the diminished pot
drives the bubble temperature upward more rapidly than at the middle sampling
points.

### LPG

At 85 percent, propane is approximately 21.36 percent of the pot but
35.69 percent of vapor. Isopentane has risen from 2 percent in the feed to
6.85 percent of the pot. The two butanes make up approximately 71.79 percent
of the pot. Preferential propane withdrawal and retention of the less volatile
components increase the bubble temperature, with increasing composition
sensitivity as the pot inventory falls. All comparisons refer to the 15 bar run.

### Kerosene

At 85 percent, C14-C16 normal alkanes constitute approximately 64.04 percent
of the pot but only 43.35 percent of vapor. Dodecane and tridecane together
make up about 28.80 percent of the pot and 42.54 percent of vapor. Continued
preferential removal of this relatively lighter portion leaves more C14-C16
material and raises the bubble temperature. The wide boiling range and
decreasing pot inventory contribute to the larger late-recovery slope.

## 12. Pressure effects and the naphtha-kerosene comparison

### LPG pressure cannot be ignored

The LPG curve is evaluated at 15 bar, while the other curves are evaluated at
1.01325 bar. Their temperature differences therefore cannot be attributed to
feed composition alone. Raising pressure increases the bubble temperature and
helps keep the C3-C4 mixture liquid at 15 C.

To isolate the pressure effect in this model, the following additional bubble
calculations hold the LPG liquid composition fixed. They are equilibrium
comparisons, not additional atmospheric distillation simulations:

| Fixed LPG liquid composition | Pressure / bar | Bubble temperature / C | Propane/n-butane relative volatility |
|---|---:|---:|---:|
| Initial feed | 1.01325 | -31.442050 | 5.594539 |
| Initial feed | 15.00 | 62.362167 | 2.308821 |
| Pot composition from the 15 bar run at 85 percent | 1.01325 | -17.507760 | 4.880549 |
| Same pot composition | 15.00 | 81.943500 | 2.122781 |

Relative volatility is defined here as alpha(propane,n-butane) =
(y_propane/x_propane)/(y_n-butane/x_n-butane). For these specific compositions,
the model predicts lower relative volatility at 15 bar. This is a calculated
finding for the stated mixture, not an assumed universal trend for every pair.

### Naphtha versus kerosene at a common pressure

| Recovery / percent | Naphtha temperature / C | Kerosene temperature / C | Kerosene minus naphtha / C |
|---:|---:|---:|---:|
| 10 | 86.902759 | 211.943634 | 125.040876 |
| 85 | 137.109646 | 246.486955 | 109.377309 |

Because both runs use 1.01325 bar, this comparison isolates feed-composition
effects within the same property model. Naphtha contains C5-C10 species,
including cyclohexane, toluene, and ethylbenzene. Kerosene contains C9-C16 normal
alkanes plus trans-decalin and 1-methylnaphthalene, which have substantially
higher characteristic boiling temperatures.

At 10 percent, naphtha still supplies appreciable pentanes and hexane to the
vapor, whereas the kerosene vapor draws from a much heavier liquid inventory.
At 85 percent, naphtha is dominated by C8-C10 liquid species and kerosene by
C13-C16 material. Kerosene therefore remains much hotter. The gap narrows from
approximately 125.04 to 109.38 C because naphtha's pot temperature rises more
over this recovery interval, as its lighter portion is removed.

## 13. Data provenance and how to read numerical precision

All 21 critical-property/acentric-factor records are extracted from the same
ChemSep v8.3 snapshot distributed by DWSIM. Trans-decalin uses CAS 493-02-7;
1-methylnaphthalene uses CAS 90-12-0. Neither is replaced with another isomer.
Sources, unit conversions, and the original snapshot SHA-256 are documented in
`DATA_PROVENANCE.md` and the delivered input table.

PR coefficients and mixing rules follow:

- Peng and Robinson (1976), *A New Two-Constant Equation of State*,
  https://doi.org/10.1021/i160057a011
- NIST, original non-translated PR:
  https://trc.nist.gov/TDE/Help/TDE103a/Model_Fitting_Control_Center/Activity_Coefficient_Model_Fitting/BinaryEOS-Peng-Robinson.htm
- IDAES cubic-EOS fugacity documentation:
  https://idaes-pse.readthedocs.io/en/stable/explanations/components/property_package/general/eos/cubic.html

More CSV digits are stored than should be reported as physically meaningful.
Trace-component relative accuracy can be much poorer than the absolute
composition error suggests. Numerical convergence does not remove uncertainty
in properties, EOS modeling error, or the natural-gasoline receiver inconsistency.
Atmospheric curves are labeled **simulated D86-style curves** and LPG a
**pressurized analogue**, not ASTM D86 tests.


## 14. Additional composition sensitivity, preserving the recovery analysis

All earlier sections and outputs are retained. This supplement addresses the
oral request for the trajectory derivative of pot temperature with respect to
each active liquid-pot mole fraction, in addition to the written assignment's
recovery derivative. No feed, pressure, volume basis, or numerical grid is changed.

At fixed case pressure, along the evolving batch-distillation path,

\[
\left.\frac{dT}{dx_i}\right|_{path}
=\frac{dT/d\mathcal R}{dx_i/d\mathcal R}.
\]

The numerator and denominator both use the same previously derived centered
seven-point, sixth-order operator D6 and the same seven uniformly spaced
recovery locations. Thus S_i = (D6 T)/(D6 x_i). The mole fractions themselves
need not be equally spaced. No linear interpolation is used. Sixth-order formal
truncation behavior requires sufficient smoothness and a nonzero denominator.

This is not an unconstrained partial derivative at fixed other mole fractions:
all other components evolve along the path and their fractions sum to one.
A negative value means temperature rises as that component's pot fraction falls
along the trajectory; it does not describe an independent component-addition
experiment. Units are C per unit mole fraction. Divide by 100 to express the
sensitivity per one mol-percent.

The independent local model check uses the analytic inner Newton sensitivity
system and the inventory balance:

\[
J_{eq}w_x=-r_{eq,x},\quad
\frac{d\boldsymbol x}{d\mathcal R}=
\frac{V_0}{100LD}(\boldsymbol x-\boldsymbol y),\quad
D=\bar{\boldsymbol v}^{T}\boldsymbol y,
\]

\[
\frac{dT}{d\mathcal R}=\boldsymbol\nabla_x T\cdot
\frac{d\boldsymbol x}{d\mathcal R}.
\]

The analytic ratio is compared to the finite-difference ratio. The EOS and
state solution are shared, so this is a derivative consistency check rather
than independent validation of the property model.

Near a stationary composition, division by dx_i/dR is ill-conditioned. If either
the numerical or implicit composition rate is below the maximum of 1e-12 and
256 machine-epsilon times the absolute weighted stencil sum, the program records
an unresolved result rather than an arbitrary large finite value. This is a
conservative numerical-resolution flag, not a rigorous error bound. A genuinely
stationary composition can also make the path locally non-invertible.

Every active component is included at recovery centers 10, 30, 50, 70 and 85
percent; both h=1 and h=0.5 percentage points and both 100/200-step grids are
used. This adds 660 composition-sensitivity records and 330 fixed-h grid
comparisons while preserving all 80 previous recovery-slope entries.

Additional output files:

- `composition_sensitivity.csv`: pot and vapor fractions, temperature, both
  derivative factors, numerical and implicit composition sensitivities, units,
  conditioning indicators, and the physical-case qualification.
- `composition_sensitivity_refinement.csv`: component-by-component grid changes
  at fixed differentiation interval.
- `composition_sensitivity.png`: all component sensitivities, with a symmetric
  logarithmic vertical scale and the chosen differentiation interval labeled.
- `temperature_composition.png`: temperature versus the initially most abundant
  component's pot fraction for each feed, colored by volume recovery.

Natural gasoline remains a formal liquid-root continuation; its receiver
instability is retained in every supplemental sensitivity record. The later
receiver bubble-temperature crossing does not validate the earlier path.
