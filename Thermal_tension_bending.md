# Thermal fluctuations and the tensionless catenoid: does a bending-only sheet acquire an effective tension?

**Status:** theory and literature note, 2026-11-05, written for the $\mu_S = 0$ bead
runs (`usMembraneStretching = 0`). The simulation side is being run in a separate
thread; this note says what the literature predicts, how to phrase the hypothesis so
that one measurement decides it, and which artefacts would mimic a positive answer.

Companion notes: [`elastic_box.md`](elastic_box.md) (frame tension, the vertex gas and
the undulation pull as the box measures them), [`elastic_box_with_bead.md`](elastic_box_with_bead.md)
(the catenoidal neck at $\sigma \to 0$), [`flat_tension_matrix.md`](flat_tension_matrix.md)
(the three reservoirs at "zero tension" and what the spectrum reads under each),
[`membrane_fluctuation_derivation.md`](membrane_fluctuation_derivation.md) (static
spectrum, $\Gamma_q = \Lambda K_q$).

---

## 0. Summary

**The hypothesis.** At zero tension the bending-energy minimiser around a bound bead is a
catenoid, a minimal surface with $H = 0$ whose height grows as $\ln r$ without bound
(Deserno 2004). The hypothesis is that at finite temperature the *mean* shape is not a
catenoid: thermal undulations generate an effective areal penalty ("fluctuation tension")
from the bending energy alone, so the mean profile acquires non-zero mean curvature and
decays on a finite length even though $\mu_S = 0$.

**What the literature says.**

1. Fluctuations do enter the mean shape, but only through renormalised coefficients. At
   one loop a symmetric membrane's effective Hamiltonian is still Helfrich: $\kappa$,
   $\bar\kappa$ and the tension are renormalised; no spontaneous-curvature term is
   generated (Peliti & Leibler 1985; Helfrich 1985; Pinnow & Helfrich 2000; Gueguen et
   al. 2017). The mean far-field profile therefore obeys
   $\kappa_R \nabla^4 \langle h\rangle - r\,\nabla^2 \langle h\rangle = 0$, where $r$ is
   the *fluctuation tension*, the $q^2$ coefficient of the measured spectrum. This is
   exact at linear order by the fluctuation-response theorem (section 4). **The
   hypothesis is equivalent to "$r > 0$ in a $\mu_S = 0$ run."**
2. Whether $r > 0$ is an ensemble question, not a bending-energy question. The consensus
   of the last fifteen years (Schmid 2011; Farago 2011; Shiba, Noguchi & Fournier 2016;
   Gueguen et al. 2017; Durand 2022) is that $r$ equals the mechanical frame tension
   $\tau$, the force per length the sheet exerts on its frame. Fluctuations shift $\tau$
   relative to the bare tension $\sigma$ by $-\varepsilon k_BT/(2a_p)$, with
   $\varepsilon = 1$ if only heights fluctuate and $\varepsilon = 3$ if the in-plane
   coordinates do too (Cai et al. 1994; Fournier & Barbetta 2008; Gueguen et al. 2017).
   **The sign is negative.** A bending-only sheet ($\sigma = 0$, $\mu_S = 0$) held in a
   fixed frame has $r = \tau < 0$: it pushes on its frame, and beyond
   $|\tau| > \kappa (2\pi/L)^2$ it buckles (Hamkens, Jeppesen & Ipsen 2018). It does not
   acquire a positive areal penalty.
3. A *positive* entropic tension does arise, and is well documented, when the **true**
   area is constrained: a sheet with an area modulus whose relaxed area equals the frame
   area pays $K\,\Delta A/A_0$ for the area its undulations consume (Helfrich & Servuss
   1984; Evans & Rawicz 1990; Seifert 1995; Fournier, Ajdari & Peliti 2001). For
   SLIMED's defaults that is $\approx 1.5$ pN/nm (derived in section 5), decay length
   $\approx 7$ nm, and it is what `flat_tension_matrix.md` measured in the fixed box
   with $K = 250$. That case cuts the catenoid off, but it is $\mu_S > 0$.
4. For a colloid at $\sigma = 0$ the continuum problem is degenerate: the free catenoid
   costs no bending energy, so the wrapped area is selected by adhesion alone and there
   is no stable partial wrapping (Deserno & Bickel 2003; Deserno 2004). Triangulated
   Monte Carlo at finite temperature reproduces the catenoid for spheres at zero tension
   (Dasgupta, Auth & Gompper 2013); the most recent method comparison finds partially
   wrapped states at zero tension in both of its thermal simulation models and attributes
   them to fluctuations (Sillano et al. 2026); and the first correction to the catenoid
   carries a neck cost (boundary-layer analysis, arXiv:2608.11039). These are $O(k_BT)$ and $O(\kappa\, c^2/L^2)$ corrections that
   pick a state out of a flat landscape; they are not an areal penalty.

**What to expect in the $\mu_S = 0$ runs.** In a fixed box the sheet is at or past the
buckling threshold ($\tau \approx -0.25$ to $-0.45$ pN/nm on a 100 nm tile against a
threshold of $-0.33$, section 5). The thermal mean profile will have non-zero mean
curvature, but from compression and the finite box, not from a positive tension, and a
$K_0$ fit will not describe it. Three artefacts produce an apparent positive cutoff and
must be excluded first: the finite box (section 7.1), an unrelaxed far field, whose
apparent tension decays as $t^{-1/2}$ (section 7.2), and lateral wandering of the bead
(section 7.3).

**The decisive measurement** (section 8): in the same ensemble, measure $r$ from the
spectrum of a bead-free sheet and $\lambda$ from a $K_0$ fit of the bead's far field in
the bead's co-moving frame, both after the far field has relaxed. The hypothesis
predicts $\lambda^{-2} = r/\kappa_R > 0$ with $r$ scaling as $k_BT$; the literature
predicts $r \le 0$ at $\mu_S = 0$ and a far field set by $L$ alone.

---

## 1. The hypothesis, stated so that it can fail

Let $\sigma$ be the bare tension in the Hamiltonian, zero here, and let $\mu_S = 0$ mean
no area-constraint term at all, so the true area is free. The claim is that at finite
$T$ the mean shape $\langle h(\mathbf r)\rangle$ around a bound bead satisfies an
effective shape equation with a positive tension $\sigma_{\rm eff}(T) > 0$ generated by
the bending fluctuations, so that

* the far field decays as $K_0(r/\lambda_{\rm eff})$ with
  $\lambda_{\rm eff} = \sqrt{\kappa/\sigma_{\rm eff}}$ finite,
* the mean curvature of the mean shape is non-zero, $2\langle H\rangle \simeq
  (\sigma_{\rm eff}/\kappa)\,(\langle h\rangle - h_\infty)$,
* and $\sigma_{\rm eff} \to 0$ as $T \to 0$, recovering Deserno's catenoid.

Section 4 shows that if such a $\sigma_{\rm eff}$ exists it *is* the fluctuation tension
$r$ read from the height spectrum, so the hypothesis is the statement $r > 0$ in the
$\mu_S = 0$ ensemble. That is measurable without a bead.

---

## 2. Zero temperature: Deserno's catenoid and what cuts it off

### 2.1 The axisymmetric free membrane

For the membrane outside the contact line, the Helfrich energy with tension is
$E = \int dA\,[\tfrac{\kappa}{2}(2H)^2 + \sigma]$. At $\sigma = 0$ the Euler-Lagrange
equation is solved by any minimal surface, and the only non-planar axisymmetric one is
the catenoid

$$
r(z) = c\cosh\frac{z}{c}, \qquad z(r) = c\,\operatorname{arccosh}\frac{r}{c}
\;\simeq\; c\ln\frac{2r}{c}\quad (r \gg c),
$$

with $H = 0$ everywhere, zero bending energy, and principal curvatures $c_1 = -c_2 =
\pm c/r^2$. Deserno's colloid paper states that the solution of the shape equations at
zero tension is the catenoid, "which diverges logarithmically" at large arc length, and
that "for any nonzero tension the profile height remains bounded and converges toward a
constant" (Deserno 2004, section on the tensionless case; Deserno & Bickel 2003 make the
same point, and the nanoparticle-wrapping literature restates it as the zero-tension
membrane never reaching a flat state at any finite distance from the particle). The
neck parameter $c$ is fixed by the
tangent-matching at the contact line, $c = r_c \sin\psi_c$ with $r_c = R\sin\alpha$ the
contact radius and $\psi_c$ the tangent angle there.

### 2.2 Small gradients with tension

Linearising for $|\nabla h| \ll 1$, $\kappa\nabla^4 h - \sigma\nabla^2 h = 0$, i.e.
$\nabla^2(\nabla^2 - \lambda^{-2})h = 0$ with $\lambda = \sqrt{\kappa/\sigma}$. The
axisymmetric solutions bounded at infinity are $1$, $\ln r$ and $K_0(r/\lambda)$. For a
bead that carries no net vertical force the far field is

$$
h(r) - h_\infty = -\frac{S}{2\pi}\,K_0\!\left(\frac{r}{\lambda}\right)
\;\xrightarrow{\,r \ll \lambda\,}\; \frac{S}{2\pi}\Big[\ln\frac{r}{2\lambda} + \gamma_E\Big]
\;\xrightarrow{\,r \gg \lambda\,}\; -\frac{S}{2\pi}\sqrt{\frac{\pi\lambda}{2r}}\,e^{-r/\lambda},
$$

where $S = 2\pi c$ is the strength of the localised curvature source that the neck
presents to the outer solution ($\nabla^2 h = S\,\delta^2(\mathbf r)$ reproduces
$c\ln r$). The $\ln r$ of the catenoid is the $\lambda \to \infty$ limit of $K_0$; any
$\sigma > 0$ replaces it by an exponential beyond $\lambda$ and gives the profile a mean
curvature $2H = \nabla^2 h = (h - h_\infty)/\lambda^2$. A bead that *does* exert a net
force $F$ adds the $-(F/2\pi\sigma)[\ln(r/\lambda) + K_0(r/\lambda)]$ response, whose
$\sigma \to 0$ limit is the biharmonic $F r^2\ln r/8\pi\kappa$ (Weikl, Kozlov & Helfrich
1998; Powers, Huber & Goldstein 2002 for the tether, where the $K_0$ boundary layer
"cancels the logarithmic divergence" of the inner catenoid). The same structure governs
tethers: the catenoid is the force-free outer solution, and bending stiffness with a
tension boundary layer of width $\sqrt{\kappa/\sigma}$ selects the neck (Powers et al.
2002).

### 2.3 The finite box already gives the catenoid a mean curvature (derived here)

A periodic box does not admit $\ln r$ out to infinity. At $\sigma = 0$ the axisymmetric
biharmonic solutions are $h = c\ln r + b\,r^2 + h_0$ (the $r^2\ln r$ term carries a net
force and is absent for a force-free bead). The image symmetry of the box demands
$h'(L/2) \simeq 0$, so $b = -2c/L^2$ and

$$
2H_{T=0} = \nabla^2 h = 4b = -\frac{8c}{L^2}, \qquad
H_{T=0} = -\frac{4c}{L^2}.
$$

| neck $c$ (nm) | $L = 100$ nm | $L = 200$ nm |
| ---: | ---: | ---: |
| 3 | $-1.2\times10^{-3}$ /nm (radius 830 nm) | $-3.0\times10^{-4}$ /nm |
| 5 | $-2.0\times10^{-3}$ /nm (radius 500 nm) | $-5.0\times10^{-4}$ /nm |
| 8 | $-3.2\times10^{-3}$ /nm (radius 310 nm) | $-8.0\times10^{-4}$ /nm |

So the $T = 0$ minimiser in the box is *not* a catenoid either: it has a uniform mean
curvature of order $c/L^2$, of the opposite sign to the neck's log and scaling as
$L^{-2}$. A thermal mean profile must be compared with the $T = 0$ minimiser in the
same box, not with the infinite catenoid, and the finite-size curvature must be
subtracted or scaled out with $L$ before any of it is attributed to temperature.

### 2.4 At $\sigma = 0$ the wrapping problem is degenerate

With the free membrane costing nothing, the energy of a bead of radius $R$ wrapped to
angle $\alpha$ is $E = 2\pi R^2(1 - \cos\alpha)\,(2\kappa/R^2 - w)$, linear in the
wrapped area: nothing wraps below $w = 2\kappa/R^2$, everything wraps above it, and at
the threshold every $\alpha$ is degenerate (Deserno & Bickel 2003; Deserno 2004: the
envelopment transition is discontinuous, there is no stable partially wrapped state at
zero tension; the Sillano et al. 2026 comparison restates this as "the numerical
solution admits no intermediate state"). Whatever selects the thermal mean state at
$\mu_S = 0$ is therefore a *subleading* effect: the finite-box curvature above, the
$O(k_BT)$ fluctuation entropy of the neck (section 6.2), the neck correction of the
boundary-layer analysis (arXiv:2608.11039), and the mesh's own regularisers. The
hypothesis asks whether one of these is a bona fide tension. The rest of this note
argues it is not, and says what it is instead.

---

## 3. Three tensions, and the literature on which one fluctuations see

The field has settled on three distinct quantities (Cai et al. 1994; Schmid 2011; Shiba
et al. 2016):

| symbol | name | definition | SLIMED |
| --- | --- | --- | --- |
| $\sigma$ | bare / internal tension | coefficient of the true area in $\mathcal H$; conjugate to $A$ | $K(A - A_0)/A_0$ with $K$ = `usMembraneStretching`; zero at $\mu_S = 0$ |
| $\tau$ | frame (mechanical) tension | $\partial F/\partial A_p$; the force per length on the frame; the in-plane virial | `tensionMeasured` of the elastic box (`elastic_box.md` §3) |
| $r$ | fluctuation tension | the $q^2$ coefficient of $k_BT/(A\langle|h_q|^2\rangle) = \kappa_R q^4 + r q^2$ | the spectral $\sigma$ of `flat_tension_matrix.md` §2 |

**History of the $r$ versus $\tau$ question.**

* *David & Leibler 1991* ("Vanishing tension of fluctuating membranes") classified the
  ensembles and showed that the "vanishing tension" usually assumed for membranes is
  the vanishing of a particular thermodynamic quantity, not of the film tension in
  general.
* *Cai, Lubensky, Nelson & Powers 1994* computed the frame tension and the two-point
  function with the correct measure factors (Faddeev-Popov and Liouville) and
  concluded that the $q^2$ coefficient of the correlation function coincides with the
  frame tension to the order they worked.
* *Farago & Pincus 2003/2004* and *Imparato 2006* re-examined the fixed-projected-area
  ensemble. Out of that line of work came the prediction that a stress-free membrane
  retains a residual fluctuation tension of order $k_BT N/A$ ($N$ the number of
  fluctuating degrees of freedom), which Imparato and Stecki reported seeing in
  simulations. Farago & Pincus themselves gave a general argument that the fluctuation
  tension should nevertheless match the frame tension (as Schmid's 2012 reply records),
  and Farago 2011 ("Mechanical surface tension governs membrane thermal fluctuations")
  made that the main claim.
* *Fournier & Barbetta 2008* obtained $\tau$ directly from the membrane stress tensor
  in the Gaussian approximation and gave the relation between $\tau$ and $\sigma$ whose
  leading term is the $-N k_BT/(2A_p)$ undulation pull (the same term
  `elastic_box.md` §3.3 measures as the bending virial).
* *Schmid 2011* ("Are stress-free membranes really tensionless?") reviewed the
  experimental and simulation evidence and concluded that "most ... points towards
  $\sigma_{\rm fluc} = \sigma_f$ at low tensions, and against the existence of a
  residual fluctuation tension in stress-free membranes"; her 1D stiff-membrane
  simulations showed the internal stress differing from the frame tension while the
  fluctuations were driven by the frame tension.
* *Shiba, Noguchi & Fournier 2016* (lattice Monte Carlo, exact nonlinear Helfrich
  Hamiltonian, Monge gauge) found that $r$ "exhibits no significant difference from
  $\tau$ over more than five decades of tension", and that $\sigma - \tau$ agrees with
  the Fournier-Barbetta prediction, the difference being sizeable only at small
  $\tau$.
* *Gueguen, Destainville & Manghi 2017* derived at one loop
  $$\sigma_{\rm eff} = \sigma - \varepsilon\,\frac{k_BT}{2a_p},\qquad \varepsilon = 1 \text{ (heights only)},\ \ \varepsilon = 3 \text{ (in-plane too)},$$
  with $a_p$ the projected cut-off area, found numerically $r = \sigma_{\rm eff}$ for
  both move sets on triangulated vesicles, and showed that $\sigma_{\rm eff} = 0$
  coincides with vanishing Laplace and frame tensions and with the crumpling transition
  of the infinite planar sheet. Negative $\sigma_{\rm eff}$ is the bending-dominated,
  "fuzzy" regime, and planar buckling occurs at $\hat\sigma_{\rm eff} \approx -1$ in
  their units.
* *Hamkens, Jeppesen & Ipsen 2018* (Wang-Landau, framed triangulated membranes) found
  the transition from extended to buckled conformations of semi-flexible membranes "at
  negative frame tensions", and that at zero frame tension the crumpling transition is
  borderline between critical and discontinuous for low rigidity.
* *Durand 2022* ("Frame tension governs the thermal fluctuations of a fluid membrane:
  new evidence") traced the earlier disagreements to a miscounting of configurations
  that depends on the ensemble, and reaffirmed $r = \tau$.

**Bottom line used below.** $r = \tau$, and
$\tau = \sigma - \varepsilon k_BT/(2a_p) + (\text{terms of order } k_BT\sigma/\kappa) +
(\text{mesh terms})$. A membrane whose Hamiltonian has no tension and no area constraint
has $\tau < 0$. SLIMED's own decomposition (`flat_tension_matrix.md` §1: bending virial
$-0.10$, vertex gas $-0.19$, mesh terms $-0.15$ pN/nm, balanced by $+0.43$ from the area
constraint under a $\tau = 0$ box) is exactly this bookkeeping with $\varepsilon = 3$:
$k_BT/(2a) = 0.096$ and $k_BT/a = 0.193$ pN/nm at $a = 21.65$ nm$^2$.

---

## 4. Why the mean shape can only see $\kappa_R$ and $r$ (derived here)

### 4.1 Linear response

Add a weak vertical force density $f(\mathbf r)$ to the fluctuating sheet,
$\mathcal H \to \mathcal H - \int f h\,d^2r$. The static fluctuation-response theorem
gives, exactly to first order in $f$ and in any ensemble,

$$
\langle h_{\mathbf q}\rangle_f = \frac{\langle |h_{\mathbf q}|^2\rangle_0}{k_BT}\, f_{\mathbf q}
= \frac{f_{\mathbf q}}{A\,(\kappa_R q^4 + r q^2)},
$$

where the last equality *defines* $\kappa_R$ and $r$ as whatever the measured spectrum
is. Hence the mean deformation obeys $\kappa_R\nabla^4\langle h\rangle - r\nabla^2
\langle h\rangle = f$. Every fluctuation effect on the mean shape at linear order,
whatever its microscopic origin, bending entropy included, is in $\kappa_R$ and $r$.
There is no room for a separate "fluctuation-generated areal penalty" that the spectrum
does not show.

A bound bead is not a weak force, but at distances large against the neck the sheet is
nearly flat and the bead acts as a localised source (the curvature source $S$ of §2.2
plus a net force $F$ if any). The far field is therefore the Green's function of
$\kappa_R\nabla^4 - r\nabla^2$: $K_0(r/\sqrt{\kappa_R/r})$ for $r > 0$, logarithmic
(cut only by $L$) for $r = 0$, oscillatory and unstable beyond $|r| > \kappa_R(2\pi/L)^2$
for $r < 0$.

### 4.2 Beyond linear order: the one-loop effective Hamiltonian

Integrating out short-wavelength modes around a curved background gives back a Helfrich
Hamiltonian with renormalised coefficients. For a symmetric membrane:

* $\kappa_R = \kappa - \dfrac{3k_BT}{4\pi}\ln\dfrac{L}{a}$ (Peliti & Leibler 1985;
  Förster 1986; Kleinert 1986; the sign and prefactor depend on the integration measure,
  Helfrich 1985 and Pinnow & Helfrich 2000 obtaining stiffening with $\alpha = -1$ in
  $\kappa' = \kappa - \alpha(k_BT/8\pi)\ln M$, but all agree the effect is logarithmic
  and of order $k_BT$). For $\kappa = 20\,k_BT$ and $L/a = 20$ to $40$ this is a 3.6 to
  4.4 % softening: $\kappa_R \approx 80$ pN nm against the input 83.4, which is within
  the scatter of the fitted $\kappa_c$ in `flat_tension_matrix.md`.
* $\bar\kappa_R = \bar\kappa + \tfrac{10}{3}\,\dfrac{k_BT}{4\pi}\ln\dfrac{L}{a}$ in the
  simplest model (quoted with $\bar\alpha = -10/3$ in the one-loop derivative expansion
  of cond-mat/9806184); Pinnow & Helfrich find no renormalisation of $\bar\kappa$ with
  their measure. Either way $\bar\kappa$ does not enter the shape equation of a sheet of
  fixed topology.
* $\sigma_R = \sigma_{\rm eff}$ of §3, i.e. $r$.
* **No spontaneous curvature** is generated: the fluctuation free energy is even under
  $h \to -h$ for a symmetric bilayer, and Pinnow & Helfrich 2000 state explicitly that
  undulations leave $c_0$ unchanged. Nothing in the one-loop Hamiltonian makes $H = 0$
  surfaces non-stationary except through $r$.

Curvature-dependent fluctuation free energies do exist and are what the hypothesis has
in mind: Gosselin, Mohrbach & Müller 2011 ("Entropic forces of curved membranes")
computed the Gaussian fluctuation free energy around a *curved* ground state (two
cylinders on a membrane) and found that at large separation it "reduces to the known
renormalization of a flat membrane's surface tension by thermal fluctuations", while in
the strongly curved regime it adds an $O(k_BT)$ correction that strengthens the
curvature-mediated repulsion. Likewise the critical fluctuations of tense tubules
(Fournier & Galatola 2007) and the fluctuating-tubule force (Fournier 2009) are
$O(k_BT)$ corrections on a background set by $\kappa$ and $\sigma$. The lesson is the
same each time: the long-range part of the fluctuation free energy is a tension
renormalisation, and the curvature-specific part is a localised $O(k_BT)$ term, three
orders below the $4\pi\kappa(1 - \cos\alpha) \sim 10^2\,k_BT$ of the wrap.

---

## 5. The sign of $r$ at "zero tension" depends on what is held fixed

Four ensembles are available in SLIMED. The leading-order theory of §3, with SLIMED's
numbers ($k_BT = 4.17$ pN nm, $\kappa = 83.4$ pN nm, $l_{\rm Face} = 5$ nm, $a =
\tfrac{\sqrt3}{2}l^2 = 21.65$ nm$^2$), gives:

| ensemble | what is zero | predicted $r = \tau$ (pN/nm) | measured (`flat_tension_matrix.md`) | $\lambda = \sqrt{\kappa_R/r}$ |
| --- | --- | ---: | ---: | --- |
| fixed box, $\mu_S = 0$, in-plane on | $\sigma$ and $K$ | $-3k_BT/2a + \text{mesh} \approx -0.29 - 0.15 = -0.44$ | not yet run | none; past the 100 nm buckling threshold $-0.33$ |
| fixed box, $\mu_S = 0$, frozen lattice | $\sigma$ and $K$ | $-k_BT/2a + \text{mesh} \approx -0.10 - 0.16 = -0.26$ | not yet run | none; soft but unbuckled at 100 nm |
| elastic box, target $\tau = 0$, $K = 250$ | $\tau$ | $0$ | $r = +0.15$ to $+0.4$, $\tau = -0.01$ | 15 to 25 nm if the mesh offset is real |
| area reservoir ($S_0$ global/local), $K = 250$ | $\sigma$ | $-\varepsilon k_BT/2a \approx -0.29$ | $r = -0.06$ to $-0.24$ | none; at the buckling threshold |
| fixed box, $K = 250$, $A_0 = A_p$ | nothing: the undulations stretch the sheet | $+1.5$ (self-consistent, below) | $r = +1.9 \pm 0.3$ | 7 nm |

The mesh terms (tether, altitude floor, crease wall) are taken from the box
decomposition at $K = 250$ and should be re-measured at $\mu_S = 0$, where they are the
only in-plane elasticity left; with a bead that takes 14 % of the area out of the plane
the remaining sheet is stretched by that much and the $k_BT/a$ terms shrink accordingly.

**The positive case, for contrast (derived here).** With an area modulus and $A_0 =
A_p$, equipartition gives the excess area the undulations consume,

$$
\alpha \equiv \frac{A - A_p}{A_p} = \frac12\langle(\nabla h)^2\rangle
= \frac{k_BT}{8\pi\kappa}\ln\frac{\kappa q_{\max}^2 + \sigma}{\kappa q_{\min}^2 + \sigma},
$$

the planar form of the Helfrich-Servuss 1984 / Evans-Rawicz 1990 relation (the vesicle
form is $\alpha = (k_BT/8\pi\kappa)\ln(1 + c\sigma A/\kappa)$; Fournier, Ajdari & Peliti
2001 give the crossover between the entropic-tense and stretched-tense regimes;
Seifert 1995 shows the area constraint and a Lagrange-multiplier tension are
equivalent for quasi-spherical vesicles). Solving $\sigma = K\alpha(\sigma)$
self-consistently with $q_{\min} = 2\pi/L$, $q_{\max} = \pi/l_{\rm Face}$:

| $L$ (nm) | $\alpha(\sigma = 0)$ | self-consistent $\sigma$ (pN/nm) | $\alpha(\sigma)$ | $\lambda$ (nm) |
| ---: | ---: | ---: | ---: | ---: |
| 100 | 0.92 % | 1.47 | 0.59 % | 7.5 |
| 200 | 1.19 % | 1.52 | 0.61 % | 7.4 |

This is the mechanism the hypothesis describes, bending fluctuations producing an areal
penalty, and it is real, but it needs $K > 0$: the penalty is $K$ times the area the
undulations hide. Set $K = 0$ and the same undulations produce the *opposite* sign, the
pull $-k_BT/2a$ on the frame, because without an area cost the sheet's free energy is
lowered by having more true area per projected area.

**The elastic box at $\tau = 0$ with $\mu_S = 0$.** The controller
$\dot\lambda = m(\tau_{\rm target} - \tau_{\rm meas})$ will read $\tau_{\rm meas}
\approx -0.3$ pN/nm and expand the box until the mesh regularisers supply $+0.3$; the
mesh then plays the role of the area reservoir, with a stiffness that was never meant to
be physical. A $\mu_S = 0$ box run should log where the box settled and the `tension*`
decomposition before its profile is interpreted.

---

## 6. A physical model of the thermal mean shape at $\mu_S = 0$

### 6.1 Far field

Combining §2 to §5, the mean profile outside the neck in a fixed box at $\mu_S = 0$
obeys

$$
\kappa_R\nabla^4\langle h\rangle - r\,\nabla^2\langle h\rangle = 0, \qquad
r = \tau = -\varepsilon\frac{k_BT}{2a} + \tau_{\rm mesh} < 0,
$$

with periodic boundary conditions. Its axisymmetric solutions are $J_0(r/\ell)$ and
$Y_0(r/\ell)$ with $\ell = \sqrt{\kappa_R/|r|}$ (16.7 nm at $|r| = 0.3$ pN/nm) instead
of $K_0$: the neck's logarithm is not cut off, it is *modulated*, and once
$|r| > \kappa_R(2\pi/L)^2$ the lowest box mode is unstable and the sheet buckles around
the bead. The mean curvature of the mean shape is non-zero, with
$2\langle H\rangle = (r/\kappa_R)(\langle h\rangle - h_\infty)$ of the *opposite* sign to
the hypothesis, plus the finite-box $-8c/L^2$ of §2.3. For the record, the magnitudes a
positive $r$ would give at $\langle h\rangle - h_\infty = 5$ nm are $2H = 6\times10^{-3}$,
$1.8\times10^{-2}$ and $6\times10^{-2}$ /nm for $r = 0.1$, $0.3$ and $1$ pN/nm; the
finite-box term at $L = 100$ nm, $c = 5$ nm is $4\times10^{-3}$ /nm, so a 100 nm box
can hide a tension of $0.07$ pN/nm.

### 6.2 Near the neck: what fluctuations do to a minimal surface

The second variation of the Willmore (bending) energy at a minimal surface is
$\delta^2 E = \kappa\int (\mathcal J u)^2\,dA$ with $\mathcal J = \Delta_s + |A|^2 =
\Delta_s - 2K$ the Jacobi operator of the area functional ($|A|^2 = c_1^2 + c_2^2 =
-2K \ge 0$ on a minimal surface; this is the relation the 2021 Soft Matter paper on
axisymmetric membranes with edges and the Willmore-index literature use). The neck of
the catenoid has $-2K = 2c^2/r^4$, so near the neck the stiffness of a normal mode of
wavenumber $q$ is $\kappa(q^2 - 2c^2/r^4)^2$ rather than $\kappa q^4$: the neck
*softens* the modes whose wavelength matches its curvature and leaves the short ones
untouched. The catenoid is a stable critical point of the bending energy (the operator
is a square), degenerate along the Jacobi fields $\ker\mathcal J$ (the translations and
the dilation $c \to c + \delta c$, which is the degeneracy of §2.4). The Gaussian
fluctuation free energy $\tfrac{k_BT}{2}\sum\ln(\text{eigenvalues})$ is therefore
*lowered* near the neck by an amount of order $k_BT$ per soft mode: fluctuations favour
the neck, and in the degenerate family they bias the mean towards the configuration
with the most soft modes, that is towards a *narrower* neck and fuller wrap, not a cut
off one. This is the catenoid analogue of Gosselin et al.'s curved-regime result and of
the critical fluctuations of tubules (Fournier & Galatola 2007), where the Goldstone
modes of a cylinder of radius $R = \sqrt{\kappa/2\sigma}$ carry $O(k_BT)$ corrections.
In SLIMED the neck is one or two triangles across, so this physics is resolved only
marginally; the practical point is that it is $O(k_BT)$ and localised, and cannot
masquerade as a far-field tension.

### 6.3 Dynamics: the mean in "quasi-equilibrium"

Brownian dynamics samples the canonical ensemble, so the time-averaged shape *is* the
Boltzmann mean once every mode has relaxed. The question is which modes have. With the
local mobility of `membrane_fluctuation_derivation.md` §3,
$\Gamma_q = \Lambda\kappa q^4$ at $r = 0$ and $\Lambda = Da/k_BT = 5.2$ nm$^4$/(pN µs)
at $D = 1$ nm$^2$/µs, the far field has relaxed out to

$$
\lambda(t) = (\Lambda\kappa\,t)^{1/4}, \qquad \Lambda\kappa = 433\ \text{nm}^4/\text{µs},
$$

and a profile averaged over a window of length $t$ that started from a flat sheet looks
like a catenoid cut off at $\lambda(t)$, i.e. like a sheet under an apparent tension
$\kappa/\lambda(t)^2 = \sqrt{\kappa/\Lambda t}$:

| averaging window $t$ (µs) | relaxed length $\lambda(t)$ (nm) | apparent tension $\kappa/\lambda^2$ (pN/nm) |
| ---: | ---: | ---: |
| 10 | 8 | 1.27 |
| 100 | 14 | 0.40 |
| 600 | 23 | 0.16 |
| 3 000 | 34 | 0.07 |
| 10 000 | 46 | 0.04 |

The relaxation time of the lowest mode of a periodic box, $1/(\Lambda\kappa q_{\min}^4)$,
is 9 µs at $L = 50$ nm, 150 µs at 100 nm, 2.4 ms at 200 nm and 38 ms at 400 nm (the
box note quotes 44 µs for its 252-vertex 100 nm sheet, whose $a$ is larger). A
"quasi-equilibrium" mean over a 600 µs run is converged on a 100 nm tile and is *not*
on a 200 nm one, where it will show a spurious cutoff near 25 nm that shrinks as the
run is extended. This is the artefact most likely to be read as the hypothesis being
true, because it is positive, it is of the right magnitude (0.1 to 0.4 pN/nm), and it
is absent at $T = 0$ where the minimiser is converged directly.

---

## 7. Artefacts that mimic a positive effective tension

1. **Finite box** (§2.3): uniform $H = -4c/L^2$ at $T = 0$. Scale: $L^{-2}$,
   $T$-independent. Remove by comparing with the $T = 0$ minimiser in the same box or by
   an $L$ scan.
2. **Unrelaxed far field** (§6.3): apparent $\sigma \simeq \sqrt{\kappa/\Lambda t}$.
   Scale: $t^{-1/2}$, $L$-independent until $\lambda(t)$ reaches $L/2$. Remove by
   block-averaging in time and checking the fitted $\lambda$ has stopped growing, or by
   starting from the $T = 0$ minimiser rather than a flat sheet.
3. **Lateral wandering of the bead.** A lab-frame radial average
   $\langle h(|\mathbf r|)\rangle$ convolves the instantaneous profile with the bead's
   in-plane displacement distribution, rounding the neck and adding positive curvature
   on the scale of the bead's r.m.s. excursion. Remove by averaging in the bead's
   co-moving frame (`meanHeightPinned`-style pinning of the bead, or re-centering each
   frame on the bead before binning).
4. **A net force on the bead** (held bead, or an adhesion potential whose equilibrium is
   off the membrane): adds the $r^2\ln r$ / $-(F/2\pi\sigma)[\ln + K_0]$ response of
   §2.2, which is *not* a catenoid at any tension. Check the logged bead force is zero
   within noise before fitting.
5. **Cutoff dependence.** The genuine fluctuation shift of $\tau$ is $\propto k_BT/a$, a
   UV quantity that doubles when $l_{\rm Face}$ shrinks by $\sqrt2$. A physical
   long-wavelength tension does not depend on the mesh. Anything in the far field that
   moves with $l_{\rm Face}$ at fixed $L$ and $T$ is a discretisation term, including
   the mesh regularisers' contribution to $\tau$.
6. **Renormalised rigidity.** $\kappa_R \approx 0.96\,\kappa$ changes the catenoid not at
   all (it has zero bending energy) and changes a $K_0$ fit's $\lambda$ by 2 %; it is
   negligible here but should be taken from the same spectrum as $r$.

---

## 8. A run matrix that decides it

Everything below is in one ensemble at a time; mixing a fixed box, an elastic box and an
area reservoir changes the sign of $r$ (§5) and cannot be compared.

**Baseline pair.** For each box size, (a) the $T = 0$ minimiser with the bead
(`fluctuation off`, the minimiser), which gives the finite-box reference $H_{T=0}$
and the neck $c$; (b) a bead-free thermal run, which gives $\kappa_R$ and $r$ from
the spectrum and $\tau$ from the virial. Both are cheap.

**The measurement.** Thermal run with the bead, long enough that $\lambda(t)$ of §6.3
exceeds $L/2$ (or started from (a)). Average $h$ in the bead's co-moving frame, bin
radially, and fit the far field ($r \gtrsim 3c$, slopes below 0.2) to

$$
\langle h\rangle(r) = h_\infty + A\,K_0(r/\lambda) \quad (\text{or } A\ln r + B r^2 + h_\infty \text{ if } \lambda \text{ runs away}),
$$

including the first ring of periodic images. Report $\lambda^{-2}$ with its error and
compare with $r/\kappa_R$ from (b). Also report $\nabla^2\langle h\rangle$ against
$\langle h\rangle - h_\infty$ bin by bin: the hypothesis predicts a straight line of
positive slope $r/\kappa_R$ through the origin; the literature predicts a slope of
$-\varepsilon k_BT/(2a\kappa_R)$ plus the constant $-8c/L^2$.

**Scans, one at a time.**

| scan | hypothesis ($r > 0$ from bending entropy) | literature ($r = \tau \le 0$ at $\mu_S = 0$) | artefact signature |
| --- | --- | --- | --- |
| $k_BT$ at fixed $\kappa$ (0.25, 0.5, 1, 2 × 4.17) | $\lambda^{-2} \propto T$, $\to 0$ at $T \to 0$ | $\lambda$ never finite; $|r| \propto T$ with the opposite sign; buckling appears at higher $T$ | finite box: $T$-independent curvature |
| $L$ (50, 100, 200 nm), same $l_{\rm Face}$ | $\lambda$ independent of $L$ | far field set by $L$; $H \propto L^{-2}$; buckling once $|r| > \kappa(2\pi/L)^2$ | unrelaxed field: cutoff independent of $L$ *and* of $T$ |
| $l_{\rm Face}$ (4, 5, 7 nm) at fixed $L$, $T$ | $\lambda$ independent of mesh if physical | $|r| \propto 1/a$ | anything $\propto 1/a$ is cutoff physics |
| run length (0.1, 0.6, 3, 10 ms) | $\lambda$ constant in time | $\lambda$ constant in time | $\lambda \propto t^{1/4}$ |
| ensemble (fixed box / box at $\tau = 0$ / fixed box with $K = 250$, $A_0 = A_p$) | $r > 0$ in all, from bending alone | $r \approx -0.3$ / $\approx 0$ / $\approx +1.5$ pN/nm | the $\mu_S = 0$ elastic box expands until the mesh holds it |

The single cheapest discriminator is the first row: a positive $\lambda^{-2}$ that is
linear in $T$ and survives the $L$ scan would support the hypothesis against the
literature; a $\lambda^{-2}$ that is independent of $T$ is the box, and one that shrinks
with run length is the dynamics.

---

## 9. Verdict on the hypothesis

* **"Thermal fluctuation creates non-zero mean curvature in the mean shape."** Yes,
  but not for the stated reason and not with the stated sign. The $T = 0$ minimiser in
  any finite box already has $H \ne 0$; at $T > 0$ the bending-only sheet carries a
  *negative* frame tension $-\varepsilon k_BT/2a$ and sits at or past its buckling
  threshold, which gives the mean shape curvature of the opposite sign to a tension
  cutoff; and the neck's fluctuation entropy is an $O(k_BT)$ localised term that favours
  the neck rather than suppressing it.
* **"Thermal fluctuation creates an effective areal penalty due to bending energy even
  when tension is set to zero."** No, if "tension set to zero" means $\mu_S = 0$ in a
  fixed frame: every treatment from Cai et al. 1994 to Durand 2022 gives the fluctuation
  tension equal to the frame tension, and the frame tension of a bending-only sheet is
  negative. Yes, if it means a sheet with an area modulus whose relaxed area is the frame
  area: then the undulations hide 0.6 % of the area, the modulus charges $\approx 1.5$
  pN/nm for it, and the catenoid is cut off at $\approx 7$ nm. That is the
  Helfrich-Servuss / Evans-Rawicz entropic tension, and it is $\mu_S > 0$ physics.
* **"The infinite catenoid fails."** It fails at $T = 0$ already, by the box; at
  $T > 0$ and $\mu_S = 0$ it is replaced by a modulated, possibly buckled, logarithm,
  not by a $K_0$. If the local runs show a clean $K_0$ with $\lambda \sim 15$ to 25 nm,
  the first things to rule out are an unrelaxed far field on a tile wider than 100 nm
  and the mesh regularisers acting as an area reservoir.

---

## References

Full texts could not be fetched from this session (arxiv.org and the publisher hosts
are outside its network allow-list); the statements above rest on abstracts, indexed
excerpts and the citing literature, and the quotations are as reproduced there.

* Bahrami, Raatz, Agudo-Canalejo, Michel, Curtis, Hall, Gradzielski, Lipowsky & Weikl, *Wrapping of nanoparticles by membranes*, Adv. Colloid Interface Sci. **208**, 214 (2014). [doi:10.1016/j.cis.2014.02.012](https://doi.org/10.1016/j.cis.2014.02.012)
* Cai, Lubensky, Nelson & Powers, *Measure factors, tension, and correlations of fluid membranes*, J. Phys. II France **4**, 931 (1994). [arXiv:cond-mat/9401020](https://arxiv.org/abs/cond-mat/9401020)
* Dasgupta, Auth & Gompper, *Wrapping of ellipsoidal nano-particles by fluid membranes*, Soft Matter **9**, 5473 (2013). [arXiv:1303.5567](https://arxiv.org/abs/1303.5567)
* David & Leibler, *Vanishing tension of fluctuating membranes*, J. Phys. II France **1**, 959 (1991). [doi:10.1051/jp2:1991120](https://jp2.journaldephysique.org/10.1051/jp2:1991120)
* Deserno & Bickel, *Wrapping of a spherical colloid by a fluid membrane*, Europhys. Lett. **62**, 767 (2003). [arXiv:cond-mat/0212421](https://arxiv.org/abs/cond-mat/0212421)
* Deserno, *Elastic deformation of a fluid membrane upon colloid binding*, Phys. Rev. E **69**, 031903 (2004). [arXiv:cond-mat/0303656](https://arxiv.org/abs/cond-mat/0303656)
* Deserno, *When do fluid membranes engulf sticky colloids?*, J. Phys.: Condens. Matter **16**, S2061 (2004).
* Durand, *Frame tension governs the thermal fluctuations of a fluid membrane: new evidence*, Soft Matter **18**, 3891 (2022). [doi:10.1039/D1SM01765A](https://pubs.rsc.org/en/content/articlelanding/2022/sm/d1sm01765a), [arXiv:2112.06611](https://arxiv.org/abs/2112.06611)
* Evans & Rawicz, *Entropy-driven tension and bending elasticity in condensed-fluid membranes*, Phys. Rev. Lett. **64**, 2094 (1990).
* Farago & Pincus, *Statistical mechanics of bilayer membrane with a fixed projected area*, J. Chem. Phys. **120**, 2934 (2004). [arXiv:cond-mat/0307213](https://arxiv.org/abs/cond-mat/0307213)
* Farago, *Mechanical surface tension governs membrane thermal fluctuations*, Phys. Rev. E **84**, 051914 (2011). [arXiv:1111.0175](https://arxiv.org/abs/1111.0175)
* Förster, *On the scale dependence, due to thermal fluctuations, of the elastic properties of membranes*, Phys. Lett. A **114**, 115 (1986); Kleinert, *Thermal softening of curvature elasticity in membranes*, Phys. Lett. A **114**, 263 (1986).
* Fournier, Ajdari & Peliti, *Effective-area elasticity and tension of micromanipulated membranes*, Phys. Rev. Lett. **86**, 4970 (2001). [arXiv:cond-mat/0103495](https://arxiv.org/abs/cond-mat/0103495)
* Fournier & Galatola, *Critical fluctuations of tense fluid membrane tubules*, Phys. Rev. Lett. **98**, 018103 (2007).
* Fournier & Barbetta, *Direct calculation from the stress tensor of the lateral surface tension of fluctuating fluid membranes*, Phys. Rev. Lett. **100**, 078103 (2008). [HAL hal-00264891](https://hal.archives-ouvertes.fr/hal-00264891)
* Gosselin, Mohrbach & Müller, *Interface-mediated interactions: entropic forces of curved membranes*, Phys. Rev. E **83**, 051921 (2011). [arXiv:1011.1221](https://arxiv.org/abs/1011.1221)
* Gueguen, Destainville & Manghi, *Fluctuation tension and shape transition of vesicles: renormalisation calculations and Monte Carlo simulations*, Soft Matter **13**, 6100 (2017). [arXiv:1706.09476](https://arxiv.org/abs/1706.09476)
* Hamkens, Jeppesen & Ipsen, *The tension of framed membranes from computer simulations*, Eur. Phys. J. E **41**, 42 (2018). [doi:10.1140/epje/i2018-11651-6](https://link.springer.com/10.1140/epje/i2018-11651-6)
* Helfrich & Servuss, *Undulations, steric interaction and cohesion of fluid membranes*, Nuovo Cimento D **3**, 137 (1984).
* Helfrich, *Effect of thermal undulations on the rigidity of fluid membranes and interfaces*, J. Phys. (Paris) **46**, 1263 (1985).
* Imparato, *Surface tension in bilayer membranes with fixed projected area*, J. Chem. Phys. **124**, 154714 (2006). [arXiv:cond-mat/0510287](https://arxiv.org/abs/cond-mat/0510287)
* Lin, Zandi, Mohideen & Pryadko, *Fluctuation-induced forces between inclusions in a fluid membrane under tension*, Phys. Rev. Lett. **107**, 228104 (2011). [arXiv:1009.0724](https://arxiv.org/abs/1009.0724)
* Morse & Milner, *Statistical mechanics of closed fluid membranes*, Phys. Rev. E **52**, 5918 (1995).
* Noguchi, *Anisotropic surface tension of buckled fluid membranes*, Phys. Rev. E **83**, 061919 (2011). [arXiv:1103.1522](https://arxiv.org/abs/1103.1522)
* Peliti & Leibler, *Effects of thermal fluctuations on systems with small surface tension*, Phys. Rev. Lett. **54**, 1690 (1985).
* Pinnow & Helfrich, *Effect of thermal undulations on the bending elasticity and spontaneous curvature of fluid membranes*, Eur. Phys. J. E **3**, 149 (2000). [arXiv:cond-mat/0004488](https://arxiv.org/abs/cond-mat/0004488)
* Powers, Huber & Goldstein, *Fluid-membrane tethers: minimal surfaces and elastic boundary layers*, Phys. Rev. E **65**, 041901 (2002). [arXiv:cond-mat/0201290](https://arxiv.org/abs/cond-mat/0201290)
* Schmid, *Are stress-free membranes really "tensionless"?*, Europhys. Lett. **95**, 28008 (2011); Reply, Europhys. Lett. **97**, 18002 (2012). [arXiv:1204.2075](https://arxiv.org/abs/1204.2075), [arXiv:1204.2370](https://arxiv.org/abs/1204.2370)
* Seifert, *The concept of effective tension for fluctuating vesicles*, Z. Phys. B **97**, 299 (1995). [doi:10.1007/BF01307480](https://link.springer.com/doi/10.1007/BF01307480)
* Shiba, Noguchi & Fournier, *Monte Carlo study of the frame, fluctuation and internal tensions of fluctuating membranes with fixed area*, Soft Matter **12**, 2373 (2016). [arXiv:1507.08722](https://arxiv.org/abs/1507.08722)
* Sillano et al., *Membrane particle wrapping across methods and shapes*, [arXiv:2611.03310](https://arxiv.org/abs/2611.03310) (2026).
* Weikl, Kozlov & Helfrich, *Interaction of conical membrane inclusions: effect of lateral tension*, Phys. Rev. E **57**, 6988 (1998). [arXiv:cond-mat/9804187](https://arxiv.org/abs/cond-mat/9804187)
* *Boundary-layer analysis of the partial engulfment of a small particle by a lipid membrane*, [arXiv:2608.11039](https://arxiv.org/abs/2608.11039) (2026).
* *Derivative expansion of one-loop effective energy of stiff membranes with tension*, [arXiv:cond-mat/9806184](https://arxiv.org/abs/cond-mat/9806184).
* *Axisymmetric membranes with edges under external force: buckling, minimal surfaces, and tethers*, Soft Matter (2021). [arXiv:2106.01507](https://arxiv.org/abs/2106.01507)
