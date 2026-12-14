# The membrane–protein bond on the limit surface: implementation and physics

**Status:** implemented and the default since 2026-12-01 (`scaffoldingBindingSite = surface`);
13 tests in `tests/test_surface_binding.cpp`; benchmarked on the 109-mer at lFace 20 and 10 nm
(`docs/protein_assembly.md`, sections 10.5 and 10.6).
**Scope of this document:** what the surface bond is, how the bonded point is found, when it is
re-found, what an edge flip does to it, and which statements are exact, which are numerical to a
tolerance, and which are approximations. No code is needed to read it; section 11 lists where each
piece lives.
**Everything here was read from the code as it stands on 2026-12-01.** Where a statement is my own
analysis rather than something a test or a run measured, it says so.

---

## 0. Short answers

**How is the closest barycentric coordinate determined?**
By a numerical minimisation of the distance between the monomer and the Loop limit surface, in
three stages: (1) a seed, the flat control triangle nearest the monomer among the faces around its
nearest control point; (2) a damped Gauss–Newton (Levenberg–Marquardt) projection onto that face's
curved patch, confined to the face's parameter triangle; (3) a walk across an edge or a corner
whenever the projection ends on the triangle's boundary and the patch beyond is closer. The result
is a face index and barycentric coordinates $(b_0, b_1, b_2)$, good to about $10^{-7}$ nm in
position (section 3.3). It is a local minimum of the
distance reached by descent from the seed, not a proven global one. Section 3.

**What is the update interval?**
`proteinAssemblyRebindInterval`, default 1: every dynamics iteration, once, after the proteins
have moved and before the bond forces for the next membrane step are computed. Within one
iteration (the membrane's Brownian step, its wall substeps, the flip sweep and the protein step)
the binding is held as a fixed parameter point of the membrane. The search is stateless: it starts
from scratch each time and does not use the previous foot point. Other drivers differ, and two of
the details are not what the parameter's name suggests; section 5 has the table.

**How is edge flipping dealt with? Approximation, or solving for the new coordinate analytically?**
Neither a closed-form remap nor a crude approximation: a second numerical projection. An analytic
map does not exist in general, because a flip changes the limit surface itself (the valences of
four vertices change), so the old bonded point is usually not on the new surface at all. The carry
is defined as "the point of the two new patches closest in space to where the bonded point was",
and that definition is solved by the same Levenberg–Marquardt projection to the same accuracy.
With the default re-binding (every step) the point is then walked on to the point closest to the
monomer, so the carried position is only a starting guess. The bond energy before and after is
part of the flip's Metropolis energy difference. The assumptions are listed in section 6.5.

---

## 1. The bond

Each scaffolding point (a protein monomer's membrane-binding site) at position $\mathbf p_i$ is
tied to one point $\mathbf x_i$ of the membrane by a harmonic spring of stiffness $k$
(`scaffoldingSpringConstant`, 4.5 pN/nm) and rest length $\ell$ (`lbond`, 9 nm):

$$E_i = \frac{k}{2}\left(\lvert \mathbf x_i - \mathbf p_i\rvert - \ell\right)^2 .$$

The only question is what $\mathbf x_i$ is.

- **Vertex bond** (`scaffoldingBindingSite = vertex`, the default before 2026-12-01): the nearest
  *control point* of the mesh. A control point is not a point of the membrane; the membrane is the
  limit surface the control net defines, and on a dome the control points lie outside it. On a
  mesh coarser than the lattice several monomers also share one control point (109 monomers on 14
  vertices at lFace 20), and springs of length $\ell$ that meet in one point pull their other ends
  onto a sphere of radius $\ell$ about it, a shape that belongs to the mesh and to nothing
  physical.
- **Surface bond** (`scaffoldingBindingSite = surface`): the closest point of the **Loop limit
  surface**, the same surface the bending and area energies are integrated over. Every monomer
  has its own bonded point whatever the mesh size.

Physically the surface bond says: the protein is held at a fixed distance from the membrane
mid-surface, and the membrane is free to slide under it. At the foot of the perpendicular the
separation $\mathbf x - \mathbf p$ is along the surface normal, so the spring transmits a normal
force and no shear. That is the behaviour of a protein bound to a fluid bilayer, not of one
anchored to a material patch of it.

---

## 2. The surface a bond ends on

### 2.1 A point of the membrane as a weighted sum of control points

The bonded point is stored as a face $f$ and barycentric coordinates $\mathbf b = (b_0, b_1, b_2)$,
$b_0 + b_1 + b_2 = 1$, on that face's three corners. Its position is

$$\mathbf x(f, \mathbf b) = \sum_{k} w_k(\mathbf b)\,\mathbf X_k ,$$

where $\mathbf X_k$ are the control points the face's patch depends on (the union of the one-rings
of its three corners) and $w_k$ are the subdivision shape functions evaluated at $\mathbf b$.
Three properties carry the whole construction:

1. **The weights depend on the connectivity and on $\mathbf b$, not on any coordinate.** They are
   computed when a point is bound and after a flip, and reused by every force evaluation in
   between.
2. **They sum to one.** The bonded point is an affine combination of control points, so it moves
   rigidly with the mesh, and a force on it distributes over the control points with nothing lost
   (section 4).
3. **$\mathbf x$ is linear in the control points.** A force $\mathbf F$ acting at $\mathbf x$ is
   exactly the nodal force $w_k\mathbf F$ on control point $k$.

### 2.2 Three kinds of face

The energy kernels only ever need the surface at fixed quadrature points, which are tabulated.
A bonded point can be anywhere in the triangle, so the surface is evaluated at arbitrary
$\mathbf b$:

| Face | Control points | How $w_k(\mathbf b)$ is obtained |
|---|---|---|
| Regular: all three corners of valence 6 | 12 | The quartic box spline, in closed form. |
| One extraordinary corner of valence $N$ (4 to 8) | $N + 6$ (10 to 14) | Stam's exact evaluation. The triangle is covered by nested rings of regular sub-patches that shrink onto the extraordinary corner. With $s = 1 - b_{\text{EV}}$, the point lies at level $d = \lfloor -\log_2 s\rfloor$, in one of that level's three regular children; its weights are that child's box spline composed with the subdivision matrices applied $d$ times. |
| Several extraordinary corners (every face an edge flip makes) | up to 18 | One subdivision of the face's own control net splits it into three corner children and a regular centre; the point lies in one of them, which is one of the two cases above over a control net that is a linear image of the parent's. |

This is the exact Loop limit surface, not an interpolation of it: for valence 6 the recursion
reproduces the box spline to $10^{-12}$ (tested), and on a mesh scrambled by flips the surface
evaluated from either side of every edge agrees to $10^{-9}$ along the whole edge (tested).

### 2.3 Limits of the evaluation

- **Valence 4 to 8 only.** The fluid runs restrict flips so that valences stay in 5 to 7.
- **Faces that can carry a bonded point:** not a ghost face, not a boundary face, with a one-ring
  that could be built and no more than 18 control points. The search only looks at such faces, so
  a monomer that hangs beyond them is bound to the nearest point of their border, not left
  unbound (section 4.2 says what that does to the force). A monomer is unbound only if no face of
  the mesh qualifies, or after a flip that leaves neither new face able to carry a point.
- **The extraordinary corner is a singular point of the parametrisation.** The surface is smooth
  there, but its derivative with respect to $\mathbf b$ vanishes for $N < 6$ and is unbounded for
  $N > 6$. Twenty levels of the recursion are tabulated; a point closer than $2^{-20}$ of the face
  to the corner (about $2\times10^{-5}$ nm on a 20 nm face) is evaluated *as* the corner, on
  Loop's limit mask: one half on the vertex and $1/(2N)$ on each of its $N$ neighbours. Its
  position is exact; the tangents returned there are those of the deepest tabulated level, which
  is why the projection never starts exactly on a corner (section 3.2).

---

## 3. Finding the closest point

### 3.1 The problem

For a monomer at $\mathbf p$, minimise over the whole surface

$$\Phi(f, \mathbf b) = \tfrac12\,\lvert \mathbf p - \mathbf x(f, \mathbf b)\rvert^2 .$$

At an interior minimum the residual $\mathbf r = \mathbf p - \mathbf x$ is orthogonal to both
surface tangents, $\mathbf r\cdot\mathbf t_1 = \mathbf r\cdot\mathbf t_2 = 0$: the bonded point is
the foot of the perpendicular from the monomer. The tangents are
$\mathbf t_1 = \partial\mathbf x/\partial b_1 - \partial\mathbf x/\partial b_0$ (a parameter step
from corner 0 towards corner 1) and $\mathbf t_2$ likewise towards corner 2; both come from the
same weight tables as the position.

**When the foot point is unique.** The exact second derivative of $\Phi$ along a principal
direction, per unit arc length, is $1 - d\,\kappa$, with $d$ the monomer's distance and $\kappa$
the normal curvature counted positive when the monomer is on the concave side. The foot point is a
strict minimum only while $d < 1/\kappa_{\max}$; at the centre of curvature it is degenerate. In
the benchmark the lattice sits inside the bud, 9 nm from a membrane of radius about 59 nm, so
$d\kappa \approx 0.15$ and the minimum is well conditioned. A membrane creased to a radius of
curvature below the bond length on the monomer's side would not have a unique foot point; nothing
in the code detects that (the search returns whichever local minimum it reaches).

### 3.2 Stage 1: the seed

1. The nearest control point to $\mathbf p$, by a scan over all control points (only those with
   at least one face that can carry a bonded point).
2. Among the faces around that control point, the one whose **flat triangle** (the triangle of its
   three control points) is closest to $\mathbf p$, with the closest point on it found exactly
   (the standard Voronoi-region test for a point against a triangle).
3. That point's barycentric coordinates, pulled 2 % towards the centroid so that the projection
   does not start on a corner.

The seed uses control-point positions, which are not on the membrane. It only decides where the
real projection starts.

### 3.3 Stage 2: projection onto one face's patch

On one face, with $b_0 = 1 - b_1 - b_2$, the unknowns are $(b_1, b_2)$. Each iteration solves

$$\begin{pmatrix} (1+\lambda)\,\mathbf t_1\!\cdot\!\mathbf t_1 & \mathbf t_1\!\cdot\!\mathbf t_2\\ \mathbf t_1\!\cdot\!\mathbf t_2 & (1+\lambda)\,\mathbf t_2\!\cdot\!\mathbf t_2\end{pmatrix}\begin{pmatrix}\delta b_1\\ \delta b_2\end{pmatrix} = \begin{pmatrix}\mathbf r\!\cdot\!\mathbf t_1\\ \mathbf r\!\cdot\!\mathbf t_2\end{pmatrix}$$

and accepts the step only if the distance decreases.

- **Why damped.** Plain Gauss–Newton ($\lambda = 0$) uses the first fundamental form as the
  Hessian and drops the curvature term $-\mathbf r\cdot\partial^2\mathbf x$, which is the
  $d\kappa$ of section 3.1. That is harmless while the gap is small against the radius of
  curvature and oscillates when it is not (a creased patch a few nanometres under a monomer). The
  damping $\lambda$ starts at $10^{-3}$, is multiplied by 6 after a rejected step and by 0.2 after
  an accepted one (floor $10^{-7}$), with up to 14 tries per iteration, so every accepted step is
  a descent step whatever the curvature.
- **Confined to the triangle.** The barycentric triangle is an active-set constraint. A coordinate
  at zero that the step would make negative is held; the step is then the damped one-dimensional
  minimiser along that edge. At a corner the step goes along whichever of the two edges descends
  more steeply, or nowhere. Any step is cut short where it would leave the triangle.
- **Stopping.** When the accepted step is below $10^{-11}$ in barycentric units, when no descent
  step exists (a constrained stationary point), or after 80 iterations.
- **Accuracy actually reached.** A step is accepted by comparing *squared* distances, and near the
  minimum the squared distance is flat to second order in the offset. In double precision, with
  a squared distance near $81\ \text{nm}^2$, an offset below roughly $10^{-7}$ nm no longer changes
  it, so that is the accuracy of the foot point, not the $10^{-11}$ of the stopping rule. It is
  far below anything physical here (the bond length fluctuates by 0.4 nm), and because the
  distance is stationary at the foot point it changes the bond energy only at second order.

The output is the closest point of *that face's patch*, possibly on its boundary.

### 3.4 Stage 3: the walk across faces

If the projection ends in the interior of the triangle it is an interior minimum and the search
stops. If it ends on the boundary (a coordinate below $10^{-9}$):

- **on an edge:** the face across that edge is tried, started from the same surface point written
  in the neighbour's corners;
- **at a corner:** every face around that vertex is tried, each started a little inside from the
  corner.

The best candidate replaces the current face if it is strictly closer, and the test repeats, up
to 16 hops, never revisiting a face. Because the limit surface is continuous across edges, the
distance never jumps in a hop.

### 3.5 What the search does and does not guarantee

| Property | Status |
|---|---|
| The returned point is on the limit surface | Exact (it is an evaluation of it). |
| It is a local minimum of the distance, to about $10^{-7}$ nm | Yes, by construction; tested against sampled neighbours and for stationarity. |
| It is the global closest point | Not guaranteed. It is the minimum reached by descent from the faces around the nearest control point. For a membrane smooth on the scale of the bond length these coincide. |
| It depends only on the current configuration | Yes. The search is stateless: no warm start from the previous foot point. This is deliberate, so that the bond energy is a function of the configuration alone; it costs a scan of all control points per monomer per search. |
| It accounts for periodic images of the monomer | No. The search uses raw coordinates. Bond forces that land on image control points near a periodic seam are folded back onto their sources, but a lattice straddling a seam is not covered by the tests, and the production runs are on clamped sheets. |

### 3.6 Optional: binding to a lattice of sites

`scaffoldingBindingResolution` $= n \ge 1$ moves the foot point to a node of the barycentric lattice
$(i, j, k)/n$ of its face: of the up to four nodes around the continuous foot point, the one
closest **in space** to the monomer. Choosing in space rather than in the parameter means two
nodes swap where they are equally far, so the bond energy stays continuous. $n = 1$ allows only
the corners (one site per vertex, but on the limit surface instead of on the control point);
$n = 0$, the default, is the continuous closest point. On the 20 nm mesh $n = 4$ (5 nm between
sites) was indistinguishable from $n = 0$ in cap height and bond energy.

---

## 4. The force

### 4.1 On the membrane and on the monomer

With $\mathbf d = \mathbf x - \mathbf p$ and $s = \lvert\mathbf d\rvert - \ell$, the force on the
bonded membrane point is $\mathbf F = -k\,s\,\mathbf d/\lvert\mathbf d\rvert$, and

$$\mathbf F_k = w_k\,\mathbf F \quad\text{on control point } k, \qquad \mathbf F_{\text{monomer}} = -\mathbf F .$$

Because $\sum_k w_k = 1$ and $\mathbf x = \sum_k w_k\mathbf X_k$:

- **Force balance:** $\sum_k \mathbf F_k = \mathbf F$, the exact opposite of the reaction on the
  monomer.
- **Torque balance:** $\sum_k \mathbf X_k\times\mathbf F_k = \mathbf x\times\mathbf F$. The
  distributed force is statically equivalent to the point force.

Both are tested. The nodal forces enter the Brownian step through the same slot as the vertex
bond's force did.

### 4.2 Why the force at a held binding is the full gradient

$E_i$ depends on the control points directly, and indirectly through the foot point
$(f, \mathbf b)$, which moves when they move. The second dependence drops out: the foot point
minimises the distance, so $\partial\lvert\mathbf d\rvert/\partial\mathbf b = 0$ there, and

$$\frac{dE_i}{d\mathbf X_k} = \left.\frac{\partial E_i}{\partial\mathbf X_k}\right|_{f,\mathbf b} = -\,w_k\,\mathbf F .$$

This is the envelope theorem. It makes the bond a conservative function of the configuration
(membrane and monomer positions), provided the foot point is re-found whenever the force is used.
The test compares the nodal force with a finite-difference gradient: to $10^{-6}$ with the
bindings held, and to $10^{-4}$ with the foot points re-found for every displaced configuration.

Where this argument does not hold:

- **A foot point pinned at the edge of the bondable region** (the monomer hangs past the last face
  that carries a surface): the distance is not stationary in $\mathbf b$, the bond has a
  tangential component, and the held-binding force is not the full gradient.
- **A lattice of sites ($n \ge 1$):** the site is not a minimiser. The force is the gradient of
  the energy for the site held, and the energy has a kink where two sites swap.
- **A binding held for more than one step** (section 5): between searches the bond is to a
  material point, a different and also conservative energy, with a jump at each re-search.

### 4.3 The signed rule

`scaffoldingBondSigned` (default true, inherited from the minimizer) counts the distance negative
when the bonded membrane point lies **below the monomer along the lab $z$ axis**. The energy there
is $\tfrac{k}{2}(\lvert\mathbf d\rvert + \ell)^2$, whose force drives the membrane point back
through the monomer to the upper side. It is a lab-frame rule that presumes the membrane sits
above the lattice along $+z$.

The benchmark and sweep runs do not set the key, so they run with it on. In the benchmark the
branch cannot have been entered persistently: one bond in it costs at least
$\tfrac{k}{2}\ell^2 = 182$ pN nm, about 44 $k_BT$, and the whole lattice carries 10 $k_BT$. But
the rule is wrong for a lattice that reaches past its equator. There the outward normal points
downward, the correct foot point is below the monomer, and the rule would fire on a bond that is
at its rest length. The lattices run so far end at a polar angle of 71° or less as built
(GagR50_796), so this has not been met; it would be for a closed or nearly closed bud.

**Switching the rule off is not the answer for such a run.** The plain bond
(`scaffoldingBondSigned = false`) has a minimum on either side of the membrane, at
$\lvert\mathbf d\rvert = \ell$ above it as well as below, with a barrier of
$\tfrac{k}{2}\ell^2$ per bond between them. A strained lattice pays it. The 3761-mer taken from
NERDSS (`analysis/nerdss_lattice`, job 33385637, 2026-12-03) grew a 36 nm dome under the plain
bond, held flatter than it was built (fitted radius 85 nm against 65), and with 1487 subunits in
it passed through the membrane within 1 ms: about 1250 subunits ended 9 nm outside the dome, the
lattice radius dropped to 70 nm and the lattice energy from 3500 to 860 pN nm. Everything after
that is a lattice sitting on the wrong side of the membrane.

**`scaffoldingBondSignedBy = normal`** (default `z`, the rule above) keeps the signed rule and
changes the test: the distance is negative when $(\mathbf x_b - \mathbf p)\cdot\hat{\mathbf n} < 0$,
with $\hat{\mathbf n}$ the unit normal of the limit surface at the bonded point,
$\partial_1\mathbf x \times \partial_2\mathbf x$ from the same evaluator that gives the point,
oriented to the side of the sheet that faced $+z$ at the start. That orientation is the winding
of the faces, read once from the sign of the faces' summed area along $z$; neither a step nor an
edge flip changes a winding, so it is never read again. What follows from the definition:

- On a sheet that is a graph over the $x$-$y$ plane the two rules are the same rule (tested:
  equal energies and forces with half the monomers pushed through).
- For the closest-point bond, $\mathbf d$ is parallel to $\hat{\mathbf n}$, so the signed
  distance is the signed distance function of the surface, the energy
  $\tfrac{k}{2}(\phi - \ell)^2$ is smooth through the membrane, and it has one minimum. For a
  held binding (section 5) $\mathbf d$ can be oblique, and the signed distance jumps where it
  turns tangent to the surface with the monomer still away from it, as the lab-$z$ rule's does
  where $d_z$ changes sign. The continuous form below removes that jump.
- The force is the rule of the vertex bond with the new test: towards the rest length on the
  near side, back through the membrane on the far side. In the signed distance the normal
  enters only through the sign and is not differentiated; in the continuous form it enters the
  energy, and its dependence on the control points is part of the force.
- It needs `scaffoldingBindingSite = surface` (a control point has no normal) and a mesh that
  starts as a sheet facing $z$; a closed mesh is refused, because nothing says which of its
  sides is the lattice's.

Without a crossing the rule changes nothing: a 1700-subunit growth of the NERDSS lattice is
bit-identical under `normal` and under the plain bond.

**The continuous form** (`harmonicBondSideWidth > 0`, the default since 2026-12-14). The signed
distance charges the far side $2k\ell\lvert\mathbf d\rvert$ more than the near side, all at
once where the test changes sign. With $\hat{\mathbf e}$ the direction the rule tests
($\hat{\mathbf z}$ or $\hat{\mathbf n}$) and $u = -\mathbf d\cdot\hat{\mathbf e}$ the depth of
the bonded point behind the monomer, the continuous bond is

$$E = \tfrac{k}{2}\bigl(\lvert\mathbf d\rvert - \ell\bigr)^2
    + 2k\ell\,\frac{u^2}{\lvert\mathbf d\rvert}\quad (u > 0),$$

and the plain bond for $u \le 0$. The second term is the far side's charge times $\cos^2$ of
the angle between the bond and $-\hat{\mathbf e}$:

- On the near side it is the signed distance, by the same arithmetic: a run in which no bond
  is on the far side is bit-identical with the key on or off (tested).
- Straight behind ($u = \lvert\mathbf d\rvert$) it is $\tfrac{k}{2}(\lvert\mathbf d\rvert +
  \ell)^2$, the signed distance again. Along $\hat{\mathbf e}$ the energy is therefore the one
  parabola $\tfrac{k}{2}(\phi - \ell)^2$ through the membrane, with its one minimum (tested
  on both sides, both rules).
- Where the bond turns tangent the charge and its gradient vanish, so the energy is $C^1$
  there instead of jumping by $2k\ell\lvert\mathbf d\rvert$ (tested: jump and slope).
- The force on the bonded point is
  $-k(\lvert\mathbf d\rvert-\ell)\hat{\mathbf d} + 2k\ell\,(2c\,\hat{\mathbf e} +
  c^2\hat{\mathbf d})$ with $c = u/\lvert\mathbf d\rvert$, spread over the control points by
  the binding's weights. Under `normal` the control points also feel
  $4k\ell c\,(\mathbf d\cdot\partial\hat{\mathbf n}/\partial\mathbf X_k)$ through the
  normal; that part sums to zero over the control points and vanishes for a bond along the
  normal. The force is minus the gradient at a held binding for monomers and control points
  alike, and action equals reaction (tested by finite differences).

It is not the vertex bond's wall. That one rounds a wall in the depth over
`harmonicBondSideWidth`, whose slope starts at zero; added to the plain bond's cone at
$\mathbf d = 0$ it leaves a shallow second minimum just behind the bonded point, about
$\tfrac{k}{2}\ell^2\,w/(w+2\ell)$ deep. A vertex is rarely straight under its point, so that
costs the vertex bond nothing. A closest-point bond is always along the normal, and the second
minimum is what the signed rule was kept to remove. Hence the width acts here as a switch only;
`harmonicBondSideWidth = 0` restores the signed distance.

---

## 5. When the foot point is re-found

### 5.1 The dynamics with the protein assembly (the production case)

One iteration, in order, with the default `proteinAssemblyRebindInterval = 1`:

1. **Membrane Brownian step**, driven by the bond forces computed at the end of the previous
   iteration, at foot points found for that same configuration. At this instant the force is the
   exact gradient (section 4.2).
2. **Wall substeps** of the mesh-quality force, if any. The bond force is not re-applied in them.
3. **Energy and force evaluation** on the moved membrane, with the bindings still held from the
   previous iteration.
4. **Edge-flip sweep**, if enabled. Bindings on flipped patches are carried (section 6).
5. **Protein step.** The monomers move under the reactions of the same bond forces that drove
   step 1, so membrane and lattice respond to one force pair evaluated at one configuration.
6. **Re-binding:** every assembled monomer's foot point is searched afresh (section 3) against
   the new membrane and the new monomer positions.
7. **Bond forces refreshed** from the new bindings, for the next iteration's step 1.
8. If a monomer is due, it is added, and **all** bindings are searched again.

So the update interval is one iteration: 0.06 µs in the lFace 20 runs and 0.03 µs in the lFace 10
runs. Between steps 1 and 6 the binding is a fixed parameter point $(f, \mathbf b)$ of the
membrane and moves with it as a material point.

**What the one-step lag costs.** In steps 3 and 4 the bond energy is evaluated at a foot point
that was exact one membrane step earlier. Because the distance is stationary at the foot point,
the error in the distance is second order in how far the true foot point has moved during the
step. That is my reading of the scheme; the size of the lag has not been measured on its own.

### 5.2 Other settings and drivers

| Case | When foot points are searched | Between searches |
|---|---|---|
| Assembly, `proteinAssemblyRebindInterval = 1` (default) | Every iteration, after the protein step; and at every monomer addition | Held for one iteration |
| Assembly, interval $m > 1$ | Every $m$-th iteration (only on iterations where the protein step runs); and at every addition | Material point: the bond acquires a tangential component as membrane and lattice move apart laterally, and the energy jumps, unpriced, at each search |
| Assembly, interval 0 | At every monomer addition, for **all** assembled monomers; never otherwise | Material point. Note the parameter's description says "once, when the monomer is added"; in fact each addition re-binds every monomer, so bindings are truly frozen only once the lattice is complete |
| Dynamics with a static scaffold, no assembly | Once, at setup | Material point for the whole run, except that flips carry it (and see the caveat in 6.5) |
| Minimizer | At setup, on restart, and every `propagateScaffoldingInterv` (default 7) iterations from iteration 1000 on, after the scaffold is repositioned | Held: the line search minimises over the membrane with bindings fixed |
| Metropolis addition of a monomer | The trial monomer is priced by its own fresh search | n/a |

**A correction to the earlier documentation.** Section 10.2 of `docs/protein_assembly.md` and a
comment in `tests/test_run_drivers.cpp` said that the minimizer re-finds the foot points once per
iteration and that this explained the rise of the total energy after the first step of the
wrapped 392-mer test (5313 to 5946 pN nm). That was wrong, and both are corrected. The minimizer
does not re-bind before iteration 1000. In a six-iteration run of that test (re-run 2026-12-01)
the log shows no re-binding; it shows the minimizer's spring-constant ramp raising $k$ from 4.5 to
5.92 pN/nm after the first step, and the bond energy going from 3355 to 4288 pN nm, a factor 1.28
against the ramp's 1.316. The rise is the ramp.

---

## 6. Edge flips

### 6.1 What a flip changes

A flip replaces the diagonal of a quadrilateral of two triangles by the other diagonal. No control
point moves. Under the vertex bond nothing happens to the bond at all. Under the surface bond two
things change:

1. **The two triangles are different triangles.** A point bonded on one of them has barycentric
   coordinates on corners that no longer form a face.
2. **The membrane itself moves.** The valence of the two old end points drops by one and that of
   the two new end points rises by one. The limit surface of a face depends on the one-rings of
   its corners, so the surface of **every face touching any of the four vertices** changes shape:
   16 faces where all four vertices have valence 6. This set is the flip's *patch*; outside it
   nothing changes.

Point 2 is why there is no analytic remap. If the surface were the flat triangles, a point of the
quadrilateral would have exact new barycentric coordinates on one of the two new triangles. On the
limit surface the old bonded point is in general not on the new surface, so "the same point" has
to be defined before it can be computed.

### 6.2 The carry rule

Before the flip, every bonded point on a face of the patch is recorded with its position on the
old surface. After the flip:

**A point on one of the two retriangulated faces.**

1. For each of the two new faces: the closest point of its flat triangle to the old position is
   the seed (pulled 2 % inward), and the Levenberg–Marquardt projection of section 3.3 finds the
   closest point of that face's new patch to the **old position**. The closer of the two is kept.
   This is the definition of the material point after the flip: the nearest point, in space, of
   the two new patches to where the bonded point was.
2. If the foot point is re-found every step (interval 1), the point is then walked (section 3.4)
   from there to the point closest to the **monomer**, free to cross into neighbouring faces. The
   material carry of step 1 is then only the starting guess, and what is priced is the bond at
   the new closest point.
3. If neither new face can carry a surface point, the monomer is unbound until the next search.

**A point on any other face of the patch.** It keeps its face and its $(b_0, b_1, b_2)$. Only its
weights are rebuilt, because its face's control net is no longer the one they were computed for.
Its position in space shifts with the surface under it. It is not re-projected, even with interval
1.

A bookkeeping detail matters for exactness: the barycentric coordinates are keyed to vertex
identities, not to positions in the face's corner list, because a face can return from a trial
flip as the same triangle listed from a different corner.

### 6.3 The Metropolis difference

The flip is a Monte Carlo move at fixed control points, accepted with probability
$\min(1, e^{-\Delta E/k_BT})$, with

$$\Delta E = \Delta E_{\text{bend}} + \Delta E_{\text{mesh}} + \Delta E_{\text{area}} + \Delta E_{\text{volume}} + \Delta E_{\text{bond}} ,$$

$$\Delta E_{\text{bond}} = \sum_{i\,\in\,\text{patch}} \left[E_i(\text{carried binding, new surface}) - E_i(\text{binding as it stood, old surface})\right].$$

The trial flips the edge, carries the bindings, prices them, flips back and restores every binding
to the bit (tested). An accepted flip repeats the same deterministic carry, so the state it leaves
is the state the trial priced (tested to $10^{-9}$ pN nm).

### 6.4 Is the carry exact?

| Step | Nature |
|---|---|
| Position of the bonded point on the old and on the new surface | Exact evaluation of the limit surface |
| "Same material point" after the flip | A **definition** (nearest point in space on the two new patches), not a derived quantity |
| Solving that definition | Numerical, to about $10^{-7}$ nm; local minimum from a flat-triangle seed |
| Walk to the monomer's closest point (interval 1) | Numerical, same accuracy; local minimum from the carried seed |
| Points on the other patch faces | Parameter coordinates held; **not** re-minimised: an approximation under interval 1 |
| $\Delta E_{\text{bond}}$ for the bindings so obtained | Exact difference of the two energies |

### 6.5 Assumptions, and what they imply

These follow from the construction. Except where a measurement is quoted they are my analysis and
have not been tested individually.

1. **Material identity is nearest-in-space.** No lipid-conserving or area-preserving map is used.
   The flip test only bounds the displacement of a carried point (below 3 nm on its test sphere);
   typical values were not recorded.
2. **The material carry looks only at the two new faces.** If the old position is now nearest to
   a neighbouring patch, the point is left on the outer edge of the pair. With interval 1 the
   following walk can cross that edge; with a material bond it cannot.
3. **Under interval 1, the carried state approximates "every foot point is the closest point".**
   Two deviations: bonded points on the other faces of the patch keep their parameters although
   the surface under them has moved; and the walk starts from the carried position, where the
   stateless search would start from the nearest control point. Both are removed, without being
   priced, by the re-binding at the end of the same iteration. The first is small for the same
   reason as in section 5.1: the distance is stationary at the old foot point, so a small shift
   of the surface changes it to second order in the tangential offset.
4. **The "before" energy uses bindings that are one membrane step old** (section 5.1), since the
   sweep runs before the iteration's re-binding.
5. **Reversibility.** With foot points that are functions of the configuration, the bond energy is
   a state function of the triangulation and Metropolis on $\Delta E$ is valid up to deviations 3
   and 4. With a material bond (interval 0 or above 1) the bindings are extra state, and the carry
   is not its own inverse: projecting old to new and back does not return the starting point. The
   flip move is then not exactly reversible, and detailed balance for the bindings is approximate.
   This has not been quantified.
6. **A caveat on which rule the carry uses.** It decides "closest-point bond or material bond"
   from `proteinAssemblyRebindInterval == 1` alone. A dynamics run with a static scaffold and no
   assembly never re-binds, yet with the parameter at its default the carry walks flipped points
   to the monomer's closest point while unflipped points stay material. For a consistent material
   bond in such a run the parameter has to be set to 0.
7. **Insertion curvature is not carried.** Where an insertion curvature different from the
   membrane's is configured, it is stored per face, on the face each monomer is bonded to. The
   flip admission test refuses an edge whose two faces carry different spontaneous curvature, so
   a flip never moves an insertion onto an unbonded triangle; an edge between two bonded faces
   can still flip. The carry moves the binding but not the curvature, which is put back on the
   bonded faces at the next search. With the insertion curvature equal to the membrane's (all
   runs so far) none of this is active.

**What was measured.** A fluid 20 nm sheet with 109 surface-bonded monomers ran 10 ms with 69 955
flips accepted of 198 106 attempts: 35.3 %, against 36.4 % with the vertex bond, whose flips do
not see the bond. The mean accepted $\Delta E$ was $+0.006\,k_BT$, cap height and bond energy
matched the frozen-mesh run (4.67 against 4.76 nm; 10.3 against 9.7 $k_BT$), and no binding was
lost. After a sweep every binding carries the weights of the control net its face has now, for
both the closest-point and the material bond (tested).

---

## 7. Other couplings

- **Monte Carlo vertex moves do not price the bond.** The vertex-move sweep's energy difference
  has bending, mesh-quality, area and volume terms and no scaffolding term, for either binding. A
  run that combines vertex moves with a scaffold samples those moves as if the bond were absent.
  None of the surface-bond runs enabled vertex moves.
- **Monomer addition.** With Metropolis acceptance a trial monomer is priced with the surface
  bond at its own freshly searched foot point. The benchmark runs used unconditional addition;
  this path is implemented but not exercised.
- **Insertion curvature.** Where an insertion is configured, the spontaneous curvature is placed
  on the face a monomer is bonded to, and is re-placed at every search.
- **Periodic seams.** A bonded point near a seam depends on image control points; their share of
  the force is folded onto their sources. See the last row of the table in 3.5.
- **Restart.** The minimizer's checkpoint does not store bindings; they are searched again on
  restart. The dynamics driver has no restart.
- **Output.** With the surface bond the per-monomer frame file carries the face, its three corner
  vertices, $(b_0, b_1, b_2)$ and the bonded position, so analysis can draw each bond to its own
  point of the membrane. Wherever a single "its vertex" is still expected (logs), the corner with
  the largest barycentric coordinate stands in.

---

## 8. What the benchmark showed

All on the 300 nm clamped sheet with the bonded 109-mer (lattice radius 50 nm), statistics over
the second half of 20 ms runs; full tables in `docs/protein_assembly.md` 10.5 and 10.6.

| | lFace 20, vertex | lFace 20, surface | lFace 10, vertex | lFace 10, surface |
|---|---|---|---|---|
| Distinct binding sites for 109 monomers | 14 | 109 | 34.5 | 109 |
| Bond energy at K = 1000 ($k_BT$) | 65.2 | 9.7 | 30.0 | 13.8 |
| Bond tilt from the monomer's normal (deg) | 36.8 | 5.9 | 24.8 | 7.4 |
| Cap above its rim, K = 1000 (nm) | 2.80 | 4.76 | 3.76 | 4.36 |
| Cap above its rim, K = 10⁴ (nm) | 2.89 | 4.94 | 3.89 | 4.60 |
| Step cost (ms) | 3.9 | 5.7 | 10 | 13 |

- Step cost: the lFace 20 pair was timed alone on a core, the lFace 10 pair with two runs at a
  time.
- The gap between the two meshes at K = 1000 fell from 0.98 nm to 0.40 nm, and two seeds agree to
  0.01 nm with the surface bond, so the remaining 0.40 nm is a mesh effect, not noise.
- The run with one site per vertex but on the limit surface ($n = 1$) already has a 4.65 nm cap
  with the vertex bond's 65.7 $k_BT$ and 37° tilt. In that one run per variant, the height deficit
  goes with bonding the control net and the energy and tilt go with sharing sites.
- The 59 nm sphere (a membrane one bond length outside the lattice) gives a 4.8 nm cap. It is a
  geometric estimate that the two meshes straddle, not a reference value.

---

## 9. Not done, not measured

- lFace 5, which would say whether the 10 nm result is converged.
- The size of the one-step lag (5.1) and of the unpriced corrections at re-binding after flips
  (6.5, items 3 and 4), as energies per step.
- Reversibility of the material carry (6.5, item 5).
- A monomer on the concave side closer to the centre of curvature than the bond length (3.1), and
  the signed rule past the equator in a run (4.3; only the static case is tested).
- A lattice across a periodic seam (3.5).
- Vertex moves with a scaffold (section 7), and the Metropolis addition under the surface bond.
- A warm-started search. It would remove most of the extra step cost, at the price of making the
  foot point depend on history.

---

## 10. Summary of what is exact and what is not

| Statement | Exact | Numerical to tolerance | Approximation or definition |
|---|---|---|---|
| Bonded point lies on the limit surface the energy is integrated over | ✓ | | |
| Force and torque on the membrane balance the reaction on the monomer | ✓ | | |
| Foot point is a local minimum of the distance | | ✓ (about $10^{-7}$ nm) | |
| Foot point is the global closest point | | | assumed (descent from the nearest control point) |
| Nodal force is the full gradient of the bond energy | ✓ at the instant of re-binding | | one-step lag afterwards, second order |
| Material point after a flip | | ✓ for the stated definition | the definition itself (nearest in space, two faces only) |
| Bond term of the flip's $\Delta E$ | ✓ for the bindings used | | bindings on other patch faces not re-minimised; "before" bindings one step old |
| Detailed balance of flips | | | closest-point bond: up to the two items above; material bond: carry not reversible |

---

## 11. Where it lives

| Piece | File |
|---|---|
| Limit surface at arbitrary $\mathbf b$ (box spline, Stam recursion, multi-extraordinary split) | `include/mesh/Limit_surface_point.hpp`, `src/mesh/Limit_surface_point.cpp` |
| Seed, projection, walk, site lattice, force, flip carry | `src/energy_force/Scaffolding_surface_binding.cpp` |
| Flip trial with the bond term | `src/energy_force/Local_patch_energy.cpp` (`evaluate_edge_flip`) |
| Accepted flip | `src/mesh/Edge_flip_sweep.cpp` |
| Re-binding schedule in the dynamics | `src/dynamics/Protein_assembly.cpp` (`relax`, `activate`), `src/Run_dynamics_flat.cpp` |
| Re-binding in the minimizer | `src/Run_flat.cpp` |
| Parameters | `scaffoldingBindingSite`, `scaffoldingBindingResolution`, `proteinAssemblyRebindInterval`, `scaffoldingBondSigned`, `scaffoldingBondSignedBy`, `harmonicBondSideWidth` (as a switch, 4.3), `scaffoldingSpringConstant`, `lbond` |
| Tests | `tests/test_surface_binding.cpp` |
| Benchmarks and figures | `docs/protein_assembly.md` 10.5 and 10.6, `analysis/surface_binding/` |
