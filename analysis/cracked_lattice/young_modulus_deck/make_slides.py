#!/usr/bin/env python3
"""Writes the publishable files of the Young-modulus deck (a Claude Slides artifact).

    python make_assets.py      # equations and figures -> fig/
    python make_slides.py      # project/deck.json, project/deck.css, project/slides/*.html
    python preview.py [ids]    # local screenshots of the slides -> preview/
    python make_gadget.py      # ../young_modulus_gadget.html

Slides run no script, so every equation and figure is a PNG that was uploaded to the
deck as an asset and is referenced as /_blob/<id>. BLOB below maps each fig/<name>.png
to the id it was uploaded under: a figure that changes has to be uploaded again and its
id replaced here, or the deck keeps showing the old picture.
"""
import json
import os
import shutil

ROOT = os.path.dirname(os.path.abspath(__file__))
SIZES = json.load(open(os.path.join(ROOT, "fig", "sizes.json")))["sizes"]
BLOB = dict(
    e_w="a53ef0de6370f68c2b92c11c47dedd2a", e_Ydef="8ac74283227576157801080abd6fb2ea", e_Yforce="db38034b60ae5eab05df17e8d68666a5",
    e_dl="13aef4b5267455bb62c411b049123469", e_E22="068fb216adff3c18eac45c68899f109f", e_w2="674a4ecf2536a0ec09a4a995f2b1dd43",
    e_dil_strain="61dd4feb0f2223fef25a5926ccfeeb8a", e_sh_strain="99d0025940f2388c923e7185aa6e88cd", e_dil="23ebaccf8a77427fb49afbbb71cacf44",
    e_sh="68eae2896adae94c21eabdecb0030c8d", e_K="46aef173c3cf7de834e67d55f07a24b6", e_mu="80acec300355d3663e34f9bd4fb77527",
    e_wxy="d6b5e6d864f2dbbca319d893d8841fb9", e_min="e11483b6da2c45f40b0daa3803e38648", e_nu="411a381265e50943bef8acf0d9bf50fc",
    e_u="858965ea10512fa53f590301d33294b1", e_relax="32353b53f706e324ad8d0c89520a8640", e_dlsh="0213a75ccffc653dd1e32e8b2210e8fc",
    e_Yfinal="b12897e0f4a79c6a6340f1d1e17361fc", e_nufinal="d6cd8d39b7c85a0ed0bec4048d300112", e_wdens="435b444dc44930591a71627efceca426",
    e_Y_light="d8475bb791e5e2d29439713679ff930a", e_Yinv_light="4e9fcf1c9000a593efb2f165bb6f066e", e_nu_light="f5a125fdf733e36ee96b3836b3070a1f",
    e_Y="aed5233491d1646cbe546bc8b2f061a3", e_nu_s="d363c6948c7570fceb88b89284e198d1", f_recipe="292579835a45b4b039555d23e68e125e",
    f_affine="f122b3680960d7a88ca70e0096b4f67a", f_relaxed="387406ee1f29d0210d39ab3dce014969", f_cover="1e63cfc8857ef24e0efff93633ac0e56",
    f_bond="56f697500b48d3031ca1471d89e9b1ac", f_ref="7fecd38d331ab9f02bc43943e198b60b", f_dil="0d49502cdcbf6a63b345410fd176911d",
    f_shear="dbe0dbf5e969e4c49fccb37e16f47fd8", f_compete="0c4687bf53329f7c14f542ed50db533f", f_tri="4b2626b0b077e7fcfc4719e2a5086042")
ALT = dict(
    e_w="w equals the integral of sigma xx d epsilon xx, equals one half Y epsilon xx squared",
    e_Ydef="Y equals the second derivative of w with respect to epsilon xx",
    e_Yforce="Y equals sigma xx over epsilon xx, with sigma yy equal to zero",
    e_dl="Delta l i j is approximately (u j minus u i) dot t i j",
    e_E22="E equals k over 2 times the sum over bonds of [(u j minus u i) dot t i j] squared",
    e_w2="w equals K 2D over 2 times (epsilon xx plus epsilon yy) squared, plus mu times epsilon prime contracted with epsilon prime",
    e_dil_strain="epsilon xx equals epsilon yy equals epsilon zero", e_sh_strain="epsilon xx equals epsilon zero, epsilon yy equals minus epsilon zero",
    e_dil="w dil equals one half K 2D (2 epsilon zero) squared, equals 2 K 2D epsilon zero squared",
    e_sh="w sh equals mu (epsilon zero squared plus epsilon zero squared), equals 2 mu epsilon zero squared",
    e_K="K 2D equals w dil over 2 epsilon zero squared", e_mu="mu equals w sh over 2 epsilon zero squared",
    e_wxy="w equals K 2D over 2 times (epsilon x plus epsilon y) squared, plus mu over 2 times (epsilon x minus epsilon y) squared",
    e_min="d w by d epsilon y equals zero, equivalent to sigma yy equals zero",
    e_nu="nu equals minus epsilon y over epsilon x, equals (K 2D minus mu) over (K 2D plus mu)",
    e_u="u i equals epsilon q i plus v i", e_relax="E star of epsilon equals the minimum of E over the inner v i, at most E affine",
    e_dlsh="Delta l equals l epsilon zero cosine 2 theta",
    e_Yfinal="Y equals 2 E star dil E star sh over A epsilon zero squared (E star dil plus E star sh)",
    e_nufinal="nu equals (E star dil minus E star sh) over (E star dil plus E star sh)",
    e_wdens="w equals one over A times k over 2 times the sum over bonds of g b Delta l b squared",
    e_Y_light="Y equals 4 K 2D mu over (K 2D plus mu)", e_Yinv_light="1 over Y equals one quarter of (1 over K 2D plus 1 over mu)",
    e_nu_light="nu equals (K 2D minus mu) over (K 2D plus mu)", e_Y="Y equals 4 K 2D mu over (K 2D plus mu)",
    e_nu_s="nu equals (K 2D minus mu) over (K 2D plus mu)",
    f_recipe="The 156-node lattice laid flat: outer nodes in orange, inner nodes in blue, the triangles of inner nodes shaded, their outline bonds drawn thick, and a dashed circle at 0.72 of the rim radius",
    f_affine="The lattice under an affine pure shear, with an arrow on each interior node for the net force left on it",
    f_relaxed="The lattice under the same pure shear after relaxation, with an arrow on each interior node for its non-affine displacement",
    f_cover="The 156-subunit lattice drawn as a network of bonds",
    f_bond="A bond from q i to q j; the relative displacement of its ends is split into a part along the bond, which stretches it by Delta l, and a part across, which turns it",
    f_ref="A small triangular spring lattice at rest", f_dil="The same lattice enlarged equally in every direction, over its rest outline",
    f_shear="The same lattice stretched along x and compressed along y, over its rest outline",
    f_compete="Energy against transverse strain at fixed longitudinal strain: the area term is lowest at minus one, the shape term at plus one, and their sum at minus 0.32",
    f_tri="A regular triangular lattice with the three bond directions of one node, 0, 60 and 120 degrees, and the area that belongs to the node")


def img(name, w=None, h=None, extra=""):
    w0, h0 = SIZES[name]
    if w is None and h is None:
        w, h = w0, h0
    elif h is None:
        h = round(h0 * w / w0)
    else:
        w = round(w0 * h / h0)
    return f'<img src="/_blob/{BLOB[name]}" alt="{ALT[name]}" style="width:{w}px; height:{h}px; object-fit:contain;{extra}">'


FOOT = '<div class="foot"><p>Lattice Young’s modulus</p><p class="pg"></p></div>'
S = {}

S["cover"] = f'''<section id="cover" class="dark" data-transition="fade">
<div class="cover-art">{img("f_cover", 640)}</div>
<p class="cover-meta">SLIMED · LATTICE FLATTENABILITY</p>
<div class="spacer"></div>
<h1 class="cover-title">How the lattice Young’s modulus is obtained</h1>
<p class="cover-sub">Homogenising a network of bonds into a two-dimensional elastic sheet, by matching their energies.</p>
<aside>This deck explains where the Y of the flattenability model comes from. It is computed on the bond list by an energy-matching procedure, and every number shown is printed by analysis/cracked_lattice/lattice_moduli_check.py. The network on the right is the real 156-subunit lattice.</aside>
</section>
'''

S["claim"] = f'''<section id="claim" class="tint" data-transition="fade">
<p class="eyebrow">THE IDEA</p>
<h2>Y is not put into the network. It is read off its energy.</h2>
<div class="body">
<div class="card grow"><h3>Bond network</h3>{img("e_E22", h=118)}<p class="cap">Hookean bonds of constant k. Their directions, their connectivity and the freedom of nodes to rearrange decide the stiffness.</p></div>
<div class="eqsign"><p class="big">=</p><p class="note">same deformation,<br>same stored energy</p></div>
<div class="card grow"><h3>Elastic sheet</h3>{img("e_w2", h=88)}<p class="cap">A continuous, isotropic sheet in two dimensions. Its moduli are whatever makes the two energies agree.</p></div>
</div>
<p class="lead after">This is numerical homogenisation: the discrete network is replaced by the continuum that stores the same energy.</p>
{FOOT}
<aside>Young’s modulus is an emergent property of the network: it follows from bond stiffness, bond orientations, connectivity and non-affine rearrangement. Left: the microscopic law. Right: the most general quadratic energy of an isotropic 2D sheet. The rest of the deck is how to get from one to the other.</aside>
</section>
'''

S["energy"] = f'''<section id="energy" data-transition="fade">
<p class="eyebrow">WHAT Y MEASURES</p>
<h2>Young’s modulus is the curvature of the energy</h2>
<div class="body">
<div class="col">
<p>The textbook test: stretch along x and let the transverse direction relax freely.</p>
{img("e_Yforce")}
<p>The work done is stored as elastic energy per unit area.</p>
{img("e_w")}
</div>
<div class="card col accent">
<h3>The same modulus, from energy</h3>
{img("e_Ydef", h=160)}
<p class="cap">taken along the uniaxial path, with the transverse stress kept at zero.</p>
<p class="lead">A modulus can therefore come from energies alone, with no force or stress to measure.</p>
</div>
</div>
{FOOT}
<aside>The larger the energy penalty of a strain, the stiffer the material. This is why the whole calculation can be done on the energy of the spring network.</aside>
</section>
'''

S["bond"] = f'''<section id="bond" data-transition="fade">
<p class="eyebrow">ONE BOND</p>
<h2>Only the stretch along the bond costs energy</h2>
<div class="body">
<div class="figbox">{img("f_bond", 800)}</div>
<div class="col">
<p>Move the two ends of a bond by different amounts. To first order, the part of the relative displacement along the bond changes its length; the part across only turns it.</p>
{img("e_dl")}
<p>With every bond a Hookean spring of constant k, the network energy is</p>
{img("e_E22")}
</div>
</div>
{FOOT}
<aside>q are the stress-free positions, t the unit vector along the bond, u the displacements. This sum is the microscopic constitutive law. The goal is a macroscopic law that reproduces it.</aside>
</section>
'''

S["modes"] = f'''<section id="modes" data-transition="fade">
<p class="eyebrow">THE CONTINUUM SIDE</p>
<h2>An isotropic sheet has two ways to deform</h2>
<div class="body g32">
<div class="col w500">
<p>Any small strain splits into a change of area and a change of shape. Each has its own modulus, and isotropy forbids a cross term.</p>
{img("e_w2", 500)}
<p class="note">ε′ is the traceless (shape) part of the strain. Y and ν are not extra constants: they follow from K₂D and μ.</p>
</div>
<div class="card mode"><h3>Rest</h3>{img("f_ref", 280)}<p class="cap">Stress-free reference.</p></div>
<div class="card mode"><h3 class="blue">Dilation</h3>{img("f_dil", 280)}{img("e_dil_strain", h=40)}<p class="cap">Area changes, shape does not. Resisted by K₂D.</p></div>
<div class="card mode"><h3 class="orange">Pure shear</h3>{img("f_shear", 280)}{img("e_sh_strain", h=40)}<p class="cap">Shape changes, area does not. Resisted by μ.</p></div>
</div>
{FOOT}
<aside>Strains are drawn large (20 %) to be visible; the calculation is for infinitesimal strain. Pure shear has no off-diagonal entries here; it is a simple shear seen in axes turned by 45 degrees.</aside>
</section>
'''

S["probes"] = f'''<section id="probes" data-transition="fade">
<p class="eyebrow">TWO NUMERICAL EXPERIMENTS</p>
<h2>Each modulus is one energy over one strain</h2>
<div class="body">
<div class="card col">
<h3 class="blue">Dilation probes K₂D</h3>
<p class="cap">Both directions stretch by ε₀, so the area grows by 2ε₀ and the shape part of the strain is zero.</p>
{img("e_dil", h=84)}
<div class="spacer"></div>
<div class="result">{img("e_K", h=96)}</div>
</div>
<div class="card col">
<h3 class="orange">Pure shear probes μ</h3>
<p class="cap">Stretch by ε₀ along x and compress by ε₀ along y: the area is unchanged to first order, so only the shape term is left.</p>
{img("e_sh", h=56)}
<div class="spacer"></div>
<div class="result">{img("e_mu", h=96)}</div>
</div>
</div>
{FOOT}
<aside>w dil and w sh are energy densities: the network energy divided by the area it is counted over. The same strain magnitude and the same area are used in both experiments.</aside>
</section>
'''

S["compete"] = f'''<section id="compete" data-transition="fade">
<p class="eyebrow">UNIAXIAL STRETCH</p>
<h2>Pull along x: area and shape disagree about y</h2>
<div class="body">
<div class="figbox">{img("f_compete", 840)}</div>
<div class="col">
{img("e_wxy", 600)}
<p>The <b class="blue">area</b> term is lowest when y shrinks as much as x grows: the area is kept. The <b class="orange">shape</b> term is lowest when y grows as much as x: the shape is kept.</p>
<p>The sheet settles at the minimum of the total, where the transverse stress vanishes:</p>
{img("e_nu")}
<p class="note">Curves drawn for this lattice, K₂D / μ = 1.93.</p>
</div>
</div>
{FOOT}
<aside>The longitudinal strain is imposed and the transverse strain is free. The position of the minimum is minus the Poisson ratio; the curvature of the total energy along x at that minimum is Y.</aside>
</section>
'''

S["young"] = f'''<section id="young" class="dark" data-transition="fade">
<p class="eyebrow">THE COMBINATION</p>
<h2>Both moduli set Y</h2>
<div class="body center">
<div class="col yform">{img("e_Y_light")}<p>Stress along x at the relaxed transverse strain, divided by the strain.</p></div>
<div class="col">
<div class="row center">{img("e_Yinv_light", h=110)}<p>The two compliances add.</p></div>
<table class="limits">
<tr><th>Sheet</th><th>Poisson ratio</th><th>Young’s modulus</th></tr>
<tr><td>K₂D much larger than μ</td><td>ν → 1</td><td>Y → 4μ</td></tr>
<tr><td>K₂D = μ</td><td>ν = 0</td><td>Y = 2μ</td></tr>
<tr><td>K₂D much smaller than μ</td><td>ν → −1</td><td>Y → 4K₂D</td></tr>
<tr><td>μ → 0 (fluid membrane)</td><td>ν → 1</td><td>Y → 0</td></tr>
</table>
</div>
</div>
{FOOT}
<aside>A fluid membrane resists area change strongly but has no equilibrium shear modulus, so its Young’s modulus is zero: it elongates by area-preserving rearrangement. A solid lattice needs both moduli.</aside>
</section>
'''

S["relax"] = f'''<section id="relax" data-transition="fade">
<p class="eyebrow">WHY THE INSIDE IS RELAXED</p>
<h2>An irregular network does not deform affinely</h2>
<div class="body">
<div class="card fig"><h3 class="orange">Affine</h3>{img("f_affine", 480)}<p class="cap">Every node follows the strain. Interior nodes are left with net forces (arrows).</p></div>
<div class="card fig"><h3 class="blue">Relaxed</h3>{img("f_relaxed", 480)}<p class="cap">Interior nodes shift until forces balance (arrows: the shift, drawn 23 times larger).</p></div>
<div class="col">
{img("e_u", h=44)}
{img("e_relax", 500)}
<p>The energy is quadratic in the displacements, so the minimum is one linear solve.</p>
<p class="note">On this lattice, relaxing lowers K₂D from 0.910 k to 0.870 k, μ from 0.458 k to 0.451 k, and Y from 1.22 k to 1.19 k.</p>
</div>
</div>
{FOOT}
<aside>Both panels are the real lattice under a pure shear drawn at 10 %. On a perfectly regular triangular lattice the affine state is already in equilibrium; on an irregular one it is not, and holding it would overstate the stiffness. The largest non-affine shift is 0.44 of a bond length per unit strain.</aside>
</section>
'''

S["recipe"] = f'''<section id="recipe" data-transition="fade">
<p class="eyebrow">THE PROCEDURE ON OUR LATTICE</p>
<h2>Hold the rim, relax the middle, measure inside</h2>
<div class="body">
<div class="figbox">{img("f_recipe", 610)}</div>
<div class="col">
<ol class="steps">
<li>Lay the 156 nodes flat and take that state as stress-free.</li>
<li>Displace the 78 nodes beyond 0.72 of the rim radius by a uniform strain (orange).</li>
<li>Relax the 78 inner nodes (blue) to force balance.</li>
<li>Add up the bond energy of the 124 triangles made of inner nodes (shaded, 1428 nm²). A bond on their outline (thick blue) counts by half.</li>
<li>Do it twice: a dilation for K₂D, a pure shear for μ.</li>
</ol>
<div class="row center">{img("e_wdens", h=100)}<p class="note">g = 1 inside, ½ on the outline, 0 outside: 171, 30 and 228 of the 429 bonds.</p></div>
</div>
</div>
{FOOT}
<aside>The half weight matters. An outline bond borders one counted triangle and one that is not counted. Counting those bonds in full overstates the moduli by the ratio of bonds to shared bonds: 1.29 k instead of 1.19 k here.</aside>
</section>
'''

S["check"] = f'''<section id="check" data-transition="fade">
<p class="eyebrow">CHECK AGAINST A KNOWN ANSWER</p>
<h2>A regular triangular lattice has exact moduli</h2>
<div class="body">
<div class="col narrow">
<div class="figbox">{img("f_tri", 520)}</div>
<p class="note">Three bond directions per node, and an area √3/2 l² per node. A pure shear stretches them by l ε₀ cos 2θ: 1, −½ and −½ times l ε₀.</p>
</div>
<div class="col">
<table class="check">
<tr><th>Per spring constant k</th><th>Exact</th><th>Same procedure</th></tr>
<tr><td>Area modulus K₂D</td><td>√3/2 = 0.8660</td><td>0.8660</td></tr>
<tr><td>Shear modulus μ</td><td>√3/4 = 0.4330</td><td>0.4330</td></tr>
<tr><td>Young’s modulus Y</td><td>2/√3 = 1.1547</td><td>1.1547</td></tr>
<tr><td>Poisson ratio ν</td><td>1/3</td><td>0.3333</td></tr>
</table>
<p>The bond length drops out: the energy per bond grows as l², and the number of bonds per area falls as 1/l².</p>
<p class="note">Run on a disc of regular 5.2 nm lattice of the same radius, with the same 0.72 rule. With outline bonds counted in full it returns 1.256 k.</p>
</div>
</div>
{FOOT}
<aside>Dilation: every bond stretches by l ε₀, three bonds per node, so w = √3 k ε₀² and K₂D = √3/2 k. Pure shear: the squared extensions sum to 3/2 l² ε₀², so w = √3/2 k ε₀² and μ = √3/4 k. These are the classical values for central-force springs.</aside>
</section>
'''

S["result"] = f'''<section id="result" data-transition="fade">
<p class="eyebrow">RESULT</p>
<h2>The 156-subunit lattice is 3 % stiffer than a regular one</h2>
<div class="body">
<div class="card stat"><h3 class="blue">Area modulus</h3><p class="big">0.870 k</p><p class="cap">K₂D · regular 0.866 k</p></div>
<div class="card stat"><h3 class="orange">Shear modulus</h3><p class="big">0.451 k</p><p class="cap">μ · regular 0.433 k</p></div>
<div class="card stat hero"><h3>Young’s modulus</h3><p class="big">1.19 k</p><p class="cap">Y · regular 1.155 k</p></div>
<div class="card stat"><h3>Poisson ratio</h3><p class="big">0.32</p><p class="cap">ν · regular 0.333</p></div>
</div>
<p class="after">k is the bond spring constant (K_sigma). In two dimensions Y, K₂D and μ all carry its units, energy per area or force per length: no thickness has to be defined.</p>
{FOOT}
<aside>429 bonds of 4.48 to 8.25 nm, mean 5.2 nm. The flattenability model does not use Y for its lines: it takes the stretching energy from the network directly. Y converts that energy to the continuum quantity Psi and back.</aside>
</section>
'''

S["limits"] = f'''<section id="limits" data-transition="fade">
<p class="eyebrow">WHAT THE NUMBER ASSUMES</p>
<h2>Four assumptions, and how far each moves Y</h2>
<div class="body grid2">
<div class="card"><h3>Isotropy</h3><p class="cap">Two constants suffice only for an isotropic sheet (six in general). Shear along the axes and at 45° gives μ = 0.451 k and 0.428 k; direct pulls along x and y give Y = 1.11 k and 1.26 k.</p></div>
<div class="card"><h3>Stress-free flat state</h3><p class="cap">A cap cannot be laid flat without changing bond lengths. Rest lengths are reset to the flat ones, so Y is that of a hypothetical unstressed planar network.</p></div>
<div class="card"><h3>Energy counted inside only</h3><p class="cap">The inner region avoids the ragged rim, but its strain is only on average the imposed one. Y is 1.17 to 1.20 k for a region of 0.5 to 0.85 of the rim radius.</p></div>
<div class="card"><h3>Central springs only</h3><p class="cap">The angular (theta) terms also resist a bond turning in the plane. With them, at K_theta = K_sigma × 1 nm² and interface distance 1.5 nm: Y = 1.47 K, ν = 0.17, which is 24 % higher.</p></div>
</div>
{FOOT}
<aside>The derivation is exact; the approximations are in treating the network as a homogeneous, isotropic, stress-free, linear 2D continuum and in estimating its energy density on an interior region. The 45-degree shear is a necessary check of isotropy, not a sufficient one. The direct pulls leave both the transverse strain and the shear free; the formula value, 1.19 k, lies between them.</aside>
</section>
'''

S["summary"] = f'''<section id="summary" class="tint" data-transition="fade">
<p class="eyebrow">THE WHOLE CHAIN</p>
<h2>From a bond list to Y in four steps</h2>
<div class="chain center">
<div class="card step"><p class="num">1</p><h3>Bond energy</h3><p class="cap">Hookean springs, stretch along each bond.</p></div>
<x-shape kind="arrow-right" class="arr"></x-shape>
<div class="card step"><p class="num">2</p><h3>Relax</h3><p class="cap">Rim held at a uniform strain, inner nodes to equilibrium.</p></div>
<x-shape kind="arrow-right" class="arr"></x-shape>
<div class="card step"><p class="num">3</p><h3>Two strains</h3><p class="cap">Dilation gives K₂D, pure shear gives μ.</p></div>
<x-shape kind="arrow-right" class="arr"></x-shape>
<div class="card step"><p class="num">4</p><h3>Combine</h3><p class="cap">Uniaxial stretch with free transverse strain.</p></div>
</div>
<div class="row center closing">
{img("e_Yfinal", h=120)}
{img("e_nufinal", h=114)}
<p>Everything in terms of the two relaxed energies E*, over the same area A and strain ε₀.</p>
</div>
<p class="gadget">Try it on the real lattice: <a href="https://claude.ai/artifact/WcyxWTseJJiuPnbYBY75fv">interactive spring-network gadget</a>. Impose each strain, switch the relaxation on and off, move the measured region, and watch the moduli.</p>
{FOOT}
<aside>The calculation is not an empirical estimate: it is a coarse-graining derived from the equality of elastic energies. An interactive version, with the real lattice, lets you impose each strain, switch relaxation on and off and move the measured region.</aside>
</section>
'''

CSS = '''body { font-family: 'Inter', Arial, sans-serif; color: #16202E; }
section { padding: 128px 128px 160px; background: #F7F6F2; display: flex; flex-direction: column; counter-increment: page; }
section.tint { background: #ECEAE3; }
section.dark { background: #16202E; }
h1, h2, h3 { font-family: 'Space Grotesk', Arial, sans-serif; color: #16202E; }
h1 { font-size: 112px; font-weight: 600; line-height: 1.05; letter-spacing: -2px; }
h2 { font-size: 64px; font-weight: 600; line-height: 1.1; letter-spacing: -1px; }
h3 { font-size: 40px; font-weight: 600; line-height: 1.2; }
p { font-size: 30px; line-height: 1.4; color: #44505F; }
.dark h1, .dark h2, .dark h3 { color: #F7F6F2; }
.dark p { color: #B9C4D2; }
.eyebrow { font-size: 24px; font-weight: 600; letter-spacing: 3px; color: #1F6FB2; margin-bottom: 20px; }
.dark .eyebrow { color: #7DB8EA; }
.lead { font-size: 40px; line-height: 1.3; color: #16202E; }
.body { margin-top: 40px; flex: 1; display: flex; gap: 48px; }
.center { align-items: center; }
.col { flex: 1; display: flex; flex-direction: column; gap: 24px; }
.narrow { flex: none; width: 560px; }
.row { display: flex; gap: 32px; }
.grow { flex: 1; }
.spacer { flex: 1; }
.card { background: #FFFEFB; border: 2px solid #DDD9CE; border-radius: 16px; padding: 36px; display: flex; flex-direction: column; gap: 20px; }
.card .cap { font-size: 26px; line-height: 1.35; color: #44505F; }
.accent { border: 3px solid #1F6FB2; }
.blue { color: #1F6FB2; }
.orange { color: #B35410; }
.note { font-size: 24px; line-height: 1.35; color: #5B6675; }
.figbox { display: flex; align-items: center; justify-content: center; }
.foot { position: absolute; left: 128px; bottom: 64px; width: 1664px; display: flex; justify-content: space-between; }
.foot p { font-size: 24px; line-height: 1.2; color: #5B6675; }
.dark .foot p { color: #8E9BAC; }
.pg::after { content: counter(page); }
.cover-art { position: absolute; left: 1190px; top: 220px; width: 640px; height: 640px; opacity: 0.6; }
.cover-meta { font-size: 24px; letter-spacing: 3px; font-weight: 600; color: #7DB8EA; }
.cover-title { width: 1040px; }
.cover-sub { font-size: 40px; line-height: 1.3; color: #B9C4D2; margin-top: 40px; width: 980px; }
.eqsign { width: 250px; display: flex; flex-direction: column; align-items: center; justify-content: center; gap: 12px; }
.eqsign .note { text-align: center; }
.big { font-family: 'Space Grotesk', Arial, sans-serif; font-size: 84px; font-weight: 600; line-height: 1; color: #16202E; }
.mode { flex: 1; padding: 30px; gap: 14px; align-items: center; }
.g32 { gap: 32px; }
.w500 { flex: none; width: 500px; }
.mode .cap { text-align: center; }
.result { border: 3px solid #16202E; border-radius: 12px; padding: 20px 32px; align-self: flex-start; display: flex; }
.yform { flex: none; width: 640px; gap: 40px; }
.limits { font-size: 28px; color: #F7F6F2; }
.check { font-size: 30px; color: #16202E; }
.fig { width: 552px; padding: 30px 36px; gap: 12px; }
.steps { font-size: 30px; line-height: 1.35; color: #44505F; }
.steps li { margin-bottom: 14px; }
.stat { flex: 1; gap: 16px; justify-content: center; }
.stat .big { font-size: 84px; }
.stat h3 { font-size: 30px; }
.after { margin-top: 36px; }
.hero { background: #16202E; border: 2px solid #16202E; }
.hero h3 { color: #F7F6F2; }
.hero .big { color: #F7F6F2; }
.hero .cap { color: #B9C4D2; }
.grid2 { display: grid; grid-template-columns: 1fr 1fr; gap: 32px; }
.chain { margin-top: 40px; display: flex; gap: 20px; }
.step { flex: 1; gap: 12px; align-self: stretch; }
.num { font-family: 'Space Grotesk', Arial, sans-serif; font-size: 40px; font-weight: 600; line-height: 1; color: #1F6FB2; }
.arr { width: 48px; height: 28px; background: #16202E; }
.closing { margin-top: 56px; gap: 56px; }
.gadget { font-size: 30px; line-height: 1.4; color: #44505F; margin-top: 48px; }
'''

os.makedirs(os.path.join(ROOT, "project", "slides"), exist_ok=True)
for sid, html in S.items():
    with open(os.path.join(ROOT, "project", "slides", sid + ".html"), "w") as handle:
        handle.write(html)
with open(os.path.join(ROOT, "project", "deck.css"), "w") as handle:
    handle.write(CSS)
shutil.copyfile(os.path.join(ROOT, "deck.json"), os.path.join(ROOT, "project", "deck.json"))
with open(os.path.join(ROOT, "blobmap.json"), "w") as handle:
    json.dump({v: k for k, v in BLOB.items()}, handle)
print(len(S), "slides")
