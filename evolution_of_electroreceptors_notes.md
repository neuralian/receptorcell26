# Evolution of Electroreceptors — Project Notes

Handover notes. Originally written 2026-07-21; **updated 2026-07-26** to cover the
kinocilium / transduction-channel-distribution work and to record open questions
before the project is set down for a while.

Many details are still missing; this is a working model, not a finished one.

> **Read this first if you are picking the project back up:** the kinocilium geometry
> added on 2026-07-26 is **built and visually verified but never solved**. The mesh has
> not been generated with a cilium present and the PDE has not been run. See §4.3 and
> §7 before trusting anything downstream of the geometry.

---

## 1. Purpose

Model and understand the **evolution of electroreceptors** by comparing a derived,
highly specialised receptor (shark ampulla of Lorenzini) with a putatively simple /
ancestral condition (Placozoan). The immediate question the model is being used to
probe: *what does the highly resistive ampullary epithelium actually buy the shark,
and what is the minimal arrangement that works?*

As of this session a second question has been added, and it is now the more active
one: *what does the **kinocilium** buy, and why are transduction channels distributed
the way they are on it?* (§7, TBD-4.)

The comparative framing is deliberate — the same solver runs both species via a
switch, so differences are attributable to specific parameters rather than to
different codebases.

---

## 2. Repository state

| File | Status |
|---|---|
| `receptor_in_epithelium.jl` | **Primary model.** Species / Epithelium / Kinocilium switches, transduction-channel distribution, plotting. **Uncommitted changes.** |
| `isolated_receptor.jl` | Superseded — reproduced by `Epithelium = false`. **Still contains the flux bug (§5.1), line 319.** |
| `Apical-basal resistance estimates by Gemini.md` | Source of the 100/25 MΩ membrane values. **AI-generated; primary sources unverified.** |
| `evolution_of_electroreceptors_notes.md` | This file. |
| `geometry.jl`, `hello.jl` | Scratch, not part of the model. |

Git: HEAD is `82a2f87` "Fix axisymmetric flux weighting; add project handover notes"
— **the flux fix of §5.1 is now committed.** `receptor_in_epithelium.jl` has
uncommitted modifications (the entire kinocilium feature). Commit it.

`Project.toml` / `Manifest.toml` are still untracked. They pin Makie 0.24.13 /
VoronoiFVM; worth tracking for reproducibility.

Run: `julia receptor_in_epithelium.jl` (~2.5 min pre-kinocilium; unknown with a
cilium, probably longer — see §6.10). Writes two figures to **fixed filenames**,
so switching species/settings overwrites the previous ones:

- `receptor_geometry.png` — meridian profile + apical zoom panel (new this session)
- `receptor_in_epithelium.png` — potential field, current arrows, axial profile

---

## 3. The model

Axisymmetric (r,z) steady conduction, `∇·(σ∇φ) = 0`, solved with VoronoiFVM on a
Triangulate mesh. One receptor cell on the symmetry axis, embedded in an epithelial
sheet, with baths above (lumen) and below (basal).

**Regions:** cytoplasm, apical membrane shell, basal membrane shell, lateral
"dielectric" shell, seawater, epithelium, and (new) ciliary passive shell + ciliary
transducing shell. Membranes are thin (0.1 µm) shells whose bulk resistivity is set
so the patch resistance equals the specified lumped value.

**Boundary conditions:**
- `z = z_lumen_ref = +25 µm`: Dirichlet, `V_lumen_ref = −100 µV`
- `z = z_ref = −20 µm`: Dirichlet, 0 V (ground, 5 µm below the basal epithelium)
- `r = 0` and `r = domain_radius`: unspecified ⇒ natural zero-flux. On the axis this
  is axisymmetry; at the outer edge it is the **periodic-array symmetry mid-plane**,
  i.e. the Wigner–Seitz unit cell of receptors spaced `cell_spacing` apart. This is
  why current is exactly vertical at x = ±domain_radius.

### Parameters (current)

| Parameter | Shark | Placozoan |
|---|---|---|
| Apical Ø / basal Ø | 5 / 10 µm (truncated cone) | 5 / 5 µm (cylinder) |
| Membrane patch Ø (inset by 0.5 µm bevel) | 4.0 / 9.0 µm | 4.0 / 4.0 µm |
| Cell height | 15 µm | 15 µm |
| Spacing → unit cell radius | 20 → 10 µm | 20 → 10 µm |
| R_apical / R_basal | 100 / 25 MΩ | same (not yet species-specific) |
| Epithelium (areal) | 10 kΩ·cm² | 15.77 Ω·cm² (matched, computed) |
| Kinocilium | Ø 0.5 µm × 5 µm | same geometry (not yet species-specific) |

Bulk: cytoplasm 40 Ω·cm, seawater 25 Ω·cm.

**Apical:basal area ratio is no longer a fixed cell property** — it is derived, and it
moves as the channel distribution is swept (§4.2):

| Configuration | Apical channel-bearing area | Ratio to basal |
|---|---|---|
| No kinocilium | 12.57 µm² | 0.198 |
| Cilium, no ciliary channels | 12.37 µm² (annulus) | 0.194 |
| Cilium, extent 0.5 / start 0.5 | 16.49 µm² | 0.259 |
| Cilium, extent 1.0 (whole shaft) | 20.42 µm² | 0.321 |

### Switches (top of script)

```julia
@enum SpeciesKind Shark Placozoan
const Species    = Shark   # Shark | Placozoan
const Epithelium = true    # false ⇒ transparent (seawater) for either species
const Kinocilium = true    # NEW

const transduction_channel_extent       = 0.5   # NEW
const transduction_channel_start_height = 0.5   # NEW
```

`@enum` rather than `Symbol` so a typo is a load-time error, not a silent fallthrough.

The Placozoan epithelium is **computed, not hardcoded**: it is matched to the cell's
own transcellular resistance `(R_a + R_b)·A_patch + ρ_cyto·H`, so the composite sheet
is electrically uniform and current stays vertical (verified: all arrows vertical and
equal length). Note a *transparent* sheet would **not** achieve this — the resistive
cell in a conductive surround still deflects current around itself.

---

## 4. The kinocilium (added 2026-07-26)

### 4.1 Geometry

`Kinocilium = true` puts a thin cylindrical extension of the apical membrane on the
symmetry axis: **Ø 0.5 µm, 5 µm long**, projecting into the lumen from z = 0 to
z = +5 µm. It is cytoplasm-cored, wrapped in the same 0.1 µm membrane shell as the
rest of the cell, and closed by a flat tip cap.

It **punches a hole in the flat apical patch**, which becomes the annulus
r ∈ [0.25, 2.0] µm. Nothing else about the cell changes.

Implementation, for whoever has to modify it:

- `receptor_profile` now optionally begins the meridian trace at the ciliary tip pole
  and walks down the shaft before crossing the apical plane. The inner
  (cytoplasm-side) trace is the same shape offset inward by one membrane thickness,
  with the **same shaft length** — it starts and ends one thickness lower.
- Transduction-band boundaries that fall strictly inside the shaft become extra
  vertices on **both** traces at **matching indices**, so each mesh partition facet is
  simply `inner_idx[k] → outer_idx[k]`. This is the trick that keeps the code short;
  don't break it by inserting vertices into only one trace.
- The apical rim is no longer at index 2 — `IDX_RIM_OUTER` / `IDX_RIM_INNER` are
  computed from the split count and checked by assertion at load.
- Each band of the shaft is its own mesh cell region. The tip cap is joined to the
  topmost band at the corner, so **the tip transduces iff the band reaches the top**,
  which is exactly the intended rule and requires no extra code.

### 4.2 Transduction-channel distribution — and the fixed-budget decision

Two knobs, both fractions of the shaft length:

- `transduction_channel_extent` ∈ [0,1] — what proportion of the ciliary membrane
  transduces (0 = none, 1 = all)
- `transduction_channel_start_height` ∈ [0,1] — where that band starts above the
  apical face (redundant when extent is 0 or 1)

e.g. extent 0.5 / start 0.25 ⇒ the middle half, z ∈ [1.25, 3.75] µm.

**`R_apical_total` is a FIXED BUDGET.** This was decided explicitly this session (my
first implementation had ciliary channels *adding* conductance in parallel, which was
wrong for the intended experiment). The 100 MΩ is the total resistance of the whole
channel-bearing apical membrane — flat annulus plus ciliary band together — so the
channel *density* is set by the combined area:

    ρ_apical_shell = R_apical_total · (A_flat + A_ciliary_band) / thickness

and the transducing ciliary bands take exactly the same resistivity. Moving channels
onto the cilium therefore **redistributes** the same conductance over more surface; it
does not add any. For extent 0.5 / start 0.5:

```
band area 4.123 µm² = 51.2% of the ciliary membrane, 25.0% of the 16.493 µm²
                      channel-bearing apical membrane
→ of the fixed 100 MΩ budget the cilium carries 25% of the conductance
  (400 MΩ alone); the flat annulus carries 75% (133.3 MΩ).  400 ∥ 133.3 = 100 MΩ.
```

**Why this matters methodologically:** with the budget fixed, the cell's total apical
resistance is invariant across every setting of the two knobs, so the apical/basal
voltage divider (§5.2) is invariant too. Any change in the result is therefore
attributable **purely to where the channels sit in the field**, not to a change in the
cell's input resistance. That is a clean experiment, and it is worth preserving that
property in any future variant.

Non-obvious consequences, both already in the code:

- `apical_area_ratio` and the apical effective specific resistance are now *derived*
  and move with the knobs (§3 table). Don't quote them as constants.
- `A_patch_cm2` (used only for the Placozoan matched-sheet calculation) was pinned to
  the apical **footprint** π·r_apical², not the membrane area, so the matched
  epithelium doesn't drift as the ciliary band is swept. It wants area *of
  epithelium*, which is a different thing from area *of membrane*.

### 4.3 What has and has not been verified

| | Status |
|---|---|
| Meridian geometry, all switch combinations | Rendered and eyeballed ✔ |
| Landmark-index assertions, area bookkeeping | Pass at load ✔ |
| Fixed-budget arithmetic (400 ∥ 133.3 = 100 MΩ) | Checked ✔ |
| **Mesh generation with a cilium** | **Never run ✘** |
| **PDE solve with a cilium** | **Never run ✘** |
| Diagnostics (`membrane_potential`) with a cilium | Code updated, never exercised ✘ |

The geometry preview was produced by evaluating the script only as far as the
meridian figure. §6.10 lists what is likely to break when the rest is run.

---

## 5. Analyses and conclusions

### 5.1 CRITICAL: the axisymmetric flux bug

`flux!` computed the axisymmetric weight as `edge.coord[1,1]` / `edge.coord[1,2]`.
`edge.coord` is the **full coordinate matrix**, so those index *global nodes 1 and 2* —
the same two numbers for every edge. Verified by probe: every edge reported
`coord[1,1]=0.0, coord[1,2]=1.0` while its own node radii varied.

`r_mid` was therefore a **constant**, which factors out of the whole system: the model
was solving the **planar** problem, not the axisymmetric one.

Correct form:
```julia
r_mid = (edge.coord[1, edge.node[1]] + edge.coord[1, edge.node[2]]) / 2
```

**Symptom:** a membrane disc's conductance scaled as `r` (a strip) instead of `r²`
(a disc), so `R_eff ∝ R_total × r`. Unequal apical/basal radii then broke the voltage
divider. Predicted vs measured pre-fix ratios:

| | R_a·r_a | R_b·r_b | Predicted | Measured (buggy) |
|---|---|---|---|---|
| Shark | 100×2.0 = 200 | 25×4.5 = 112.5 | 1.78 | 1.77 |
| Placozoan | 100×2.0 = 200 | 25×2.0 = 50 | 4.00 | 3.95 |

Placozoan looked correct only because its **equal radii made the error cancel**. Any
pre-fix result involving unequal radii is wrong.

**`isolated_receptor.jl` still contains this bug** (line 319, confirmed 2026-07-26).
Fix or delete it. This is a live trap.

### 5.2 The apical/basal split is set by the cell, not the epithelium

Once solved correctly, the apical share is the series divider

    δV_apical = δV_te × R_apical/(R_apical + R_basal) = 100/125 = 0.80

confirmed by the model (79.71 of 99.81 µV). It is **independent of the epithelium**,
of how much current flows, and of cell geometry. The epithelium controls how much of
the applied potential reaches the cell at all — not how it divides once there.

Because the ciliary channel budget is fixed (§4.2), **this stays true with a cilium**,
to the extent that the ciliary core resistance is negligible — which it is not (§8.2).

### 5.3 The epithelium saturates — the model is in the wrong regime

10 kΩ·cm² and 150 kΩ·cm² are indistinguishable, but transparent gives a **2.2× swing**
(−79.7 → −36.4 µV). This is saturation, not irrelevance.

The sheet's resistance only competes against the **series resistance of the rest of
the loop**. In the current configuration:

- seawater above: ρL/A = 2.5e5 × 25/(π·10²) ≈ 20 kΩ; below ≈ 4 kΩ → **R_access ≈ 24 kΩ**
- epithelium at 10 kΩ·cm² over the 236 µm² annulus ≈ **4.2 GΩ** (10⁵× larger)

Setting R_epi = R_access puts the **knee at ≈ 0.06 Ω·cm²** — barely above seawater's
0.0375. Everything from ~0.1 Ω·cm² upward is saturated. The Dirichlet planes are an
**ideal voltage source with zero impedance** sitting 25 µm above the sheet, and an
ideal source cannot be loaded down, so the shunt is free.

Real ampullae invert both impedances: a long canal in series (~10 cm of jelly at
~25 Ω·cm through a ~1 mm bore ⇒ R_canal ~ 10⁴–10⁵ Ω) and a large pooled epithelium in
parallel (~mm², ~10⁴ Ω). Those are **comparable**, i.e. the animal sits *at the knee*,
where epithelial resistance is decisive. *(Canal figures are my order-of-magnitude
estimates, not sourced — verify.)*

### 5.4 Correction: shunting does NOT divert current from the receptor

I initially claimed a "second job" for the tight epithelium: forcing current *through*
the receptor rather than between cells (98 % vs 0.016 % of transepithelial current).
**That claim was wrong as a functional argument**, and the reasoning that killed it is
worth preserving:

At fixed V_te the cell and the junctions are parallel branches across the same two
nodes, so

    I_cell = V_te / (R_apical + R_basal)

contains no junction term. Junctional current is *additional* current in parallel, not
current stolen from the cell. At fixed V_te a leaky sheet changes neither δV across the
apical membrane nor δI through it. Since CaV1.3 is **voltage**-gated, and the applied
field is a small perturbation on a resting operating point (δV_m → δP_open), the
current-fraction statistic has no consequence of its own.

The only route by which sheet conductance reaches the receptor is by loading a
finite-impedance source and pulling down V_te — which is §5.3 restated. **There is one
job, not two.** The word "deflected" implies a fixed current budget being stolen; there
isn't one.

### 5.5 What the high resistance actually buys: spatial sampling

    ΔV = E · L

A 10 cm canal in a 1 µV/cm gradient delivers ~10 µV to the epithelium; a bare 20 µm
cell in the same field sees ~2 nV — a **~5000× advantage**, purely geometric. This
works only if the canal wall is resistive enough that the pore potential survives the
trip (cable space constant λ = √(r_m/r_i)). The high resistance is not shaping the
local circuit; it is **making a long-baseline voltmeter possible**.

This is likely the dominant selective pressure, and it is **entirely outside the
current model's domain** — there is no canal.

Note the kinocilium is the *same argument at 10⁴× smaller scale* — a 5 µm baseline
instead of 10 cm. See §8.1 for why that scaling probably does not work in its favour.

### 5.6 Channel count and density (updated for the fixed budget)

At R_apical = 100 MΩ and 1 pS average channel conductance at rest:

    G = 1/100 MΩ = 10 nS  →  N = 10 nS / 1 pS = **10,000 channels**

(independent of area). Spreading them over more surface dilutes the density:

| Configuration | Area | Channels/µm² | Specific R |
|---|---|---|---|
| No kinocilium | 12.57 µm² | 800 | 12.6 Ω·cm² |
| Cilium, extent 0.5 / start 0.5 | 16.49 µm² | 606 | 16.5 Ω·cm² |
| Cilium, extent 1.0 | 20.42 µm² | 490 | 20.4 Ω·cm² |

So the cilium moves the density in the right direction but **does not resolve the
tension**: even full ciliary coverage is still ~2 orders of magnitude leakier than a
typical membrane (1–10 kΩ·cm²). Either the apical area, the 100 MΩ, or the 1 pS needs
revisiting — a 5 µm cilium is not enough surface to rescue it. (To reach 1 kΩ·cm² at
10,000 channels you would need 1000 µm² of channel-bearing membrane — ~60× the current
apical area, and ~3× the entire surface of the cell.)

Note also that raising R_apical improves the voltage divider (§5.2) but means *fewer*
open channels at rest — **gain and voltage-division pull in opposite directions**, and
that trade-off is probably where the interesting biology sits. TBD-1 and TBD-2 are the
machinery needed to make that trade-off quantitative.

---

## 6. Known limitations

1. **No canal.** The single most important omission — it is where the shark's
   specialisation lives (§5.3, §5.5).
2. **Ideal voltage source.** Dirichlet planes 25 µm above / 5 µm below give ~zero
   source impedance, so the model cannot exhibit the epithelium's value.
3. **Membrane resistances are not species-specific** — both use 100/25 MΩ.
4. **Purely resistive, steady-state.** No capacitance, so no frequency response; no
   active conductances, so no CaV1.3 gating, no negative-conductance amplification
   (Lu & Fishman 1994). This is now the binding constraint on the whole project —
   see TBD-1 and TBD-2.
5. **Axisymmetric unit cell** approximates a 2D array by an equal-radius disc; radius
   is taken as spacing/2 (nearest-neighbour half-distance) rather than equal-area.
6. **Bevel artefact.** The 0.5 µm bevel means the membrane patch is inset from the cell
   diameter, so the flat faces are Ø4/Ø9 not Ø5/Ø10. `A_patch_cm2` (used for the
   Placozoan match) uses `r_apical`, which is only the right footprint for a cylinder.
7. **Parameter provenance.** The 100/25 MΩ values come from an AI-generated summary;
   primary sources (Clusin & Bennett 1979; Waltman 1966) are unverified.
8. **NEW — the 0.1 µm membrane shell is now a first-order artefact.** The shell is a
   numerical device, ~14× a real 7 nm bilayer. That was harmless when it wrapped a
   2.5 µm-radius cell. It is **not** harmless on a 0.25 µm-radius cilium: it consumes
   40 % of the radius and **64 % of the cross-sectional area**, so the modelled
   cytoplasmic core is 0.15 µm rather than ~0.24 µm and its longitudinal resistance is
   inflated ~2.5×. See §8.2 — this directly biases the question being asked. Consider a
   thinner shell for the ciliary region, or a Robin/thin-layer boundary condition
   instead of a resolved shell.
9. **NEW — the kinocilium has no axoneme.** A real 9+2 axoneme plus its dynein and
   matrix fills much of the lumen and is not simply cytoplasm; the true core resistance
   is higher than even the geometric estimate. Also no rootlet, no basal body, and no
   distinction between kinocilium and stereovilli.
10. **NEW — the ciliary near-field is under-resolved.** `maxvol_seawater = 0.5 µm²` puts
    triangle edges at ~1 µm, i.e. **coarser than the cilium is wide**. The bath around
    the shaft will need local refinement or the ciliary field will be meaningless. The
    reentrant corner at the ciliary base and the 0.1 µm shell band (at
    `maxvol_shell = 0.002 µm²`, ~0.06 µm edges) are also a meshing risk that has not
    been tested.
11. **NEW — diagnostics assume a flat apical face.** `membrane_potential` has been
    extended to probe an annulus, but with channels spread up a cilium the outside
    potential varies along the channel-bearing surface, so *a single ΔV no longer
    characterises the apical membrane*. See §8.3.

---

## 7. TBD — open questions to pick up next

Recorded 2026-07-26 at the point the project was set down. Items 1–4 are the user's;
item 5 is mine (§8). *(The original list numbered two items "3"; renumbered here.)*

### TBD-1. Define the performance metrics properly

Given a microscopic change `dV` in the applied field, the key metrics of receptor
performance are:

- **`d(p_open)/dV`** — rate of change of transduction-channel open probability at the
  resting potential.
- **`(dI/dV)/I`** — fractional sensitivity of the transduction current to a change in
  the applied field at the resting potential.

Both are evaluated *at rest*, i.e. they are properties of the operating point, not of
the stimulus. Everything the model currently reports (ΔV across a patch) is only an
input to these. See §8.4 for analytic forms and a first estimate — including the
important fact that **the two metrics are maximised at different operating points.**

### TBD-2. Need a model of `p_open(V)` and `I(V)` per channel

The resistive model has no gating. A per-channel `p_open(V)` (Boltzmann or a
state model) and a single-channel `i(V)` (GHK or ohmic with a reversal potential) are
required before TBD-1 can be computed at all. This is the single biggest missing piece
of machinery in the project.

Decide also whether the channel model feeds back into the field solve (self-consistent:
conductance depends on local V, which depends on current, which depends on
conductance) or is applied post hoc as a small-signal readout of the solved field. The
post-hoc route is almost certainly right to start with, since the applied field is a
µV-scale perturbation on a mV-scale gating curve and the linearisation is excellent
(§8.4).

### TBD-3. Check the membrane biophysics of the transducing region

Verify how the membrane resistivity in the transducing region *should* be computed —
and more generally audit the membrane biophysics for things I may have got wrong or
not known to ask about. Specific items already visible:

- Is a fixed total `R_apical_total` spread at uniform density the right model, or
  should the density itself vary along the cilium?
- Does the resting resistance include a leak conductance distinct from the transduction
  channels? If so, only the transduction fraction should be redistributed.
- Surface charge / local ion concentrations in a 0.5 µm-diameter, possibly enclosed
  compartment — is bulk seawater resistivity even the right value adjacent to the
  ciliary membrane?
- The 0.1 µm shell artefact (§6.8) is a modelling decision that now needs a
  biophysical justification or replacement.
- Specific membrane capacitance will matter as soon as the model goes time-dependent,
  and the ciliary surface-to-volume ratio makes the cilium capacitively significant out
  of proportion to its area.

### TBD-4. Why *this* arrangement in sharks? Voltage probe or impedance matching?

The observed/evolved arrangement in sharks is transduction channels **clustered on the
proximal end of the cilium and across the apical face**. Why?

Two competing hypotheses to discriminate with the model:

- **Voltage probe** — the kinocilium samples the potential of the field *above* the
  apical face, giving the cell a longer baseline than the apical membrane alone
  (§5.5 at small scale).
- **Impedance matching** — the arrangement maximises the efficiency of the
  `dV → dI` conversion.

The fact that the kinocilium has been **retained** suggests it has an important role in
transduction, rather than being a vestige.

The model as built is designed exactly for this: sweep `transduction_channel_extent`
and `transduction_channel_start_height` at fixed apical budget and see which
distribution maximises the TBD-1 metrics. The observed arrangement (proximal cluster +
apical face) corresponds roughly to `extent ≈ 0.2–0.4, start = 0.0`. **If the model's
optimum lands there, that is a real result.** See §8.1–§8.2 for a prediction I would
make before running it.

### TBD-5. The placozoan pit

Placozoan **type 1 gland cells** are candidate model "ancestors" of electroreceptors,
expressing **CaV1.3** channels on their apical faces. In these cells the kinocilium
sits **in a pit** on the apical face, with sensory transduction channels (but *not*
CaV1.3) concentrated on the **pit walls and the lower portion of the kinocilium**.

Questions: what is the effect of the pit on electric field transduction (and on the
kinocilium) if type 1 gland cells expressed CaV1.3 there?

Note this is a strikingly similar *topology* to the shark arrangement (channels
proximal on the cilium) but with an added confining compartment. The pit is
straightforward to add to this axisymmetric geometry — an annular depression at z = 0
around the ciliary base — and doing so would let the shark and placozoan arrangements be
compared in one framework. See §8.5 for an estimate of whether a pit at this scale can
do anything electrically at all.

---

## 8. My own comments (TBD-5 in the original list)

These are analyses and order-of-magnitude estimates made while building the geometry.
**None of them has been checked against the solver** — several are predictions
specifically so that running the model can falsify them.

### 8.1 The probe hypothesis should give almost nothing *in the current configuration*

If the kinocilium is a voltage probe, its value is the potential difference between the
lumen at the tip and the lumen at the apical face. But the existing solved results show
the apical bath varies by only **~0.2–0.5 µV across the entire apical half-space** at
100 µV drive (this is why the plot needs a log colour scale up there, §9). Almost the
whole drop is taken by the epithelium and the cell.

So a 5 µm probe in a nearly equipotential bath should buy very little — I would predict
a **sub-percent** effect from moving channels up the shaft, on probe grounds alone.

**This is a prediction, and it is also a warning about the setup rather than the
biology.** The bath is nearly equipotential *because* the model has an ideal voltage
source and no canal (§5.3, limitation 2). A configuration where the lumen carries a real
gradient — a canal, or a finite-impedance source — could make the probe mechanism
matter a great deal. If the kinocilium sweep is run in the current saturated regime and
shows nothing, **that is not evidence against the probe hypothesis**; it is the same
regime error as §5.3. I would add the series source impedance *before* interpreting any
ciliary result.

### 8.2 The ciliary core resistance is NOT negligible — and it predicts proximal clustering

This is the estimate I think is most worth checking, because it favours the
impedance-matching hypothesis and it independently predicts the observed arrangement.

The cytoplasmic core of the cilium is a very thin, very long conductor in series
between distal channels and the cell body:

    ρ_cyto = 40 Ω·cm = 4×10⁵ Ω·µm
    core radius (as modelled) = r_kino − t = 0.15 µm  →  A = 0.0707 µm²
    R_core(full 5 µm) = ρL/A = 4×10⁵ × 5 / 0.0707 ≈ 2.8×10⁷ Ω ≈ **28 MΩ**

That is **28 % of the entire 100 MΩ apical budget**, in series with any channel at the
tip. With the more realistic ~0.24 µm core implied by a 7 nm bilayer (§6.8):

    A = 0.181 µm²  →  R_core ≈ 1.1×10⁷ Ω ≈ **11 MΩ**   (still ~11 % of the budget)

and an axoneme (§6.9) pushes it back up. Either way it is a first-order term, not a
correction.

**The consequence:** a transduction channel at height h is separated from the soma by
~`R_core·(h/L)`, so distal channels suffer a divider that attenuates their contribution
to the somatic signal, and their own local transmembrane δV is reduced by the IR drop of
the current the *more proximal* channels are already driving through the core.
Sensitivity per channel should therefore **fall monotonically with height**, which is
precisely the observed arrangement: **channels clustered proximally on the cilium and on
the apical face**.

If that is right, the answer to TBD-4 is closer to *impedance matching* than *voltage
probe* — but with a specific mechanism: not matching in the maximum-power-transfer
sense, but **minimising the series access resistance between the transducer and the
cell body**, subject to whatever non-electrical constraint requires a cilium to exist at
all. It would also mean the kinocilium is retained for reasons that are **not primarily
electrical** (developmental, structural, ciliary signalling, positioning in the pit or
canal lumen), with the channel distribution being the electrical *compromise* — the
cell putting its transducers where the cilium costs it least.

**Falsifiable:** the model should show sensitivity declining with `start_height` at
fixed `extent`, with a scale set by R_core. If it instead shows a distal optimum, the
probe mechanism is winning and §8.1 is wrong. Either result is informative. Note the
0.1 µm shell inflates R_core ~2.5×, so **fix §6.8 before quantifying this** or the
effect size will be overstated.

### 8.3 A single ΔV no longer characterises the apical membrane

Once channels are spread over a surface at varying potential, the right output is an
integral, not a number:

    I_apical = ∫ g_specific · [φ_out(s) − φ_in(s)] dA

over the channel-bearing surface, and for TBD-1 the local `dp/dV` must be evaluated
*pointwise* and then integrated — `p(1−p)` is nonlinear, so the integral of the response
is **not** the response at the average potential. The existing `membrane_potential`
diagnostic reports a patch average and will quietly mislead here. Recommend replacing
it with a surface integral over the tagged apical + ciliary-channel facets, which also
gives the total transduction current directly. This should be built **before** the
parameter sweep, not after.

### 8.4 First cut at the TBD-1 metrics

With Boltzmann gating `p = 1/(1 + exp(−(V − V½)/k))`:

    dp/dV     = p(1 − p)/k                     — maximal at p = ½, value 1/(4k)
    (dI/dV)/I = (dp/dV)/p + (di/dV)/i
              ≈ (1 − p)/k                      — maximal as p → 0

**These two peak at different operating points.** Absolute sensitivity `dI/dV` is
greatest at V½ (half-activated); *fractional* sensitivity is greatest at the **foot** of
the activation curve. Which one the animal should optimise depends on what the
downstream synapse is limited by, and that is a real question, not a detail. If the
limit is channel-gating shot noise, neither is the answer:

    signal ∝ N·p(1−p)·δV/k ,  noise ∝ √(N p(1−p))
    SNR = √(N p(1−p)) · δV/k        — maximal at p = ½

Putting numbers in, with k ≈ 5 mV (CaV1.3-ish), N = 10,000 (§5.6), and the model's
δV_apical ≈ 80 µV:

    δV/k        ≈ 0.016          → ~1.6 % modulation of p_open
    SNR(p = ½)  ≈ √2500 × 0.016  ≈ **0.8 per independent sample**

Order-unity single-sample SNR is a satisfying place to land — it says the receptor is
operating right at the point where integration time and channel number, not the field
physics, set the detection limit. It also means N, k and the gating kinetics matter as
much as any of the geometry in this model. **Treat these numbers as sketches** (k, p at
rest, and the 1 pS are all unverified), but the *structure* of the argument should
survive.

### 8.5 Can a pit do anything electrically at this scale? Probably not on its own

For TBD-5, before modelling: the spreading (access) resistance of a circular mouth of
radius a into a half-space is `ρ/(4a)`, and a cylindrical pit of depth d adds
`ρd/(πa²)`. In seawater (ρ = 2.5×10⁵ Ω·µm):

    a = 0.5 µm mouth          → ρ/(4a) ≈ 1.25×10⁵ Ω  ≈ 125 kΩ
    plus 1 µm of depth        → ρd/(πa²) ≈ 3.2×10⁵ Ω

Against the ~400 MΩ of the channels draining into it, that is a divider of ~10⁻³: the
pit potential would sit within ~0.1 % of bulk. **A micron-scale open pit is not an
electrical device.** To reach a pit resistance of order the membrane's 100 MΩ you need
`d/a² ≈ 1250 µm⁻¹` — e.g. a 0.5 µm bore about **300 µm deep**.

Which is, of course, **a canal**. That comparison seems to me the most interesting thing
in this whole set of notes: the ampullary canal and the placozoan pit may be the same
device at the two ends of a scaling series, and the shark's is long enough to work as a
voltmeter baseline (§5.5) while the placozoan's is not. If so, the pit's role in
Placozoa is probably *not* electrical — chemical confinement, mechanical protection, or
simply where the cilium is anchored — and the interesting question becomes what changed
to make elongation pay.

Worth checking whether the pit is **sealed by tight junctions**, since a pit whose walls
are tight and whose mouth is narrow is a different circuit entirely, and that is the
version worth modelling. If type 1 gland cells did express CaV1.3 in the pit, the pit
would become a shared extracellular node coupling all the channels on its walls to each
other through the mouth resistance — a local feedback loop, and a plausible substrate
for the negative-conductance amplification already flagged in limitation 4
(Lu & Fishman 1994). That is the mechanism I would look for first.

### 8.6 Smaller observations

- The fixed-budget design (§4.2) is worth keeping in any future variant precisely
  because it makes the sweep a *pure geometry experiment*. If you later want to ask
  "what if the cilium adds channels", make that a separate explicit switch rather than
  changing the budget semantics — otherwise old results become uninterpretable.
- The Placozoan matched-epithelium calculation was never intended to cope with a
  kinocilium. `Kinocilium = true` with `Species = Placozoan` currently runs, but the
  match is computed from the apical footprint and ignores the cilium entirely. For
  TBD-5 that will need revisiting — and the pit changes the footprint too.
- Everything about the kinocilium is currently species-independent. Given TBD-4 and
  TBD-5 describe *different* ciliary arrangements in the two animals, the ciliary
  parameters probably want to move into the per-species block alongside the cell
  diameters.

---

## 9. Suggested next steps

Ordered by value, with the new work folded in:

1. **Commit** the kinocilium work, and **fix or delete `isolated_receptor.jl`** (§5.1).
2. **Run the mesh and solve with `Kinocilium = true`** — nothing downstream of the
   geometry has ever executed (§4.3). Expect to have to refine the bath around the
   shaft (§6.10) before the result means anything.
3. **Replace the patch-average diagnostic with a surface integral** over the apical +
   ciliary-channel facets (§8.3). This is prerequisite to any sweep.
4. **Add a canal / series source impedance** — a Robin boundary or an explicit canal
   segment above the lumen plane. Still the highest-value *physics* change: it moves the
   model into the regime where epithelial resistance matters, lets you sweep
   `R_epithelium_areal` to trace the knee, and — new argument — is probably required
   before any ciliary result can be interpreted at all (§8.1).
5. **Build the channel model** (TBD-2), then the metrics (TBD-1). Without these the
   model cannot express what "better" means.
6. **Sweep `transduction_channel_extent` × `transduction_channel_start_height`** and
   test the §8.2 prediction against the observed shark arrangement (TBD-4).
7. **Add the pit** (TBD-5), ideally after checking §8.5's estimate — if it holds, the
   interesting version is a *sealed* pit, not an open one.
8. **Species-specific membrane resistances and ciliary geometry**, once sourced.
9. **Verify the primary literature** behind the 100/25 MΩ split (§6.7).
10. Longer term: membrane capacitance (frequency response) and an active CaV1.3
    conductance, which is where transduction and amplification actually happen.

---

## 10. Practical gotchas

- **Two sources of truth.** Colour knobs are `const`s (`APICAL_SCALE`, `APICAL_DECADES`,
  …) that serve as `plot_rz_field`'s keyword defaults; the call site passes nothing.
  Do not also pass them at the call site — an explicit keyword silently overrides the
  const, which has already cost one debugging session.
- **Landmark indices are computed, not literal.** With a kinocilium the apical rim is no
  longer `profile[2]`. Use `IDX_RIM_OUTER` / `IDX_RIM_INNER`; the assertions after the
  profile build will catch it if you break them.
- **Matching vertices in the two traces.** Ciliary band boundaries must be inserted into
  *both* the outer and inner profiles so partition facets stay horizontal and index-
  aligned (§4.1). Adding a vertex to only one trace will produce a mesh that builds but
  is subtly wrong.
- **Plot pipeline details** (all deliberate, don't "simplify" them away):
  - Grid sampling **rasterises each triangle** (O(grid), zero nearest-node fallbacks).
    The earlier nearest-node search caused triangular shading artefacts.
  - Conductivity is smoothed as **resistivity (harmonic mean)** before forming J.
    Arithmetic smoothing fabricates huge false currents at the sub-grid-thin membranes.
  - Colour scale **splits at z = 0**: linear below, log of (φ − V_lumen) above. The
    apical variation is ~0.2–0.5 µV out of 100 µV, so a single linear scale washes it
    out; log is correct *there* because u ~ 1/distance spans decades. **The cilium now
    lives entirely inside that log-scaled region** — check the scale still reads well
    with a 0.5 µm structure in it.
  - Bulk mesh (`maxvol_seawater`) must scale with domain size — coarse elements make
    the FE gradient change in visible steps. It is now also **too coarse for the
    cilium** (§6.10).
- **Julia syntax trap:** `\` is not a line continuation. `@assert cond "msg"` across two
  lines must be written `@assert(cond, "msg")`. Cost a run this session.
- Figure filenames are fixed; switching species or channel settings overwrites both
  `receptor_geometry.png` and `receptor_in_epithelium.png`.
