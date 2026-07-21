# Evolution of Electroreceptors — Project Notes

Handover notes, written 2026-07-21. Summarises the state of the model, the results
so far, and the reasoning behind them. Many details are still missing; this is a
working model, not a finished one.

---

## 1. Purpose

Model and understand the **evolution of electroreceptors** by comparing a derived,
highly specialised receptor (shark ampulla of Lorenzini) with a putatively simple /
ancestral condition (Placozoan). The immediate question the model is being used to
probe: *what does the highly resistive ampullary epithelium actually buy the shark,
and what is the minimal arrangement that works?*

The comparative framing is deliberate — the same solver runs both species via a
switch, so differences are attributable to specific parameters rather than to
different codebases.

---

## 2. Repository state

| File | Status |
|---|---|
| `receptor_in_epithelium.jl` | **Primary model.** Species switch, epithelium, plotting. |
| `isolated_receptor.jl` | Superseded — reproduced by `Epithelium = false`. **Contains a known bug (§6.1).** |
| `Apical-basal resistance estimates by Gemini.md` | Source of the 100/25 MΩ membrane values. **AI-generated; primary sources unverified.** |
| `geometry.jl`, `hello.jl` | Scratch, not part of the model. |

Git: last commit `450a805`. **There is an uncommitted critical fix** in
`receptor_in_epithelium.jl` (the axisymmetric flux fix, §6.1) — commit it early.

`Project.toml` / `Manifest.toml` are untracked. They pin Makie 0.24.13 / VoronoiFVM;
worth tracking for reproducibility.

Run: `julia receptor_in_epithelium.jl` (~2.5 min). Writes `receptor_in_epithelium.png`
to a **fixed filename**, so switching species overwrites the previous figure.

---

## 3. The model

Axisymmetric (r,z) steady conduction, `∇·(σ∇φ) = 0`, solved with VoronoiFVM on a
Triangulate mesh. One receptor cell on the symmetry axis, embedded in an epithelial
sheet, with baths above (lumen) and below (basal).

**Regions:** cytoplasm, apical membrane shell, basal membrane shell, lateral
"dielectric" shell, seawater, epithelium. Membranes are thin (0.1 µm) shells whose
bulk resistivity is set so the patch resistance equals the specified lumped value.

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
| Apical:basal area ratio | 0.198 | 1.0 |
| Cell height | 15 µm | 15 µm |
| Spacing → unit cell radius | 20 → 10 µm | 20 → 10 µm |
| R_apical / R_basal | 100 / 25 MΩ | same (not yet species-specific) |
| Epithelium (areal) | 10 kΩ·cm² | 15.77 Ω·cm² (matched, computed) |

Bulk: cytoplasm 40 Ω·cm, seawater 25 Ω·cm.

### Switches (top of script)

```julia
@enum SpeciesKind Shark Placozoan
const Species    = Shark   # Shark | Placozoan
const Epithelium = true    # false ⇒ transparent (seawater) for either species
```

`@enum` rather than `Symbol` so a typo is a load-time error, not a silent fallthrough.

The Placozoan epithelium is **computed, not hardcoded**: it is matched to the cell's
own transcellular resistance `(R_a + R_b)·A_patch + ρ_cyto·H`, so the composite sheet
is electrically uniform and current stays vertical (verified: all arrows vertical and
equal length). Note a *transparent* sheet would **not** achieve this — the resistive
cell in a conductive surround still deflects current around itself.

---

## 4. Results (all post-fix, see §6.1)

| Config | Apical ΔV | Basal ΔV | Ratio | Capture |
|---|---|---|---|---|
| Shark, epithelium 10 kΩ·cm² | −79.71 µV | +20.10 µV | 3.97 | −99.81 µV |
| Shark, epithelium 150 kΩ·cm² | −79.7 µV | +20.1 µV | 3.97 | −99.8 µV |
| Shark, transparent | **−36.35 µV** | +10.57 µV | 3.44 | −46.92 µV |
| Placozoan, matched | −78.98 µV | +20.29 µV | 3.89 | −99.27 µV |

"Capture" = apicalΔV − basalΔV = the potential difference across the cell, i.e. how
much of the applied 100 µV survives to reach the receptor.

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

**`isolated_receptor.jl` still contains this bug** (line 319). Fix or delete it.

### 5.2 The apical/basal split is set by the cell, not the epithelium

Once solved correctly, the apical share is the series divider

    δV_apical = δV_te × R_apical/(R_apical + R_basal) = 100/125 = 0.80

confirmed by the model (79.71 of 99.81 µV). It is **independent of the epithelium**,
of how much current flows, and of cell geometry. The epithelium controls how much of
the applied potential reaches the cell at all — not how it divides once there.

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

### 5.6 Channel count and density

At R_apical = 100 MΩ and 1 pS average channel conductance at rest:

    G = 1/100 MΩ = 10 nS  →  N = 10 nS / 1 pS = **10,000 channels**

(independent of area). Over the current apical patch (π·2² = 12.57 µm²) that is
**~800 channels/µm²**, equivalent to a specific resistance of **12.6 Ω·cm²**.

Still ~2 orders of magnitude leakier than a typical membrane (1–10 kΩ·cm²), though far
better than the earlier small-apical geometry (7,074/µm², 1.4 Ω·cm²). Flagged as an
unresolved tension: either the apical area, the 100 MΩ, or the 1 pS needs revisiting.
Note also that raising R_apical improves the voltage divider (§5.2) but means *fewer*
open channels at rest — **gain and voltage-division pull in opposite directions**, and
that trade-off is probably where the interesting biology sits.

---

## 6. Known limitations

1. **No canal.** The single most important omission — it is where the shark's
   specialisation lives (§5.3, §5.5).
2. **Ideal voltage source.** Dirichlet planes 25 µm above / 5 µm below give ~zero
   source impedance, so the model cannot exhibit the epithelium's value.
3. **Membrane resistances are not species-specific** — both use 100/25 MΩ.
4. **Purely resistive, steady-state.** No capacitance, so no frequency response; no
   active conductances, so no CaV1.3 gating, no negative-conductance amplification
   (Lu & Fishman 1994).
5. **Axisymmetric unit cell** approximates a 2D array by an equal-radius disc; radius
   is taken as spacing/2 (nearest-neighbour half-distance) rather than equal-area.
6. **Bevel artefact.** The 0.5 µm bevel means the membrane patch is inset from the cell
   diameter, so the flat faces are Ø4/Ø9 not Ø5/Ø10. `A_patch_cm2` (used for the
   Placozoan match) uses `r_apical`, which is only the right footprint for a cylinder.
7. **Parameter provenance.** The 100/25 MΩ values come from an AI-generated summary;
   primary sources (Clusin & Bennett 1979; Waltman 1966) are unverified.

---

## 7. Suggested next steps

1. **Commit the flux fix** and fix or delete `isolated_receptor.jl`.
2. **Add a canal / series source impedance** — a Robin boundary or an explicit canal
   segment above the lumen plane. This is the highest-value change: it moves the model
   into the regime where epithelial resistance matters, and lets you sweep
   `R_epithelium_areal` to trace the knee and ask *what canal length makes 10 kΩ·cm²
   optimal*.
3. **Species-specific membrane resistances**, once sourced.
4. **Verify the primary literature** behind the 100/25 MΩ split.
5. Longer term: add membrane capacitance (frequency response) and a CaV1.3
   conductance, which is where transduction and amplification actually happen.

---

## 8. Practical gotchas

- **Two sources of truth.** Colour knobs are `const`s (`APICAL_SCALE`, `APICAL_DECADES`,
  …) that serve as `plot_rz_field`'s keyword defaults; the call site passes nothing.
  Do not also pass them at the call site — an explicit keyword silently overrides the
  const, which has already cost one debugging session.
- **Plot pipeline details** (all deliberate, don't "simplify" them away):
  - Grid sampling **rasterises each triangle** (O(grid), zero nearest-node fallbacks).
    The earlier nearest-node search caused triangular shading artefacts.
  - Conductivity is smoothed as **resistivity (harmonic mean)** before forming J.
    Arithmetic smoothing fabricates huge false currents at the sub-grid-thin membranes.
  - Colour scale **splits at z = 0**: linear below, log of (φ − V_lumen) above. The
    apical variation is ~0.2–0.5 µV out of 100 µV, so a single linear scale washes it
    out; log is correct *there* because u ~ 1/distance spans decades.
  - Bulk mesh (`maxvol_seawater`) must scale with domain size — coarse elements make
    the FE gradient change in visible steps.
- Figure filename is fixed; switching species overwrites it.
