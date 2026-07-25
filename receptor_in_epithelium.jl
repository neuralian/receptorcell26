import Pkg
Pkg.activate(@__DIR__)

using GLMakie
using GeometryBasics
using ExtendableGrids
using SimplexGridFactory
using Triangulate
using VoronoiFVM

# ══════════════════════════════════════════════════════════════════════════════
# GLOBAL SWITCHES — set these two; everything else follows
# ══════════════════════════════════════════════════════════════════════════════
# An @enum (rather than a Symbol) so that a mistyped species is a load-time error
# instead of silently falling through to the default branch.
@enum SpeciesKind Shark Placozoan

const Species    = Shark    # Shark | Placozoan
const Epithelium = true     # true  → sheet carries the species' areal resistance
                            # false → sheet is transparent (plain seawater)
const Kinocilium = true     # true  → a kinocilium rises from the apical membrane
                            #         on the axis (r = 0) into the lumen
                            # false → bare flat apical membrane (as before)

# Resulting epithelium (resolved in the "Active epithelium" block below):
#   Epithelium=false → transparent (plain seawater), either species
#   Shark     + true → shark_epithelial_resistance      (10 kΩ·cm², a tight sheet)
#   Placozoan + true → placozoan_epithelium_resistance  (MATCHED to the cell's own
#                      transcellular resistance, so the sheet is electrically
#                      uniform: current is neither drawn into nor deflected around
#                      the receptor, and J stays vertical)
#
# Species currently switches cell geometry and the epithelium; future versions
# will also switch the membrane resistances.

# ── Geometry constants (all lengths in μm) ────────────────────────────────────
# Cell shape is species-specific:
#   Shark     — flask / truncated cone, 5 μm apical widening to 10 μm basal
#   Placozoan — cylinder, 5 μm at both ends
#
# The cell is embedded in an EPITHELIUM: a sheet filling the annulus around the
# cell between z = -H (basal) and z = 0 (apical), from the cell's lateral surface
# out to the edge of the scene.  It stands in for the surrounding epithelial cells
# / tight junctions.  For the shark it is highly resistive and so funnels the
# applied transepithelial current through the receptor; for Placozoa it is matched
# to the cell, so the current stays uniform and vertical.
const receptor_height   = 15.0
const bevel_radius      = 0.5
const n_bevel           = 8

const H = receptor_height

const apical_diameter = Species == Shark ?  5.0 : 5.0     # μm
const basal_diameter  = Species == Shark ? 10.0 : 5.0     # μm

const R_top    = apical_diameter / 2      # outer radius, apical (top) end
const R_bottom = basal_diameter  / 2      # outer radius, basal (bottom) end
const r_apical = R_top    - bevel_radius  # flat apical membrane patch radius
const r_basal  = R_bottom - bevel_radius  # flat basal  membrane patch radius

const R_mid    = (R_top + R_bottom) / 2   # lateral-wall radius at mid-height (seeding)

# ── Kinocilium (Kinocilium = true) ────────────────────────────────────────────
# A thin cylindrical extension of the apical membrane, standing on the symmetry
# axis and projecting into the lumen: cytoplasm core, wrapped in a membrane shell
# of the same `membrane_thickness` as the rest of the cell, closed by a flat tip
# membrane.  It PUNCHES A HOLE in the flat apical patch, which becomes the annulus
# r ∈ [r_kino, r_apical]; the ciliary wall and tip are their own surface regions
# (`:kino_lateral`, `:kino_tip`) and their own mesh cell region, so their membrane
# resistivity is an independent knob.
const kino_diameter = 0.5      # μm  outer diameter of the ciliary shaft
const kino_length   = 5.0      # μm  height above the apical membrane plane (z = 0)
const r_kino        = kino_diameter / 2            # outer radius, 0.25 μm
const kino_hole     = Kinocilium ? r_kino : 0.0    # radius removed from the flat patch

# ── Transduction-channel distribution on the kinocilium ───────────────────────
# The ciliary membrane carries ONE band of transduction channels, specified as
# fractions of the shaft length:
#   transduction_channel_extent        what proportion of the ciliary membrane
#                                      transduces (0 = none, 1 = all of it)
#   transduction_channel_start_height  how far above the apical face that band
#                                      begins — redundant when the extent is 0 or 1
# e.g. extent 0.5 with start 0.25 → the middle half, z ∈ [0.25, 0.75]·kino_length.
#
# Inside the band the ciliary membrane has the same conductance PER UNIT AREA as the
# flat apical face; outside it, the same as the cell's lateral wall (insulating).
# Since the shell thickness is uniform, "same conductance per unit area" is simply
# "same resistivity", so each band is a mesh cell region carrying either
# rho_apical_shell or rho_dielectric_shell — see the shell resistivities below.
#
# R_apical_total is a FIXED BUDGET: it is the total resistance of the whole
# channel-bearing apical membrane, flat annulus plus ciliary band together.  So the
# channel density is set by the COMBINED area — moving channels out onto the cilium
# redistributes the same conductance over a larger surface rather than adding to it,
# and the cell's total apical resistance stays R_apical_total for every setting of
# the two knobs below.  What changes is WHERE that conductance sits in the field.
const transduction_channel_extent       = 0.5
const transduction_channel_start_height = 0.5

@assert 0 <= transduction_channel_extent <= 1 "extent is a proportion, in [0,1]"
@assert 0 <= transduction_channel_start_height <= 1 "start height is a fraction, in [0,1]"
@assert(transduction_channel_start_height + transduction_channel_extent <= 1 + 1e-12,
        "channel band runs past the ciliary tip")

const kino_zone_lo = transduction_channel_start_height * kino_length
const kino_zone_hi = (transduction_channel_start_height +
                      transduction_channel_extent) * kino_length
const kino_has_channels   = Kinocilium && transduction_channel_extent > 0
# The tip cap transduces iff the band reaches the top of the shaft.
const kino_tip_transduces = kino_has_channels && kino_zone_hi >= kino_length - 1e-9

in_channel_zone(z) = kino_has_channels &&
                     kino_zone_lo - 1e-9 <= z <= kino_zone_hi + 1e-9

# Band boundaries that fall strictly INSIDE the shaft become extra vertices on the
# ciliary wall, listed top-down to match the direction the profile is traced.
const kino_wall_splits = kino_has_channels ?
    sort(filter(z -> 1e-9 < z < kino_length - 1e-9, [kino_zone_lo, kino_zone_hi]);
         rev = true) : Float64[]
const N_KINO_SPLITS = length(kino_wall_splits)
# Bands of the shaft, bottom-up: [0, …splits…, kino_length].  One mesh cell region
# each, transducing or not according to the midpoint.
const kino_band_edges = Kinocilium ? [0.0; reverse(kino_wall_splits); kino_length] :
                                     Float64[]

# ── Membrane patch areas ──────────────────────────────────────────────────────
# The channel-bearing apical membrane is the flat annulus (the cilium punches a hole
# in the disc) PLUS the transducing band of the ciliary surface — wall band, and the
# tip cap when the band reaches the top.  `area_apical_um2` is that combined area:
# it is what the fixed R_apical_total budget is spread over, so it — not the flat
# patch alone — sets the channel density and hence the apical shell resistivity.
const area_apical_flat_um2 = π * (r_apical^2 - kino_hole^2)
const area_kino_wall_um2   = Kinocilium ? 2π * r_kino * kino_length : 0.0
const area_kino_tip_um2    = Kinocilium ? π * r_kino^2 : 0.0
const area_kino_band_um2   = kino_has_channels ?
    2π * r_kino * (kino_zone_hi - kino_zone_lo) +
    (kino_tip_transduces ? area_kino_tip_um2 : 0.0) : 0.0

const area_apical_um2 = area_apical_flat_um2 + area_kino_band_um2
const area_basal_um2  = π * r_basal^2

# Derived (this used to be the input): area(apical) / area(basal)
const apical_area_ratio = area_apical_um2 / area_basal_um2

@assert 0 < bevel_radius < R_top "bevel_radius must be in (0, R_top)"
@assert 2 * bevel_radius < H "bevel_radius too large relative to receptor_height"
@assert 0 < r_apical <= r_basal "apical patch must not be wider than the basal patch"
@assert kino_hole < r_apical "kinocilium must be narrower than the flat apical patch"
@assert !Kinocilium || kino_length > 0 "kinocilium length must be positive"

# ── Surface region tags ───────────────────────────────────────────────────────
const REGION_NAMES = [
    :kino_tip,
    :kino_channel,
    :kino_lateral,
    :apical_membrane,
    :apical_cap,
    :apical_bevel,
    :lateral,
    :basal_bevel,
    :basal_cap,
    :basal_membrane,
]
const REGION_COLORS = Dict(
    :kino_tip        => :darkviolet,
    :kino_channel    => :magenta,
    :kino_lateral    => :mediumseagreen,
    :apical_membrane => :crimson,
    :apical_cap      => :peachpuff,
    :apical_bevel    => :gray70,
    :lateral         => :steelblue,
    :basal_bevel     => :gray70,
    :basal_cap       => :peachpuff,
    :basal_membrane  => :orange,
)
region_id(tag::Symbol) = findfirst(==(tag), REGION_NAMES)

# ── Membrane electrical parameters ────────────────────────────────────────────
# Lumped total resistance across each flat membrane patch.
const R_apical_total = 100.0e6  # Ω  (100 MΩ)
const R_basal_total  = 25.0e6   # Ω  (25 MΩ)

# Conductance per unit area of a patch of total resistance R_total and area A.
# Led by AREA (not radius) because the kinocilium turns the apical patch into an
# annulus — a radius alone no longer determines the area.
membrane_conductance(R_total, area) = 1 / (R_total * area)

function membrane_parameters(area_apical, area_basal)
    g_apical = membrane_conductance(R_apical_total, area_apical)
    g_basal  = membrane_conductance(R_basal_total,  area_basal)
    @assert isapprox(1 / (g_apical * area_apical), R_apical_total; rtol = 1e-9)
    @assert isapprox(1 / (g_basal  * area_basal),  R_basal_total;  rtol = 1e-9)
    effective_specific_R_apical = R_apical_total * area_apical / 1e8
    effective_specific_R_basal  = R_basal_total  * area_basal  / 1e8
    return (; g_apical, g_basal, area_apical, area_basal,
              effective_specific_R_apical, effective_specific_R_basal)
end

# ── Applied field / domain ────────────────────────────────────────────────────
# Ground (0 V) reference plane, `z_ref_depth` below the BASAL face of the
# epithelium (which sits at z = -H).  The solved/plotted domain runs from this
# plane up to the upper voltage reference plane at z = z_lumen_ref.
const z_ref_depth   = 5.0
const z_ref         = -H - z_ref_depth     # = -20 μm  (ground/basal reference plane)
const z_lumen_ref   = 25.0                 #           (lumen reference plane)
const V_lumen_ref   = -100e-6    # V, negative → E field points +z

# Receptors tile the epithelium, so model ONE cell of a periodic array rather than
# an isolated cell in an unbounded sheet.  This is an axisymmetric model, so a true
# Cartesian row of cells cannot be represented exactly; the standard equivalent is
# the unit-cell (Wigner–Seitz) approximation — replace the polygonal tile by a disc
# of the same area, so each cell owns a disc of radius cell_spacing/2.  By symmetry
# no current crosses the mid-plane between neighbours, i.e. J_r = 0 at
# r = domain_radius.  That is exactly the natural (zero-flux) condition the lateral
# boundary already carries — see `bcondition!` — so J is purely vertical there.
const cell_spacing  = 20.0                 # centre-to-centre receptor spacing (μm)
const domain_radius = cell_spacing / 2     # x ∈ [-10, +10] μm

# ── Bulk resistivities ────────────────────────────────────────────────────────
const rho_cytoplasm_Ωcm = 40.0
const rho_seawater_Ωcm  = 25.0
const CM_TO_UM           = 1.0e4
const rho_cytoplasm  = rho_cytoplasm_Ωcm * CM_TO_UM
const rho_seawater   = rho_seawater_Ωcm  * CM_TO_UM
const sigma_cytoplasm = 1 / rho_cytoplasm
const sigma_seawater  = 1 / rho_seawater

# ── Epithelium resistance — THE barrier knob ──────────────────────────────────
# Epithelia are characterised by their AREAL (transepithelial) resistance in
# Ω·cm², so that is the natural unit to specify.  The bulk resistivity the solver
# needs follows from the sheet thickness (the slab spans z = -H … 0):
#     ρ [Ω·cm] = R_areal [Ω·cm²] / thickness [cm]
#
# Named values to swap between:
const shark_epithelial_resistance = 1.0e4   # Ω·cm²  elasmobranch epithelium, 10 kΩ·cm²
const insulating_epithelium       = 1.5e5   # Ω·cm²  near-perfect barrier (former default)
const transparent_epithelium      = rho_seawater_Ωcm * (H / CM_TO_UM)   # Ω·cm² ≡ seawater

# Placozoan: sheet MATCHED to the receptor's own transcellular resistance, so the
# composite epithelium is electrically uniform — no conductivity contrast, hence
# no current drawn into or deflected around the cell, and J stays vertical.
# Referred to the cell footprint: (R_apical + R_basal)·A_patch + ρ_cyto·H.
# (The cell's insulating lateral wall blocks radial current, so matching the
# *total* column resistance is what makes the current uniform, even though the
# potential profile down a cell column differs from one down the sheet.)
# The cell's apical FOOTPRINT (not its membrane area): what a column of the sheet has
# to match is the resistance of a column of cell, per unit area of epithelium.
const A_patch_cm2 = π * r_apical^2 / 1e8                # cm²  (μm² → cm²)
const placozoan_epithelium_resistance =
    (R_apical_total + R_basal_total) * A_patch_cm2 +
    rho_cytoplasm_Ωcm * (H / CM_TO_UM)                  # Ω·cm²
# With `transparent_epithelium` the sheet vanishes electrically (the z = 0 and
# z = -H facets are interior interfaces carrying no condition, so they do not
# impede flux) and the model reduces to an isolated cell — making
# isolated_receptor.jl redundant.  To match that script exactly also set
# `cell_spacing = 50.0`, since it uses domain_radius = 25 μm.

# ── Active epithelium — resolved from the global switches at the top ──────────
const R_epithelium_areal = !Epithelium              ? transparent_epithelium :
                            Species == Shark        ? shark_epithelial_resistance :
                                                      placozoan_epithelium_resistance

const epithelium_is_transparent = R_epithelium_areal == transparent_epithelium
const epithelium_is_matched     = Epithelium && Species == Placozoan
const epithelium_label =
    epithelium_is_transparent ? "transparent (seawater)" :
    epithelium_is_matched     ? "matched/uniform, $(round(R_epithelium_areal, digits=1)) Ω·cm²" :
                                "$(round(R_epithelium_areal/1e3, digits=1)) kΩ·cm²"

const rho_epithelium_Ωcm = R_epithelium_areal / (H / CM_TO_UM)   # Ω·cm  (H is μm)
const rho_epithelium     = rho_epithelium_Ωcm * CM_TO_UM
const sigma_epithelium   = 1 / rho_epithelium

# ── Membrane shell ────────────────────────────────────────────────────────────
const membrane_thickness = 0.1   # μm
const dielectric_factor  = 1.0e3
@assert membrane_thickness < bevel_radius
# The ciliary shaft must be wide enough for a lumen inside its membrane shell, and
# short enough to stay well below the lumen reference plane.
@assert !Kinocilium || membrane_thickness < r_kino / 2
@assert !Kinocilium || kino_length + 2membrane_thickness < z_lumen_ref

"""
    receptor_profile(; radius_top, radius_bottom, height, bevel, z_top, ra, rb)

Meridian (r, z) profile traced from apical pole (r=0, z=z_top) to basal pole
(r=0, z=z_top-height). The lateral wall slopes from `radius_top` (apical) to
`radius_bottom` (basal), giving a truncated-cone / flask shape.  Used directly
as the 2D mesh boundary (no revolution).
Returns `(pts, tags)` where `tags[i]` labels the segment from `pts[i]` to `pts[i+1]`.

With `kino_r > 0` the trace instead starts at the KINOCILIUM tip pole
(r=0, z=z_top+kino_len), runs out along the tip membrane, down the ciliary wall to
the apical plane, and only then out across the (now annular) apical membrane.
`kino_splits` lists ABSOLUTE z heights at which to plant extra vertices on the
ciliary wall, top-down: the transduction-band boundaries, plus (on the inner,
cytoplasm-side trace) z = 0 so the mesh can carry a partition facet separating the
ciliary shell from the flat apical shell.  Because the splits are absolute, the
outer and inner traces get matching vertices at the same index, and a partition
facet is just a straight line between the two.

Wall segments are tagged `:kino_channel` or `:kino_lateral` by whether their
midpoint lies in the transduction band.  (On the inner trace the midpoints sit one
membrane thickness low, but those tags are discarded — only the outer surface is
tagged as a boundary region.)
"""
function receptor_profile(; radius_top = R_top, radius_bottom = R_bottom,
                            height = H, bevel = bevel_radius,
                            z_top = 0.0, ra = r_apical, rb = r_basal,
                            kino_r = kino_hole, kino_len = kino_length,
                            kino_splits = kino_wall_splits)
    b = bevel
    pts  = Tuple{Float64,Float64}[]
    tags = Symbol[]

    if kino_r > 0
        push!(pts, (0.0,    z_top + kino_len))
        push!(pts, (kino_r, z_top + kino_len))
        push!(tags, kino_tip_transduces ? :kino_channel : :kino_tip)

        z_prev = z_top + kino_len
        for z_s in kino_splits          # strictly descending, inside the shaft
            push!(pts, (kino_r, z_s))
            push!(tags, in_channel_zone((z_prev + z_s) / 2) ? :kino_channel : :kino_lateral)
            z_prev = z_s
        end
        push!(pts, (kino_r, z_top))
        push!(tags, in_channel_zone((z_prev + z_top) / 2) ? :kino_channel : :kino_lateral)
    else
        push!(pts, (0.0, z_top))
    end

    if ra < radius_top - b - 1e-9
        push!(pts, (ra,             z_top)); push!(tags, :apical_membrane)
        push!(pts, (radius_top - b, z_top)); push!(tags, :apical_cap)
    else
        push!(pts, (radius_top - b, z_top)); push!(tags, :apical_membrane)
    end

    ctop = (radius_top - b, z_top - b)
    for k in 1:n_bevel
        θ = (π / 2) * (1 - k / n_bevel)
        push!(pts, (ctop[1] + b * cos(θ), ctop[2] + b * sin(θ)))
        push!(tags, :apical_bevel)
    end

    push!(pts, (radius_bottom, z_top - (height - b))); push!(tags, :lateral)

    cbot = (radius_bottom - b, z_top - (height - b))
    for k in 1:n_bevel
        θ = -(π / 2) * (k / n_bevel)
        push!(pts, (cbot[1] + b * cos(θ), cbot[2] + b * sin(θ)))
        push!(tags, :basal_bevel)
    end

    if rb < radius_bottom - b - 1e-9
        push!(pts, (rb,  z_top - height)); push!(tags, :basal_cap)
        push!(pts, (0.0, z_top - height)); push!(tags, :basal_membrane)
    else
        push!(pts, (0.0, z_top - height)); push!(tags, :basal_membrane)
    end

    return pts, tags
end

# ── Build profiles ────────────────────────────────────────────────────────────
profile, tags = receptor_profile()

# The inner (cytoplasm-side) profile is the outer one offset inward by one membrane
# thickness everywhere.  For the cilium that means a narrower shaft (r_kino − t) but
# the SAME `kino_len`: the inner trace starts one thickness lower (z_top = −t) and
# ends one thickness lower at the tip, so the height of the shaft is unchanged.
inner_profile, _ = receptor_profile(
    radius_top    = R_top    - membrane_thickness,
    radius_bottom = R_bottom - membrane_thickness,
    height        = H        - 2membrane_thickness,
    bevel         = bevel_radius - membrane_thickness,
    z_top         = -membrane_thickness,
    kino_r        = Kinocilium ? r_kino - membrane_thickness : 0.0,
    kino_splits   = Kinocilium ? [kino_wall_splits; 0.0] : Float64[],
)

# Landmark vertex indices.  Without a kinocilium the apical rim (r_apical, z_top) is
# the second point of each trace.  With one, both traces begin with the tip pole and
# tip rim, then one vertex per split; the inner trace carries one extra split (z = 0).
# The shared splits land at the SAME index in both traces, which is what lets a
# partition facet be drawn as inner_idx[k] → outer_idx[k].
const IDX_RIM_OUTER  = Kinocilium ? N_KINO_SPLITS + 4 : 2   # (r_apical, 0)
const IDX_RIM_INNER  = Kinocilium ? N_KINO_SPLITS + 5 : 2   # (r_apical, -t)
const IDX_KINO_OUTER = N_KINO_SPLITS + 3   # (r_kino,     0)  shaft base — Kinocilium only
const IDX_KINO_INNER = N_KINO_SPLITS + 3   # (r_kino - t, 0)  z=0 split  — Kinocilium only
same_point(p, q) = isapprox(p[1], q[1]; atol = 1e-9) && isapprox(p[2], q[2]; atol = 1e-9)
@assert same_point(profile[IDX_RIM_OUTER],       (r_apical, 0.0))
@assert same_point(inner_profile[IDX_RIM_INNER], (r_apical, -membrane_thickness))
@assert !Kinocilium || same_point(profile[IDX_KINO_OUTER],
                                  (r_kino, 0.0))
@assert !Kinocilium || same_point(inner_profile[IDX_KINO_INNER],
                                  (r_kino - membrane_thickness, 0.0))
# Shared band-boundary vertices must coincide in r-offset and sit at equal z, so the
# partition facets are horizontal.
for k in 1:N_KINO_SPLITS
    @assert same_point(profile[2 + k],       (r_kino, kino_wall_splits[k]))
    @assert same_point(inner_profile[2 + k], (r_kino - membrane_thickness, kino_wall_splits[k]))
end

println("Species = $(Species)   |   Epithelium switch = $(Epithelium)   |   ",
        "Kinocilium = $(Kinocilium)   |   sheet = $(epithelium_label)")
println("Domain: z ∈ [$(z_ref), $(z_lumen_ref)] μm  (ground plane $(z_ref_depth) μm ",
        "below the basal epithelium at z = $(-H))")
println("Receptor cell ($(R_top ≈ R_bottom ? "cylinder" : "truncated cone")): ",
        "apical Ø=$(apical_diameter) μm, basal Ø=$(basal_diameter) μm, ",
        "height=$(receptor_height) μm, bevel=$(bevel_radius) μm")
println("Membrane patches (flat faces, inset by the bevel): ",
        "Ø_apical=$(2r_apical) μm$(Kinocilium ? " (annulus, Ø_hole=$(2r_kino) μm)" : "")",
        ", Ø_basal=$(2r_basal) μm ",
        "→ area ratio apical/basal = $(round(apical_area_ratio, digits=3))")
if Kinocilium
    println("Kinocilium: Ø=$(kino_diameter) μm, length=$(kino_length) μm on the axis, ",
            "tip at z=$(kino_length) μm")
    println("  surface: wall $(round(area_kino_wall_um2, digits=3)) μm² + tip ",
            "$(round(area_kino_tip_um2, digits=3)) μm² = ",
            "$(round(area_kino_wall_um2 + area_kino_tip_um2, digits=3)) μm², vs flat ",
            "apical annulus $(round(area_apical_flat_um2, digits=3)) μm²")
    println("  transduction band: extent=$(transduction_channel_extent), ",
            "start=$(transduction_channel_start_height) → z ∈ ",
            kino_has_channels ? "[$(kino_zone_lo), $(kino_zone_hi)] μm" : "∅ (no channels)",
            kino_tip_transduces ? " + tip cap" : "")
    if kino_has_channels
        # Fixed budget: the band takes a SHARE of the apical conductance, set purely
        # by its share of the channel-bearing area.  Nothing is added.
        share = area_kino_band_um2 / area_apical_um2
        println("  band area $(round(area_kino_band_um2, digits=3)) μm² = ",
                "$(round(100area_kino_band_um2/(area_kino_wall_um2+area_kino_tip_um2), digits=1))% ",
                "of the ciliary membrane, and $(round(100share, digits=1))% of the ",
                "$(round(area_apical_um2, digits=3)) μm² channel-bearing apical membrane")
        println("  → of the fixed $(R_apical_total/1e6) MΩ apical budget the cilium ",
                "carries $(round(100share, digits=1))% of the conductance ",
                "($(round(R_apical_total/share/1e6, digits=1)) MΩ on its own), the flat ",
                "annulus the remaining $(round(100(1-share), digits=1))% ",
                "($(round(R_apical_total/(1-share)/1e6, digits=1)) MΩ)")
    end
end
println("Epithelium barrier: z ∈ [$(-H), 0] μm, r ∈ [cell wall, $(domain_radius)] μm")
println("Periodic array: receptor spacing $(cell_spacing) μm → unit cell r ≤ ",
        "$(domain_radius) μm with zero radial current (J vertical) at the edge")

membrane = membrane_parameters(area_apical_um2, area_basal_um2)
println("Apical: R_total=$(R_apical_total/1e9) GΩ over ",
        "area=$(round(membrane.area_apical,digits=3)) μm²",
        kino_has_channels ? " (flat $(round(area_apical_flat_um2,digits=3)) + ciliary band " *
                            "$(round(area_kino_band_um2,digits=3)))" : "",
        ", eff. specific R=$(round(membrane.effective_specific_R_apical,digits=1)) Ω·cm²")
println("Basal:  R_total=$(R_basal_total/1e9) GΩ, area=$(round(membrane.area_basal,digits=3)) μm², ",
        "eff. specific R=$(round(membrane.effective_specific_R_basal,digits=1)) Ω·cm²")

# ── 2D profile visualization (meridian cross-section) ────────────────────────
geometry_fig = let
    # Draws the meridian section into `ax`, mirrored about the axis.  `lw` is turned
    # down for the zoom panel, where the 0.1 μm shell would otherwise be swamped by
    # the line width itself.
    function draw_section!(ax; lw = 3)
        for i in 1:length(profile)-1
            r1, z1 = profile[i];  r2, z2 = profile[i+1]
            lines!(ax, [r1, r2], [z1, z2]; color = REGION_COLORS[tags[i]], linewidth = lw)
            lines!(ax, [-r1, -r2], [z1, z2]; color = REGION_COLORS[tags[i]], linewidth = lw)
        end

        # Cytoplasm-side (inner) profile, dotted: shows the membrane shell thickness,
        # including the lumen running up the inside of the ciliary shaft.
        lines!(ax, [ p[1] for p in inner_profile], [p[2] for p in inner_profile];
               color = :gray50, linewidth = 1, linestyle = :dot)
        lines!(ax, [-p[1] for p in inner_profile], [p[2] for p in inner_profile];
               color = :gray50, linewidth = 1, linestyle = :dot)

        # Epithelium barrier top (z=0) and bottom (z=-H) surfaces
        lines!(ax, [ r_apical,  domain_radius], [0.0, 0.0]; color = :purple, linewidth = lw)
        lines!(ax, [-r_apical, -domain_radius], [0.0, 0.0]; color = :purple, linewidth = lw)
        lines!(ax, [ r_basal,   domain_radius], [-H, -H];   color = :purple, linewidth = lw)
        lines!(ax, [-r_basal,  -domain_radius], [-H, -H];   color = :purple, linewidth = lw)
    end

    fig = Figure(size = (950, 640))
    ax  = Axis(fig[1, 1]; xlabel = "r (μm)", ylabel = "z (μm)", aspect = DataAspect(),
        title = "Receptor cell in epithelium — meridian profile",
        subtitle = "$(Species) · kinocilium: " *
                   (Kinocilium ? "Ø$(kino_diameter) × $(kino_length) μm · channels: " *
                       (kino_has_channels ?
                        "extent $(transduction_channel_extent), start $(transduction_channel_start_height) " *
                        "→ z ∈ [$(kino_zone_lo), $(kino_zone_hi)] μm" : "none") : "none"),
        subtitlesize = 11)

    draw_section!(ax)

    lines!(ax,
        [0, domain_radius, domain_radius, -domain_radius, -domain_radius, 0],
        [z_lumen_ref, z_lumen_ref, z_ref, z_ref, z_lumen_ref, z_lumen_ref];
        color = :gray40, linewidth = 1, linestyle = :dash)

    # Zoom panel on the apical end.  At full scale the cilium is 0.5 μm across in a
    # 45 μm tall scene — a hairline — so the shaft, its membrane shell and the hole
    # it punches in the apical patch are only legible blown up.
    zw = Kinocilium ? 4r_kino : r_apical
    zlo, zhi = -1.0, Kinocilium ? kino_length + 0.6 : 1.0
    ax_zoom = Axis(fig[1, 2]; xlabel = "r (μm)", ylabel = "z (μm)", aspect = DataAspect(),
        title = Kinocilium ? "apical end (zoom)" : "apical end (zoom, no kinocilium)",
        titlesize = 12, xlabelsize = 11, ylabelsize = 11,
        xticklabelsize = 9, yticklabelsize = 9)
    draw_section!(ax_zoom; lw = 2)
    if kino_has_channels
        hlines!(ax_zoom, [kino_zone_lo, kino_zone_hi];
                color = (:magenta, 0.4), linestyle = :dash, linewidth = 1)
    end
    limits!(ax_zoom, -zw, zw, zlo, zhi)

    # Outline of the zoom window on the full view
    lines!(ax, [-zw, zw, zw, -zw, -zw], [zlo, zlo, zhi, zhi, zlo];
           color = :gray20, linewidth = 1)

    shown = [n for n in REGION_NAMES if n in tags]   # drop :kino_* when switched off
    Legend(fig[1, 3],
        [LineElement(color = REGION_COLORS[n], linewidth = 3) for n in shown],
        string.(shown), "Surface regions"; framevisible = false)
    colsize!(fig.layout, 1, Relative(0.4))

    display(fig)
    fig
end
save("receptor_geometry.png", geometry_fig)

# ── Facet / cell region markers ───────────────────────────────────────────────
const FACET_INNER_SHELL    = 20
const FACET_WALL_APICAL    = 21
const FACET_WALL_BASAL     = 22
const FACET_WALL_KINO      = 23   # z = 0 partition: ciliary shell | apical shell
const FACET_EPI_TOP        = 30   # z = 0  interface: apical seawater | epithelium
const FACET_EPI_BOTTOM     = 31   # z = -H interface: epithelium | basal seawater
const FACET_AXIS           = 100
const FACET_DOMAIN_TOP     = 101
const FACET_DOMAIN_BOTTOM  = 102
const FACET_DOMAIN_LATERAL = 103

const CELLREGION_CYTOPLASM        = 1
const CELLREGION_APICAL_SHELL     = 2
const CELLREGION_BASAL_SHELL      = 3
const CELLREGION_DIELECTRIC_SHELL = 4
const CELLREGION_SEAWATER         = 5
const CELLREGION_EPITHELIUM       = 6
const CELLREGION_KINO_PASSIVE     = 7   # ciliary membrane outside the transduction band
const CELLREGION_KINO_CHANNEL     = 8   # ciliary membrane inside  the transduction band

# ── Shell resistivities ───────────────────────────────────────────────────────
# `membrane.area_apical` is the COMBINED channel-bearing area (flat annulus + ciliary
# band), so this resistivity is the one channel density that spends the fixed
# R_apical_total budget across both — which is why the transducing ciliary band takes
# exactly the same value.  Redistributing channels onto the cilium therefore dilutes
# the density (ρ rises with the total area) instead of adding conductance.
rho_apical_shell     = (R_apical_total * membrane.area_apical) / membrane_thickness
rho_basal_shell      = (R_basal_total  * membrane.area_basal)  / membrane_thickness
rho_dielectric_shell = dielectric_factor * min(rho_apical_shell, rho_basal_shell)

# Kinocilium membrane, band by band: transducing bands share the apical shell's
# resistivity; outside the band the membrane is the lateral wall's insulating
# dielectric.  Which bands are which is set by the transduction_channel_* knobs.
rho_kino_channel = rho_apical_shell
rho_kino_passive = rho_dielectric_shell

# NB: rho_epithelium / sigma_epithelium are set near the top of the script,
# alongside the other bulk resistivities — they are an independent knob, no
# longer tied to the cell's lateral dielectric shell.
sigma_apical_shell     = 1 / rho_apical_shell
sigma_basal_shell      = 1 / rho_basal_shell
sigma_dielectric_shell = 1 / rho_dielectric_shell
sigma_kino_passive     = 1 / rho_kino_passive
sigma_kino_channel     = 1 / rho_kino_channel

sigma_by_region = [sigma_cytoplasm, sigma_apical_shell, sigma_basal_shell,
                   sigma_dielectric_shell, sigma_seawater, sigma_epithelium,
                   sigma_kino_passive, sigma_kino_channel]

println()
println("Shell / barrier resistivities:")
println("  apical:     ρ=$(round(rho_apical_shell/CM_TO_UM/1e6,digits=1)) MΩ·cm")
println("  basal:      ρ=$(round(rho_basal_shell/CM_TO_UM/1e6,digits=1)) MΩ·cm")
println("  dielectric: ρ=$(round(rho_dielectric_shell/CM_TO_UM/1e6,digits=1)) MΩ·cm")
Kinocilium &&
println("  kinocilium: ρ=$(round(rho_kino_passive/CM_TO_UM/1e6,digits=1)) MΩ·cm passive ",
        "(= lateral wall) / $(round(rho_kino_channel/CM_TO_UM/1e6,digits=1)) MΩ·cm ",
        "transducing (= apical face)")
# Epithelium led by its areal (transepithelial) resistance, since that is both how
# it is specified above and how epithelia are characterised (cf. TEER).
# Real epithelia: ~10-100 Ω·cm² leaky, ~1-10 kΩ·cm² tight.
println("  epithelium: R=$(round(rho_epithelium*H/1e8, sigdigits=4)) Ω·cm²",
        "  (ρ=$(round(rho_epithelium/CM_TO_UM/1e6, digits=3)) MΩ·cm, ",
        "$(round(rho_epithelium/rho_seawater, sigdigits=3))× seawater)")
if epithelium_is_transparent
    println("  → epithelium is TRANSPARENT (= seawater): this reduces to an ",
            "isolated cell, i.e. isolated_receptor.jl")
end
if epithelium_is_matched
    # Cross-check: the sheet should carry the same Ω·cm² as a cell column, so the
    # composite epithelium is uniform and the current stays vertical.
    R_cell_col = (R_apical_total + R_basal_total) * A_patch_cm2 +
                 rho_cytoplasm_Ωcm * (H / CM_TO_UM)
    println("  → MATCHED to the cell column ($(round(R_cell_col, digits=2)) Ω·cm²): ",
            "uniform sheet, current stays vertical")
end

# ── Triangle area constraints (μm²) ──────────────────────────────────────────
const maxvol_shell     = 0.002
const maxvol_cytoplasm = 0.5
# Fine bulk cells: the FE gradient is constant per triangle, so coarse seawater
# elements make E (and hence the current field) change direction in visible steps.
# Scaled to the unit cell: at domain_radius = 5 μm these give ~7 elements across
# the seawater width, where the old 2.0 would have left only 2-3.
const maxvol_seawater  = 0.5
const maxvol_epithelium = 0.5

# ── Build 2D axisymmetric mesh ────────────────────────────────────────────────
#
# Domain is the (r, z) half-plane r ∈ [0, domain_radius], z ∈ [z_ref, z_lumen_ref].
# The cell outer profile and inward-offset inner profile bound the membrane shell.
# Five axis segments cover r=0 from top to bottom, forming the symmetry boundary.
# Two short partition walls split the shell into apical / dielectric / basal sub-regions.
# Two horizontal facets at z=0 and z=-H run from the cell rim to the domain edge,
# carving the epithelium slab out of the surrounding medium and splitting the
# seawater into apical-side (above) and basal-side (below) bodies.

builder = SimplexGridBuilder(Generator = Triangulate)

# Domain corners
A = point!(builder, 0.0,           z_lumen_ref)   # top-left  (axis)
B = point!(builder, domain_radius, z_lumen_ref)   # top-right
C = point!(builder, domain_radius, z_ref)          # bottom-right
D = point!(builder, 0.0,           z_ref)          # bottom-left (axis)

# Epithelium corner points on the domain lateral boundary
E_top = point!(builder, domain_radius, 0.0)   # z = 0  on right edge
E_bot = point!(builder, domain_radius, -H)    # z = -H on right edge

# Cell profile vertices
outer_idx = [point!(builder, p[1], p[2]) for p in profile]
inner_idx = [point!(builder, p[1], p[2]) for p in inner_profile]
# outer_idx[1]     = apical pole        (0,  0)  — or the CILIARY TIP pole (0, kino_length)
# outer_idx[end]   = basal pole         (0, -H)
# outer_idx[IDX_RIM_OUTER] = apical rim (r_apical,  0)        ← apical partition wall / epi top
# outer_idx[end-1] = basal rim          (r_basal,  -H)        ← basal partition wall / epi bottom
# inner_idx[1]     = inner apical pole  (0, -membrane_thickness) — or inner ciliary tip
# inner_idx[end]   = inner basal pole   (0, -(H-membrane_thickness))

# Domain boundary
facetregion!(builder, FACET_DOMAIN_TOP);     facet!(builder, [A, B])
facetregion!(builder, FACET_DOMAIN_BOTTOM);  facet!(builder, [C, D])

# Domain lateral boundary — split by the epithelium at z=0 and z=-H
facetregion!(builder, FACET_DOMAIN_LATERAL)
facet!(builder, [B,     E_top])   # apical-side seawater edge
facet!(builder, [E_top, E_bot])   # epithelium edge
facet!(builder, [E_bot, C])       # basal-side seawater edge

# Symmetry axis — five contiguous segments from D up to A
facetregion!(builder, FACET_AXIS)
facet!(builder, [D,              outer_idx[end]])   # below cell (basal seawater)
facet!(builder, [outer_idx[end], inner_idx[end]])   # basal shell
facet!(builder, [inner_idx[end], inner_idx[1]])     # cytoplasm
facet!(builder, [inner_idx[1],   outer_idx[1]])     # apical shell
facet!(builder, [outer_idx[1],   A])                # above cell (apical seawater)

# Outer cell surface (each segment tagged by its surface region)
for i in 1:length(profile)-1
    facetregion!(builder, region_id(tags[i]))
    facet!(builder, [outer_idx[i], outer_idx[i+1]])
end

# Inner surface: cytoplasm | shell interface
facetregion!(builder, FACET_INNER_SHELL)
for i in 1:length(inner_profile)-1
    facet!(builder, [inner_idx[i], inner_idx[i+1]])
end

# Partition walls splitting the shell into apical / dielectric / basal
facetregion!(builder, FACET_WALL_APICAL)
facet!(builder, [outer_idx[IDX_RIM_OUTER], inner_idx[IDX_RIM_INNER]])

facetregion!(builder, FACET_WALL_BASAL)
facet!(builder, [outer_idx[end-1], inner_idx[end-1]])

# Ciliary partitions: z = 0 closes off the shaft's shell from the flat apical shell,
# and each transduction-band boundary splits the shaft's shell again, so every band
# is its own cell region and can carry its own membrane resistivity.
if Kinocilium
    facetregion!(builder, FACET_WALL_KINO)
    facet!(builder, [inner_idx[IDX_KINO_INNER], outer_idx[IDX_KINO_OUTER]])
    for k in 1:N_KINO_SPLITS
        facet!(builder, [inner_idx[2 + k], outer_idx[2 + k]])
    end
end

# Epithelium slab: horizontal interfaces from the cell rim to the domain edge
facetregion!(builder, FACET_EPI_TOP)
facet!(builder, [outer_idx[IDX_RIM_OUTER], E_top])   # z = 0,  apical rim → edge

facetregion!(builder, FACET_EPI_BOTTOM)
facet!(builder, [outer_idx[end-1], E_bot])   # z = -H, basal rim → edge

# Interior region seeds
cellregion!(builder, CELLREGION_CYTOPLASM);        maxvolume!(builder, maxvol_cytoplasm)
regionpoint!(builder, 0.1, -H / 2)

cellregion!(builder, CELLREGION_APICAL_SHELL);     maxvolume!(builder, maxvol_shell)
regionpoint!(builder, (kino_hole + r_apical) / 2, -membrane_thickness / 2)

# Ciliary shell, one seed per band of the wall r ∈ [r_kino−t, r_kino].  The tip cap
# is joined to the topmost band at the corner, so that band's seed claims it too —
# which is exactly the intended rule: the tip transduces iff the band reaches the top.
if Kinocilium
    for i in 1:length(kino_band_edges)-1
        z_mid = (kino_band_edges[i] + kino_band_edges[i+1]) / 2
        cellregion!(builder, in_channel_zone(z_mid) ? CELLREGION_KINO_CHANNEL :
                                                      CELLREGION_KINO_PASSIVE)
        maxvolume!(builder, maxvol_shell)
        regionpoint!(builder, r_kino - membrane_thickness / 2, z_mid)
    end
end

cellregion!(builder, CELLREGION_BASAL_SHELL);      maxvolume!(builder, maxvol_shell)
regionpoint!(builder, r_basal / 2, -(H - membrane_thickness / 2))

cellregion!(builder, CELLREGION_DIELECTRIC_SHELL); maxvolume!(builder, maxvol_shell)
regionpoint!(builder, R_mid - membrane_thickness / 2, -H / 2)

# Seawater is now two disconnected bodies (above / below the epithelium slab)
cellregion!(builder, CELLREGION_SEAWATER);         maxvolume!(builder, maxvol_seawater)
regionpoint!(builder, 0.5 * domain_radius, 0.5 * z_lumen_ref)      # apical-side (above z=0)
regionpoint!(builder, 0.5 * domain_radius, 0.5 * (z_ref - H))      # basal-side  (below z=-H)

cellregion!(builder, CELLREGION_EPITHELIUM);       maxvolume!(builder, maxvol_epithelium)
regionpoint!(builder, R_bottom + 0.5 * (domain_radius - R_bottom), -H / 2)

println()
println("Building 2D axisymmetric mesh with Triangulate...")
vol_grid = simplexgrid(builder)
println("2D mesh: $(num_nodes(vol_grid)) nodes, $(num_cells(vol_grid)) triangles")

# ══════════════════════════════════════════════════════════════════════════════
# PDE: axisymmetric steady conduction  (1/r) ∂(r σ ∂φ/∂r)/∂r + ∂(σ ∂φ/∂z)/∂z = 0
#
# In VoronoiFVM's flux formulation the 2π factor from revolving the Voronoi cell
# cancels, leaving flux ∝ r_mid · σ · Δu where r_mid is the edge midpoint radius.
# ══════════════════════════════════════════════════════════════════════════════

function flux!(f, u, edge, data)
    # `edge.coord` is the FULL coordinate matrix, so it must be indexed with this
    # edge's own global node numbers.  Writing edge.coord[1,1] / [1,2] instead
    # yields the radii of global nodes 1 and 2 — the same two numbers for every
    # edge — which turns the r-weighting into an overall constant that factors
    # out, silently solving the PLANAR problem.  The symptom is that a membrane
    # disc's conductance scales as r rather than r², so unequal apical/basal radii
    # break the R_apical : R_basal voltage divider.
    r_mid = (edge.coord[1, edge.node[1]] + edge.coord[1, edge.node[2]]) / 2
    f[1]  = r_mid * data.sigma_by_region[edge.region] * (u[1, 1] - u[1, 2])
end

function bcondition!(f, u, bnode, data)
    boundary_dirichlet!(f, u, bnode; species = 1, region = FACET_DOMAIN_TOP,    value = V_lumen_ref)
    boundary_dirichlet!(f, u, bnode; species = 1, region = FACET_DOMAIN_BOTTOM, value = 0.0)
    # FACET_AXIS and FACET_DOMAIN_LATERAL are deliberately left unspecified: in the
    # finite-volume discretisation that IS the natural zero-flux (Neumann) condition.
    #   r = 0             → axisymmetry
    #   r = domain_radius → symmetry mid-plane between neighbouring cells of the
    #                       periodic array, so J_r = 0 and current runs vertically.
end

sys = VoronoiFVM.System(vol_grid; flux = flux!, bcondition = bcondition!,
                         species = [1], data = (; sigma_by_region))

println("Solving...")
sol = VoronoiFVM.solve(sys)
println("Solve complete. Potential range: $(extrema(sol[1, :])) V")

# ══════════════════════════════════════════════════════════════════════════════
# Visualize potential and current density
# ══════════════════════════════════════════════════════════════════════════════

# ── Colour-scale knobs — EDIT HERE ────────────────────────────────────────────
# These are the SINGLE source of truth: they are `plot_rz_field`'s keyword
# defaults, and the call at the bottom of the file passes no colour arguments, so
# changing a value here is all that is needed.  (Do not also pass these at the
# call site — an explicitly passed keyword silently overrides the default.)
#
#   APICAL_SCALE    log10 (default) | identity (linear) | sqrt | log | log2
#   APICAL_DECADES  decades below the peak that the log scale spans.
#                   SMALLER ⇒ contrast concentrated at the apical membrane
#                   (try 1.0–2.0); LARGER ⇒ more of the far lumen field.
#   APICAL_MAX/MIN  explicit colour-range ends in volts; `nothing` ⇒ derived
#                   (peak, and peak/10^APICAL_DECADES respectively).
#   APICAL_REF      potential subtracted before scaling, so u = φ − ref ≥ 0.
const APICAL_SCALE    = log10
const APICAL_DECADES  = 1.0
const APICAL_COLORMAP = :viridis
const APICAL_REF      = V_lumen_ref
const APICAL_MAX      = nothing
const APICAL_MIN      = nothing
const BASAL_COLORMAP  = :rainbow
const SPLIT_Z         = 0.0

"""
    plot_rz_field(vol_grid, sol, profile; kwargs...)

Potential heatmap with current-density arrows overlaid.  The (r,z) solution is
mirrored to (-r,z) for the full symmetric xz cross-section.

The colour scale is SPLIT at `split_z` (default 0.0, the epithelium's apical face).
Below it the potential is shown linearly; above it the plotted quantity is the
elevation above a reference, u = φ − `apical_ref`, which is 0 in the far lumen and
peaks at the apical pore.  u is what carries the structure up there (φ itself is
≈ −100 μV everywhere), and around a point current sink u ~ 1/distance, so u spans
decades — hence the default `log10` colour scale.

# Apical (z > split_z) colour knobs
- `apical_scale`    : colour transform — `log10` (default), `identity` (linear),
                      `sqrt`, `log`, `log2`.  Anything Makie can invert for ticks.
- `apical_decades`  : for log scales, how many decades below the peak to show.
                      SMALLER ⇒ more contrast concentrated at the membrane
                      (try 1.5–2.0); larger ⇒ more of the far field. Default 2.5.
- `apical_colormap` : colormap for the apical panel (default `:viridis`).
                      Use e.g. `Reverse(:viridis)` to flip it.
- `apical_ref`      : potential subtracted before scaling (default `V_lumen_ref`,
                      the far-lumen Dirichlet value, which makes u ≥ 0).
- `apical_max`      : top of the colour range in volts; `nothing` ⇒ data peak.
                      Set below the peak to saturate the hotspot and bring out mid range.
- `apical_min`      : bottom of the colour range in volts; `nothing` ⇒ derived from
                      `apical_decades` (log) or 0 (linear).
- `split_z`         : z of the colour-scale split (default 0.0).
- `basal_colormap`  : colormap below the split (default `:rainbow`).

# Arrows
`arrow_decades` log-scales arrow length so the (near-zero) current in the
insulating epithelium visibly vanishes while the much weaker seawater current stays
legible next to the concentrated cell current.  `n_arrow_x`/`n_arrow_z` set density.
"""
function plot_rz_field(vol_grid, sol, profile;
                        n_arrow_x = 11, n_arrow_z = 15, arrow_decades = 4.0,
                        split_z         = SPLIT_Z,
                        apical_scale    = APICAL_SCALE,
                        apical_decades  = APICAL_DECADES,
                        apical_colormap = APICAL_COLORMAP,
                        apical_ref      = APICAL_REF,
                        apical_max      = APICAL_MAX,
                        apical_min      = APICAL_MIN,
                        basal_colormap  = BASAL_COLORMAP)
    coord = vol_grid[Coordinates]
    rs    = coord[1, :]
    zs    = coord[2, :]
    vs    = sol[1, :]

    # ── Regular (r,z) grid: potential by barycentric interpolation ───────────
    nr_g, nz_g = 200, 400
    r_g  = range(0.0, domain_radius, length = nr_g)
    z_g  = range(z_ref, z_lumen_ref, length = nz_g)
    dr_g, dz_g = step(r_g), step(z_g)

    conn        = vol_grid[CellNodes]     # 3 × num_cells
    cellregions = vol_grid[CellRegions]

    # Rasterize each triangle onto the grid: for every grid point in the
    # triangle's bounding box, test the barycentric coordinates and, if inside,
    # interpolate φ linearly and tag the point with the triangle's conductivity.
    # This is O(grid) rather than a per-point nearest-node search, so the mesh can
    # be refined freely, and it never falls back to blocky nearest-node shading.
    # Float64 throughout: the apical view below expands a ~0.2 μV window out of a
    # 100 μV solution, which leaves Float32 only a couple of significant digits.
    Vg      = zeros(Float64, nr_g, nz_g)
    sigma_g = zeros(Float64, nr_g, nz_g)
    filled  = falses(nr_g, nz_g)

    for tri in 1:num_cells(vol_grid)
        i1 = conn[1, tri]; i2 = conn[2, tri]; i3 = conn[3, tri]
        r1, z1 = coord[1, i1], coord[2, i1]
        r2, z2 = coord[1, i2], coord[2, i2]
        r3, z3 = coord[1, i3], coord[2, i3]
        denom = (z2 - z3) * (r1 - r3) + (r3 - r2) * (z1 - z3)
        abs(denom) < 1e-14 && continue
        σtri = sigma_by_region[cellregions[tri]]
        v1, v2, v3 = vs[i1], vs[i2], vs[i3]

        ir_lo = max(1,    floor(Int, min(r1, r2, r3) / dr_g) + 1)
        ir_hi = min(nr_g, floor(Int, max(r1, r2, r3) / dr_g) + 2)
        iz_lo = max(1,    floor(Int, (min(z1, z2, z3) - z_ref) / dz_g) + 1)
        iz_hi = min(nz_g, floor(Int, (max(z1, z2, z3) - z_ref) / dz_g) + 2)

        for iz in iz_lo:iz_hi, ir in ir_lo:ir_hi
            r, z = r_g[ir], z_g[iz]
            λ1 = ((z2 - z3) * (r - r3) + (r3 - r2) * (z - z3)) / denom
            λ2 = ((z3 - z1) * (r - r3) + (r1 - r3) * (z - z3)) / denom
            λ3 = 1 - λ1 - λ2
            (λ1 >= -1e-9 && λ2 >= -1e-9 && λ3 >= -1e-9) || continue
            Vg[ir, iz]      = λ1 * v1 + λ2 * v2 + λ3 * v3
            sigma_g[ir, iz] = σtri
            filled[ir, iz]  = true
        end
    end

    # Any grid point not covered (outside the meshed domain) falls back to its
    # nearest node; with a rectangular domain this is at most a few edge points.
    n_missed = count(!, filled)
    if n_missed > 0
        d2 = similar(rs)
        for iz in 1:nz_g, ir in 1:nr_g
            filled[ir, iz] && continue
            r, z = r_g[ir], z_g[iz]
            @. d2 = (rs - r)^2 + (zs - z)^2
            kn = argmin(d2)
            Vg[ir, iz]      = vs[kn]
            sigma_g[ir, iz] = sigma_seawater
        end
    end
    println("Grid sampling: $(n_missed) of $(nr_g*nz_g) points fell back to nearest node")

    # ── Smooth φ and the conductivity before differentiating ─────────────────
    # φ is smoothed because the barycentric grid is only C0 (constant gradient per
    # triangle), which otherwise makes field lines change direction abruptly at
    # every triangle edge.  Conductivity is smoothed as RESISTIVITY (i.e. a
    # harmonic mean of σ): the membranes and epithelium faces are thinner than a
    # grid cell, and pairing their large neighbouring σ with the barrier's steep
    # ∂φ/∂z would fabricate a huge false current right at each interface.  The
    # harmonic mean is the correct series average for through-barrier transport.
    n_smooth = 8
    Vs   = copy(Vg)
    rhog = 1.0 ./ sigma_g
    tmp  = similar(Vs)
    rtmp = similar(rhog)
    for _ in 1:n_smooth
        for iz in 1:nz_g, ir in 1:nr_g
            irm, irp = max(ir - 1, 1), min(ir + 1, nr_g)
            tmp[ir, iz]  = 0.25   * (Vs[irm, iz]   + 2Vs[ir, iz]   + Vs[irp, iz])
            rtmp[ir, iz] = 0.25   * (rhog[irm, iz] + 2rhog[ir, iz] + rhog[irp, iz])
        end
        for iz in 1:nz_g, ir in 1:nr_g
            izm, izp = max(iz - 1, 1), min(iz + 1, nz_g)
            Vs[ir, iz]   = 0.25   * (tmp[ir, izm]  + 2tmp[ir, iz]  + tmp[ir, izp])
            rhog[ir, iz] = 0.25   * (rtmp[ir, izm] + 2rtmp[ir, iz] + rtmp[ir, izp])
        end
    end
    sigma_s = 1.0 ./ rhog

    # ── Electric field  E = −∇φ,  and current density  J = σE ────────────────
    Er_g = Matrix{Float64}(undef, nr_g, nz_g)
    Ez_g = Matrix{Float64}(undef, nr_g, nz_g)
    for iz in 1:nz_g, ir in 1:nr_g
        irm, irp = max(ir - 1, 1), min(ir + 1, nr_g)
        izm, izp = max(iz - 1, 1), min(iz + 1, nz_g)
        Er_g[ir, iz] = -(Vs[irp, iz] - Vs[irm, iz]) / ((irp - irm) * dr_g)
        Ez_g[ir, iz] = -(Vs[ir, izp] - Vs[ir, izm]) / ((izp - izm) * dz_g)
    end
    # E_r = 0 on BOTH radial boundaries — each is an exact physical condition:
    # the symmetry axis, and the periodic-array mid-plane at r = domain_radius
    # (zero radial current).  Enforcing it makes J exactly vertical at x = ±15,
    # rather than leaving the small residual of a one-sided difference there.
    Er_g[1, :]    .= 0.0
    Er_g[nr_g, :] .= 0.0
    Jr_g = sigma_s .* Er_g
    Jz_g = sigma_s .* Ez_g

    # Mirror r → -r for full symmetric xz display
    # V_full[ix, iz] = potential at (x_g[ix], z_g[iz])
    x_g    = range(-domain_radius, domain_radius, length = 2 * nr_g - 1)
    V_full = vcat(Vg[nr_g:-1:2, :], Vg)   # (2*nr_g-1) × nz_g

    # ── Plot ──────────────────────────────────────────────────────────────────
    # Almost the whole 100 μV drop is taken up by the cell/epithelium, so on a
    # single linear scale the apical (z > 0) seawater is one flat colour.  The
    # variation there is a tiny ADDITIVE offset at the extreme end of the range
    # (not a multiplicative dynamic range), so a log scale would compress it
    # further rather than reveal it.  Instead the image is split at the epithelium's
    # apical face (z = 0) and each part gets its own auto-scaled LINEAR range and
    # its own colourbar, with distinct colormaps so the two can't be confused.
    iz0 = findfirst(>=(split_z), z_g)             # first grid row at/above split_z
    iz0 = iz0 === nothing ? nz_g : clamp(iz0, 2, nz_g)   # keep both slices non-empty
    V_lo = @view V_full[:, 1:iz0-1]               # below split: cell, epithelium, basal
    V_hi = @view V_full[:, iz0:end]               # above split: apical / lumen side
    lo_range = extrema(V_lo)
    hi_range = extrema(V_hi)

    # Apical side: colour the ELEVATION above the reference, u = φ − apical_ref
    # (0 in the far lumen, maximal at the apical pore).  Around a point current sink
    # u ~ 1/distance, so u genuinely spans decades across the apical half-space —
    # multiplicative range, which is what a log map is for: even contrast per decade,
    # accentuating the steep near field right at the apical membrane.
    is_log = apical_scale in (log10, log, log2)
    U_hi   = max.(V_hi .- apical_ref, 0.0)
    u_top  = apical_max === nothing ? maximum(U_hi) : apical_max
    u_bot  = apical_min !== nothing ? apical_min :
             (is_log ? u_top / 10.0^apical_decades : 0.0)
    U_hi   = clamp.(U_hi, u_bot, u_top)

    scale_label = apical_scale === identity ? "linear" : string(nameof(apical_scale))

    println("Potential range  below split : $(round.(lo_range .* 1e6, digits = 3)) μV")
    println("Potential range  above split : $(round.(hi_range .* 1e6, digits = 3)) μV",
            "  (span $(round((hi_range[2]-hi_range[1])*1e6, digits = 4)) μV)")
    println("Apical colour: u = φ − ref ∈ [$(round(u_bot*1e6, digits = 5)), ",
            "$(round(u_top*1e6, digits = 4))] μV, scale=$(scale_label)",
            is_log ? ", $(apical_decades) decades" : "", ", cmap=$(apical_colormap)")

    fig = Figure(size = (800, 600))   # tall: x spans 10 μm, z spans 50 μm
    ax  = Axis(fig[1, 1]; xlabel = "x (μm)", ylabel = "z (μm)", aspect = DataAspect(),
        title = "$(Species) receptor · epithelium: $(epithelium_label)",
        subtitle = "z<0 linear · z>0 φ−V_ref ($(scale_label)) · arrows J=σE",
        subtitlesize = 12)
    hm_lo = heatmap!(ax, x_g, z_g[1:iz0-1], V_lo;
                     colormap = basal_colormap, colorrange = lo_range)
    hm_hi = heatmap!(ax, x_g, z_g[iz0:end], U_hi;
                     colormap = apical_colormap, colorrange = (u_bot, u_top),
                     colorscale = apical_scale)
    Colorbar(fig[1, 3], hm_lo; label = "V   (z < $(split_z))")
    Colorbar(fig[1, 4], hm_hi; label = "φ − V_ref  (V, $(scale_label))   z > $(split_z)")

    # ── Current-density arrows  J = σE ───────────────────────────────────────
    # |J| spans ~6 decades (cytoplasm/seawater vs the insulating epithelium), so
    # arrow length is log-scaled over `arrow_decades` below the maximum: full
    # length in the cell, still visible in seawater, and vanishing in the barrier.
    function sample_J(r, z)
        r  = clamp(r, 0.0, domain_radius)
        z  = clamp(z, z_ref, z_lumen_ref)
        ir = clamp(floor(Int, r / dr_g) + 1, 1, nr_g - 1)
        iz = clamp(floor(Int, (z - z_ref) / dz_g) + 1, 1, nz_g - 1)
        fr = (r - r_g[ir]) / dr_g
        fz = (z - z_g[iz]) / dz_g
        jr = (1-fr)*(1-fz)*Jr_g[ir,iz]   + fr*(1-fz)*Jr_g[ir+1,iz] +
             (1-fr)*fz    *Jr_g[ir,iz+1] + fr*fz    *Jr_g[ir+1,iz+1]
        jz = (1-fr)*(1-fz)*Jz_g[ir,iz]   + fr*(1-fz)*Jz_g[ir+1,iz] +
             (1-fr)*fz    *Jz_g[ir,iz+1] + fr*fz    *Jz_g[ir+1,iz+1]
        return jr, jz
    end

    # Sample right out to ±domain_radius so the periodic-array symmetry is visible:
    # the edge column of arrows must be exactly vertical.
    ax_x = range(-domain_radius, domain_radius, length = n_arrow_x)
    ax_z = range(z_ref + 0.05 * (z_lumen_ref - z_ref),
                 z_lumen_ref - 0.05 * (z_lumen_ref - z_ref), length = n_arrow_z)

    axp = Float64[]; azp = Float64[]; aJx = Float64[]; aJz = Float64[]
    for x in ax_x, z in ax_z
        jr, jz = sample_J(abs(x), z)
        push!(axp, x); push!(azp, z)
        push!(aJx, x < 0 ? -jr : jr); push!(aJz, jz)
    end

    amag = hypot.(aJx, aJz)
    Jmax = maximum(amag)
    arrow_len = 0.75 * min(step(ax_x), step(ax_z))   # max arrow length (μm)

    # Split by side of z = 0 so each set can be styled against its own colormap.
    # (The log-scaled apical map is mostly mid-to-bright viridis, so black reads
    # better there than white — especially over the bright peak at the pore.)
    xs_lo = Float64[]; zs_lo = Float64[]; us_lo = Float64[]; ws_lo = Float64[]
    xs_hi = Float64[]; zs_hi = Float64[]; us_hi = Float64[]; ws_hi = Float64[]
    for k in eachindex(amag)
        m = amag[k]
        m <= 0 && continue
        s = clamp((log10(m / Jmax) + arrow_decades) / arrow_decades, 0.0, 1.0)
        s < 0.03 && continue      # essentially no current here (epithelium)
        u = aJx[k] / m * s * arrow_len
        w = aJz[k] / m * s * arrow_len
        if azp[k] > split_z
            push!(xs_hi, axp[k]); push!(zs_hi, azp[k]); push!(us_hi, u); push!(ws_hi, w)
        else
            push!(xs_lo, axp[k]); push!(zs_lo, azp[k]); push!(us_lo, u); push!(ws_lo, w)
        end
    end

    arrows2d!(ax, xs_lo, zs_lo, us_lo, ws_lo; lengthscale = 1.0, color = :black,
              shaftwidth = 1.4, tiplength = 7, tipwidth = 6)
    arrows2d!(ax, xs_hi, zs_hi, us_hi, ws_hi; lengthscale = 1.0, color = :black,
              shaftwidth = 1.4, tiplength = 7, tipwidth = 6)

    # ── Cell outline ──────────────────────────────────────────────────────────
    cell_r = [p[1] for p in profile]
    cell_z = [p[2] for p in profile]
    lines!(ax,  cell_r, cell_z; color = :white, linewidth = 1.5)
    lines!(ax, -cell_r, cell_z; color = :white, linewidth = 1.5)

    # ── Epithelium barrier outline (z=0 and z=-H, cell rim → scene edge) ───────
    lines!(ax, [ r_apical,  domain_radius], [0.0, 0.0]; color = :white, linewidth = 1.5, linestyle = :dash)
    lines!(ax, [-r_apical, -domain_radius], [0.0, 0.0]; color = :white, linewidth = 1.5, linestyle = :dash)
    lines!(ax, [ r_basal,   domain_radius], [-H, -H];   color = :white, linewidth = 1.5, linestyle = :dash)
    lines!(ax, [-r_basal,  -domain_radius], [-H, -H];   color = :white, linewidth = 1.5, linestyle = :dash)

    # ── Potential profile along the axis (x = 0) ──────────────────────────────
    # Uses the RAW (unsmoothed) grid column at r = 0.  Sharing/linking the z axis
    # with the map lets each feature be read off at the depth where it occurs: the
    # profile is flat in both baths and takes almost the whole drop in two steps,
    # at the apical (z = 0) and basal (z = -H) membranes.
    phi_axis = Vg[1, :] .* 1e6          # μV, along r = 0
    ax_p = Axis(fig[1, 2]; xlabel = "φ along x=0  (μV)",
                xlabelsize = 11, xticklabelsize = 9)
    hlines!(ax_p, [0.0, -H]; color = :gray50, linestyle = :dash, linewidth = 1)
    lines!(ax_p, phi_axis, collect(z_g); color = :black, linewidth = 1.6)
    linkyaxes!(ax, ax_p)
    ylims!(ax_p, z_ref, z_lumen_ref)   # linked, so this pins BOTH; without it the
                                       # profile's autolimit padding blanks the map
    hideydecorations!(ax_p; grid = false)
    colsize!(fig.layout, 2, Relative(0.26))

    println("Axial profile: φ(top)=$(round(phi_axis[end], digits=2)) μV, ",
            "φ(bottom)=$(round(phi_axis[1], digits=2)) μV")

    display(fig)

    return fig
end

# Colour knobs live in the APICAL_* / BASAL_* / SPLIT_Z constants above.
# Deliberately passed nothing here: an explicit keyword would override those.
fig = plot_rz_field(vol_grid, sol, profile)

# ══════════════════════════════════════════════════════════════════════════════
# Membrane potentials
# ══════════════════════════════════════════════════════════════════════════════

function nearest_node_value(vol_grid, sol, r, z)
    coord = vol_grid[Coordinates]
    d2 = (coord[1, :] .- r).^2 .+ (coord[2, :] .- z).^2
    i  = argmin(d2)
    return sol[1, i], sqrt(d2[i])
end

"""
    membrane_potential(vol_grid, sol; r_patch, z_outer, z_inner, label, r_hole, r_probe)

Transmembrane potential across a membrane patch: seawater-side (z_outer) minus
cytoplasm-side (z_inner). Reports both a single-point value at radius `r_probe`
(the axis by default) and the average over all mesh nodes of the patch,
r ∈ [`r_hole`, `r_patch`], at each face.

`r_hole` is nonzero for the apical patch when a kinocilium punches it out; there the
axis is cytoplasm, not membrane, so `r_probe` must sit inside the annulus instead.
"""
function membrane_potential(vol_grid, sol; r_patch, z_outer, z_inner, label,
                            r_hole = 0.0, r_probe = 0.0)
    coord = vol_grid[Coordinates]
    r = coord[1, :]
    z = coord[2, :]

    v_outer_c, d_outer = nearest_node_value(vol_grid, sol, r_probe, z_outer)
    v_inner_c, d_inner = nearest_node_value(vol_grid, sol, r_probe, z_inner)

    outer_mask = (abs.(z .- z_outer) .< 1e-6) .& (r .<= r_patch + 1e-6) .& (r .>= r_hole - 1e-6)
    inner_mask = (abs.(z .- z_inner) .< 1e-6) .& (r .<= r_patch + 1e-6) .& (r .>= r_hole - 1e-6)
    v_outer_avg = sum(sol[1, outer_mask]) / count(outer_mask)
    v_inner_avg = sum(sol[1, inner_mask]) / count(inner_mask)

    ΔV_center = v_outer_c - v_inner_c
    ΔV_avg    = v_outer_avg - v_inner_avg

    println("$label membrane potential (seawater-side minus cytoplasm-side):")
    println("  at r = $(round(r_probe, digits=3)) μm: $(round(ΔV_center*1e6, digits=2)) μV",
            "  (nearest nodes $(round(d_outer,digits=4))/$(round(d_inner,digits=4)) μm from the probe point)")
    println("  patch average:  $(round(ΔV_avg*1e6, digits=2)) μV",
            "  ($(count(outer_mask)) outer / $(count(inner_mask)) inner nodes)")
    return (; ΔV_center, ΔV_avg)
end

println()
apical = membrane_potential(vol_grid, sol;
    r_patch = r_apical, z_outer = 0.0,  z_inner = -membrane_thickness,        label = "Apical",
    r_hole  = kino_hole, r_probe = (kino_hole + r_apical) / 2)
basal  = membrane_potential(vol_grid, sol;
    r_patch = r_basal,  z_outer = -H,   z_inner = -(H - membrane_thickness),  label = "Basal")

println()
println("Sanity check: apical_ΔV - basal_ΔV = ",
        "$(round((apical.ΔV_center - basal.ΔV_center)*1e6, digits=2)) μV",
        "  (should ≈ V_lumen_ref = $(V_lumen_ref*1e6) μV, modulo small bulk drops)")

save("receptor_in_epithelium.png", fig)
