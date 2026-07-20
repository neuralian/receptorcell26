import Pkg
Pkg.activate(@__DIR__)

using GLMakie
using GeometryBasics
using ExtendableGrids
using SimplexGridFactory
using Triangulate
using VoronoiFVM

# ── Geometry constants (all lengths in μm) ────────────────────────────────────
# The cell is a flask / truncated cone: a wide basal (bottom) end and a narrow
# apical (top) end, so the flat apical membrane patch has 1/5 the area of the
# flat basal membrane patch.  Since area ∝ r², r_apical = r_basal · √(1/5).
#
# The cell is embedded in an EPITHELIUM: a high-resistance ("dielectric") sheet
# filling the annulus around the cell between z = -H (basal) and z = 0 (apical),
# from the cell's lateral surface out to the edge of the scene.  It stands in for
# the surrounding epithelial cells / tight junctions and forces the applied
# transepithelial current through the receptor cell rather than around it.
const receptor_height   = 15.0
const basal_diameter    = 4.0            # wide (basal) end diameter
const bevel_radius      = 0.5
const n_bevel           = 8
const apical_area_ratio = 1 / 5          # area(apical membrane) / area(basal membrane)

const H = receptor_height

# Basal (wide) end: outer radius and flat membrane-patch radius
const R_bottom = basal_diameter / 2
const r_basal  = R_bottom - bevel_radius

# Apical (narrow) end: patch radius set so area_apical = apical_area_ratio · area_basal
const r_apical = r_basal * sqrt(apical_area_ratio)
const R_top    = r_apical + bevel_radius

const R_mid    = (R_top + R_bottom) / 2  # lateral-wall radius at mid-height (seeding)

@assert 0 < bevel_radius < R_top "bevel_radius must be in (0, R_top)"
@assert 2 * bevel_radius < H "bevel_radius too large relative to receptor_height"
@assert 0 < r_apical < r_basal "apical patch must be narrower than basal patch"

# ── Surface region tags ───────────────────────────────────────────────────────
const REGION_NAMES = [
    :apical_membrane,
    :apical_cap,
    :apical_bevel,
    :lateral,
    :basal_bevel,
    :basal_cap,
    :basal_membrane,
]
const REGION_COLORS = Dict(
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

membrane_conductance(R_total, r) = 1 / (R_total * π * r^2)

function membrane_parameters(r_apical, r_basal)
    area_apical = π * r_apical^2
    area_basal  = π * r_basal^2
    g_apical = membrane_conductance(R_apical_total, r_apical)
    g_basal  = membrane_conductance(R_basal_total,  r_basal)
    @assert isapprox(1 / (g_apical * area_apical), R_apical_total; rtol = 1e-9)
    @assert isapprox(1 / (g_basal  * area_basal),  R_basal_total;  rtol = 1e-9)
    effective_specific_R_apical = R_apical_total * area_apical / 1e8
    effective_specific_R_basal  = R_basal_total  * area_basal  / 1e8
    return (; g_apical, g_basal, area_apical, area_basal,
              effective_specific_R_apical, effective_specific_R_basal)
end

# ── Applied field / domain ────────────────────────────────────────────────────
const z_ref_depth   = 10.0
const z_ref         = -H - z_ref_depth
const z_lumen_ref   = 25.0
const V_lumen_ref   = -100e-6    # V, negative → E field points +z
const domain_radius = 25.0

# ── Bulk resistivities ────────────────────────────────────────────────────────
const rho_cytoplasm_Ωcm = 40.0
const rho_seawater_Ωcm  = 25.0
const CM_TO_UM           = 1.0e4
const rho_cytoplasm  = rho_cytoplasm_Ωcm * CM_TO_UM
const rho_seawater   = rho_seawater_Ωcm  * CM_TO_UM
const sigma_cytoplasm = 1 / rho_cytoplasm
const sigma_seawater  = 1 / rho_seawater

# ── Membrane shell ────────────────────────────────────────────────────────────
const membrane_thickness = 0.1   # μm
const dielectric_factor  = 1.0e3
@assert membrane_thickness < bevel_radius

"""
    receptor_profile(; radius_top, radius_bottom, height, bevel, z_top, ra, rb)

Meridian (r, z) profile traced from apical pole (r=0, z=z_top) to basal pole
(r=0, z=z_top-height). The lateral wall slopes from `radius_top` (apical) to
`radius_bottom` (basal), giving a truncated-cone / flask shape.  Used directly
as the 2D mesh boundary (no revolution).
Returns `(pts, tags)` where `tags[i]` labels the segment from `pts[i]` to `pts[i+1]`.
"""
function receptor_profile(; radius_top = R_top, radius_bottom = R_bottom,
                            height = H, bevel = bevel_radius,
                            z_top = 0.0, ra = r_apical, rb = r_basal)
    b = bevel
    pts  = Tuple{Float64,Float64}[]
    tags = Symbol[]

    push!(pts, (0.0, z_top))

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

inner_profile, _ = receptor_profile(
    radius_top    = R_top    - membrane_thickness,
    radius_bottom = R_bottom - membrane_thickness,
    height        = H        - 2membrane_thickness,
    bevel         = bevel_radius - membrane_thickness,
    z_top         = -membrane_thickness,
)

println("Receptor cell (truncated cone): apical Ø=$(round(2r_apical,digits=3)) μm, ",
        "basal Ø=$(basal_diameter) μm, height=$(receptor_height) μm, bevel=$(bevel_radius) μm")
println("Membrane patches: r_apical=$(r_apical) μm, r_basal=$(r_basal) μm")
println("Epithelium barrier: z ∈ [$(-H), 0] μm, r ∈ [cell wall, $(domain_radius)] μm")

membrane = membrane_parameters(r_apical, r_basal)
println("Apical: R_total=$(R_apical_total/1e9) GΩ, area=$(round(membrane.area_apical,digits=3)) μm², ",
        "eff. specific R=$(round(membrane.effective_specific_R_apical,digits=1)) Ω·cm²")
println("Basal:  R_total=$(R_basal_total/1e9) GΩ, area=$(round(membrane.area_basal,digits=3)) μm², ",
        "eff. specific R=$(round(membrane.effective_specific_R_basal,digits=1)) Ω·cm²")

# ── 2D profile visualization (meridian cross-section) ────────────────────────
let
    fig = Figure(size = (700, 700))
    ax  = Axis(fig[1, 1]; xlabel = "r (μm)", ylabel = "z (μm)", aspect = DataAspect(),
        title = "Receptor cell in epithelium — meridian profile")

    for i in 1:length(profile)-1
        r1, z1 = profile[i];  r2, z2 = profile[i+1]
        lines!(ax, [r1, r2], [z1, z2]; color = REGION_COLORS[tags[i]], linewidth = 3)
        lines!(ax, [-r1, -r2], [z1, z2]; color = REGION_COLORS[tags[i]], linewidth = 3)
    end

    # Epithelium barrier top (z=0) and bottom (z=-H) surfaces
    lines!(ax, [ r_apical,  domain_radius], [0.0, 0.0]; color = :purple, linewidth = 3)
    lines!(ax, [-r_apical, -domain_radius], [0.0, 0.0]; color = :purple, linewidth = 3)
    lines!(ax, [ r_basal,   domain_radius], [-H, -H];   color = :purple, linewidth = 3)
    lines!(ax, [-r_basal,  -domain_radius], [-H, -H];   color = :purple, linewidth = 3)

    lines!(ax,
        [0, domain_radius, domain_radius, -domain_radius, -domain_radius, 0],
        [z_lumen_ref, z_lumen_ref, z_ref, z_ref, z_lumen_ref, z_lumen_ref];
        color = :gray40, linewidth = 1, linestyle = :dash)

    Legend(fig[1, 2],
        [LineElement(color = REGION_COLORS[n], linewidth = 3) for n in REGION_NAMES],
        string.(REGION_NAMES), "Surface regions"; framevisible = false)

    display(fig)
end

# ── Facet / cell region markers ───────────────────────────────────────────────
const FACET_INNER_SHELL    = 20
const FACET_WALL_APICAL    = 21
const FACET_WALL_BASAL     = 22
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

# ── Shell resistivities ───────────────────────────────────────────────────────
rho_apical_shell     = (R_apical_total * membrane.area_apical) / membrane_thickness
rho_basal_shell      = (R_basal_total  * membrane.area_basal)  / membrane_thickness
rho_dielectric_shell = dielectric_factor * min(rho_apical_shell, rho_basal_shell)

# Epithelium is a bulk dielectric barrier: same insulating resistivity as the
# cell's lateral dielectric shell, so it is effectively non-conducting compared
# to the through-cell path and to seawater.
rho_epithelium = rho_dielectric_shell

sigma_apical_shell     = 1 / rho_apical_shell
sigma_basal_shell      = 1 / rho_basal_shell
sigma_dielectric_shell = 1 / rho_dielectric_shell
sigma_epithelium       = 1 / rho_epithelium

sigma_by_region = [sigma_cytoplasm, sigma_apical_shell, sigma_basal_shell,
                   sigma_dielectric_shell, sigma_seawater, sigma_epithelium]

println()
println("Shell / barrier resistivities:")
println("  apical:     ρ=$(round(rho_apical_shell/CM_TO_UM/1e6,digits=1)) MΩ·cm")
println("  basal:      ρ=$(round(rho_basal_shell/CM_TO_UM/1e6,digits=1)) MΩ·cm")
println("  dielectric: ρ=$(round(rho_dielectric_shell/CM_TO_UM/1e6,digits=1)) MΩ·cm")
println("  epithelium: ρ=$(round(rho_epithelium/CM_TO_UM/1e6,digits=1)) MΩ·cm")

# ── Triangle area constraints (μm²) ──────────────────────────────────────────
const maxvol_shell     = 0.002
const maxvol_cytoplasm = 0.5
# Fine bulk cells: the FE gradient is constant per triangle, so coarse seawater
# elements make E (and hence the field lines) change direction in visible steps.
const maxvol_seawater  = 2.0
const maxvol_epithelium = 2.0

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
# outer_idx[1]     = apical pole        (0,  0)
# outer_idx[end]   = basal pole         (0, -H)
# outer_idx[2]     = apical rim         (r_apical,  0)        ← apical partition wall / epi top
# outer_idx[end-1] = basal rim          (r_basal,  -H)        ← basal partition wall / epi bottom
# inner_idx[1]     = inner apical pole  (0, -membrane_thickness)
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
facet!(builder, [outer_idx[2], inner_idx[2]])

facetregion!(builder, FACET_WALL_BASAL)
facet!(builder, [outer_idx[end-1], inner_idx[end-1]])

# Epithelium slab: horizontal interfaces from the cell rim to the domain edge
facetregion!(builder, FACET_EPI_TOP)
facet!(builder, [outer_idx[2], E_top])       # z = 0,  apical rim → edge

facetregion!(builder, FACET_EPI_BOTTOM)
facet!(builder, [outer_idx[end-1], E_bot])   # z = -H, basal rim → edge

# Interior region seeds
cellregion!(builder, CELLREGION_CYTOPLASM);        maxvolume!(builder, maxvol_cytoplasm)
regionpoint!(builder, 0.1, -H / 2)

cellregion!(builder, CELLREGION_APICAL_SHELL);     maxvolume!(builder, maxvol_shell)
regionpoint!(builder, r_apical / 2, -membrane_thickness / 2)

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
    r_mid = (edge.coord[1, 1] + edge.coord[1, 2]) / 2
    f[1]  = r_mid * data.sigma_by_region[edge.region] * (u[1, 1] - u[1, 2])
end

function bcondition!(f, u, bnode, data)
    boundary_dirichlet!(f, u, bnode; species = 1, region = FACET_DOMAIN_TOP,    value = V_lumen_ref)
    boundary_dirichlet!(f, u, bnode; species = 1, region = FACET_DOMAIN_BOTTOM, value = 0.0)
end

sys = VoronoiFVM.System(vol_grid; flux = flux!, bcondition = bcondition!,
                         species = [1], data = (; sigma_by_region))

println("Solving...")
sol = VoronoiFVM.solve(sys)
println("Solve complete. Potential range: $(extrema(sol[1, :])) V")

# ══════════════════════════════════════════════════════════════════════════════
# Visualize potential and electric field lines
# ══════════════════════════════════════════════════════════════════════════════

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
                        n_arrow_x = 21, n_arrow_z = 17, arrow_decades = 4.0,
                        split_z         = 0.0,
                        apical_scale    = log10,
                        apical_decades  = 2.5,
                        apical_colormap = :viridis,
                        apical_ref      = V_lumen_ref,
                        apical_max      = nothing,
                        apical_min      = nothing,
                        basal_colormap  = :rainbow)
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
    Er_g[1, :] .= 0.0            # E_r = 0 on the symmetry axis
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

    fig = Figure(size = (1020, 780))
    ax  = Axis(fig[1, 1]; xlabel = "x (μm)", ylabel = "z (μm)", aspect = DataAspect(),
        title = "Receptor Cell in Epithelium",
        subtitle = "z<$(split_z): potential (linear)   ·   z>$(split_z): φ − V_ref ($(scale_label))   ·   arrows: J = σE (length ∝ log|J|)")
    hm_lo = heatmap!(ax, x_g, z_g[1:iz0-1], V_lo;
                     colormap = basal_colormap, colorrange = lo_range)
    hm_hi = heatmap!(ax, x_g, z_g[iz0:end], U_hi;
                     colormap = apical_colormap, colorrange = (u_bot, u_top),
                     colorscale = apical_scale)
    Colorbar(fig[1, 2], hm_lo; label = "V   (z < $(split_z))")
    Colorbar(fig[1, 3], hm_hi; label = "φ − V_ref  (V, $(scale_label))   z > $(split_z)")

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

    ax_x = range(-0.93 * domain_radius, 0.93 * domain_radius, length = n_arrow_x)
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

    display(fig)

    return fig
end

# Colour knobs for the apical (z > split_z) panel — see plot_rz_field docstring.
# apical_scale:   log10 (default) | identity | sqrt
# apical_decades: smaller ⇒ more contrast at the membrane (try 1.5–2.0)
# apical_max:     set below the peak to saturate the hotspot; nothing ⇒ data peak
fig = plot_rz_field(vol_grid, sol, profile;
                    apical_scale    = log10,
                    apical_decades  = 2.5,
                    apical_colormap = :viridis,
                    apical_max      = nothing,
                    apical_min      = nothing)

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
    membrane_potential(vol_grid, sol; r_patch, z_outer, z_inner, label)

Transmembrane potential across a membrane patch: seawater-side (z_outer) minus
cytoplasm-side (z_inner). Reports both the on-axis center value and the average
over all mesh nodes within r_patch of the axis at each face.
"""
function membrane_potential(vol_grid, sol; r_patch, z_outer, z_inner, label)
    coord = vol_grid[Coordinates]
    r = coord[1, :]
    z = coord[2, :]

    v_outer_c, d_outer = nearest_node_value(vol_grid, sol, 0.0, z_outer)
    v_inner_c, d_inner = nearest_node_value(vol_grid, sol, 0.0, z_inner)

    outer_mask = (abs.(z .- z_outer) .< 1e-6) .& (r .<= r_patch + 1e-6)
    inner_mask = (abs.(z .- z_inner) .< 1e-6) .& (r .<= r_patch + 1e-6)
    v_outer_avg = sum(sol[1, outer_mask]) / count(outer_mask)
    v_inner_avg = sum(sol[1, inner_mask]) / count(inner_mask)

    ΔV_center = v_outer_c - v_inner_c
    ΔV_avg    = v_outer_avg - v_inner_avg

    println("$label membrane potential (seawater-side minus cytoplasm-side):")
    println("  at axis center: $(round(ΔV_center*1e6, digits=2)) μV",
            "  (nearest nodes $(round(d_outer,digits=4))/$(round(d_inner,digits=4)) μm from exact pole)")
    println("  patch average:  $(round(ΔV_avg*1e6, digits=2)) μV",
            "  ($(count(outer_mask)) outer / $(count(inner_mask)) inner nodes)")
    return (; ΔV_center, ΔV_avg)
end

println()
apical = membrane_potential(vol_grid, sol;
    r_patch = r_apical, z_outer = 0.0,  z_inner = -membrane_thickness,        label = "Apical")
basal  = membrane_potential(vol_grid, sol;
    r_patch = r_basal,  z_outer = -H,   z_inner = -(H - membrane_thickness),  label = "Basal")

println()
println("Sanity check: apical_ΔV - basal_ΔV = ",
        "$(round((apical.ΔV_center - basal.ΔV_center)*1e6, digits=2)) μV",
        "  (should ≈ V_lumen_ref = $(V_lumen_ref*1e6) μV, modulo small bulk drops)")

save("receptor_in_epithelium.png", fig)
