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

membrane = membrane_parameters(r_apical, r_basal)
println("Apical: R_total=$(R_apical_total/1e9) GΩ, area=$(round(membrane.area_apical,digits=3)) μm², ",
        "eff. specific R=$(round(membrane.effective_specific_R_apical,digits=1)) Ω·cm²")
println("Basal:  R_total=$(R_basal_total/1e9) GΩ, area=$(round(membrane.area_basal,digits=3)) μm², ",
        "eff. specific R=$(round(membrane.effective_specific_R_basal,digits=1)) Ω·cm²")

# ── 2D profile visualization (meridian cross-section) ────────────────────────
let
    fig = Figure(size = (700, 700))
    ax  = Axis(fig[1, 1]; xlabel = "r (μm)", ylabel = "z (μm)", aspect = DataAspect(),
        title = "Receptor cell meridian profile")

    for i in 1:length(profile)-1
        r1, z1 = profile[i];  r2, z2 = profile[i+1]
        lines!(ax, [r1, r2], [z1, z2]; color = REGION_COLORS[tags[i]], linewidth = 3)
        lines!(ax, [-r1, -r2], [z1, z2]; color = REGION_COLORS[tags[i]], linewidth = 3)
    end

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
const FACET_AXIS           = 100
const FACET_DOMAIN_TOP     = 101
const FACET_DOMAIN_BOTTOM  = 102
const FACET_DOMAIN_LATERAL = 103

const CELLREGION_CYTOPLASM        = 1
const CELLREGION_APICAL_SHELL     = 2
const CELLREGION_BASAL_SHELL      = 3
const CELLREGION_DIELECTRIC_SHELL = 4
const CELLREGION_SEAWATER         = 5

# ── Shell resistivities ───────────────────────────────────────────────────────
rho_apical_shell     = (R_apical_total * membrane.area_apical) / membrane_thickness
rho_basal_shell      = (R_basal_total  * membrane.area_basal)  / membrane_thickness
rho_dielectric_shell = dielectric_factor * min(rho_apical_shell, rho_basal_shell)

sigma_apical_shell     = 1 / rho_apical_shell
sigma_basal_shell      = 1 / rho_basal_shell
sigma_dielectric_shell = 1 / rho_dielectric_shell

sigma_by_region = [sigma_cytoplasm, sigma_apical_shell, sigma_basal_shell,
                   sigma_dielectric_shell, sigma_seawater]

println()
println("Shell resistivities:")
println("  apical:     ρ=$(round(rho_apical_shell/CM_TO_UM/1e6,digits=1)) MΩ·cm")
println("  basal:      ρ=$(round(rho_basal_shell/CM_TO_UM/1e6,digits=1)) MΩ·cm")
println("  dielectric: ρ=$(round(rho_dielectric_shell/CM_TO_UM/1e6,digits=1)) MΩ·cm")

# ── Triangle area constraints (μm²) ──────────────────────────────────────────
const maxvol_shell     = 0.002
const maxvol_cytoplasm = 1.0
const maxvol_seawater  = 20.0

# ── Build 2D axisymmetric mesh ────────────────────────────────────────────────
#
# Domain is the (r, z) half-plane r ∈ [0, domain_radius], z ∈ [z_ref, z_lumen_ref].
# The cell outer profile and inward-offset inner profile bound the membrane shell.
# Five axis segments cover r=0 from top to bottom, forming the symmetry boundary.
# Two short partition walls split the shell into apical / dielectric / basal sub-regions.

builder = SimplexGridBuilder(Generator = Triangulate)

# Domain corners
A = point!(builder, 0.0,           z_lumen_ref)   # top-left  (axis)
B = point!(builder, domain_radius, z_lumen_ref)   # top-right
C = point!(builder, domain_radius, z_ref)          # bottom-right
D = point!(builder, 0.0,           z_ref)          # bottom-left (axis)

# Cell profile vertices
outer_idx = [point!(builder, p[1], p[2]) for p in profile]
inner_idx = [point!(builder, p[1], p[2]) for p in inner_profile]
# outer_idx[1]     = apical pole        (0,  0)
# outer_idx[end]   = basal pole         (0, -H)
# outer_idx[2]     = apical rim         (r_apical,  0)        ← apical partition wall
# outer_idx[end-1] = basal rim          (r_basal,  -H)        ← basal partition wall
# inner_idx[1]     = inner apical pole  (0, -membrane_thickness)
# inner_idx[end]   = inner basal pole   (0, -(H-membrane_thickness))

# Domain boundary
facetregion!(builder, FACET_DOMAIN_TOP);     facet!(builder, [A, B])
facetregion!(builder, FACET_DOMAIN_LATERAL); facet!(builder, [B, C])
facetregion!(builder, FACET_DOMAIN_BOTTOM);  facet!(builder, [C, D])

# Symmetry axis — five contiguous segments from D up to A
facetregion!(builder, FACET_AXIS)
facet!(builder, [D,              outer_idx[end]])   # below cell (seawater)
facet!(builder, [outer_idx[end], inner_idx[end]])   # basal shell
facet!(builder, [inner_idx[end], inner_idx[1]])     # cytoplasm
facet!(builder, [inner_idx[1],   outer_idx[1]])     # apical shell
facet!(builder, [outer_idx[1],   A])                # above cell (seawater)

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

# Interior region seeds
cellregion!(builder, CELLREGION_CYTOPLASM);        maxvolume!(builder, maxvol_cytoplasm)
regionpoint!(builder, 0.1, -H / 2)

cellregion!(builder, CELLREGION_APICAL_SHELL);     maxvolume!(builder, maxvol_shell)
regionpoint!(builder, r_apical / 2, -membrane_thickness / 2)

cellregion!(builder, CELLREGION_BASAL_SHELL);      maxvolume!(builder, maxvol_shell)
regionpoint!(builder, r_basal / 2, -(H - membrane_thickness / 2))

cellregion!(builder, CELLREGION_DIELECTRIC_SHELL); maxvolume!(builder, maxvol_shell)
regionpoint!(builder, R_mid - membrane_thickness / 2, -H / 2)

cellregion!(builder, CELLREGION_SEAWATER);         maxvolume!(builder, maxvol_seawater)
regionpoint!(builder, R_bottom + (domain_radius - R_bottom) / 2, -H / 2)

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
    compute_node_gradients(vol_grid, sol)

Area-weighted average of the per-triangle linear gradient of `sol`, accumulated
at each mesh node.  Returns `(Gr, Gz)`: node arrays of ∂φ/∂r and ∂φ/∂z.
"""
function compute_node_gradients(vol_grid, sol)
    coord = vol_grid[Coordinates]
    cells = vol_grid[CellNodes]
    Gr = zeros(num_nodes(vol_grid))
    Gz = zeros(num_nodes(vol_grid))
    w  = zeros(num_nodes(vol_grid))
    for k in 1:num_cells(vol_grid)
        i1, i2, i3 = cells[1, k], cells[2, k], cells[3, k]
        r1, z1 = coord[1, i1], coord[2, i1]
        r2, z2 = coord[1, i2], coord[2, i2]
        r3, z3 = coord[1, i3], coord[2, i3]
        v1, v2, v3 = sol[1, i1], sol[1, i2], sol[1, i3]
        det = r1 * (z2 - z3) + r2 * (z3 - z1) + r3 * (z1 - z2)
        abs(det) < 1e-14 && continue
        gr   = (v1 * (z2 - z3) + v2 * (z3 - z1) + v3 * (z1 - z2)) / det
        gz   = (v1 * (r3 - r2) + v2 * (r1 - r3) + v3 * (r2 - r1)) / det
        area = 0.5 * abs(det)
        for n in (i1, i2, i3)
            Gr[n] += area * gr
            Gz[n] += area * gz
            w[n]  += area
        end
    end
    valid = w .> 0
    Gr[valid] ./= w[valid]
    Gz[valid] ./= w[valid]
    return Gr, Gz
end

"""
    plot_rz_field(vol_grid, sol, profile; n_field_lines, field_step)

Smooth potential heatmap with electric-field lines overlaid.  The (r,z)
solution is mirrored to (-r,z) for the full symmetric xz cross-section.

Field lines are integrated with RK4 from seeds along the bottom boundary
(z = z_ref) upward along E = −∇φ.  The x > 0 path is mirrored to x < 0
for exact left-right symmetry.  `n_field_lines` seeds are placed uniformly
in r ∈ [0, domain_radius); `field_step` (μm) controls integration accuracy.
"""
function plot_rz_field(vol_grid, sol, profile; n_field_lines = 12, field_step = 0.1)
    coord = vol_grid[Coordinates]
    rs    = coord[1, :]
    zs    = coord[2, :]
    vs    = sol[1, :]
    vmin, vmax = extrema(vs)

    Gr, Gz = compute_node_gradients(vol_grid, sol)

    # ── Regular (r,z) grid: potential (barycentric) + field (nearest-node) ───
    # Nearest-node gives blocky Voronoi patches on the coarse seawater mesh.
    # Barycentric interpolation (linear within each triangle) cures this: for
    # each grid point we find the containing triangle via the nearest node's
    # adjacency list, then interpolate the three vertex values.  For the field
    # we keep nearest-node because compute_node_gradients already area-averages
    # element gradients to nodes, giving a smooth scalar field there.
    nr_g, nz_g = 200, 400
    r_g  = range(0.0, domain_radius, length = nr_g)
    z_g  = range(z_ref, z_lumen_ref, length = nz_g)
    dr_g, dz_g = step(r_g), step(z_g)

    conn      = vol_grid[CellNodes]   # 3 × num_cells
    node_tris = [Int[] for _ in 1:num_nodes(vol_grid)]
    for k in 1:num_cells(vol_grid)
        push!(node_tris[conn[1, k]], k)
        push!(node_tris[conn[2, k]], k)
        push!(node_tris[conn[3, k]], k)
    end

    # Barycentric weights of (r,z) within triangle `tri`, or `nothing` if outside.
    # Used to interpolate potential AND gradients linearly within each triangle:
    # nearest-node shading gives piecewise-constant patches that both kink
    # streamlines and (under a high-contrast colormap) show as triangular blocks;
    # barycentric interpolation makes both the potential and field C0-continuous.
    function bary_in(tri, r, z)
        i1 = conn[1, tri]; i2 = conn[2, tri]; i3 = conn[3, tri]
        r1, z1 = coord[1, i1], coord[2, i1]
        r2, z2 = coord[1, i2], coord[2, i2]
        r3, z3 = coord[1, i3], coord[2, i3]
        denom = (z2 - z3) * (r1 - r3) + (r3 - r2) * (z1 - z3)
        abs(denom) < 1e-14 && return nothing
        λ1 = ((z2 - z3) * (r - r3) + (r3 - r2) * (z - z3)) / denom
        λ2 = ((z3 - z1) * (r - r3) + (r1 - r3) * (z - z3)) / denom
        λ3 = 1 - λ1 - λ2
        (λ1 >= -1e-8 && λ2 >= -1e-8 && λ3 >= -1e-8) || return nothing
        return (λ1, λ2, λ3, i1, i2, i3)
    end

    Vg   = Matrix{Float32}(undef, nr_g, nz_g)
    Er_g = Matrix{Float32}(undef, nr_g, nz_g)
    Ez_g = Matrix{Float32}(undef, nr_g, nz_g)
    d2   = similar(rs)
    for iz in 1:nz_g, ir in 1:nr_g
        r, z = r_g[ir], z_g[iz]
        @. d2 = (rs - r)^2 + (zs - z)^2
        kn   = argmin(d2)

        # Fast path: triangles incident to the nearest node.  This misses points
        # whose containing triangle touches none of the nearest node's cells (at
        # mesh-size transitions / skinny triangles), so on a miss fall back to a
        # global triangle scan before nearest-node.  Skipping the scan leaves flat
        # nearest-node patches that read as triangular artifacts under :rainbow.
        hit = nothing
        for tri in node_tris[kn]
            hit = bary_in(tri, r, z); hit !== nothing && break
        end
        if hit === nothing
            for tri in 1:num_cells(vol_grid)
                hit = bary_in(tri, r, z); hit !== nothing && break
            end
        end
        if hit !== nothing
            λ1, λ2, λ3, i1, i2, i3 = hit
            Vg[ir, iz]  = Float32(λ1 * vs[i1]    + λ2 * vs[i2]    + λ3 * vs[i3])
            Er_g[ir,iz] = Float32(λ1 * (-Gr[i1]) + λ2 * (-Gr[i2]) + λ3 * (-Gr[i3]))
            Ez_g[ir,iz] = Float32(λ1 * (-Gz[i1]) + λ2 * (-Gz[i2]) + λ3 * (-Gz[i3]))
        else   # point outside the mesh (domain corners): nearest node
            Vg[ir, iz]  = Float32(vs[kn])
            Er_g[ir,iz] = Float32(-Gr[kn])
            Ez_g[ir,iz] = Float32(-Gz[kn])
        end
    end
    Er_g[1, :] .= 0.0f0   # E_r = 0 on symmetry axis (physical BC; nearest-node noise otherwise nonzero)

    # Mirror r → -r for full symmetric xz display
    # V_full[ix, iz] = potential at (x_g[ix], z_g[iz])
    x_g    = range(-domain_radius, domain_radius, length = 2 * nr_g - 1)
    V_full = vcat(Vg[nr_g:-1:2, :], Vg)   # (2*nr_g-1) × nz_g

    # ── Plot ──────────────────────────────────────────────────────────────────
    fig = Figure(size = (900, 750))
    ax  = Axis(fig[1, 1]; xlabel = "x (μm)", ylabel = "z (μm)", aspect = DataAspect(),
        title = "Receptor Cell in Seawater")
    hm  = heatmap!(ax, x_g, z_g, V_full; colormap = :rainbow, colorrange = (vmin, vmax))
    Colorbar(fig[1, 2], hm; label = "V")

    # ── Electric field lines  E = −∇φ ────────────────────────────────────────
    # Bilinear interpolation of the pre-built (Er_g, Ez_g) grid at any (r,z).
    # Returns unit-length (er, ez); nudges upward in zero-field so RK4 doesn't stall.
    function efield_rz(r, z)
        r  = clamp(r, 0.0, domain_radius)
        z  = clamp(z, z_ref, z_lumen_ref)
        ir = clamp(floor(Int, (r - r_g[1]) / dr_g) + 1, 1, nr_g - 1)
        iz = clamp(floor(Int, (z - z_g[1]) / dz_g) + 1, 1, nz_g - 1)
        fr = (r - r_g[ir]) / dr_g
        fz = (z - z_g[iz]) / dz_g
        er = (1-fr)*(1-fz)*Er_g[ir,iz]   + fr*(1-fz)*Er_g[ir+1,iz] +
             (1-fr)*fz    *Er_g[ir,iz+1] + fr*fz    *Er_g[ir+1,iz+1]
        ez = (1-fr)*(1-fz)*Ez_g[ir,iz]   + fr*(1-fz)*Ez_g[ir+1,iz] +
             (1-fr)*fz    *Ez_g[ir,iz+1] + fr*fz    *Ez_g[ir+1,iz+1]
        len = sqrt(er^2 + ez^2)
        len < 1e-10 && return 0.0, 1.0
        return er / len, ez / len
    end

    # RK4 step in (r,z) space; clamps r ≥ 0 at each sub-step so paths never cross the axis.
    function rk4_rz(r, z, h)
        er1, ez1 = efield_rz(r, z)
        er2, ez2 = efield_rz(max(0.0, r + h/2*er1), z + h/2*ez1)
        er3, ez3 = efield_rz(max(0.0, r + h/2*er2), z + h/2*ez2)
        er4, ez4 = efield_rz(max(0.0, r + h*er3),   z + h*ez3)
        return max(0.0, r + h/6*(er1+2er2+2er3+er4)),
                        z + h/6*(ez1+2ez2+2ez3+ez4)
    end

    # Seed uniformly in r ∈ [0, domain_radius), start each line at z = z_ref,
    # integrate forward along E (which points toward +z) until the path exits the domain.
    # Mirror the finished (r,z) path to x < 0 — exact symmetry by construction.
    r_seeds   = range(0.0, domain_radius, length = n_field_lines + 1)[1:end-1]
    max_steps = ceil(Int, 4 * (z_lumen_ref - z_ref) / field_step)

    for r0 in r_seeds
        r, z = r0, z_ref
        path = [(r, z)]
        for _ in 1:max_steps
            rn, zn = rk4_rz(r, z, field_step)
            (rn > domain_radius + 0.1 ||
             zn < z_ref - 0.1 ||
             zn > z_lumen_ref + 0.1) && break
            r, z = rn, zn
            push!(path, (r, z))
        end
        length(path) < 2 && continue
        lines!(ax, [Point2f( p[1], p[2]) for p in path]; color = :white, linewidth = 0.8)
        lines!(ax, [Point2f(-p[1], p[2]) for p in path]; color = :white, linewidth = 0.8)
    end

    # ── Cell outline ──────────────────────────────────────────────────────────
    cell_r = [p[1] for p in profile]
    cell_z = [p[2] for p in profile]
    lines!(ax,  cell_r, cell_z; color = :white, linewidth = 1.5)
    lines!(ax, -cell_r, cell_z; color = :white, linewidth = 1.5)

    display(fig)

    return fig
end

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
        
    save("receptor_potential_fieldlines.png", fig)