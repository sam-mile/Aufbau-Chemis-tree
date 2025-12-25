using Pkg


Pkg.activate("/home/samith/julia_envs/md_gpu")

using CairoMakie
using Colors
using Random
using Base64

CairoMakie.activate!()

# ==========================================================
# PARAMETERS 
# ==========================================================
P = (;
    # ---------- Output ----------
    outdir   = "/home/samith/notebooks1",
    png_name = "aufbau_chemis_tree_electrons.png",
    gif_name = "aufbau_chemis_tree_electrons.gif",

    # ---------- Element ----------
    # Atomic number Z controls how many electrons are filled (simple Aufbau/Madelung, no exceptions).
    Z = 118,

    # ---------- Animation ----------
    make_gif     = true,
    fps          = 10,
    frames_total = 360,

    # ---------- Figure ----------
    fig_w = 1100,
    fig_h = 900,

    # ---------- Layout (normalized coordinates 0..1) ----------
    # Column positions for s/p/d/f blocks
    x_s = 0.50,
    x_p = 0.62,
    x_d = 0.74,
    x_f = 0.86,

    # IMPORTANT: lowered y_top so top text won't overlap the 1s node
    y_top   = 0.78,
    row_gap = 0.105,

    # ---------- Node sizes (pixels) ----------
    node_size          = 118,     # orbital node size
    electron_dot_size  = 10.8,    # electron dot size (bigger = clearer)
    electron_ring_r    = 0.36,   # ring radius relative to node radius

    # ---------- Text positions (in pixels) ----------
    title_y   = 0.955,   # fraction of fig_h
    config_y  = 0.895,   # config line (move up/down)
    footer_y  = 0.095,   # where to place the small "Madelung (n+ℓ)" line (near bottom)

    # ---------- Title / config ----------
    title           = "Merry Xmas",
    show_config     = true,
    show_footer_rule = true,

    # ---------- Rule line (goes near bottom, small font) ----------
    footer_rule_text = "",
    footer_fontsize  = 12,

    # ---------- Tree ribbon (green zig-zag) ----------
    show_tree_ribbon = true,
    ribbon_width     = 14,
    ribbon_color     = RGBf(0.08, 0.38, 0.14),
    ribbon_shadow    = RGBAf(0, 0, 0, 0.20),

    # ---------- Decorations ----------
    show_decor_star  = false,   

    # ---------- Node colors ----------
    node_fill  = RGBf(1, 1, 1),   
    node_edge  = RGBAf(0, 0, 0, 0.18),
    node_text_color = RGBf(0.10, 0.10, 0.10),

    # ---------- Electrons (make them brighter) ----------
    dot_filled_color = RGBf(1.0, 0.15, 0.15),         # bright red
    dot_empty_color  = RGBAf(1.0, 0.15, 0.15, 0.18),  # faint red placeholders


    # ---------- Background ----------
    bg_top    = RGBf(0.02, 0.03, 0.08),
    bg_bottom = RGBf(0.01, 0.01, 0.03),

    # ---------- Banner message ----------
    show_banner      = true,
    banner_text      = "Aufbau Chemis-tree",
    banner_fontsize  = 18,
    banner_padding   = 14,
    banner_wrap_px   = 900,
    banner_box_color = RGBAf(0, 0, 0, 0.35),  # dark transparent 
    banner_text_color= RGBAf(1, 1, 1, 0.95),  # white text
    banner_anchor    = :bottom,
    banner_margin    = 24,
)

# ==========================================================
# FILE PATHS
# ==========================================================
mkpath(P.outdir)
png_path = joinpath(P.outdir, P.png_name)
gif_path = joinpath(P.outdir, P.gif_name)

# ==========================================================
# CHEMISTRY / AUFBAU HELPERS
# ==========================================================
const L_LETTER = Dict(0=>"s", 1=>"p", 2=>"d", 3=>"f")
cap(l) = 2 * (2l + 1)  # s=2, p=6, d=10, f=14

"""
Chart layout :
n=1: s
n=2: s p
n=3: s p d
n=4: s p d f
n=5: s p d f
n=6: s p d
n=7: s p
"""
function chart_orbitals()
    orbs = NamedTuple[]
    for n in 1:7
        ls = if n == 1
            0:0
        elseif n == 2
            0:1
        elseif n == 3
            0:2
        elseif n == 6
            0:2
        elseif n == 7
            0:1
        else
            0:3
        end
        for l in ls
            push!(orbs, (n=n, l=l, label="$(n)$(L_LETTER[l])", cap=cap(l)))
        end
    end
    return orbs
end

# Madelung ordering (n+ℓ), tie-break by smaller n
madelung_sort(orbs) = sort(orbs, by = o -> (o.n + o.l, o.n))

# Fill electrons up to Z using pure Aufbau/Madelung 
function fill_by_aufbau(Z::Int, ordered_orbs)
    filled = zeros(Int, length(ordered_orbs))
    e_left = Z
    for i in eachindex(ordered_orbs)
        take = min(e_left, ordered_orbs[i].cap)
        filled[i] = take
        e_left -= take
        e_left <= 0 && break
    end
    return filled
end

# Configuration text like "1s2 2s2 2p6 ..."
function config_string(ordered_orbs, filled)
    parts = String[]
    for i in eachindex(ordered_orbs)
        filled[i] == 0 && continue
        push!(parts, "$(ordered_orbs[i].label)$(filled[i])")
    end
    join(parts, " ")
end

# For animation: filled state after E_total electrons
function filled_for_total(E_total::Int, ordered_orbs)
    filled = zeros(Int, length(ordered_orbs))
    e_left = E_total
    for i in eachindex(ordered_orbs)
        take = min(e_left, ordered_orbs[i].cap)
        filled[i] = take
        e_left -= take
        e_left <= 0 && break
    end
    return filled
end

# ==========================================================
# LAYOUT HELPERS
# ==========================================================
x_for_l(l, P) = l==0 ? P.x_s : l==1 ? P.x_p : l==2 ? P.x_d : P.x_f
y_for_n(n, P) = P.y_top - (n - 1) * P.row_gap
to_px_x(x, P) = x * P.fig_w
to_px_y(y, P) = y * P.fig_h

function find_grid_index(orbs_grid, orb)
    for (i, g) in enumerate(orbs_grid)
        if g.n == orb.n && g.l == orb.l
            return i
        end
    end
    error("orbital not found in grid: $(orb)")
end

# ==========================================================
# ELECTRON DOT HELPERS
# ==========================================================
function electron_ring_positions(cx, cy, capacity; ring_radius_px=18.0)
    pts = Vector{Point2f}(undef, capacity)
    for k in 1:capacity
        θ = 2π * (k - 1) / capacity
        pts[k] = Point2f(Float32(cx + ring_radius_px * cos(θ)),
                         Float32(cy + ring_radius_px * sin(θ)))
    end
    pts
end

# ==========================================================
# BANNER HELPERS 
# ==========================================================
ascii_only(s::String) = String([c for c in s if c <= '\u007f'])

function wrap_text(msg::String, wrap_px::Int, fontsize::Real)
    avg_char_px = 0.60 * fontsize
    max_chars = max(10, Int(floor(wrap_px / avg_char_px)))

    words = split(msg)
    lines = String[]
    current = ""
    for w in words
        if isempty(current)
            current = w
        elseif length(current) + 1 + length(w) <= max_chars
            current *= " " * w
        else
            push!(lines, current)
            current = w
        end
    end
    !isempty(current) && push!(lines, current)
    return lines
end

function draw_banner!(ax, P)
    pad = P.banner_padding
    line_h = 1.25 * P.banner_fontsize

    function draw_lines!(lines, y0, box_w, box_h)
        # panel
        rect_pts = Point2f[
            Point2f(Float32((P.fig_w - box_w)/2),          Float32(y0)),
            Point2f(Float32((P.fig_w - box_w)/2 + box_w),  Float32(y0)),
            Point2f(Float32((P.fig_w - box_w)/2 + box_w),  Float32(y0 + box_h)),
            Point2f(Float32((P.fig_w - box_w)/2),          Float32(y0 + box_h)),
        ]
        poly!(ax, rect_pts; color=P.banner_box_color, strokecolor=RGBAf(1,1,1,0.10), strokewidth=1)

        # text
        x0 = (P.fig_w - box_w)/2
        tx = x0 + pad
        ty_top = y0 + box_h - pad
        for (i, ln) in enumerate(lines)
            y = ty_top - (i-1)*line_h
            text!(ax, ln;
                position = (tx, y),
                align = (:left, :top),
                fontsize = P.banner_fontsize,
                color = P.banner_text_color
            )
        end
    end

    # fallback to ASCII-only if emoji crashes
    msg = P.banner_text
    lines = wrap_text(msg, P.banner_wrap_px, P.banner_fontsize)
    box_w = min(P.banner_wrap_px + 2pad, P.fig_w - 2P.banner_margin)
    box_h = length(lines)*line_h + 2pad
    y0 = P.banner_anchor == :bottom ? P.banner_margin : (P.fig_h - P.banner_margin - box_h)

    try
        draw_lines!(lines, y0, box_w, box_h)
    catch
        msg2 = ascii_only(P.banner_text)
        lines2 = wrap_text(msg2, P.banner_wrap_px, P.banner_fontsize)
        box_h2 = length(lines2)*line_h + 2pad
        y02 = P.banner_anchor == :bottom ? P.banner_margin : (P.fig_h - P.banner_margin - box_h2)
        draw_lines!(lines2, y02, box_w, box_h2)
    end
end

# ==========================================================
# BUILD DATA
# ==========================================================
orbs_grid = chart_orbitals()
node_xy = [(x_for_l(o.l, P), y_for_n(o.n, P)) for o in orbs_grid]

orbs_ordered = madelung_sort(orbs_grid)
filled_final = fill_by_aufbau(P.Z, orbs_ordered)
conf_str = config_string(orbs_ordered, filled_final)

order_to_grid = [find_grid_index(orbs_grid, o) for o in orbs_ordered]
node_centers_px = [(to_px_x(x, P), to_px_y(y, P)) for (x,y) in node_xy]

# Electron slots around each node (always show ALL slots → “every shell has dots”)
slot_points = Vector{Vector{Point2f}}(undef, length(orbs_grid))
node_radius_px = P.node_size / 2
for i in eachindex(orbs_grid)
    cx, cy = node_centers_px[i]
    ring_r = node_radius_px * P.electron_ring_r
    slot_points[i] = electron_ring_positions(cx, cy, orbs_grid[i].cap; ring_radius_px=ring_r)
end

# Convert final ordered fill -> grid fill counts
filled_grid_final = zeros(Int, length(orbs_grid))
for j in eachindex(orbs_ordered)
    grid_i = order_to_grid[j]
    filled_grid_final[grid_i] = filled_final[j]
end

# ==========================================================
# DRAW FIGURE
# ==========================================================
fig = Figure(size=(P.fig_w, P.fig_h))

ax = Axis(fig[1, 1];
    xticksvisible=false, yticksvisible=false,
    xticklabelsvisible=false, yticklabelsvisible=false,
)
limits!(ax, 0, P.fig_w, 0, P.fig_h)
hidespines!(ax)

# Background gradient
bg_h, bg_w = 260, 320
bg = Matrix{RGBf}(undef, bg_h, bg_w)
for j in 1:bg_h
    t = (j - 1) / (bg_h - 1)
    c = RGBf((1-t)*P.bg_top.r    + t*P.bg_bottom.r,
             (1-t)*P.bg_top.g    + t*P.bg_bottom.g,
             (1-t)*P.bg_top.b    + t*P.bg_bottom.b)
    for i in 1:bg_w
        bg[j, i] = c
    end
end
image!(ax, 0..P.fig_w, 0..P.fig_h, bg)

# Title
text!(ax, P.title,
    position=(P.fig_w*0.5, P.fig_h*P.title_y),
    align=(:center, :center),
    fontsize=40,
    color=RGBAf(1,1,1,0.96)
)

# Config (kept high enough so it doesn't overlap 1s)
if P.show_config
    text!(ax, "Z = $(P.Z)   |   Aufbau config:  $conf_str",
        position=(P.fig_w*0.5, P.fig_h*P.config_y),
        align=(:center, :center),
        fontsize=15,
        color=RGBAf(1,1,1,0.90)
    )
end

# Footer rule line (“n+1 rule thing should come very lower end … small font”)
if P.show_footer_rule
    text!(ax, P.footer_rule_text,
        position=(P.fig_w*0.5, P.fig_h*P.footer_y),
        align=(:center, :center),
        fontsize=P.footer_fontsize,
        color=RGBAf(1,1,1,0.70)
    )
end

# Ribbon (Madelung order)
if P.show_tree_ribbon
    path_pts = Point2f[]
    for idx in order_to_grid
        x, y = node_xy[idx]
        push!(path_pts, Point2f(Float32(to_px_x(x, P)), Float32(to_px_y(y, P))))
    end
    lines!(ax, path_pts; linewidth=P.ribbon_width + 8, color=P.ribbon_shadow)
    lines!(ax, path_pts; linewidth=P.ribbon_width,     color=P.ribbon_color)
end

# Optional decorative star (OFF by default)
if P.show_decor_star
    scatter!(ax, [P.fig_w*0.23], [P.fig_h*0.83];
        marker=:star5, markersize=54,
        color=RGBf(1.0, 0.86, 0.18)
    )
end

# Orbital nodes + labels
for (i, o) in enumerate(orbs_grid)
    cx, cy = node_centers_px[i]

    scatter!(ax, [cx], [cy];
        marker=:circle,
        markersize=P.node_size,
        color=P.node_fill,
        strokewidth=2,
        strokecolor=P.node_edge
    )

    text!(ax, o.label,
        position=(cx, cy+2),
        align=(:center, :center),
        fontsize=22,
        color=P.node_text_color
    )

    # capacity label (subtle)
    text!(ax, "cap $(o.cap)",
        position=(cx, cy-26),
        align=(:center, :center),
        fontsize=12,
        color=RGBAf(0,0,0,0.55)
    )

    # row labels on the left
    if o.l == 0
        text!(ax, "n = $(o.n)",
            position=(P.fig_w*0.08, cy),
            align=(:left, :center),
            fontsize=14,
            color=RGBAf(1,1,1,0.70)
        )
    end
end

# Electrons as Observables (so GIF updates them)
dot_colors_obs = Vector{Observable{Vector{RGBAf}}}(undef, length(orbs_grid))

for i in eachindex(orbs_grid)
    ccap  = orbs_grid[i].cap
    nfill = filled_grid_final[i]

    cols = Vector{RGBAf}(undef, ccap)
    for k in 1:ccap
        cols[k] = (k <= nfill) ?
            RGBAf(P.dot_filled_color.r, P.dot_filled_color.g, P.dot_filled_color.b, 1.0) :
            RGBAf(P.dot_empty_color.r,  P.dot_empty_color.g,  P.dot_empty_color.b,  P.dot_empty_color.alpha)
    end
    dot_colors_obs[i] = Observable(cols)

    pts = slot_points[i]
    xs = Float32[p[1] for p in pts]
    ys = Float32[p[2] for p in pts]

    scatter!(ax, xs, ys;
        marker=:circle,
        markersize=P.electron_dot_size,
        color=dot_colors_obs[i],
        overdraw=true
    )
end

function update_electrons!(E_total::Int, orbs_ordered, orbs_grid, order_to_grid, dot_colors_obs, P)
    filled_now = filled_for_total(E_total, orbs_ordered)

    filled_grid = zeros(Int, length(orbs_grid))
    for j in eachindex(orbs_ordered)
        grid_i = order_to_grid[j]
        filled_grid[grid_i] = filled_now[j]
    end

    for i in eachindex(orbs_grid)
        ccap  = orbs_grid[i].cap
        nfill = filled_grid[i]

        cols = Vector{RGBAf}(undef, ccap)
        for k in 1:ccap
            cols[k] = (k <= nfill) ?
                RGBAf(P.dot_filled_color.r, P.dot_filled_color.g, P.dot_filled_color.b, 1.0) :
                RGBAf(P.dot_empty_color.r,  P.dot_empty_color.g,  P.dot_empty_color.b,  P.dot_empty_color.alpha)
        end
        dot_colors_obs[i][] = cols
    end
end

# Banner (dark transparent panel + white text)
if P.show_banner
    draw_banner!(ax, P)
end

# Save PNG
save(png_path, fig)
println("Saved PNG: ", png_path)

# Save GIF
if P.make_gif
    E_frames = round.(Int, range(0, P.Z, length=P.frames_total))
    record(fig, gif_path, E_frames; framerate=P.fps) do E
        update_electrons!(E, orbs_ordered, orbs_grid, order_to_grid, dot_colors_obs, P)
    end
    println("Saved GIF: ", gif_path)
end

# ==========================================================
# Optional: notebook previews (base64 HTML)
# ==========================================================
function show_png(path; maxwidth=900)
    isfile(path) || error("PNG not found: $path")
    b64 = base64encode(read(path))
    display("text/html",
        "<div><h3>PNG preview</h3>
         <img style='max-width:$(maxwidth)px; border:1px solid #ddd;' src='data:image/png;base64,$b64' />
         </div>"
    )
end

function show_gif(path; maxwidth=900)
    isfile(path) || error("GIF not found: $path")
    b64 = base64encode(read(path))
    display("text/html",
        "<div style='margin-top:14px'><h3>GIF preview</h3>
         <img style='max-width:$(maxwidth)px; border:1px solid #ddd;' src='data:image/gif;base64,$b64' />
         </div>"
    )
end




