# Unstable mode of the non-rotating cluster a = 0.88, c = 0.12 for m = 2, at ω = 0.16i, as in Tep, Pichon &
# Petersen 2025 (arXiv:2412.15033). Two figures are drawn:
#
#   - the isocontours of the determinant det(I - M(ω)) in the complex plane (figure 1 of the paper);
#   - the isosurfaces of the density of the mode, in space.
#
#   julia --project=examples --threads=auto examples/mode_isocontours.jl
#
# The basis is that of the paper: lmax = 30, nmax = 10 and kmax = 10. The action grid is not: Gauss-Legendre
# nodes, 16 × 32 × 64 by default (`--nodes`), replace the 256 × 256 × 128 nodes of the paper. The mode is at
# 0.1555i, and does not move with a finer grid. It does not appear if lmax is too small (10).
#
# The matrix is computed at a few frequencies and fitted by rational functions to draw the map. The mode is
# then corrected with the matrix itself.

using ArgParse, LinearAlgebra, Plots, Printf, StacKK

function parse_arguments(args)
    settings = ArgParseSettings(description = "Isocontours of the determinant and of the density of a mode")
    @add_arg_table! settings begin
        "--lmax"
        help = "maximum harmonic number"
        arg_type = Int
        default = 30
        "--nodes"
        help = "numbers of nodes in Ju, Jv and Lz (the last one is even)"
        arg_type = Int
        nargs = 3
        default = [16, 32, 64]
        "--nfit"
        help = "number of frequencies of the fit"
        arg_type = Int
        default = 16
        "--level"
        help = "isosurfaces of the density, as a fraction of its maximum"
        arg_type = Float64
        default = 0.2
        "--output"
        help = "file of the map of the determinant (pdf, png or svg)"
        default = "mode_determinant.pdf"
        "--output_density"
        help = "file of the isosurfaces of the density (png, pdf or svg)"
        default = "mode_density.png"
    end
    args = parse_args(args, settings; as_symbols = true)
    args === nothing && exit()    # --help
    if !(0 < args[:level] < 1)
        println(stderr, "Error: --level must be between 0 and 1")
        exit(1)
    end
    return args
end

###############################################################
# Map of the determinant
###############################################################

"Map of `log10 |det(I - M)|`, whose axes are the real and imaginary parts of the frequency."
function draw_determinant(re, im, logdet, omega)
    lowest, highest = -4, -1
    figure = contourf(re, im, clamp.(logdet, lowest, highest)'; levels = range(lowest, highest, step = 0.125),
                      color = :inferno, clims = (lowest, highest), linewidth = 0.6, linecolor = :gray30,
                      xlabel = "Re(ω)", ylabel = "Im(ω)", xticks = -0.1:0.05:0.1, yticks = 0.1:0.02:0.2,
                      title = "log₁₀ |det(I − M(ω))|, a = 0.88, m = 2: mode at ω = $(round(imag(omega), digits = 3)) i",
                      titlefontsize = 11, framestyle = :box, xlims = extrema(re), ylims = extrema(im),
                      size = (760, 440), margin = 5Plots.mm)
    return figure
end

###############################################################
# Density of the mode
###############################################################

"""
Complex amplitude `ρ(R, z)` of the density of a mode, up to a constant factor. The density is the real
part of `ρ(R, z) exp(i(mϕ - ωt))`.
"""
function density_amplitude(model, basis, m, mode, R, z)
    coords = StacKK.coordinates(model)
    # Spheroidal coordinates ξ = cosh(u) and η = cos(v), from the distances to the foci
    r1, r2 = hypot(R, z + coords.Delta), hypot(R, z - coords.Delta)
    xi = max((r1 + r2) / (2 * coords.Delta), 1 + 1e-12)
    eta = clamp((r1 - r2) / (2 * coords.Delta), -1.0, 1.0)
    angular = Dict(l => StacKK.angular_function(l, m, acos(eta)) for l in StacKK.harmonic_indices(basis, m))
    total = sum(zip(basis_elements(basis, m), mode.components)) do ((l, n), component)
        iszero(component) ? 0.0im : component * density_function(basis, coords, l, m, n, xi) * angular[l]
    end
    return total / (xi^2 - eta^2)    # from the Laplacian in spheroidal coordinates
end

"""
Density at `t = 0` on the grid `x × y × z`, relative to its maximum. The origin of the angles is such that
the density is the largest along the axis `y`, above the plane.
"""
function density_on_grid(model, basis, m, mode, x, y, z)
    # The amplitude only depends on (R, z), and many nodes share the same R
    radii = sort!(unique(round.([hypot(a, b) for a in x, b in y], digits = 10)))
    amplitude = zeros(ComplexF64, length(radii), length(z))
    Threads.@threads for i in CartesianIndices(amplitude)
        amplitude[i] = density_amplitude(model, basis, m, mode, radii[i[1]], z[i[2]])
    end
    index = Dict(R => i for (i, R) in enumerate(radii))
    above = amplitude[:, z .> 0]
    phase = m * pi / 2 + angle(above[argmax(abs.(above))])
    density = [real(amplitude[index[round(hypot(a, b), digits = 10)], k] * cis(m * atan(b, a) - phase))
               for a in x, b in y, k in eachindex(z)]
    return density ./ maximum(abs, density)
end

"Trilinear interpolation, at the point `p`, of the `values` given on a uniform grid of axes `axes`."
function interpolate(values, axes, p)
    t = clamp.((p .- first.(axes)) ./ step.(axes) .+ 1, 1, size(values) .- 1e-9)
    i = floor.(Int, t)
    f = t .- i
    total = 0.0
    for c in CartesianIndices((0:1, 0:1, 0:1))
        weights = ifelse.(Tuple(c) .== 1, f, 1 .- f)
        total += prod(weights) * values[(i .+ Tuple(c))...]
    end
    return total
end

"Perspective view of the origin from the direction given by an azimuth and an elevation, in degrees."
struct Camera
    eye::NTuple{3, Float64}      # position
    forward::NTuple{3, Float64}
    right::NTuple{3, Float64}
    up::NTuple{3, Float64}
end

function Camera(azimuth, elevation; distance = 6.0)
    (sa, ca), (se, ce) = sincosd(azimuth), sincosd(elevation)
    direction = (sa * ce, -ca * ce, se)
    return Camera(distance .* direction, .-direction, (ca, sa, 0.0), (-sa * se, ca * se, ce))
end

"Position on the screen of the point `p`."
function project(camera::Camera, p)
    q = p .- camera.eye
    return (dot(q, camera.right), dot(q, camera.up)) ./ dot(q, camera.forward)
end

"""
Color of the first surface `density = ±level` met by the ray of the screen position `(X, Y)`, or `nothing`.
"""
function trace(density, axes, level, camera, X, Y)
    direction = camera.forward .+ X .* camera.right .+ Y .* camera.up
    # Part of the ray inside the box
    t1, t2 = (first.(axes) .- camera.eye) ./ direction, (last.(axes) .- camera.eye) ./ direction
    enter, leave = maximum(min.(t1, t2)), minimum(max.(t1, t2))
    enter < leave || return nothing

    excess(t) = abs(interpolate(density, axes, camera.eye .+ t .* direction)) - level
    dt = minimum(step.(axes)) / 2
    t = enter
    while excess(t) < 0
        t += dt
        t > leave && return nothing
    end
    outside, inside = max(t - dt, enter), t
    for _ in 1:12    # bisection
        middle = (outside + inside) / 2
        excess(middle) < 0 ? (outside = middle) : (inside = middle)
    end

    point = camera.eye .+ inside .* direction
    sign_density = sign(interpolate(density, axes, point))
    h = step.(axes)
    shifts = ((h[1], 0.0, 0.0), (0.0, h[2], 0.0), (0.0, 0.0, h[3]))
    gradient = map(s -> sign_density * (interpolate(density, axes, point .+ s) - interpolate(density, axes, point .- s)) / 2sum(s), shifts)
    normal = .-gradient ./ norm(gradient)
    view_direction = .-direction ./ norm(direction)
    light = normalize(collect(camera.right .* -0.3 .+ camera.up .* 0.9 .- camera.forward))
    diffuse = max(dot(normal, light), 0)
    highlight = max(dot(normal, normalize(collect(light .+ view_direction))), 0)^30
    color = sign_density > 0 ? (0.96, 0.56, 0.10) : (0.35, 0.58, 0.97)
    return RGB(clamp.(color .* (0.40 + 0.65 * diffuse) .+ 0.3 * highlight, 0, 1)...)
end

"Surfaces where the density of the mode is `±level` times its maximum: positive in orange, negative in blue."
function draw_density(model, basis, m, mode, level; azimuth = 28, elevation = 35, pixels = 1200)
    x = y = range(-1, 1, length = 81)
    z = range(-0.5, 0.5, length = 61)
    axes = (x, y, z)
    density = density_on_grid(model, basis, m, mode, x, y, z)
    camera = Camera(azimuth, elevation)

    # Image of the surfaces
    corners = vec([project(camera, (a, b, c)) for a in (-1, 1), b in (-1, 1), c in (-0.5, 0.5)])
    Xs, Ys = (range(extrema(getindex.(corners, k))...; step = 0.4 / pixels) for k in 1:2)
    image = fill(RGB(1.0, 1.0, 1.0), length(Ys), length(Xs))
    covered = falses(length(Ys), length(Xs))
    colors = Matrix{Union{Nothing, RGB{Float64}}}(nothing, size(image))
    Threads.@threads for i in CartesianIndices(image)
        colors[i] = trace(density, axes, level, camera, Xs[i[2]], Ys[i[1]])
    end
    for i in eachindex(image)
        colors[i] === nothing || ((image[i], covered[i]) = (colors[i], true))
    end
    figure = plot(Xs, Ys, image; yflip = false, aspect_ratio = :equal, axis = false, ticks = false, legend = false,
                  xlims = extrema(Xs) .+ (-0.05, 0.04), ylims = extrema(Ys) .+ (-0.05, 0.01), size = (800, 640), title = "δρ")

    # Edges of the box. The surfaces hide those which are behind, connected to the corner (-1, 1, -0.5)
    function edge(p, q; hidden = false)
        line = [project(camera, p .+ t .* (q .- p)) for t in range(0, 1, length = 400)]
        visible((X, Y)) = !(hidden && covered[clamp(searchsortedlast(Ys, Y), 1, length(Ys)), clamp(searchsortedlast(Xs, X), 1, length(Xs))])
        points = [visible(P) ? P : (NaN, NaN) for P in line]
        plot!(figure, first.(points), last.(points); color = :gray40, linewidth = 0.7)
    end
    for a in (-1, 1), c in (-0.5, 0.5)
        edge((a, -1, c), (a, 1, c); hidden = (a, c) == (-1, -0.5))
        edge((-1, a, c), (1, a, c); hidden = (a, c) == (1, -0.5))
    end
    for a in (-1, 1), b in (-1, 1)
        edge((a, b, -0.5), (a, b, 0.5); hidden = (a, b) == (-1, 1))
    end

    # Graduations, away from the box, and names of the axes
    function graduate(name, values, position, offset, middle)
        for value in values
            X, Y = project(camera, position(value))
            plot!(figure, [X, X + 0.2 * offset[1]], [Y, Y + 0.2 * offset[2]]; color = :gray40, linewidth = 0.7)
            annotate!(figure, X + 0.6 * offset[1], Y + 0.6 * offset[2], text(string(value), 9))
        end
        X, Y = project(camera, position(middle))
        annotate!(figure, X + 1.5 * offset[1], Y + 1.5 * offset[2], text(name, 11))
    end
    graduate("x", -1:0.5:1, v -> (v, -1, -0.5), (-0.012, -0.024), 0)
    graduate("y", -1:0.5:1, v -> (1, v, -0.5), (0.032, -0.008), 0)
    graduate("z", -0.5:0.5:0.5, v -> (-1, -1, v), (-0.03, 0.0), 0.25)
    return figure
end

###############################################################
# Main program
###############################################################

function main(arguments)
    args = parse_arguments(arguments)
    model = KuzminKutuzov(a = 0.88, c = 0.12)
    basis = SpheroidalBasis(lmax = args[:lmax], mmax = 2, nmax = 10)
    nbJu, nbJv, nbLz = args[:nodes]
    grid = GaussLegendreGrid(; nbJu, nbJv, nbLz)

    println("Fitting the matrix from $(args[:nfit]) frequencies...")
    fit = fit_response(model, basis, 2; re = (-0.1, 0.1), im = (0.1, 0.2), nfit = args[:nfit], grid,
                       params = NumericalParameters(kmax = 10), rotation = false)
    @time modes = find_modes(fit; verbose = true)
    isempty(modes) && error("no mode found in the domain of the figure")
    for mode in modes
        @printf("Mode %s in z: ω = %.5f %+.5fi (paper: 0.16i)\n", mode.parity, reim(mode.omega)...)
    end

    re, im = range(fit.re..., length = 81), range(fit.im..., length = 41)
    logdet = log10.(abs.(dielectric_determinant(fit, [complex(x, y) for x in re, y in im])))
    savefig(draw_determinant(re, im, logdet, modes[1].omega), args[:output])
    savefig(draw_density(model, basis, 2, modes[1], args[:level]), args[:output_density])
    println("Figures saved in ", args[:output], " and ", args[:output_density])
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
