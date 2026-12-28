# Sampling of the boundary term C, an integral over (Ju, Jv) at Lz = 0.

"""
    BoundaryGrid(nbJu, nbJv)

Gauss-Legendre sampling of the meridional orbits by their turning points. There are `nbJu * nbJv` nodes,
numbered as those of an [`ActionGrid`](@ref), with an orbit of each family per node. With `x = √λ` and
`y = √ν`, at the nodes `t` in `Ju` and `t'` in `Jv`:

- the orbits which cross the axis between the foci (`u0 = 0`) have
  `x1 = a + (a + c) t / (1 - t)` and `(a - y0) / (y0 - c) = 3 t'² / (1 - t')²`;
- those which cross it beyond the foci (`v0 = 0`) have
  `x0 = a + (a + c) t'² / (1 - t')²` and `x1 = x0 (1 + (a + c)/a t / (1 - t))`.

A grid in actions would mix both families, on both sides of a separatrix where the frequencies are singular.
"""
struct BoundaryGrid
    gap::Vector{Float64}             # t / (1 - t)
    weight_gap::Vector{Float64}      # weights, including the jacobian
    square::Vector{Float64}          # t'² / (1 - t')²
    weight_square::Vector{Float64}
end

function BoundaryGrid(nbJu::Int, nbJv::Int)
    t, w = gauss_legendre(nbJu)
    s, ws = gauss_legendre(nbJv)
    return BoundaryGrid(t ./ (1 .- t), w ./ (1 .- t) .^ 2,
                        (s ./ (1 .- s)) .^ 2, 2 .* ws .* s ./ (1 .- s) .^ 3)
end

"""
    boundary_orbits(boundary::BoundaryGrid, setup, node)
    boundary_orbits(::Nothing, setup, node)

Orbits of a node of the 2D grid, as a tuple of `(orbit, freq, weight)`, where the weight is that of an
integral over `Ju` and `Jv`. Without a `BoundaryGrid`, there is a single one, of actions given by the action
grid, and at `Lz = Lz_offset` instead of 0.
"""
function boundary_orbits(boundary::BoundaryGrid, setup, node)
    (; model, params) = setup
    (; a, c, Delta) = coordinates(model)
    i, j = fldmod1(node, length(boundary.square))
    gap, weight_gap = boundary.gap[i], boundary.weight_gap[i]
    square, weight_square = boundary.square[j], boundary.weight_square[j]
    sinh2(x) = (x - a) * (x + a) / Delta^2    # sinh²u at √λ = x, of derivative 2x/Δ²

    # Crossing between the foci
    x1 = a + (a + c) * gap
    z = 3.0 * square
    height, depth = (a - c) / (1.0 + z), (a - c) * z / (1.0 + z)    # √ν - c and a - √ν
    y = c + height
    inner, jacobian = inner_meridional_orbit(model, sinh2(x1), depth * (a + y) / Delta^2, height * (y + c) / Delta^2)
    freq = frequencies(model, inner, params)
    weight = weight_gap * (a + c) * 2.0 * x1 / Delta^2 *
             weight_square * 3.0 * height / (1.0 + z) * 2.0 * y / Delta^2 * jacobian * freq.jacobian

    # Crossing beyond the foci
    x0 = a + (a + c) * square
    x1 = x0 * (1.0 + (a + c) / a * gap)
    outer, jacobian = outer_meridional_orbit(model, sinh2(x0), sinh2(x1))
    freq_outer = frequencies(model, outer, params)
    weight_outer = weight_square * (a + c) * 2.0 * x0 / Delta^2 *
                   weight_gap * x0 * (a + c) / a * 2.0 * x1 / Delta^2 * jacobian * freq_outer.jacobian
    return (inner, freq, weight), (outer, freq_outer, weight_outer)
end

function boundary_orbits(::Nothing, setup, node)
    (; model, params, grid) = setup
    scale = action_scale(model)
    Ju, Jv, jacobian = action_node_2d(grid, node)
    orbit = orbit_from_actions(model, scale * Ju, scale * Jv, scale * params.Lz_offset, params)
    dtJu, dtJv, _ = steps(grid)
    return ((orbit, frequencies(model, orbit, params), scale^2 * jacobian * dtJu * dtJv),)
end
