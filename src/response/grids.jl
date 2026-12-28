"""
    AbstractActionGrid

Sampling of action space: a [`GaussLegendreGrid`](@ref) (default) or an [`ActionGrid`](@ref). A subtype has the
fields `nbJu`, `nbJv` and `nbLz`, and methods for `steps`, `action_node` and `action_node_2d`. The weight
of a node is its jacobian times the steps. The nodes must be symmetric in `Lz`.

The actions of a grid are in units of the [`action_scale`](@ref StacKK.action_scale) of the model, so that
the same grid suits any system of units.
"""
abstract type AbstractActionGrid end

"""
    ActionGrid(; nbJu = 128, nbJv = 128, nbLz = 80, cutoff = 0.01)

Midpoint sampling of action space, uniform in `atan(Ju)`, `atan(Jv)` and `atan(Lz)`, where the actions
are in units of the [`action_scale`](@ref StacKK.action_scale) of the model.
The largest actions are left out through `cutoff`: the arctangents cover `[0, (1-cutoff) π/2]`
for `Ju` and `Jv`, and `[-(1-cutoff) π/2, (1-cutoff) π/2]` for `Lz`. The nodes are symmetric with
respect to `Lz = 0`, where orbits are singular: `nbLz` must be even.

Its nodes are numbered from 1 to `length(grid)`, `Lz` varying fastest and `Ju` slowest. Those of
the 2D grid in `(Ju, Jv)` are numbered from 1 to `nbJu * nbJv`.
"""
struct ActionGrid <: AbstractActionGrid
    nbJu::Int
    nbJv::Int
    nbLz::Int
    cutoff::Float64

    function ActionGrid(nbJu, nbJv, nbLz, cutoff)
        min(nbJu, nbJv, nbLz) >= 1 || throw(ArgumentError("the numbers of nodes must be positive"))
        0 <= cutoff < 1 || throw(ArgumentError("cutoff must be in [0, 1), got $cutoff"))
        iseven(nbLz) || throw(ArgumentError("nbLz must be even, got $nbLz"))
        return new(nbJu, nbJv, nbLz, cutoff)
    end
end

"""
    ActionGrid(; nbJu = 128, nbJv = 128, nbLz = 80, cutoff = 0.01)

Grid with the given number of nodes in each action.
"""
ActionGrid(; nbJu = 128, nbJv = 128, nbLz = 80, cutoff = 0.01) = ActionGrid(nbJu, nbJv, nbLz, cutoff)

"""
    length(grid::AbstractActionGrid)

Number of nodes `nbJu * nbJv * nbLz` of the 3D grid.
"""
Base.length(grid::AbstractActionGrid) = grid.nbJu * grid.nbJv * grid.nbLz

"""
    steps(grid) -> (dtJu, dtJv, dtLz)

Steps of the grid in the arctangents of the actions.
"""
function steps(grid::ActionGrid)
    range = 1.0 - grid.cutoff
    return pi / 2.0 * range / grid.nbJu, pi / 2.0 * range / grid.nbJv, pi * range / grid.nbLz
end

"""
    action_node(grid, index) -> (Ju, Jv, Lz, jacobian)

Actions of a node of the 3D grid, and jacobian of the arctangent mapping,
`(1 + Ju²)(1 + Jv²)(1 + Lz²)`.
"""
function action_node(grid::ActionGrid, index::Int)
    index2d, iz = fldmod1(index, grid.nbLz)
    Ju, Jv, jacobian = action_node_2d(grid, index2d)
    Lz = tan(-pi / 2.0 * (1.0 - grid.cutoff) + steps(grid)[3] * (iz - 0.5))
    return Ju, Jv, Lz, jacobian * (1.0 + Lz^2)
end

"""
    action_node_2d(grid, index) -> (Ju, Jv, jacobian)

Same as [`action_node`](@ref StacKK.action_node) for the 2D grid in `(Ju, Jv)`.
"""
function action_node_2d(grid::ActionGrid, index::Int)
    iu, iv = fldmod1(index, grid.nbJv)
    dtJu, dtJv, _ = steps(grid)
    Ju, Jv = tan(dtJu * (iu - 0.5)), tan(dtJv * (iv - 0.5))
    return Ju, Jv, (1.0 + Ju^2) * (1.0 + Jv^2)
end

"""
    GaussLegendreGrid(; nbJu = 16, nbJv = 32, nbLz = 64, scale_J = 0.3, scale_Lz = 0.7, Jmax = 20.0)

Gauss-Legendre sampling of action space, in the variables `t` such that

    Ju, Jv = scale_J t² / (1 - t),    |Lz| = scale_Lz t / (1 - t)

The nodes are concentrated towards `Ju, Jv → 0`, where the distribution function of a flattened system
is peaked. Each action is sampled up to `Jmax`; the rule covers `0 < t < 1`, i.e. all the actions, if
`Jmax = Inf`. The contribution of the actions above the default is negligible. Each sign of `Lz` has its own
rule with `nbLz / 2` nodes, since orbits are singular at `Lz = 0`: `nbLz` must be even. The scales and
`Jmax` are in units of the [`action_scale`](@ref StacKK.action_scale) of the model.

`Lz` needs the largest number of nodes and `Ju` the smallest, especially for a flattened system: the default is
more accurate than 32 nodes in each action, for the same number of orbits. To check a result, increase
`nbLz` first.

The nodes are numbered as those of an [`ActionGrid`](@ref). The smallest `Ju` and `Jv` may be lower than
the default `inversion_tol` of [`NumericalParameters`](@ref).
"""
struct GaussLegendreGrid <: AbstractActionGrid
    nbJu::Int
    nbJv::Int
    nbLz::Int
    Ju::Vector{Float64}           # nodes
    Jv::Vector{Float64}
    Lz::Vector{Float64}
    weight_Ju::Vector{Float64}    # weights, including the jacobian dJ/dt
    weight_Jv::Vector{Float64}
    weight_Lz::Vector{Float64}
end

function GaussLegendreGrid(; nbJu = 16, nbJv = 32, nbLz = 64, scale_J = 0.3, scale_Lz = 0.7, Jmax = 20.0)
    min(nbJu, nbJv, nbLz) >= 1 || throw(ArgumentError("the numbers of nodes must be positive"))
    min(scale_J, scale_Lz, Jmax) > 0 || throw(ArgumentError("the scales and Jmax must be positive"))
    iseven(nbLz) || throw(ArgumentError("nbLz must be even, got $nbLz"))

    # Values of t at Jmax
    x = Jmax / scale_J
    tmax_J = isinf(Jmax) ? 1.0 : 2.0 / (1.0 + sqrt(1.0 + 4.0 / x))
    tmax_Lz = isinf(Jmax) ? 1.0 : Jmax / (Jmax + scale_Lz)

    function rule(nb)
        t, w = tmax_J .* gauss_legendre(nb)
        return scale_J .* t .^ 2 ./ (1 .- t), scale_J .* w .* t .* (2 .- t) ./ (1 .- t) .^ 2
    end
    Ju, weight_Ju = rule(nbJu)
    Jv, weight_Jv = rule(nbJv)
    t, w = tmax_Lz .* gauss_legendre(nbLz ÷ 2)
    Lz, weight_Lz = scale_Lz .* t ./ (1 .- t), scale_Lz .* w ./ (1 .- t) .^ 2
    return GaussLegendreGrid(nbJu, nbJv, nbLz, Ju, Jv, [-reverse(Lz); Lz],
                             weight_Ju, weight_Jv, [reverse(weight_Lz); weight_Lz])
end

# The weights are included in the jacobian of each node
steps(::GaussLegendreGrid) = (1.0, 1.0, 1.0)

function action_node(grid::GaussLegendreGrid, index::Int)
    index2d, iz = fldmod1(index, grid.nbLz)
    Ju, Jv, jacobian = action_node_2d(grid, index2d)
    return Ju, Jv, grid.Lz[iz], jacobian * grid.weight_Lz[iz]
end

function action_node_2d(grid::GaussLegendreGrid, index::Int)
    iu, iv = fldmod1(index, grid.nbJv)
    return grid.Ju[iu], grid.Jv[iv], grid.weight_Ju[iu] * grid.weight_Jv[iv]
end

"""
    mirror_node(grid, index)

Node of opposite `Lz`, and of the same `Ju` and `Jv`.
"""
function mirror_node(grid::AbstractActionGrid, index::Int)
    index2d, iz = fldmod1(index, grid.nbLz)
    return index2d * grid.nbLz + 1 - iz
end

"""
    grid_part(grid, i, n) -> (; nodes, nodes2d)

Keywords of [`response_matrix`](@ref) for the part `i` out of `n` of the nodes, to distribute a calculation:

```julia
R = sum(response_matrix(model, basis, m, omega; grid, grid_part(grid, i, 4)...) for i in 1:4)
```

The nodes with opposite `Lz` are kept in the same part: they share the same orbit, computed only once.
"""
function grid_part(grid::AbstractActionGrid, i::Integer, n::Integer)
    1 <= i <= n || throw(ArgumentError("i must be between 1 and n = $n, got $i"))
    nodes2d = i:n:grid.nbJu*grid.nbJv
    return (; nodes = [(k - 1) * grid.nbLz + iz for k in nodes2d for iz in 1:grid.nbLz], nodes2d)
end

"""
    frequency_grid(re_omega, im_omega)

All the complex frequencies with real and imaginary parts in the given collections, as a vector
in which the imaginary part varies fastest.

# Examples
```jldoctest
julia> frequency_grid([0, 1], [0.5])
2-element Vector{ComplexF64}:
 0.0 + 0.5im
 1.0 + 0.5im
```
"""
frequency_grid(re_omega, im_omega) = [complex(float(x), float(y)) for x in re_omega for y in im_omega]
