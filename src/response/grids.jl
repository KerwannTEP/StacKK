"""
    ActionGrid(; nbJu = 128, nbJv = 128, nbLz = 80, cutoff = 0.01)

Midpoint sampling of action space, uniform in `atan(Ju)`, `atan(Jv)` and `atan(Lz)`.
The largest actions are left out through `cutoff`: the arctangents cover `[0, (1-cutoff) π/2]`
for `Ju` and `Jv`, and `[-(1-cutoff) π/2, (1-cutoff) π/2]` for `Lz`. The nodes are symmetric with
respect to `Lz = 0`, where orbits are singular: `nbLz` must be even.

Its nodes are numbered from 1 to `length(grid)`, `Lz` varying fastest and `Ju` slowest. Those of
the 2D grid in `(Ju, Jv)` are numbered from 1 to `nbJu * nbJv`.
"""
struct ActionGrid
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
    length(grid::ActionGrid)

Number of nodes `nbJu * nbJv * nbLz` of the 3D grid.
"""
Base.length(grid::ActionGrid) = grid.nbJu * grid.nbJv * grid.nbLz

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
