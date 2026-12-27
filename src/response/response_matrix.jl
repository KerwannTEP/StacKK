"""
    ResponseMatrix

Response matrix at one frequency (matrices) or several (arrays whose last index is the frequency).
For the distribution function `F(E, Lz) (1 + α sign(Lz))`, the matrix is `M = A + α (B + C)`.
See [`total_matrix`](@ref) and [`dielectric_determinant`](@ref).

# Fields
- `omega`: the frequency, or the vector of frequencies.
- `A`: non-rotating part.
- `B`: contribution of rotation from the gradients of `F`.
- `C`: contribution of rotation from the discontinuity at `Lz = 0`.
"""
struct ResponseMatrix{N, W}
    omega::W
    A::Array{ComplexF64, N}
    B::Array{ComplexF64, N}
    C::Array{ComplexF64, N}
end

"""
    show(io::IO, R::ResponseMatrix)

Print the dimensions of the matrix.
"""
Base.show(io::IO, R::ResponseMatrix) =
    print(io, "ResponseMatrix(", join(size(R.A), "×"), ", ", length(R.omega), " frequencies)")

"""
    R::ResponseMatrix + S::ResponseMatrix

Sum of partial matrices, computed at the same frequencies over distinct nodes of the action grid.
"""
function Base.:+(R::ResponseMatrix, S::ResponseMatrix)
    R.omega == S.omega || throw(ArgumentError("the matrices have different frequencies"))
    return ResponseMatrix(R.omega, R.A + S.A, R.B + S.B, R.C + S.C)
end

"""
    total_matrix(R; alpha = 0)

Response matrix `A + α (B + C)` of the system of rotation parameter `alpha`, between -1 and 1.
"""
total_matrix(R::ResponseMatrix; alpha = 0.0) = R.A + alpha * (R.B + R.C)

"""
    dielectric_determinant(R; alpha = 0)

Determinant `det(I - M)`, which vanishes at the frequencies of the modes. Returns a number for a
single frequency, and a vector otherwise.
"""
dielectric_determinant(R::ResponseMatrix{2}; alpha = 0.0) = det(I - total_matrix(R; alpha))
dielectric_determinant(R::ResponseMatrix{3}; alpha = 0.0) =
    [det(I - M) for M in eachslice(total_matrix(R; alpha); dims = 3)]

"""
    response_matrix(model, basis, m, omega; kwargs...) -> ResponseMatrix

Response matrix of `model` for the azimuthal number `m`, at the complex frequency `omega` or at
all those of a vector (see [`frequency_grid`](@ref)). Sampling many frequencies in one call is
much cheaper than calling the function for each of them. Rows and columns are ordered as in
[`basis_elements`](@ref).

# Keywords
- `grid = ActionGrid()`: sampling of action space.
- `params = NumericalParameters()`: parameters of the orbital integrals.
- `rotation = true`: whether to compute `C`. If `false`, it is left to zero.
- `gram_schmidt = :after`: when to orthonormalise the basis. `:after` works with the bare radial
  functions and transforms the final matrix. It is the fastest, but is numerically unstable for
  `nmax ≳ 10`. `:before` uses the orthonormal functions throughout.
- `nodes = 1:length(grid)`, `nodes2d = 1:nbJu*nbJv`: nodes of the action grid to consider, for
  `A` and `B` and for `C`. To distribute the calculation over several machines, give a different
  part to each of them and add up the results.

The calculation uses all the threads available to Julia.
"""
function response_matrix(model::AbstractStaeckelModel, basis::SpheroidalBasis, m::Integer,
                         omega::AbstractVector{<:Number}; kwargs...)
    return compute_response(model, basis, Int(m), collect(ComplexF64, omega); kwargs...)
end

function response_matrix(model::AbstractStaeckelModel, basis::SpheroidalBasis, m::Integer,
                         omega::Number; kwargs...)
    R = compute_response(model, basis, Int(m), [ComplexF64(omega)]; kwargs...)
    return ResponseMatrix(R.omega[1], R.A[:, :, 1], R.B[:, :, 1], R.C[:, :, 1])
end

"""
    compute_response(model, basis, m, omegas; kwargs...)

Implementation of [`response_matrix`](@ref) for a vector of frequencies.
"""
function compute_response(model, basis, m, omegas;
                          grid::ActionGrid = ActionGrid(),
                          params::NumericalParameters = NumericalParameters(),
                          rotation::Bool = true,
                          gram_schmidt::Symbol = :after,
                          nodes = 1:length(grid),
                          nodes2d = 1:grid.nbJu*grid.nbJv)
    abs(m) <= min(basis.mmax, basis.lmax) ||
        throw(ArgumentError("|m| = $(abs(m)) exceeds the mmax or lmax of the basis"))
    isempty(radial_indices(basis, m)) && throw(ArgumentError("nmax must be at least 1 for m ≠ 0"))
    issubset(nodes, 1:length(grid)) || throw(ArgumentError("nodes must be within 1:$(length(grid))"))
    issubset(nodes2d, 1:grid.nbJu*grid.nbJv) ||
        throw(ArgumentError("nodes2d must be within 1:$(grid.nbJu * grid.nbJv)"))

    setup = ResponseSetup(model, basis, m, omegas, grid, params, gram_schmidt)

    # Orbits with Lz > 0 and Lz < 0 are kept apart, as they enter A and B with different signs
    prograde, retrograde = threaded_sum(add_orbit!, setup, nodes, 2)
    boundary, = threaded_sum(add_boundary_orbit!, setup, rotation && m != 0 ? nodes2d : (1:0), 1)

    # Factor Δ: normalisation of the basis. Factor 2: jump of sign(Lz) at Lz = 0.
    Delta = coordinates(model).Delta
    dtJu, dtJv, dtLz = steps(grid)
    prefactor = (2 * pi)^3 * 4 * pi * gravitational_constant(model) / Delta^2 * Delta * dtJu * dtJv
    return ResponseMatrix(omegas,
                          finalise(setup, prograde + retrograde, prefactor * dtLz),
                          finalise(setup, prograde - retrograde, prefactor * dtLz),
                          finalise(setup, boundary, 2.0 * prefactor))
end

###############################################################
# Setup and workspaces
###############################################################

"""
    ResponseSetup(model, basis, m, omegas, grid, params, gram_schmidt)

Everything which does not depend on the orbit.

# Fields
- `model`, `basis`, `m`, `omegas`, `grid`, `params`: see [`response_matrix`](@ref).
- `radial_transform`: radial functions used in the orbital integrals, as components over the bare
  ones.
- `matrix_transform`: transformation to apply to the final matrix.
- `harmonics`: number `l` of each basis element.
- `radial_column`, `angular_column`: columns of each basis element in `Wu` and `Wv`.
"""
struct ResponseSetup{M <: AbstractStaeckelModel}
    model::M
    basis::SpheroidalBasis
    m::Int
    omegas::Vector{ComplexF64}
    grid::ActionGrid
    params::NumericalParameters
    radial_transform::Matrix{Float64}    # radial functions used in the orbital integrals
    matrix_transform::Matrix{Float64}    # transformation to apply to the final matrix
    harmonics::Vector{Int}               # l of each basis element
    radial_column::Vector{Int}           # column of each basis element in Wu
    angular_column::Vector{Int}          # column of each basis element in Wv
end

"""
    ResponseSetup(model, basis, m, omegas, grid, params, gram_schmidt::Symbol)

Prepare the transformations for `gram_schmidt = :after` or `:before`.
"""
function ResponseSetup(model, basis, m, omegas, grid, params, gram_schmidt)
    nbn = length(radial_indices(basis, m))
    ls = harmonic_indices(basis, m)
    elements = basis_elements(basis, m)
    blocks = [basis.gram_schmidt[(l, abs(m))] for l in ls]
    nbp = length(elements)

    if gram_schmidt === :after
        # The bare radial functions are common to all the harmonics
        radial_transform = Matrix(1.0I, nbn, nbn)
        matrix_transform = cat(blocks...; dims = (1, 2))
        radial_column = [mod1(p, nbn) for p in 1:nbp]
    elseif gram_schmidt === :before
        radial_transform = reduce(hcat, blocks)
        matrix_transform = Matrix(1.0I, nbp, nbp)
        radial_column = collect(1:nbp)
    else
        throw(ArgumentError("gram_schmidt must be :after or :before, got :$gram_schmidt"))
    end
    return ResponseSetup(model, basis, m, omegas, grid, params, radial_transform, matrix_transform,
                         first.(elements), radial_column, [l - abs(m) + 1 for (l, _) in elements])
end

"""
    FourierWorkspace(setup::ResponseSetup)

Allocate the storage suited to a calculation.
"""
function FourierWorkspace(setup::ResponseSetup)
    (; basis, m, params, radial_transform) = setup
    return FourierWorkspace(params.nbt, params.kmax, size(radial_transform)...,
                            length(harmonic_indices(basis, m)))
end

"""
    threaded_sum(add!, setup, nodes, nmatrices)

Sum over `nodes`, with all threads, of the contributions that `add!(matrices, ws, setup, node)` adds
to its `nmatrices` matrices. Each task has its own matrices and workspace, so that no data is shared.
"""
function threaded_sum(add!, setup::ResponseSetup, nodes, nmatrices)
    nbp = length(setup.harmonics)
    zero_matrices() = [zeros(ComplexF64, nbp, nbp, length(setup.omegas)) for _ in 1:nmatrices]

    ntasks = min(Threads.nthreads(), length(nodes))
    tasks = map(1:ntasks) do itask
        Threads.@spawn begin
            matrices, ws = zero_matrices(), FourierWorkspace(setup)
            for node in nodes[itask:ntasks:end]
                add!(matrices, ws, setup, node)
            end
            matrices
        end
    end
    return reduce(.+, fetch.(tasks); init = zero_matrices())
end

###############################################################
# Contribution of the orbits
###############################################################

"""
    add_orbit!(matrices, ws, setup, node)

Contribution to `A` and `B` of a node of the 3D action grid. It is added to `matrices[1]` if `Lz > 0`,
and to `matrices[2]` otherwise.
"""
function add_orbit!(matrices, ws, setup::ResponseSetup, node)
    (; model, m) = setup
    Ju, Jv, Lz, jacobian = action_node(setup.grid, node)
    orbit, freq = prepare_orbit!(ws, setup, Ju, Jv, Lz)

    # Gradient of F(E, Lz) with respect to the actions
    dFdE, dFdLz = df_derivatives(model, orbit.E, orbit.Lz)
    gradient = dFdE .* freq.Omega .+ (0.0, 0.0, dFdLz)

    add_resonances!(matrices[Lz > 0 ? 1 : 2], ws, setup, freq, jacobian) do k1, k2
        k1 * gradient[1] + k2 * gradient[2] + m * gradient[3]
    end
end

"""
    add_boundary_orbit!(matrices, ws, setup, node)

Contribution to `C` of a node of the 2D action grid: mean of both sides of `Lz = 0`.
"""
function add_boundary_orbit!(matrices, ws, setup::ResponseSetup, node)
    (; model, m, params) = setup
    Ju, Jv, jacobian = action_node_2d(setup.grid, node)
    for Lz in (params.Lz_offset, -params.Lz_offset)
        orbit, freq = prepare_orbit!(ws, setup, Ju, Jv, Lz)
        weight = m * distribution_function(model, orbit.E, orbit.Lz)
        add_resonances!((k1, k2) -> weight, matrices[1], ws, setup, freq, 0.5 * jacobian)
    end
end

"""
    prepare_orbit!(ws, setup, Ju, Jv, Lz) -> (orbit, freq)

Orbit of the given actions and its frequencies. Its Fourier transforms are stored in `ws`.
"""
function prepare_orbit!(ws, setup::ResponseSetup, Ju, Jv, Lz)
    (; model, basis, m, params, radial_transform) = setup
    orbit = orbit_from_actions(model, Ju, Jv, Lz, params)
    freq = frequencies(model, orbit, params)
    fourier_transform!(ws, model, basis, m, orbit, freq, params, radial_transform)
    return orbit, freq
end

"""
    add_resonances!(numerator, matrix, ws, setup, freq, jacobian)

Add to the upper triangle of `matrix` the terms `numerator(k1, k2) Wp Wq / (ω - k⋅Ω)` of all the
resonances, times `jacobian`. An element only contributes if `l + m + k2` is even.
"""
function add_resonances!(numerator, matrix, ws, setup::ResponseSetup, freq, jacobian)
    (; m, omegas, params, harmonics, radial_column, angular_column) = setup
    (; Wu, WuJ, Wv, WvJ) = ws
    Omega = freq.Omega
    kmax = params.kmax
    W = zeros(length(harmonics))

    for k1 in -kmax:kmax, k2 in -kmax:kmax
        k = resonance_index(k1, k2, kmax)
        for p in eachindex(W)
            n, l = radial_column[p], angular_column[p]
            contributes = iseven(harmonics[p] + m + k2)
            W[p] = contributes ? Wu[k, n] * WvJ[k, l] + WuJ[k, n] * Wv[k, l] : 0.0
        end

        weight = numerator(k1, k2) * jacobian
        resonance = k1 * Omega[1] + k2 * Omega[2] + m * Omega[3]
        for (i, omega) in enumerate(omegas)
            factor = weight / (omega - resonance)
            @inbounds for q in eachindex(W)
                W[q] == 0.0 && continue
                factor_q = factor * W[q]
                @simd for p in 1:q
                    matrix[p, q, i] += factor_q * W[p]
                end
            end
        end
    end
end

"""
    finalise(setup, matrix, prefactor)

Symmetrise the matrices, apply the Gram-Schmidt transformation, and normalise.
"""
function finalise(setup::ResponseSetup, matrix, prefactor)
    Y = setup.matrix_transform
    result = similar(matrix)
    for i in axes(matrix, 3)
        full = Matrix(Symmetric(matrix[:, :, i], :U))
        result[:, :, i] = prefactor * (transpose(Y) * full * Y)
    end
    return result
end
