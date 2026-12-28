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
- `grid = GaussLegendreGrid()`: sampling of action space, see [`GaussLegendreGrid`](@ref). The other
  choice is the midpoint rule of [`ActionGrid`](@ref).
- `params = NumericalParameters()`: parameters of the orbital integrals.
- `rotation = true`: whether to compute `C`. If `false`, it is left to zero.
- `integrands = :shared`: radial functions integrated along each orbit. `:shared` integrates the `radial`
  functions of the [`SpheroidalBasis`](@ref), common to all the harmonics, and orthonormalises the result
  before summing over the orbits. It is the fastest. `:orthonormal` integrates the orthonormal functions,
  distinct for each harmonic. Both agree up to rounding errors, which are negligible for the basis
  `:jacobi`, and increase with `nmax` for `:monomial`. The former names `gram_schmidt = :after` and
  `gram_schmidt = :before` are deprecated.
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
                          grid::AbstractActionGrid = GaussLegendreGrid(),
                          params::NumericalParameters = NumericalParameters(),
                          rotation::Bool = true,
                          integrands::Symbol = :shared,
                          gram_schmidt::Union{Nothing, Symbol} = nothing,    # deprecated
                          nodes = 1:length(grid),
                          nodes2d = 1:grid.nbJu*grid.nbJv)
    gram_schmidt === nothing || (integrands = renamed_integrands(gram_schmidt))
    abs(m) <= min(basis.mmax, basis.lmax) ||
        throw(ArgumentError("|m| = $(abs(m)) exceeds the mmax or lmax of the basis"))
    isempty(radial_indices(basis, m)) && throw(ArgumentError("nmax must be at least 1 for m ≠ 0"))
    issubset(nodes, 1:length(grid)) || throw(ArgumentError("nodes must be within 1:$(length(grid))"))
    issubset(nodes2d, 1:grid.nbJu*grid.nbJv) ||
        throw(ArgumentError("nodes2d must be within 1:$(grid.nbJu * grid.nbJv)"))

    setup = ResponseSetup(model, basis, m, omegas, grid, params, integrands)

    # Orbits with Lz > 0 and Lz < 0 are kept apart, as they enter A and B with different signs
    prograde, retrograde = threaded_sum(add_orbit!, setup, nodes, 2)
    boundary, = threaded_sum(add_boundary_orbit!, setup, rotation && m != 0 ? nodes2d : (1:0), 1)

    # Factor Δ: normalisation of the basis. Factor 2: jump of sign(Lz) at Lz = 0.
    Delta = coordinates(model).Delta
    dtJu, dtJv, dtLz = steps(grid)
    prefactor = (2 * pi)^3 * 4 * pi * gravitational_constant(model) / Delta^2 * Delta * dtJu * dtJv
    return ResponseMatrix(omegas,
                          finalise(prograde + retrograde, prefactor * dtLz),
                          finalise(prograde - retrograde, prefactor * dtLz),
                          finalise(boundary, 2.0 * prefactor))
end

"""
    renamed_integrands(gram_schmidt)

Value of the keyword `integrands` for a value of the former keyword `gram_schmidt`, with a warning.
"""
function renamed_integrands(gram_schmidt)
    names = (after = :shared, before = :orthonormal)
    haskey(names, gram_schmidt) ||
        throw(ArgumentError("gram_schmidt, now replaced by integrands, must be :after or :before, got :$gram_schmidt"))
    integrands = names[gram_schmidt]
    Base.depwarn("`gram_schmidt = :$gram_schmidt` is deprecated, use `integrands = :$integrands` instead.",
                 :response_matrix; force = true)
    return integrands
end

###############################################################
# Setup and workspaces
###############################################################

"""
    ParityBlock

Basis elements which share a parity in `z`, and the only resonances to which they contribute: those
for which `l + m + k2` is even. Elements of distinct blocks do not couple.

# Fields
- `elements`: indices of the basis elements.
- `resonances`: the resonances `(k1, k2)`.
- `rows`: rows of these resonances in the tables of [`FourierWorkspace`](@ref StacKK.FourierWorkspace).
"""
struct ParityBlock
    elements::Vector{Int}
    resonances::Vector{NTuple{2, Int}}
    rows::Vector{Int}
end

"""
    parity_blocks(harmonics, m, kmax)

The non-empty blocks, given the number `l` of each basis element.
"""
function parity_blocks(harmonics, m, kmax)
    blocks = map(0:1) do parity
        resonances = [(k1, k2) for k1 in -kmax:kmax for k2 in -kmax:kmax if mod(k2, 2) == parity]
        ParityBlock(findall(l -> mod(l + m, 2) == parity, harmonics), resonances,
                    [resonance_index(k1, k2, kmax) for (k1, k2) in resonances])
    end
    return filter(block -> !isempty(block.elements) && !isempty(block.rows), blocks)
end

"""
    ResponseSetup(model, basis, m, omegas, grid, params, integrands)

Everything which does not depend on the orbit.

# Fields
- `model`, `basis`, `m`, `omegas`, `grid`, `params`: see [`response_matrix`](@ref).
- `radial_transform`: radial functions used in the orbital integrals, as components over those of
  [`radial_functions!`](@ref StacKK.radial_functions!).
- `harmonic_transforms`: for each harmonic, transformation to apply to the Fourier transforms of its
  elements.
- `harmonics`: number `l` of each basis element.
- `radial_column`, `angular_column`: columns of each basis element in `Wu` and `Wv`.
- `blocks`: the [`ParityBlock`](@ref StacKK.ParityBlock)s of the matrix.
"""
struct ResponseSetup{M <: AbstractStaeckelModel, G <: AbstractActionGrid}
    model::M
    basis::SpheroidalBasis
    m::Int
    omegas::Vector{ComplexF64}
    grid::G
    params::NumericalParameters
    radial_transform::Matrix{Float64}    # radial functions used in the orbital integrals
    harmonic_transforms::Vector{Matrix{Float64}}    # transformations of the orbital integrals
    harmonics::Vector{Int}               # l of each basis element
    radial_column::Vector{Int}           # column of each basis element in Wu
    angular_column::Vector{Int}          # column of each basis element in Wv
    blocks::Vector{ParityBlock}
end

"""
    ResponseSetup(model, basis, m, omegas, grid, params, integrands::Symbol)

Prepare the transformations for `integrands = :shared` or `:orthonormal`.
"""
function ResponseSetup(model, basis, m, omegas, grid, params, integrands)
    nbn = length(radial_indices(basis, m))
    ls = harmonic_indices(basis, m)
    elements = basis_elements(basis, m)
    blocks = [basis.gram_schmidt[(l, abs(m))] for l in ls]
    nbp = length(elements)

    if integrands === :shared
        # The functions of `radial_functions!` are common to all the harmonics
        radial_transform = Matrix(1.0I, nbn, nbn)
        harmonic_transforms = blocks
        radial_column = [mod1(p, nbn) for p in 1:nbp]
    elseif integrands === :orthonormal
        radial_transform = reduce(hcat, blocks)
        harmonic_transforms = [Matrix(1.0I, nbn, nbn) for _ in ls]
        radial_column = collect(1:nbp)
    else
        throw(ArgumentError("integrands must be :shared or :orthonormal, got :$integrands"))
    end
    return ResponseSetup(model, basis, m, omegas, grid, params, radial_transform, harmonic_transforms,
                         first.(elements), radial_column, [l - abs(m) + 1 for (l, _) in elements],
                         parity_blocks(first.(elements), m, params.kmax))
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
    BlockSum

Sum over the orbits, for one [`ParityBlock`](@ref StacKK.ParityBlock) of the matrix.

# Fields
- `real`, `imag`: its real and imaginary parts, `[element, element, frequency]`.
"""
struct BlockSum
    real::Array{Float64, 3}
    imag::Array{Float64, 3}
end

"""
    BlockSum(block, nfrequencies)

Sum initialised to zero.
"""
BlockSum(block::ParityBlock, nfrequencies) =
    BlockSum((zeros(length(block.elements), length(block.elements), nfrequencies) for _ in 1:2)...)

"""
    BlockWorkspace(block)

Storage needed to add the contribution of one orbit to a [`BlockSum`](@ref StacKK.BlockSum).

# Fields
- `W`: Fourier transforms of the basis elements, `[resonance, element]`.
- `bare`: the same, before the transformations of the setup.
- `weighted`: `W` times the weights of the resonances.
- `numerators`, `frequencies`: numerator and frequency `k⋅Ω` of each resonance.
- `weights`: resonant weights `numerator / (ω - k⋅Ω)`.
"""
struct BlockWorkspace
    W::Matrix{Float64}
    bare::Matrix{Float64}
    weighted::Matrix{Float64}
    numerators::Vector{Float64}
    frequencies::Vector{Float64}
    weights::Vector{ComplexF64}
end

function BlockWorkspace(block::ParityBlock)
    nbk, nbp = length(block.rows), length(block.elements)
    return BlockWorkspace((zeros(nbk, nbp) for _ in 1:3)..., zeros(nbk), zeros(nbk), zeros(ComplexF64, nbk))
end

"""
    OrbitWorkspace(setup)

Storage needed by one task: a [`FourierWorkspace`](@ref StacKK.FourierWorkspace), and a
[`BlockWorkspace`](@ref StacKK.BlockWorkspace) for each block.
"""
struct OrbitWorkspace
    fourier::FourierWorkspace
    blocks::Vector{BlockWorkspace}
end

OrbitWorkspace(setup::ResponseSetup) = OrbitWorkspace(FourierWorkspace(setup), BlockWorkspace.(setup.blocks))

"""
    BLAS_USERS

Number of calculations in progress which need a single-threaded BLAS, and number of BLAS threads to
restore after the last one.
"""
const BLAS_USERS = (lock = ReentrantLock(), count = Ref(0), threads = Ref(1))

"""
    with_serial_blas(f)

Call `f()` with a single BLAS thread: parallelism is over the orbits, and nesting both would be slower.
This setting is global. It is restored once all the simultaneous calls are over.
"""
function with_serial_blas(f)
    (; lock, count, threads) = BLAS_USERS
    @lock lock begin
        if count[] == 0
            threads[] = BLAS.get_num_threads()
            BLAS.set_num_threads(1)
        end
        count[] += 1
    end
    try
        return f()
    finally
        @lock lock begin
            count[] -= 1
            count[] == 0 && BLAS.set_num_threads(threads[])
        end
    end
end

"""
    threaded_sum(add!, setup, nodes, nmatrices)

Sum over `nodes`, with all threads, of the contributions that `add!(sums, ws, setup, node)` adds to
its `nmatrices` matrices, each given as a vector of [`BlockSum`](@ref StacKK.BlockSum)s. Each task has
its own sums and workspace, so that no data is shared. Returns the full matrices.
"""
function threaded_sum(add!, setup::ResponseSetup, nodes, nmatrices)
    ntasks = min(Threads.nthreads(), length(nodes))
    partial_sums = with_serial_blas() do
        tasks = map(1:ntasks) do itask
            Threads.@spawn begin
                sums = [BlockSum.(setup.blocks, length(setup.omegas)) for _ in 1:nmatrices]
                ws = OrbitWorkspace(setup)
                for node in nodes[itask:ntasks:end]
                    add!(sums, ws, setup, node)
                end
                sums
            end
        end
        fetch.(tasks)
    end

    nbp = length(setup.harmonics)
    return map(1:nmatrices) do imatrix
        matrix = zeros(ComplexF64, nbp, nbp, length(setup.omegas))
        for sums in partial_sums, (block, total) in zip(setup.blocks, sums[imatrix])
            view(matrix, block.elements, block.elements, :) .+= complex.(total.real, total.imag)
        end
        matrix
    end
end

###############################################################
# Contribution of the orbits
###############################################################

"""
    add_orbit!(sums, ws, setup, node)

Contribution to `A` and `B` of a node of the 3D action grid. It is added to `sums[1]` if `Lz > 0`,
and to `sums[2]` otherwise.
"""
function add_orbit!(sums, ws, setup::ResponseSetup, node)
    (; model, m) = setup
    # The nodes are in units of the action scale
    scale = action_scale(model)
    Ju, Jv, Lz, jacobian = action_node(setup.grid, node)
    orbit, freq = prepare_orbit!(ws.fourier, setup, scale * Ju, scale * Jv, scale * Lz)

    # Gradient of F(E, Lz) with respect to the actions
    dFdE, dFdLz = df_derivatives(model, orbit.E, orbit.Lz)
    gradient = dFdE .* freq.Omega .+ (0.0, 0.0, dFdLz)

    add_resonances!(sums[Lz > 0 ? 1 : 2], ws, setup, freq, scale^3 * jacobian) do k1, k2
        k1 * gradient[1] + k2 * gradient[2] + m * gradient[3]
    end
end

"""
    add_boundary_orbit!(sums, ws, setup, node)

Contribution to `C` of a node of the 2D action grid: mean of both sides of `Lz = 0`.
"""
function add_boundary_orbit!(sums, ws, setup::ResponseSetup, node)
    (; model, m, params) = setup
    scale = action_scale(model)
    Ju, Jv, jacobian = action_node_2d(setup.grid, node)
    for Lz in (params.Lz_offset, -params.Lz_offset)
        orbit, freq = prepare_orbit!(ws.fourier, setup, scale * Ju, scale * Jv, scale * Lz)
        weight = m * distribution_function(model, orbit.E, orbit.Lz)
        add_resonances!((k1, k2) -> weight, sums[1], ws, setup, freq, 0.5 * scale^2 * jacobian)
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
    add_resonances!(numerator, sums, ws, setup, freq, jacobian)

Add to the blocks `sums` of a matrix the terms `numerator(k1, k2) Wp Wq / (ω - k⋅Ω)` of all the
resonances, times `jacobian`. For each frequency, they amount to the matrix product `Wᵀ D W`, with `D`
the diagonal matrix of the resonant weights.
"""
function add_resonances!(numerator, sums, ws::OrbitWorkspace, setup::ResponseSetup, freq, jacobian)
    (; m, omegas) = setup
    Omega = freq.Omega
    for (block, total, bw) in zip(setup.blocks, sums, ws.blocks)
        fill_transforms!(bw, ws.fourier, setup, block)
        for (i, (k1, k2)) in enumerate(block.resonances)
            bw.numerators[i] = numerator(k1, k2) * jacobian
            bw.frequencies[i] = k1 * Omega[1] + k2 * Omega[2] + m * Omega[3]
        end

        # W is real: the real and imaginary parts are separate real products
        for (i, omega) in enumerate(omegas)
            bw.weights .= bw.numerators ./ (omega .- bw.frequencies)
            for (part, matrix) in ((real, total.real), (imag, total.imag))
                bw.weighted .= part.(bw.weights) .* bw.W
                mul!(view(matrix, :, :, i), transpose(bw.W), bw.weighted, 1.0, 1.0)
            end
        end
    end
end

"""
    fill_transforms!(bw, ws, setup, block)

Fill `bw.W` with the Fourier transforms of the basis elements of a block.

The coefficients of the basis `:monomial` are large and of alternate signs. Applied here, they amplify
rounding errors once. Applied to both sides of the final matrix, they would do so twice.
"""
function fill_transforms!(bw::BlockWorkspace, ws::FourierWorkspace, setup::ResponseSetup, block::ParityBlock)
    (; W, bare) = bw
    (; Wu, WuJ, Wv, WvJ) = ws
    for (j, p) in enumerate(block.elements)
        n, l = setup.radial_column[p], setup.angular_column[p]
        @inbounds for (i, k) in enumerate(block.rows)
            bare[i, j] = Wu[k, n] * WvJ[k, l] + WuJ[k, n] * Wv[k, l]
        end
    end

    # The elements of a harmonic are contiguous
    nbn = size(first(setup.harmonic_transforms), 1)
    for columns in Iterators.partition(eachindex(block.elements), nbn)
        l = setup.angular_column[block.elements[first(columns)]]
        mul!(view(W, :, columns), view(bare, :, columns), setup.harmonic_transforms[l])
    end
end

"""
    finalise(matrix, prefactor)

Symmetrise the matrices, and normalise.
"""
function finalise(matrix, prefactor)
    result = similar(matrix)
    for i in axes(matrix, 3)
        result[:, :, i] = prefactor * Symmetric(matrix[:, :, i], :U)
    end
    return result
end
