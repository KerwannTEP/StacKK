# Two ways to obtain the response matrix during the search of the modes: from the orbits
# (`DirectResponse`), or from a fit (`FittedResponse`).

"""
    parity_families(basis, m)

Indices of the basis elements which are `:symmetric` (`l + m` even) and `:antisymmetric` in `z`, as a
vector of pairs. Both do not couple. Empty families are left out.
"""
function parity_families(basis, m)
    ls = first.(basis_elements(basis, m))
    families = [:symmetric => findall(l -> iseven(l + m), ls), :antisymmetric => findall(l -> isodd(l + m), ls)]
    return filter(family -> !isempty(last(family)), families)
end

"""
    DirectResponse(model, basis, m, grid, params, rotation)

Everything needed to compute the response matrix at any frequency. Each evaluation is a pass over all the
orbits, whose cost depends little on the number of frequencies.
"""
struct DirectResponse{M <: AbstractStaeckelModel, G <: AbstractActionGrid}
    model::M
    basis::SpheroidalBasis
    m::Int
    grid::G
    params::NumericalParameters
    rotation::Bool
    families::Vector{Pair{Symbol, Vector{Int}}}
end

DirectResponse(model, basis, m, grid, params, rotation) =
    DirectResponse(model, basis, Int(m), grid, params, rotation, parity_families(basis, m))

"""
    foreach_part(f, source::DirectResponse, omegas)

Response matrices at all the frequencies. They are split so that the matrices fit in about 2 GB:
`f(positions, R)` is called for each part.
"""
function foreach_part(f, source::DirectResponse, omegas)
    (; model, basis, m, grid, params, rotation) = source
    bytes = length(basis_elements(basis, m))^2 * (16 * Threads.nthreads() + 100)
    for positions in Iterators.partition(eachindex(omegas), max(1, floor(Int, 2e9 / bytes)))
        f(positions, response_matrix(model, basis, m, omegas[positions]; grid, params, rotation))
    end
end

"""
    MatrixFit(F, omegas, A, BC)

Fits of type `F` of the two parts of the matrix `M = A + α (B + C)`: they serve for all the values of `α`.
"""
struct MatrixFit{F}
    A::F
    BC::F
end

MatrixFit(F::Type, omegas, A, BC) = MatrixFit(F(omegas, A), F(omegas, BC))

function value_and_derivative(fit::MatrixFit, alpha, omega)
    A, dA = value_and_derivative(fit.A, omega)
    iszero(alpha) && return A, dA
    BC, dBC = value_and_derivative(fit.BC, omega)
    return A .+ alpha .* BC, dA .+ alpha .* dBC
end

"""
    FittedResponse

Response matrix fitted over a region of the complex plane, obtained with [`fit_response`](@ref). It is
evaluated by [`total_matrix`](@ref) and [`dielectric_determinant`](@ref), and [`find_modes`](@ref) searches
its modes.

# Fields
- `direct`: the calculation of the matrix itself.
- `method`: `:rational` or `:aaa`.
- `re`, `im`: bounds of the region.
- `omegas`: frequencies at which the matrix was computed.
- `fits`: one [`MatrixFit`](@ref StacKK.MatrixFit) for each parity in `z`.
"""
struct FittedResponse{F, D <: DirectResponse}
    direct::D
    method::Symbol
    re::NTuple{2, Float64}
    im::NTuple{2, Float64}
    omegas::Vector{ComplexF64}
    fits::Vector{MatrixFit{F}}
end

"""
    show(io::IO, fit::FittedResponse)

Print the region and the number of frequencies.
"""
Base.show(io::IO, fit::FittedResponse) =
    print(io, "FittedResponse(:", fit.method, ", ", length(fit.omegas), " frequencies, Re(ω) in ", fit.re,
          ", Im(ω) in ", fit.im, ")")

const FIT_METHODS = (rational = RationalFit, aaa = AAAMatrixFit)

"""
    fit_response(model, basis, m; re, im, kwargs...) -> FittedResponse

Response matrix of `model` over the region `re × im` of the complex plane, each given by its bounds. The
matrix is computed at a few frequencies, in one pass over the orbits, and each of its elements is fitted by
a rational function. The result is then evaluated at any frequency and rotation parameter at a negligible
cost:

```julia
fit = fit_response(model, basis, 2; re = (0.0, 1.5), im = (0.05, 0.7))
total_matrix(fit, 0.8 + 0.1im; alpha = 1)
dielectric_determinant(fit, frequency_grid(range(0, 1.5, 100), range(0.05, 0.7, 50)); alpha = 1)
find_modes(fit; alpha = [0.5, 1])
```

The fit is accurate inside the region only, and less so close to the real axis. It is that of the matrix
of the given action grid, with its errors.

# Keywords
- `re`, `im`: bounds of the region, with `im` positive.
- `nfit = 40`: number of frequencies.
- `method = :rational`: `:rational` for a ratio of polynomials, obtained by least squares, or `:aaa` for the
  AAA algorithm, which is more accurate but slower.
- `grid`, `params`, `rotation`: see [`response_matrix`](@ref).
"""
function fit_response(model::AbstractStaeckelModel, basis::SpheroidalBasis, m::Integer; re, im, nfit = 40,
                      method::Symbol = :rational, grid::AbstractActionGrid = GaussLegendreGrid(),
                      params::NumericalParameters = NumericalParameters(), rotation::Bool = true)
    haskey(FIT_METHODS, method) || throw(ArgumentError("method must be :rational or :aaa, got :$method"))
    nfit >= 5 || throw(ArgumentError("nfit must be at least 5, got $nfit"))
    re, im = check_region(re, im)
    direct = DirectResponse(model, basis, m, grid, params, rotation)

    # The region is slightly extended, as the fit is less accurate on its edges
    margin = 0.05 .* (re[2] - re[1], im[2] - im[1])
    omegas = halton_frequencies((re[1] - margin[1], re[2] + margin[1]), (0.8 * im[1], im[2] + margin[2]), nfit)
    samples = [[zeros(ComplexF64, length(p), length(p), nfit) for _ in 1:2] for (_, p) in direct.families]
    foreach_part(direct, omegas) do positions, R
        for ((A, BC), (_, p)) in zip(samples, direct.families)
            A[:, :, positions] = @view R.A[p, p, :]
            BC[:, :, positions] = @views R.B[p, p, :] .+ R.C[p, p, :]
        end
    end
    fits = [MatrixFit(FIT_METHODS[method], omegas, A, BC) for (A, BC) in samples]
    return FittedResponse(direct, method, re, im, omegas, fits)
end

"""
    check_region(re, im)

Bounds of a region of the complex plane, as two tuples of numbers.
"""
function check_region(re, im)
    length(re) == length(im) == 2 || throw(ArgumentError("re and im must be the bounds of the region"))
    first(re) < last(re) || throw(ArgumentError("re must be increasing, got $re"))
    0 < first(im) < last(im) || throw(ArgumentError("im must be positive and increasing, got $im"))
    return Float64.((first(re), last(re))), Float64.((first(im), last(im)))
end

"""
    total_matrix(fit::FittedResponse, omega; alpha = 0)

Response matrix at the frequency `omega`, from the fit.
"""
function total_matrix(fit::FittedResponse, omega::Number; alpha = 0.0)
    matrix = zeros(ComplexF64, (length(basis_elements(fit.direct.basis, fit.direct.m)) for _ in 1:2)...)
    for (f, (_, p)) in zip(fit.fits, fit.direct.families)
        matrix[p, p] = first(value_and_derivative(f, alpha, omega))
    end
    return matrix
end

"""
    dielectric_determinant(fit::FittedResponse, omega; alpha = 0)

Determinant `det(I - M)` at the frequency `omega`, or at all those of an array, from the fit.
"""
dielectric_determinant(fit::FittedResponse, omega::Number; alpha = 0.0) =
    prod(det(I - first(value_and_derivative(f, alpha, omega))) for f in fit.fits)

function dielectric_determinant(fit::FittedResponse, omegas::AbstractArray{<:Number}; alpha = 0.0)
    determinants = zeros(ComplexF64, size(omegas))
    with_serial_blas() do
        Threads.@threads for i in eachindex(determinants, omegas)
            determinants[i] = dielectric_determinant(fit, omegas[i]; alpha)
        end
    end
    return determinants
end
