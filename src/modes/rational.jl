###############################################################
# Sampling of the frequencies
###############################################################

"""
    halton(i, base)

The `i`-th number of the Halton sequence of the given base, between 0 and 1.
"""
function halton(i, base)
    value, factor = 0.0, 1.0
    while i > 0
        factor /= base
        value += factor * mod(i, base)
        i = div(i, base)
    end
    return value
end

"""
    halton_frequencies(re, im, n)

`n` frequencies which fill the rectangle `re × im`, each given by its bounds. The first ones of a longer
sequence are the same.
"""
halton_frequencies(re, im, n) =
    [complex(re[1] + (re[2] - re[1]) * halton(i, 2), im[1] + (im[2] - im[1]) * halton(i, 3)) for i in 1:n]

###############################################################
# Singular value decomposition
###############################################################

"""
    reliable_svd(M; full = false)

Singular value decomposition of `M`. The default algorithm of LAPACK, the fastest one, fails to converge on a few
matrices out of millions, which depends on their last digits. The slower QR iteration is then used.
"""
function reliable_svd(M; full = false)
    try
        return svd(M; full)
    catch e
        e isa LinearAlgebra.LAPACKException || rethrow()
        return svd(M; full, alg = LinearAlgebra.QRIteration())
    end
end

###############################################################
# Fit P/Q
###############################################################

"""
    RationalFit(omegas, Y; degree, rtol = 1e-12)

Fit of the symmetric matrices `Y[row, column, frequency]`, known at the frequencies `omegas`. Each element
is a rational function `P(x) / Q(x)` of degrees `(degree, degree)`, with `Q(0) = 1`, of the centred and
reduced frequency `x = (ω - centre) / scale`.

The equation `P(x) - y Q(x) = 0` is linear in the coefficients, and is solved by least squares. Singular
values below `rtol` are ignored: they correspond to common factors of `P` and `Q`. The default degree is
the largest for which the coefficients are determined.

# Fields
- `centre`, `scale`: definition of `x`.
- `P`, `Q`: coefficients, `[power + 1, row, column]`.
"""
struct RationalFit
    centre::ComplexF64
    scale::Float64
    P::Array{ComplexF64, 3}
    Q::Array{ComplexF64, 3}
end

function RationalFit(omegas, Y; degree = (length(omegas) - 1) ÷ 2, rtol = 1e-12)
    centre = sum(omegas) / length(omegas)
    scale = maximum(abs, omegas .- centre)
    powers = ((omegas .- centre) ./ scale) .^ (0:degree)'
    P, Q = (zeros(ComplexF64, degree + 1, size(Y, 1), size(Y, 2)) for _ in 1:2)
    Q[1, :, :] .= 1
    foreach_upper(size(Y, 1)) do p, q
        y = Y[p, q, :]
        norm = maximum(abs, y)
        iszero(norm) && return
        y ./= norm
        F = reliable_svd([powers (-y .* view(powers, :, 2:degree+1))])
        kept = F.S .> rtol * F.S[1]
        solution = F.V[:, kept] * ((F.U[:, kept]' * y) ./ F.S[kept])
        P[:, p, q] = P[:, q, p] = norm .* solution[1:degree+1]
        Q[2:end, p, q] = Q[2:end, q, p] = solution[degree+2:end]
    end
    return RationalFit(centre, scale, P, Q)
end

"""
    foreach_upper(f, n)

Call `f(p, q)` for the elements of the upper triangle of a matrix of size `n`, with all threads.
"""
function foreach_upper(f, n)
    with_serial_blas() do
        Threads.@threads for (p, q) in [(p, q) for q in 1:n for p in 1:q]
            f(p, q)
        end
    end
end

"""
    value_and_derivative(fit, omega)

Matrix given by a [`RationalFit`](@ref StacKK.RationalFit) or an [`AAAMatrixFit`](@ref StacKK.AAAMatrixFit)
at the frequency `omega`, and its derivative.
"""
function value_and_derivative(fit::RationalFit, omega)
    x = (omega - fit.centre) / fit.scale
    Y, dY = (zeros(ComplexF64, size(fit.P)[2:3]) for _ in 1:2)
    @inbounds for j in CartesianIndices(Y)
        p = dp = q = dq = 0.0im
        for i in size(fit.P, 1):-1:1    # Horner
            dp, p = dp * x + p, p * x + fit.P[i, j]
            dq, q = dq * x + q, q * x + fit.Q[i, j]
        end
        Y[j] = p / q
        dY[j] = (dp * q - p * dq) / (q^2 * fit.scale)
    end
    return Y, dY
end

"""
    zeros_of(fit)

Zeros of the fit of a single function, all at once: a [`RationalFit`](@ref StacKK.RationalFit) of a
matrix of size 1, or an [`AAAFit`](@ref StacKK.AAAFit). Some may be artefacts of the fit.
"""
zeros_of(fit::RationalFit) = fit.centre .+ fit.scale .* polynomial_roots(fit.P[:, 1, 1])

"""
    polynomial_roots(coefficients)

Roots of a polynomial, from its coefficients in increasing order of the powers.
"""
function polynomial_roots(coefficients)
    c = coefficients[1:findlast(c -> abs(c) > 1e-14 * maximum(abs, coefficients), coefficients)]
    n = length(c) - 1
    n == 0 && return ComplexF64[]
    companion = diagm(-1 => ones(ComplexF64, n - 1))
    companion[:, n] .-= c[1:n] ./ c[n+1]
    return eigvals(companion)
end

###############################################################
# AAA algorithm
###############################################################

"""
    AAAFit(omegas, y; tol = 1e-13)

Fit of the values `y` of a function at the frequencies `omegas` by the AAA algorithm (Nakatsukasa, Sète &
Trefethen 2018). It is a rational function `Σ wᵢ yᵢ / (ω - zᵢ) / Σ wᵢ / (ω - zᵢ)`, equal to `yᵢ` at each
`zᵢ`. The frequency with the largest error is added to the `zᵢ`, until this error is below `tol` relative
to the largest value.
"""
struct AAAFit
    z::Vector{ComplexF64}
    y::Vector{ComplexF64}
    w::Vector{ComplexF64}
end

function AAAFit(omegas, y; tol = 1e-13)
    nodes, others = Int[], collect(eachindex(omegas))
    residual = abs.(y .- sum(y) / length(y))
    w = ComplexF64[]
    while length(others) > length(nodes) + 1
        push!(nodes, popat!(others, argmax(residual)))
        cauchy = 1 ./ (omegas[others] .- transpose(omegas[nodes]))
        w = conj(reliable_svd(y[others] .* cauchy .- cauchy .* transpose(y[nodes]); full = true).Vt[end, :])
        residual = abs.(y[others] .- (cauchy * (w .* y[nodes])) ./ (cauchy * w))
        maximum(residual) <= tol * maximum(abs, y) && break
    end
    return AAAFit(omegas[nodes], y[nodes], w)
end

function value_and_derivative(fit::AAAFit, omega)
    (; z, y, w) = fit
    i = findfirst(==(omega), z)
    if i !== nothing
        derivative = -sum(w[j] * (y[i] - y[j]) / (z[i] - z[j]) for j in eachindex(z) if j != i; init = 0.0im) / w[i]
        return y[i], derivative
    end
    numerator = denominator = 0.0im
    for j in eachindex(z)
        c = w[j] / (omega - z[j])
        numerator += c * y[j]
        denominator += c
    end
    value = numerator / denominator
    derivative = sum(w[j] * (value - y[j]) / (omega - z[j])^2 for j in eachindex(z)) / denominator
    return value, derivative
end

# Eigenvalues of an arrowhead matrix: the zeros of Σ wᵢ yᵢ / (ω - zᵢ)
function zeros_of(fit::AAAFit)
    n = length(fit.z)
    matrix = [0.0im transpose(fit.w .* fit.y); ones(n) diagm(fit.z)]
    return filter(isfinite, eigvals(matrix, diagm([0.0im; ones(n)])))
end

"""
    AAAMatrixFit(omegas, Y)

[`AAAFit`](@ref StacKK.AAAFit) of each element of the symmetric matrices `Y[row, column, frequency]`, or
`nothing` for those which vanish.
"""
struct AAAMatrixFit
    fits::Matrix{Union{Nothing, AAAFit}}
end

function AAAMatrixFit(omegas, Y)
    fits = Matrix{Union{Nothing, AAAFit}}(nothing, size(Y, 1), size(Y, 2))
    foreach_upper(size(Y, 1)) do p, q
        y = Y[p, q, :]
        iszero(y) || (fits[p, q] = fits[q, p] = AAAFit(omegas, y))
    end
    return AAAMatrixFit(fits)
end

function value_and_derivative(fit::AAAMatrixFit, omega)
    Y, dY = (zeros(ComplexF64, size(fit.fits)) for _ in 1:2)
    for (j, f) in pairs(IndexCartesian(), fit.fits)
        f === nothing || ((Y[j], dY[j]) = value_and_derivative(f, omega))
    end
    return Y, dY
end
