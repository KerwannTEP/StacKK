# Exact Gram-Schmidt orthonormalisation of the bare radial functions
#
#     F_n(ξ) = (ξ-1)^n / (ξ+1)^(n+1),
#
# for the scalar product (F_k, F_n) = -∫ F_k D_n dξ over 1 ≤ ξ < ∞, where D_n is the density
# associated with F_n by the Poisson equation (Tep et al. 2025, appendix D):
#
#     D_n = (ξ-1)^(n-1) / (ξ+1)^(n+3) (C0 + C1 (ξ-1) + C2 (ξ-1)²)
#           - (ξ-1)^(n-1) / (ξ+1)^(n+1) (l(l+1) (ξ-1) + m²/(ξ+1)).
#
# It is a transcription of the Mathematica notebook OrthogonalizationRobijn.nb of the SPOCK repository.
#
# The Gram matrix is far too ill-conditioned for floating-point numbers, but its elements are
# rational. With its Cholesky decomposition G = RᵀR, the coefficients are Y = R⁻¹. Rather than R,
# which contains square roots, we compute G = UᵀDU, with U unit upper triangular and D diagonal,
# both rational. Then
#     Y[i, j] = (U⁻¹)[i, j] / sqrt(D[j]) = ± sqrt(rational),
# so that exact rational arithmetic is sufficient.
#
# The coefficients Y are large and of alternate signs (1e13 for n = 20), because the F_n are almost
# collinear. The basis `radial = :monomial` uses them as they are. The basis `radial = :jacobi` deduces
# from them, in high precision, the components of the same orthonormal functions over orthogonal
# polynomials, which are of order unity: see `jacobi_components`.
#
# `SpheroidalBasis` calls these functions whenever the tabulated coefficients are not suitable. To
# prepare tables in advance, e.g. for the harmonics l ≤ 10, m ≤ 2 up to nmax = 30:
#
#   using StacKK
#   StacKK.generate_gram_schmidt("my_coeffs"; lmax = 10, mmax = 2, nmax = 30)

"""
    Exact

Type of the numbers used in the exact orthonormalisation, `Rational{BigInt}`.
"""
const Exact = Rational{BigInt}

"""
    SignedRoot(sign, square)

The number `sign * sqrt(square)`, with `square` rational.
"""
struct SignedRoot
    sign::Int
    square::Exact
end

"""
    string(x::SignedRoot)

Expression of the number in the files of coefficients, e.g. `"-sqrt(4/13)"`.
"""
Base.string(x::SignedRoot) =
    x.sign == 0 ? "0" : string(x.sign < 0 ? "-" : "", "sqrt(", numerator(x.square), "/", denominator(x.square), ")")

"""
    radial_integral(p, q)

Exact integral of `(ξ-1)^p / (ξ+1)^q` over `1 ≤ ξ < ∞`, for `0 ≤ p ≤ q - 2`.
"""
function radial_integral(p, q)
    # 2^(p-q+1) Beta(p+1, q-p-1)
    beta = factorial(big(p)) * factorial(big(q - p - 2)) // factorial(big(q - 1))
    return beta // big(2)^(q - p - 1)
end

"""
    bare_scalar_product(l, m, k, n)

Exact scalar product `-∫ F_k D_n dξ` of the bare functions `k` and `n`, for the harmonic `(l, m)`.
"""
function bare_scalar_product(l, m, k, n)
    C0 = 8 * n^2
    C1 = 2 * (1 + 2 * n * (n + 1) - 3 * (2 * n + 1))
    C2 = 2 * (1 - 2 * (n + 1))
    s = k + n
    total = C1 * radial_integral(s, s + 4) + C2 * radial_integral(s + 1, s + 4) -
            l * (l + 1) * radial_integral(s, s + 2)
    if n > 0
        total += C0 * radial_integral(s - 1, s + 4)
    end
    if m != 0
        total -= m^2 * radial_integral(s - 1, s + 3)
    end
    return -total
end

"""
    gram_matrix(l, m, nmax)

Exact Gram matrix of the bare functions of the harmonic `(l, m)`, up to `nmax`.
"""
function gram_matrix(l, m, nmax)
    ns = first_radial_index(m):nmax
    return Exact[bare_scalar_product(l, m, k, n) for k in ns, n in ns]
end

"""
    exact_gram_schmidt(l, m, nmax)

Exact upper triangular matrix `Y` of the Gram-Schmidt coefficients of the harmonic `(l, m)`, as
[`SignedRoot`](@ref StacKK.SignedRoot) numbers. Column `j` holds the components of the `j`-th
orthonormal function over the bare functions.
"""
function exact_gram_schmidt(l, m, nmax)
    0 <= m <= l || throw(ArgumentError("expected 0 ≤ m ≤ l, got l = $l, m = $m"))
    ns = first_radial_index(m):nmax
    isempty(ns) && throw(ArgumentError("nmax must be at least $(first(ns))"))
    N = length(ns)
    gram = gram_matrix(l, m, nmax)
    issymmetric(gram) || error("the Gram matrix is not symmetric")

    # Factorisation gram = UᵀDU
    U = Matrix{Exact}(I, N, N)
    D = zeros(Exact, N)
    for i in 1:N
        D[i] = gram[i, i] - sum(U[k, i]^2 * D[k] for k in 1:i-1; init = zero(Exact))
        D[i] > 0 || error("the Gram matrix is not positive definite")
        for j in i+1:N
            U[i, j] = (gram[i, j] - sum(U[k, i] * D[k] * U[k, j] for k in 1:i-1; init = zero(Exact))) / D[i]
        end
    end

    # Inverse of U, by back substitution
    V = Matrix{Exact}(I, N, N)
    for j in 1:N, i in j-1:-1:1
        V[i, j] = -sum(U[i, k] * V[k, j] for k in i+1:j)
    end
    return [SignedRoot(Int(sign(V[i, j])), V[i, j]^2 / D[j]) for i in 1:N, j in 1:N]
end

"""
    jacobi_components(m, nmax)

Exact upper triangular matrix `C` of the components of the bare functions, up to `nmax`, over the
functions of [`jacobi_functions!`](@ref StacKK.jacobi_functions!). If `Y` holds the Gram-Schmidt
coefficients, `C * Y` holds the components of the same orthonormal functions over the latter.
"""
function jacobi_components(m, nmax)
    n0 = first_radial_index(m)
    beta = 2 * n0
    f(n) = factorial(big(n))
    # x^j = Σ_k C[k, j] P_k^(0, β)(2x - 1), from the integral of x^(j+β) P_k over [0, 1]
    return Exact[k > j ? 0 : (2k + beta + 1) * binomial(big(j), big(k)) * f(k) * f(j + beta) // f(j + k + beta + 1)
                 for k in 0:nmax-n0, j in 0:nmax-n0]
end

"""
    coefficient_table(l, m, nmax)

Coefficients of the harmonic `(l, m)` as strings, in the layout of the files. Mathematica and Julia
store matrices in opposite orders, hence the transposition.
"""
coefficient_table(l, m, nmax) =
    permutedims(string.(exact_gram_schmidt(l, m, max(nmax, first_radial_index(m)))))

"""
    coefficients_file(path, l, m)

File of the coefficients of the harmonic `(l, m)` in the directory `path`.
"""
coefficients_file(path, l, m) = joinpath(path, "h_1", "l_$l", "m_$m", "Y_l_$(l)_m_$m.hdf5")

"""
    generate_gram_schmidt(path; lmin = 0, lmax, mmin = 0, mmax, nmax = 20, overwrite = false)

Compute the exact Gram-Schmidt coefficients of the harmonics `lmin ≤ l ≤ lmax` and
`mmin ≤ m ≤ min(l, mmax)`, and write them in the directory `path`, to be given to
[`SpheroidalBasis`](@ref). Existing files are kept, unless `overwrite = true`.
"""
function generate_gram_schmidt(path; lmin = 0, lmax, mmin = 0, mmax, nmax = 20, overwrite = false)
    for l in lmin:lmax, m in mmin:min(l, mmax)
        file = coefficients_file(path, l, m)
        if isfile(file) && !overwrite
            @warn "File kept, use overwrite = true to replace it" file
            continue
        end
        save_coefficients(file, coefficient_table(l, m, nmax))
    end
    return path
end

"""
    save_coefficients(file, data)

Write the coefficients `data` in `file`. A temporary name is used first, so that other processes never
read an incomplete file.
"""
function save_coefficients(file, data)
    mkpath(dirname(file))
    temporary = tempname(dirname(file))
    try
        h5open(f -> write(f, "tabY", data), temporary, "w")
        mv(temporary, file; force = true)
    finally
        rm(temporary; force = true)
    end
end
