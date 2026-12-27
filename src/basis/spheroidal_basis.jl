"""
    SpheroidalBasis(; lmax = 3, mmax = 2, nmax = 3, path = default)

Bi-orthogonal potential-density basis in spheroidal coordinates, with elements

    ψ(u, v, ϕ) ∝ F_{lmn}(cosh u) Y_{lm}(v, ϕ),    |m| ≤ l ≤ lmax,    |m| ≤ mmax,

and `n ≤ nmax` starting from 0 if `m = 0`, and from 1 otherwise. The `F_{lmn}` are the
Gram-Schmidt orthonormalisation of the bare functions `(ξ-1)^n / (ξ+1)^(n+1)`, whose exact
coefficients are read from `path` (by default, those shipped with the package, up to `nmax = 20`).
The orthonormality of the functions is checked. Coefficients which are missing or incorrect are
computed exactly, and saved in `path`.
"""
struct SpheroidalBasis
    lmax::Int
    mmax::Int
    nmax::Int
    gram_schmidt::Dict{Tuple{Int, Int}, Matrix{Float64}}    # (l, |m|) => coefficients
end

function SpheroidalBasis(; lmax = 3, mmax = 2, nmax = 3, path = default_coefficients_path())
    0 <= mmax || throw(ArgumentError("mmax must be non-negative"))
    0 <= nmax || throw(ArgumentError("nmax must be non-negative"))
    gram_schmidt = Dict((l, m) => load_gram_schmidt(path, l, m, nmax)
                        for l in 0:lmax for m in 0:min(l, mmax))
    return SpheroidalBasis(lmax, mmax, nmax, gram_schmidt)
end

Base.show(io::IO, b::SpheroidalBasis) =
    print(io, "SpheroidalBasis(lmax = ", b.lmax, ", mmax = ", b.mmax, ", nmax = ", b.nmax, ")")

first_radial_index(m) = m == 0 ? 0 : 1
radial_indices(basis::SpheroidalBasis, m) = first_radial_index(m):basis.nmax
harmonic_indices(basis::SpheroidalBasis, m) = abs(m):basis.lmax

"""
    basis_elements(basis, m)

The `(l, n)` of the basis elements of azimuthal number `m`, in the order used for the rows and
columns of the response matrix.
"""
basis_elements(basis::SpheroidalBasis, m) =
    [(l, n) for l in harmonic_indices(basis, m) for n in radial_indices(basis, m)]

###############################################################
# Radial and angular functions
###############################################################

"Bare radial function `(ξ-1)^n / (ξ+1)^(n+1)`."
bare_radial(n, xi) = 1.0 / (xi + 1.0) * ((xi - 1.0) / (xi + 1.0))^n

"Density counterpart of [`bare_radial`](@ref StacKK.bare_radial) for the harmonic `(l, m)`."
function bare_density(l, m, n, xi)
    C0 = 8.0 * n^2
    C1 = 2.0 * (1.0 + 2.0 * n * (n + 1.0) - 3.0 * (2.0 * n + 1.0))
    C2 = 2.0 * (1.0 - 2.0 * (n + 1.0))
    x = xi - 1.0
    if n == 0    # an overall factor (ξ-1) has been simplified, m = 0
        return (C1 + C2 * x) / (xi + 1.0)^3 - l * (l + 1) / (xi + 1.0)
    end
    return x^(n - 1) / (xi + 1.0)^(n + 3) * (C0 + C1 * x + C2 * x^2) -
           x^(n - 1) / (xi + 1.0)^(n + 1) * (l * (l + 1) * x + m^2 / (xi + 1.0))
end

"Angular function, i.e. `Y_{lm}(v, 0)`, with `Y_{l,-m} = (-1)^m conj(Y_{lm})`."
function angular_function(l, m, v)
    Y = SphericalHarmonics.associatedLegendre(v, l, abs(m)) / sqrt(2.0)
    return m < 0 && isodd(m) ? -Y : Y
end

function orthonormalise(f, basis::SpheroidalBasis, l, m, n)
    n in radial_indices(basis, m) || throw(ArgumentError("invalid radial index n = $n for m = $m"))
    coefficients = basis.gram_schmidt[(l, abs(m))]
    n0 = first_radial_index(m)
    return sum(coefficients[k-n0+1, n-n0+1] * f(k) for k in n0:n)
end

"""
    potential_function(basis, coords, l, m, n, xi)

Radial part `F_{lmn}(ξ)` of the potential basis elements, with `ξ = cosh(u)`.
"""
potential_function(basis::SpheroidalBasis, coords::SpheroidalCoordinates, l, m, n, xi) =
    sqrt(coords.Delta) * orthonormalise(k -> bare_radial(k, xi), basis, l, m, n)

"""
    density_function(basis, coords, l, m, n, xi)

Radial part `D_{lmn}(ξ)` of the density basis elements. It satisfies
`∫ F_{lmn} D_{lmn'} dξ = -Δ δ_{nn'}` over `1 ≤ ξ < ∞`.
"""
density_function(basis::SpheroidalBasis, coords::SpheroidalCoordinates, l, m, n, xi) =
    sqrt(coords.Delta) * orthonormalise(k -> bare_density(l, m, k, xi), basis, l, m, n)
