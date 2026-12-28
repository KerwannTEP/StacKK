"""
    SpheroidalBasis(; lmax = 3, mmax = 2, nmax = 3, radial = :jacobi, path = default)

Bi-orthogonal potential-density basis in spheroidal coordinates, with elements

    ψ(u, v, ϕ) ∝ F_{lmn}(cosh u) Y_{lm}(v, ϕ),    |m| ≤ l ≤ lmax,    |m| ≤ mmax,

and `n ≤ nmax` starting from 0 if `m = 0`, and from 1 otherwise. The `F_{lmn}` are the
Gram-Schmidt orthonormalisation of the bare functions `(ξ-1)^n / (ξ+1)^(n+1)`, whose exact
coefficients are read from `path` (by default, those shipped with the package, up to `nmax = 20`).
The orthonormality of the functions is checked. Coefficients which are missing or incorrect are
computed exactly, and saved in `path`, or in a directory of the Julia depot by default.

The keyword `radial` selects the functions whose combinations give the `F_{lmn}`:
- `:jacobi`: orthogonal polynomials of `(ξ-1)/(ξ+1)`. Rounding errors are negligible for any `nmax`.
- `:monomial`: the bare functions themselves, as in Tep et al. (2025). Large terms cancel out, so that
  rounding errors increase with `nmax`: they reach about `1e-3` on the `F_{lmn}` for `nmax = 20`.

Both define the same `F_{lmn}`, and give the same response matrix up to these errors.

# Examples
```jldoctest
julia> SpheroidalBasis(lmax = 4, mmax = 2, nmax = 5)
SpheroidalBasis(lmax = 4, mmax = 2, nmax = 5, radial = :jacobi)
```
"""
struct SpheroidalBasis
    lmax::Int
    mmax::Int
    nmax::Int
    radial::Symbol    # :jacobi or :monomial
    gram_schmidt::Dict{Tuple{Int, Int}, Matrix{Float64}}    # (l, |m|) => components over `radial_functions!`
end

"""
    SpheroidalBasis(; lmax = 3, mmax = 2, nmax = 3, radial = :jacobi, path = default_coefficients_path())

Load the basis, after checking its orthonormality.
"""
function SpheroidalBasis(; lmax = 3, mmax = 2, nmax = 3, radial::Symbol = :jacobi,
                         path = default_coefficients_path())
    0 <= mmax || throw(ArgumentError("mmax must be non-negative"))
    0 <= nmax || throw(ArgumentError("nmax must be non-negative"))
    radial in RADIAL_FUNCTIONS ||
        throw(ArgumentError("radial must be :jacobi or :monomial, got :$radial"))
    gram_schmidt = Dict((l, m) => load_gram_schmidt(path, l, m, nmax, radial)
                        for l in 0:lmax for m in 0:min(l, mmax))
    return SpheroidalBasis(lmax, mmax, nmax, radial, gram_schmidt)
end

"""
    show(io::IO, basis::SpheroidalBasis)

Print the truncation of the basis and its radial functions.
"""
Base.show(io::IO, b::SpheroidalBasis) =
    print(io, "SpheroidalBasis(lmax = ", b.lmax, ", mmax = ", b.mmax, ", nmax = ", b.nmax,
          ", radial = :", b.radial, ")")

"""
    first_radial_index(m)

Lowest radial index `n` for the azimuthal number `m`: 0 if `m = 0`, and 1 otherwise.
"""
first_radial_index(m) = m == 0 ? 0 : 1

"""
    radial_indices(basis, m)

Range of the radial indices `n` of the basis, for the azimuthal number `m`.
"""
radial_indices(basis::SpheroidalBasis, m) = first_radial_index(m):basis.nmax

"""
    harmonic_indices(basis, m)

Range of the harmonic numbers `l` of the basis, for the azimuthal number `m`.
"""
harmonic_indices(basis::SpheroidalBasis, m) = abs(m):basis.lmax

"""
    basis_elements(basis, m)

The pairs `(l, n)` of the basis elements of azimuthal number `m`, in the order used for the rows and
columns of the response matrix.

# Examples
```jldoctest
julia> basis_elements(SpheroidalBasis(lmax = 2, mmax = 1, nmax = 2), 1)
4-element Vector{Tuple{Int64, Int64}}:
 (1, 1)
 (1, 2)
 (2, 1)
 (2, 2)
```
"""
basis_elements(basis::SpheroidalBasis, m) =
    [(l, n) for l in harmonic_indices(basis, m) for n in radial_indices(basis, m)]

###############################################################
# Radial and angular functions
###############################################################

"""
    RADIAL_FUNCTIONS

Radial functions from which the basis can be built, see [`SpheroidalBasis`](@ref).
"""
const RADIAL_FUNCTIONS = (:jacobi, :monomial)

"""
    radial_functions!(values, radial, m, xi)

Fill `values` with the radial functions before orthonormalisation, for the azimuthal number `m` and
`n = n0, n0+1, …`, where `n0` is the [`first_radial_index`](@ref StacKK.first_radial_index). They are
those of [`jacobi_functions!`](@ref StacKK.jacobi_functions!) if `radial = :jacobi`, and
[`bare_radial`](@ref StacKK.bare_radial) if `radial = :monomial`.
"""
function radial_functions!(values, radial::Symbol, m, xi)
    radial === :jacobi && return jacobi_functions!(values, m, xi)
    n0 = first_radial_index(m)
    for j in eachindex(values)
        values[j] = bare_radial(n0 + j - 1, xi)
    end
    return values
end

"""
    radial_densities!(values, radial, l, m, xi)

Fill `values` with the radial part of the densities associated with
[`radial_functions!`](@ref StacKK.radial_functions!), for the harmonic `(l, m)`.
"""
function radial_densities!(values, radial::Symbol, l, m, xi)
    radial === :jacobi && return jacobi_densities!(values, l, m, xi)
    n0 = first_radial_index(m)
    for j in eachindex(values)
        values[j] = bare_density(l, m, n0 + j - 1, xi)
    end
    return values
end

"""
    bare_radial(n, xi)

Bare radial function `(ξ-1)^n / (ξ+1)^(n+1)`, before orthonormalisation.
"""
bare_radial(n, xi) = 1.0 / (xi + 1.0) * ((xi - 1.0) / (xi + 1.0))^n

"""
    bare_density(l, m, n, xi)

Radial part of the density associated with [`bare_radial`](@ref StacKK.bare_radial), for the harmonic
`(l, m)`.
"""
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

"""
    jacobi_recurrence(k, beta)

Coefficients `(a, b, c)` of the recurrence `P_k = (a x + b) P_{k-1} - c P_{k-2}`, `k ≥ 1`, of the
Jacobi polynomials `P_k^(0, β)(2x - 1)`. They are orthogonal over `0 ≤ x ≤ 1`, with the weight `x^β`.
"""
function jacobi_recurrence(k, beta)
    k == 1 && return (beta + 2.0, -(beta + 1.0), 0.0)
    s = 2.0 * k + beta
    denominator = 2.0 * k * (k + beta) * (s - 2.0)
    # In terms of t = 2x - 1: P_k = (at t + bt) P_{k-1} - c P_{k-2}
    at = (s - 1.0) * s * (s - 2.0) / denominator
    bt = -(s - 1.0) * beta^2 / denominator
    return (2.0 * at, bt - at, 2.0 * (k - 1.0) * (k + beta - 1.0) * s / denominator)
end

"""
    jacobi_functions!(values, m, xi)

Fill `values` with the functions `:jacobi` of [`radial_functions!`](@ref StacKK.radial_functions!):

    (1-x)/2 x^n0 P_{n-n0}^(0, 2 n0)(2x - 1),    x = (ξ-1)/(ξ+1),

for `n = n0, n0+1, …`, where `n0` is the [`first_radial_index`](@ref StacKK.first_radial_index).
Up to `n`, they span the same functions as the `(ξ-1)^k / (ξ+1)^(k+1) = (1-x)/2 x^k`. The latter are
almost collinear, while the polynomials `x^n0 P_{n-n0}` are orthogonal over `0 ≤ x ≤ 1`.
"""
function jacobi_functions!(values, m, xi)
    n0 = first_radial_index(m)
    x = (xi - 1.0) / (xi + 1.0)
    previous, current = 0.0, x^n0 / (xi + 1.0)    # (1-x)/2 = 1/(ξ+1)
    for j in eachindex(values)
        if j > 1
            a, b, c = jacobi_recurrence(j - 1, 2 * n0)
            previous, current = current, (a * x + b) * current - c * previous
        end
        values[j] = current
    end
    return values
end

"""
    jacobi_densities!(values, l, m, xi)

Fill `values` with the radial part of the densities associated with
[`jacobi_functions!`](@ref StacKK.jacobi_functions!), for the harmonic `(l, m)`:

    D = d/dξ[(ξ²-1) dF/dξ] - l(l+1) F - m²/(ξ²-1) F.
"""
function jacobi_densities!(values, l, m, xi)
    n0 = first_radial_index(m)
    x = (xi - 1.0) / (xi + 1.0)
    y = 2.0 / (xi + 1.0)    # 1 - x
    # Jacobi polynomial and its first two derivatives with respect to x
    P0, dP0, ddP0 = 0.0, 0.0, 0.0
    P, dP, ddP = 1.0, 0.0, 0.0
    for j in eachindex(values)
        if j > 1
            a, b, c = jacobi_recurrence(j - 1, 2 * n0)
            s = a * x + b
            P0, dP0, ddP0, P, dP, ddP =
                P, dP, ddP, s * P - c * P0, s * dP + a * P - c * dP0, s * ddP + 2.0 * a * dP - c * ddP0
        end
        # With F = (1-x)/2 p, the density is (1-x)² d/dx(x dF/dx) - l(l+1) F - m² (1-x)²/(4x) F
        if n0 == 0
            p, dp, ddp = P, dP, ddP
        else
            p, dp, ddp = x * P, P + x * dP, 2.0 * dP + x * ddP
        end
        value = y^2 / 2.0 * (y * dp - p + x * (y * ddp - 2.0 * dp)) - l * (l + 1) * y / 2.0 * p
        if m != 0    # then p/x = P
            value -= m^2 * y^3 / 8.0 * P
        end
        values[j] = value
    end
    return values
end

"""
    angular_function(l, m, v)

Angular part of the basis elements, i.e. the spherical harmonic `Y_{lm}(v, ϕ = 0)`. For negative `m`,
`Y_{l,-m} = (-1)^m conj(Y_{lm})`.
"""
function angular_function(l, m, v)
    Y = SphericalHarmonics.associatedLegendre(v, l, abs(m)) / sqrt(2.0)
    return m < 0 && isodd(m) ? -Y : Y
end

"""
    orthonormalise(values, basis, l, m, n)

Radial function or density of the element `(l, m, n)`, given the `values` of those of
[`radial_functions!`](@ref StacKK.radial_functions!) or
[`radial_densities!`](@ref StacKK.radial_densities!), at least up to `n`.
"""
function orthonormalise(values, basis::SpheroidalBasis, l, m, n)
    column = n - first_radial_index(m) + 1
    return dot(view(basis.gram_schmidt[(l, abs(m))], 1:column, column), view(values, 1:column))
end

"""
    radial_storage(basis, m, n)

Vector for the radial functions up to `n`, after checking that `n` is valid.
"""
function radial_storage(basis::SpheroidalBasis, m, n)
    n in radial_indices(basis, m) || throw(ArgumentError("invalid radial index n = $n for m = $m"))
    return zeros(n - first_radial_index(m) + 1)
end

"""
    potential_function(basis, coords, l, m, n, xi)

Radial part `F_{lmn}(ξ)` of the potential basis elements, with `ξ = cosh(u)`. The whole element is
`√(4πG)/Δ F_{lmn}(ξ) Y_{lm}(v, ϕ)`.
"""
potential_function(basis::SpheroidalBasis, coords::SpheroidalCoordinates, l, m, n, xi) =
    sqrt(coords.Delta) * orthonormalise(radial_functions!(radial_storage(basis, m, n), basis.radial, m, xi), basis, l, m, n)

"""
    density_function(basis, coords, l, m, n, xi)

Radial part `D_{lmn}(ξ)` of the density basis elements. It is bi-orthogonal to
[`potential_function`](@ref): `∫ F_{lmn} D_{lmn'} dξ = -Δ δ_{nn'}` over `1 ≤ ξ < ∞`.
"""
density_function(basis::SpheroidalBasis, coords::SpheroidalCoordinates, l, m, n, xi) =
    sqrt(coords.Delta) * orthonormalise(radial_densities!(radial_storage(basis, m, n), basis.radial, l, m, xi), basis, l, m, n)
