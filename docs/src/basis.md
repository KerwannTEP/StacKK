# Biorthogonal basis

## Radial functions

With ``\xi = \cosh u``, the radial functions ``F_{lmn}`` are combinations of the bare functions

```math
F_n(\xi) = \frac{(\xi - 1)^n}{(\xi + 1)^{n+1}} , \qquad n \geq 0 \;\; (m = 0)
\quad \text{or} \quad n \geq 1 \;\; (m \neq 0) .
```

Let ``D_n`` be the density associated with ``F_n`` by the Poisson equation, for the harmonic
``(l, m)``. The combinations are chosen to be orthonormal for the scalar product

```math
(F_k, F_n) = - \int_1^\infty F_k(\xi) \, D_n(\xi) \, \mathrm{d} \xi .
```

## Exact orthonormalisation

The Gram matrix ``G_{kn} = (F_k, F_n)`` is too ill-conditioned to be inverted with floating-point
numbers, but its elements are rational numbers. With its Cholesky decomposition
``\mathbf{G} = \mathbf{R}^\mathrm{T} \mathbf{R}``, the coefficients of the orthonormal functions are the
columns of ``\mathbf{Y} = \mathbf{R}^{-1}``.

To avoid square roots, the package computes ``\mathbf{G} = \mathbf{U}^\mathrm{T} \mathbf{D} \mathbf{U}``
in exact rational arithmetic, where ``\mathbf{U}`` is upper triangular with a unit diagonal, and
``\mathbf{D}`` is diagonal. Each coefficient is then the square root of a rational number:

```math
Y_{ij} = \frac{(\mathbf{U}^{-1})_{ij}}{\sqrt{D_j}} .
```

```@example basis
using StacKK
string.(StacKK.exact_gram_schmidt(2, 0, 2))
```

## Choice of the radial functions

With ``x = (\xi - 1)/(\xi + 1)``, the bare functions are ``F_n = (1-x)/2 \; x^n``. For large ``n``, they
are almost collinear: the coefficients ``\mathbf{Y}`` have alternate signs and reach ``10^{13}`` for
`nmax = 20`, and the sum loses as many digits in double precision. Two choices are available, with the
keyword `radial` of [`SpheroidalBasis`](@ref).

With `radial = :monomial`, the bare functions and the coefficients ``\mathbf{Y}`` are used as they are.
The error on the radial functions is about `1e-13` for `nmax = 6`, `1e-10` for `nmax = 10`, and `1e-3`
for `nmax = 20`.

With `radial = :jacobi`, the default, the monomials are replaced by polynomials which are orthogonal over ``0 \leq x \leq 1``,

```math
x^n \;\to\; x^{n_0} P^{(0,\, 2 n_0)}_{n - n_0}(2x - 1) ,
```

where ``P^{(\alpha, \beta)}_j`` are the Jacobi polynomials, and ``n_0 = 0`` if ``m = 0`` (Legendre
polynomials), or ``n_0 = 1`` otherwise. They are evaluated by recurrence. If ``\mathbf{C}`` holds the
rational components of the monomials over these polynomials, those of the orthonormal functions are
``\mathbf{C} \mathbf{Y}``. This product is computed in high precision when loading the basis. As
``\mathbf{C}`` is triangular, the orthonormal functions are the same, but their components are now of
order unity:

```@example basis
basis = SpheroidalBasis(lmax = 2, mmax = 2, nmax = 20)
maximum(abs, basis.gram_schmidt[(2, 2)])
```

The radial functions are then accurate to about `1e-14`, up to `nmax = 40` at least.

## Tables

The package ships the coefficients up to `nmax = 20`, for `l ≤ 50` if `m = 0`, and for part of the
harmonics otherwise. When creating a [`SpheroidalBasis`](@ref):

1. the coefficients are read;
2. the package checks that ``\mathbf{Y}^\mathrm{T} \mathbf{G} \mathbf{Y} = \mathbf{I}``;
3. those which are missing, incorrect, or do not reach `nmax`, are computed and saved for the next
   time.

They are saved in a directory of the Julia depot, given by `StacKK.user_coefficients_path()`. To
keep them elsewhere, give a directory: it is used both to read and to save the coefficients, and
unsuitable files are replaced there.

```julia
basis = SpheroidalBasis(lmax = 10, mmax = 2, nmax = 30, path = "my_coeffs")
```

[`StacKK.generate_gram_schmidt`](@ref) prepares a whole directory in advance.
