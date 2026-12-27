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
