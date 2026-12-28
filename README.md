# StacKK

[![Documentation](https://img.shields.io/badge/docs-dev-blue.svg)](https://KerwannTEP.github.io/StacKK.jl/dev/)
[![CI](https://github.com/KerwannTEP/StacKK.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/KerwannTEP/StacKK.jl/actions/workflows/CI.yml)

Mode computation of the Kuzmin-Kutuzov Staeckel cluster, used for
[Tep et al. (2025)](https://doi.org/10.3847/1538-4357/add5e5).

![Bar mode of a rotating cluster](./figs/bar_mode.gif)

## Installation

From the Julia prompt (Julia 1.10 or later):

```julia
using Pkg
Pkg.add(url = "https://github.com/KerwannTEP/StacKK.jl")
```

Once the package is in the General registry, `Pkg.add("StacKK")` is sufficient.

## Quick start

```julia
using StacKK

model  = KuzminKutuzov(a = 0.9, c = 0.1)
basis  = SpheroidalBasis(lmax = 3, mmax = 2, nmax = 3)
grid   = GaussLegendreGrid(nbJu = 16, nbJv = 32, nbLz = 64)
params = NumericalParameters(kmax = 10)

# Response matrix for m = 2 at a complex frequency
R = response_matrix(model, basis, 2, -0.1 + 0.08im; grid, params)

total_matrix(R; alpha = 0.5)             # M = A + alpha (B + C), for the rotation parameter alpha
dielectric_determinant(R; alpha = 0.5)   # det(I - M), which vanishes for a mode

# Many frequencies at once
omegas = frequency_grid(range(-0.5, 0.5, length = 50), range(0.01, 0.2, length = 20))
R = response_matrix(model, basis, 2, omegas; grid, params)
dielectric_determinant(R)                # one value per frequency

# Unstable modes with a frequency in a region of the complex plane, for several rotation parameters
modes = find_modes(model, basis, 2; re = (0.0, 1.5), im = (0.05, 0.7), alpha = [0.5, 1], grid, params)
modes[1].omega

# The reliable ones do not move with a finer grid
refine_modes(model, basis, 2, modes; grid = GaussLegendreGrid(nbJu = 24, nbJv = 48, nbLz = 96), params)
```

Start Julia with `--threads=auto` to use all the cores. Useful options of `response_matrix`:

- `integrands = :orthonormal` integrates the orthonormal functions of the basis along the orbits. It is slower
  than the default `:shared`, which integrates functions common to all the harmonics, and only useful to check
  its rounding errors;
- `rotation = false` skips the matrix `C`, which non-rotating systems do not need;
- `nodes` and `nodes2d` restrict the calculation to a part of the action grid. Matrices obtained
  from distinct parts (e.g. on different machines) are combined with `+`.

The script `examples/compute_matrix.jl` gives access to these from the command line:

```sh
julia --project=examples -e 'using Pkg; Pkg.instantiate()'
julia --project=examples --threads=auto examples/compute_matrix.jl --m 2 --nodes 16 32 64 --alpha 0.5
```

The script `examples/find_modes.jl` searches the unstable modes, and `examples/mode_isocontours.jl` draws one:
its determinant in the complex plane, as in figure 1 of Tep et al. (2025), and the isosurfaces of its density:

```sh
julia --project=examples --threads=auto examples/find_modes.jl --a 0.7 --c 0.3 --alpha 0.75 1 --check
julia --project=examples --threads=auto examples/mode_isocontours.jl
```

Use `--help` for the list of the options of each script. The option `--project=examples` is required.

## Using another Stäckel potential

Any oblate Stäckel system in the same spheroidal coordinates can be used. Define a subtype of
`AbstractStaeckelModel` with five methods: its coordinates, the function `G(τ)` of its potential
and its derivative, and its distribution function `F(E, Lz)` and its derivatives. See
`?AbstractStaeckelModel` and [examples/custom_model.jl](examples/custom_model.jl).

## Computing the basis coefficients

The radial functions of the basis are orthonormalised with exact Gram-Schmidt coefficients. Those
shipped in `GS_coeffs/` go up to `nmax = 20`, for all `l ≤ 50` if `m = 0` and part of the harmonics
otherwise. There is nothing to do to obtain others: `SpheroidalBasis` checks that the tabulated
functions are orthonormal, and computes the coefficients which are missing, incorrect, or do not
reach `nmax`. They are saved for the next time in a directory of the Julia depot
(`StacKK.user_coefficients_path()`), without modifying `GS_coeffs/`. Use `path` to keep them elsewhere:

```julia
basis = SpheroidalBasis(lmax = 10, mmax = 2, nmax = 30, path = "my_coeffs")
```

The calculation is done in rational arithmetic (`src/basis/orthogonalisation.jl`), since the Gram
matrix is too ill-conditioned for floating-point numbers. Tables can also be prepared in advance,
e.g. before starting several processes:

```julia
StacKK.generate_gram_schmidt("my_coeffs"; lmax = 10, mmax = 2, nmax = 30)
```

Two evaluations of the same radial functions are available:

- `radial = :jacobi` (default) combines orthogonal polynomials. Rounding errors remain negligible for
  large `nmax`, but the action grid and `nbt` must resolve the oscillations of the functions;
- `radial = :monomial` combines the bare functions of Tep et al. (2025). Rounding errors increase with
  `nmax`: about `1e-3` on the radial functions for `nmax = 20`.

```julia
basis = SpheroidalBasis(lmax = 10, mmax = 2, nmax = 10, radial = :monomial)
```

## Organisation

| Path                  | Content                                                                  |
|:----------------------|:-------------------------------------------------------------------------|
| `src/coordinates.jl`  | spheroidal coordinates                                                   |
| `src/quadrature.jl`   | Gauss-Legendre rule                                                      |
| `src/models/`         | interface of the Stäckel models, Kuzmin-Kutuzov cluster                  |
| `src/orbits/`         | turning points, actions, frequencies, inversion of the actions           |
| `src/basis/`          | bi-orthogonal basis, check and calculation of its coefficients           |
| `GS_coeffs/`          | tabulated Gram-Schmidt coefficients                                      |
| `src/response/`       | action grids, angular Fourier transforms, response matrix                |
| `src/modes/`          | search of the modes, rational fits of the response matrix                |
| `test/`               | unit tests, and comparison with matrices from the original scripts       |
| `examples/`           | command-line scripts, user-defined model                                 |
| `docs/`               | sources of the documentation                                             |

## Tests

```sh
julia --project --threads=2 -e 'using Pkg; Pkg.test()'
```

## Documentation

To build it locally, in `docs/build/`:

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl
```

## Citation

If you use this package, please cite [Tep, Pichon & Petersen (2025)](https://doi.org/10.3847/1538-4357/add5e5);
see [CITATION.bib](CITATION.bib).

## LLM

The original scientific code was written by the author. It was refactored into a package, tested and documented with the assistance of Claude Code; all the code was reviewed by the author.