# User guide

```@setup guide
using StacKK
```

A calculation combines four objects: a model, a basis, a grid in action space, and numerical
parameters.

## Model

```@example guide
model = KuzminKutuzov(a = 0.9, c = 0.1)
potential(model, 1.0, 0.5), density(model, 1.0, 0.5)
```

By default `G = M = 1`. The functions of the position take the spheroidal coordinates `(u, v)`; see
[`cylindrical_from_uv`](@ref) for the corresponding `(R, z)`.

## Basis

```@example guide
basis = SpheroidalBasis(lmax = 3, mmax = 2, nmax = 3)
basis_elements(basis, 2)    # the (l, n) of the rows and columns of the matrix for m = 2
```

The coefficients of the basis are checked, and computed if needed: see
[Biorthogonal basis](basis.md).

## Response matrix

```@example guide
grid = ActionGrid(nbJu = 6, nbJv = 6, nbLz = 6)
params = NumericalParameters(kmax = 4)
R = response_matrix(model, basis, 2, -0.1 + 0.08im; grid, params)
```

The distribution function of the rotating cluster is `F(E, Lz) (1 + α sign(Lz))`. The matrix is
returned in three parts which do not depend on `α`, so that one calculation covers all of them:

```@example guide
[dielectric_determinant(R; alpha) for alpha in (0.0, 0.5, 1.0)]
```

`total_matrix(R; alpha)` gives the matrix itself.

### Many frequencies

The orbits are the most expensive part of the calculation. They are computed once for all the
frequencies given in a vector:

```@example guide
omegas = frequency_grid(range(-0.4, 0.4, length = 5), [0.05, 0.1])
R = response_matrix(model, basis, 2, omegas; grid, params)
determinants = dielectric_determinant(R; alpha = 0.5)
omegas[argmin(abs.(determinants))]
```

Modes are the zeros of the determinant. Unstable modes have a positive imaginary part. The matrix is
computed without analytic continuation: use frequencies in the upper half of the complex plane.

## Accuracy

Increase the following parameters until the result no longer changes:

| Parameter                                | Role                                               |
|:-----------------------------------------|:---------------------------------------------------|
| `nbJu`, `nbJv`, `nbLz` of [`ActionGrid`](@ref) | number of orbits; more are needed for a small `Im(ω)` |
| `lmax`, `nmax` of [`SpheroidalBasis`](@ref) | spatial resolution                              |
| `kmax` of [`NumericalParameters`](@ref)  | number of resonances                               |
| `nbt`, `nbu`, `nbv` of [`NumericalParameters`](@ref) | sampling of each orbit                 |

For `nmax` larger than about 10, use `gram_schmidt = :before`. The default, `:after`, is faster but is
affected by the cancellation of large numbers.

If the system does not rotate, `rotation = false` skips the part `C`.

## Parallel calculations

`response_matrix` uses all the threads of Julia, which are set when starting it:

```sh
julia --threads=auto
```

To distribute a calculation over several machines, give each of them a part of the nodes of the grid,
and add up the matrices:

```@example guide
part(i, n) = response_matrix(model, basis, 2, -0.1 + 0.08im; grid, params,
                             nodes = i:n:length(grid), nodes2d = i:n:grid.nbJu*grid.nbJv)
R = part(1, 2) + part(2, 2)
dielectric_determinant(R; alpha = 0.5)
```

The script `examples/compute_matrix.jl` of the repository does this from the command line, with the
options `--part`, `--nparts` and `--output`.

## Orbits

The orbital calculations can also be used on their own:

```@example guide
orbit = orbit_from_actions(model, 0.3, 0.2, 0.4)    # Ju, Jv, Lz
frequencies(model, orbit).Omega                     # Ωu, Ωv, Ωϕ
```
