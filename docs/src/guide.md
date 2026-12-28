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

### Units

Any consistent system of units can be used: energies are in units of ``GM/L``, actions of
``\sqrt{GML}``, and frequencies of ``\sqrt{GM/L^3}``, where ``L`` is the unit of `a` and `c`. The action
grids and the tolerances are relative to scales computed from the model, [`StacKK.action_scale`](@ref) and
[`StacKK.energy_scale`](@ref). They need no adjustment. The response matrix is dimensionless.

```@example guide
galaxy = KuzminKutuzov(a = 4.5, c = 0.5, G = 4.30091e-6, M = 1e11)    # kpc, km/s, solar masses
StacKK.action_scale(galaxy)                                           # in kpc km/s
```

## Basis

```@example guide
basis = SpheroidalBasis(lmax = 3, mmax = 2, nmax = 3)
basis_elements(basis, 2)    # the (l, n) of the rows and columns of the matrix for m = 2
```

The coefficients of the basis are checked, and computed if needed: see
[Biorthogonal basis](basis.md).

## Response matrix

```@example guide
grid = GaussLegendreGrid(nbJu = 6, nbJv = 6, nbLz = 6)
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

## Modes

[`find_modes`](@ref) searches the unstable modes in a region of the complex plane:

```@example guide
model = KuzminKutuzov(a = 0.7, c = 0.3)
basis = SpheroidalBasis(lmax = 6, mmax = 2, nmax = 4)
grid = GaussLegendreGrid(nbJu = 10, nbJv = 10, nbLz = 10)
modes = find_modes(model, basis, 2; re = (0.0, 1.2), im = (0.05, 0.4), alpha = 1, grid, params)
```

Each [`Mode`](@ref) has a frequency `omega`, a `parity` with respect to `z → -z`, and `components` over the
elements of the basis. All the values of `alpha` can be given at once, as they share the same matrices.

A mode of the matrix is not always a mode of the cluster: weakly growing ones are often artefacts of the
action grid. Those which are reliable do not move with a finer grid:

```@example guide
finer = GaussLegendreGrid(nbJu = 14, nbJv = 14, nbLz = 14)
refine_modes(model, basis, 2, modes; grid = finer, params)
```

The displacement shows that the first grid, kept small for the example, is too coarse. The same check is
needed for the size of the basis.

### How the modes are found

By default, the matrix is computed at 40 frequencies, in a single pass over the orbits, and each of its
elements is fitted by a rational function of the frequency. The modes are located and refined with this fit,
then corrected with the matrix itself. The fit can be used on its own, for instance to draw a map of the
determinant or to change `alpha`, without any other orbit:

```@example guide
fit = fit_response(model, basis, 2; re = (0.0, 1.2), im = (0.05, 0.4), grid, params)
omegas = [complex(x, y) for x in range(0, 1.2, 100), y in range(0.05, 0.4, 50)]
determinants = dielectric_determinant(fit, omegas; alpha = 1)
find_modes(fit; alpha = [0.9, 1], correct = false)
```

The keywords `evaluation` and `search` of [`find_modes`](@ref) give access to other methods, which are useful
to check the result. In particular `evaluation = :direct` uses no fit.

The script `examples/find_modes.jl` of the repository does this from the command line, with the option
`--check` to refine the grid. `examples/mode_isocontours.jl` draws the map
of the determinant around a mode, as in figure 1 of Tep et al. (2025), and the isosurfaces of its density.

## Accuracy

Increase the following parameters until the result no longer changes:

| Parameter                                | Role                                               |
|:-----------------------------------------|:---------------------------------------------------|
| `nbJu`, `nbJv`, `nbLz` of [`GaussLegendreGrid`](@ref) | number of orbits; more are needed for a small `Im(ω)`, first in `Lz` |
| `lmax`, `nmax` of [`SpheroidalBasis`](@ref) | spatial resolution                              |
| `kmax` of [`NumericalParameters`](@ref)  | number of resonances                               |
| `nbt`, `nbu`, `nbv` of [`NumericalParameters`](@ref) | sampling of each orbit                 |

With the default `radial = :jacobi` of [`SpheroidalBasis`](@ref), rounding errors remain negligible for
large `nmax`. With `radial = :monomial`, they increase: see [Biorthogonal basis](basis.md). The action grid
and `nbt` must however be fine enough for the oscillations of the radial functions.

The matrix converges at a different rate in each action. For `a = 0.88`, `c = 0.12`, `lmax = 30`, `nmax = 10`
and `Im(ω) ≥ 0.1`, doubling the number of nodes from 24 in each action changes the matrix by 0.0001 % for
`Ju`, 0.4 % for `Jv` and 22 % for `Lz`. This is why the default grid has 16 × 32 × 64 nodes. The frequency of a
mode may be converged long before the whole matrix is.

The slower modes are the most sensitive to `nmax`. For `a = 0.9`, `c = 0.1`, `lmax = 20` and `alpha = 1`, they still move by
several hundredths between `nmax = 10` and `nmax = 14`.

The distribution function of [`KuzminKutuzov`](@ref) is an integral, computed by default with
`df_quadrature = :gauss_legendre`. It is converged, except for extremely flattened clusters: increase `nbK` and
`nbK_F` if `c/a < 0.02`. The alternative `df_quadrature = :midpoint` changes the matrix by about 0.01 %.

[`GaussLegendreGrid`](@ref) concentrates the orbits where the distribution function of a flattened
system is peaked. [`ActionGrid`](@ref), a midpoint rule
in the arctangents of the actions, needs more orbits for the same accuracy, except for a small
`Im(ω)`. For a rotating cluster with `a = 0.9`, its matrix is wrong by 12 % with 64 nodes in both `Ju` and `Jv`, and by 3 % with 128.
Comparing both grids is a way to check the result, if [`ActionGrid`](@ref) has enough nodes.

If the system does not rotate, `rotation = false` skips the part `C`.

## Parallel calculations

`response_matrix` uses all the threads of Julia, which are set when starting it:

```sh
julia --threads=auto
```

To distribute a calculation over several machines, give each of them a part of the nodes of the grid with
[`grid_part`](@ref), and add up the matrices:

```@example guide
part(i, n) = response_matrix(model, basis, 2, -0.1 + 0.08im; grid, params,
                             grid_part(grid, i, n)...)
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
