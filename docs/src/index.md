# StacKK.jl

StacKK computes the linear response matrix of flattened and rotating stellar clusters, in order to
find their modes. It applies to oblate systems with a Stäckel potential, whose orbits are all
integrable. The Kuzmin-Kutuzov cluster is built in, and
[other Stäckel models](models.md) can be added.

![Bar mode of a rotating cluster](https://raw.githubusercontent.com/KerwannTEP/StacKK.jl/main/figs/bar_mode.gif)

## Installation

Julia 1.10 or later is required. From the Julia prompt:

```julia
using Pkg
Pkg.add(url = "https://github.com/KerwannTEP/StacKK.jl")
```

Once the package is in the General registry, `Pkg.add("StacKK")` is sufficient.

## A first calculation

```@example first
using StacKK

model = KuzminKutuzov(a = 0.9, c = 0.1)                 # the cluster
basis = SpheroidalBasis(lmax = 3, mmax = 2, nmax = 3)   # the potential-density basis
grid = ActionGrid(nbJu = 8, nbJv = 8, nbLz = 8)         # the sampling of the orbits

# Response matrix for m = 2, at the complex frequency ω
R = response_matrix(model, basis, 2, -0.1 + 0.08im; grid)

# det(I - M) vanishes at the frequency of a mode
dielectric_determinant(R; alpha = 0.5)
```

This grid is kept small for the example. The [user guide](guide.md) explains how to choose the
parameters.

## Citation

If you use this package, please cite
[Tep, Pichon & Petersen (2025)](https://doi.org/10.3847/1538-4357/add5e5), in which the method is
described and applied.
