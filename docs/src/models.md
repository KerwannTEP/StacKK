# Other Stäckel models

Any oblate potential which is separable in the same spheroidal coordinates can be used. It is
defined by a function `G(τ)`,

```math
\psi(u, v) = \frac{\cosh^2(u) \, G(\lambda) - \cos^2(v) \, G(\nu)}{\sinh^2 u + \sin^2 v} ,
```

where ``\lambda(u) \geq a^2`` and ``c^2 \leq \nu(v) \leq a^2``. For the Kuzmin-Kutuzov cluster,
``G(\tau) = - G M / (c + \sqrt{\tau})``.

## Example

Define a subtype of [`AbstractStaeckelModel`](@ref), and five methods. Here, the potential is that of a
Kuzmin-Kutuzov cluster, for a population of stars of distribution function ``F \propto (-E)^p``:

```@example custom
using StacKK

struct TracerPopulation <: AbstractStaeckelModel
    coords::SpheroidalCoordinates
    F0::Float64
    p::Float64
end

StacKK.coordinates(model::TracerPopulation) = model.coords

# Potential
StacKK.staeckel_function(model::TracerPopulation, tau) = -1 / (model.coords.c + sqrt(tau))
StacKK.staeckel_derivative(model::TracerPopulation, tau) =
    1 / (2 * sqrt(tau) * (model.coords.c + sqrt(tau))^2)

# Distribution function, and the tuple of its derivatives in E and Lz
StacKK.distribution_function(model::TracerPopulation, E, Lz) = model.F0 * (-E)^model.p
StacKK.df_derivatives(model::TracerPopulation, E, Lz) =
    (-model.F0 * model.p * (-E)^(model.p - 1), 0.0)
nothing # hide
```

All the functions of the package then accept this model:

```@example custom
model = TracerPopulation(SpheroidalCoordinates(0.9, 0.1), 0.02, 3.5)
basis = SpheroidalBasis(lmax = 3, mmax = 2, nmax = 3)
R = response_matrix(model, basis, 2, -0.1 + 0.08im;
                    grid = GaussLegendreGrid(nbJu = 6, nbJv = 6, nbLz = 6),
                    params = NumericalParameters(kmax = 4))
dielectric_determinant(R)
```

!!! warning
    The package does not check that the distribution function generates the potential. The one of
    this example does not.

Stäckel potentials with the same foci, i.e. the same ``\Delta^2 = a^2 - c^2``, can be added. See
`examples/two_component_model.jl` in the repository.

## Checking a model

- `StacKK.staeckel_derivative` and `StacKK.df_derivatives` should agree with finite differences.
- `actions(model, orbit_from_actions(model, Ju, Jv, Lz))` should return `(Ju, Jv)`.
- The distribution function must be even in `Lz`: rotation is added through the parameter `alpha`. If it is not,
  but is continuous at `Lz = 0`, only the part `A` is meaningful: use `alpha = 0` and `rotation = false`.

## Closed forms

The default methods work for any `G(τ)`, but may lose accuracy at very large `u`. If so, override
`StacKK.radial_force_term`, `StacKK.angular_force_term`, or `potential`, as is done for
[`KuzminKutuzov`](@ref).
