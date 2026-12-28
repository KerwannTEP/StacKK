# Public interface

```@meta
CurrentModule = StacKK
```

```@contents
Pages = ["api.md"]
Depth = 2:2
```

## Package

```@docs
StacKK
```

## Models

```@docs
KuzminKutuzov
AbstractStaeckelModel
potential
density
distribution_function
```

## Interface of the models

These functions are not exported: define methods with the prefix `StacKK.`.

```@docs
coordinates
staeckel_function
staeckel_derivative
df_derivatives
gravitational_constant
central_potential
energy_scale
action_scale
radial_force_term
angular_force_term
```

## Coordinates

```@docs
SpheroidalCoordinates
lambda_from_u
nu_from_v
cylindrical_from_uv
```

## Orbits

```@docs
Orbit
orbit_from_actions
actions
frequencies
OrbitFrequencies
```

## Basis

```@docs
SpheroidalBasis
basis_elements
potential_function
density_function
generate_gram_schmidt
```

## Response matrix

```@docs
response_matrix
ResponseMatrix
total_matrix
dielectric_determinant
Base.:+(::ResponseMatrix, ::ResponseMatrix)
ActionGrid
GaussLegendreGrid
grid_part
frequency_grid
NumericalParameters
```

## Modes

```@docs
find_modes
Mode
refine_modes
fit_response
FittedResponse
```
