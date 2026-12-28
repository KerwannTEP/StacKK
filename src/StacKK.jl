"""
    StacKK

Linear response matrices of oblate Stäckel stellar systems, with the Kuzmin-Kutuzov
cluster as the built-in model.

Typical use:

```julia
using StacKK

model  = KuzminKutuzov(a = 0.9, c = 0.1)
basis  = SpheroidalBasis(lmax = 3, mmax = 2, nmax = 3)
grid   = GaussLegendreGrid(nbJu = 16, nbJv = 32, nbLz = 64)

R = response_matrix(model, basis, 2, -0.1 + 0.08im; grid)
dielectric_determinant(R)               # det(I - M), no net rotation
dielectric_determinant(R; alpha = 0.5)  # same, for the rotating cluster

find_modes(model, basis, 2; re = (0, 1.5), im = (0.05, 0.7), alpha = 1, grid)    # unstable modes
```

To study another oblate Stäckel potential, see [`AbstractStaeckelModel`](@ref).
"""
module StacKK

using HDF5
using LinearAlgebra
using Scratch
using SphericalHarmonics

include("quadrature.jl")

# Coordinates and models
include("coordinates.jl")
include("models/interface.jl")
include("models/kuzmin_kutuzov.jl")

# Orbits: turning points, actions, frequencies
include("parameters.jl")
include("orbits/bisection.jl")
include("orbits/motion.jl")
include("orbits/meridional.jl")
include("orbits/actions.jl")
include("orbits/inversion.jl")

# Bi-orthogonal basis
include("basis/gram_schmidt.jl")
include("basis/spheroidal_basis.jl")
include("basis/orthogonalisation.jl")

# Response matrix
include("response/grids.jl")
include("response/boundary.jl")
include("response/fourier.jl")
include("response/response_matrix.jl")

# Search of the modes
include("modes/rational.jl")
include("modes/sources.jl")
include("modes/search.jl")
include("modes/find_modes.jl")

export SpheroidalCoordinates, lambda_from_u, nu_from_v, cylindrical_from_uv
export AbstractStaeckelModel, KuzminKutuzov
export potential, density, distribution_function
export NumericalParameters
export Orbit, actions, frequencies, orbit_from_actions
export SpheroidalBasis, basis_elements, potential_function, density_function
export ActionGrid, GaussLegendreGrid, grid_part, frequency_grid
export ResponseMatrix, response_matrix, total_matrix, dielectric_determinant
export FittedResponse, fit_response
export Mode, find_modes, refine_modes

end # module
