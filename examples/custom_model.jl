# Response matrix of a user-defined model, implemented in two_component_model.jl.
#
#   julia --project=examples --threads=auto examples/custom_model.jl

include("two_component_model.jl")

model = TwoComponentModel(SpheroidalCoordinates(0.9, 0.1), 0.5, 0.7, 0.3, 0.02, 3.5)

orbit = orbit_from_actions(model, 0.3, 0.2, 0.4)
println("Orbit:       ", orbit)
println("Frequencies: ", frequencies(model, orbit).Omega)

basis = SpheroidalBasis(lmax = 3, mmax = 2, nmax = 3)
grid = GaussLegendreGrid(nbJu = 8, nbJv = 8, nbLz = 8)
R = response_matrix(model, basis, 2, -0.1 + 0.08im; grid, params = NumericalParameters(kmax = 4))
println("det(I - M) = ", dielectric_determinant(R))
