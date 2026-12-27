# A user-defined oblate Stäckel model: the potential of two Kuzmin-Kutuzov components of masses
# M1 and M2 which share the same foci, i.e. the same Δ² = a² - c². Stäckel potentials with the
# same coordinates can be added, and so can their functions G(τ).
#
# The distribution function F ∝ (-E)^p is only a placeholder, which is NOT self-consistent with
# this potential. Replace it with the one of your system.

using StacKK

struct TwoComponentModel <: AbstractStaeckelModel
    coords::SpheroidalCoordinates    # of the first component
    c2::Float64                      # scale parameter c of the second component
    M1::Float64
    M2::Float64
    F0::Float64                      # normalisation of the distribution function
    p::Float64
end

StacKK.coordinates(model::TwoComponentModel) = model.coords

StacKK.staeckel_function(model::TwoComponentModel, tau) =
    kk_function(model.M1, model.coords.c, model.coords.c, tau) +
    kk_function(model.M2, model.c2, model.coords.c, tau)

StacKK.staeckel_derivative(model::TwoComponentModel, tau) =
    kk_derivative(model.M1, model.coords.c, model.coords.c, tau) +
    kk_derivative(model.M2, model.c2, model.coords.c, tau)

# Kuzmin-Kutuzov component of parameter ci. The variable τ is defined with respect to c, hence the
# shift τ - c² + ci², which leaves λ - c² = Δ² cosh²(u) unchanged.
kk_function(Mi, ci, c, tau) = -Mi / (ci + sqrt(tau - c^2 + ci^2))
function kk_derivative(Mi, ci, c, tau)
    root = sqrt(tau - c^2 + ci^2)
    return Mi * 0.5 / root / (ci + root)^2
end

StacKK.distribution_function(model::TwoComponentModel, E, Lz) = model.F0 * (-E)^model.p
StacKK.df_derivatives(model::TwoComponentModel, E, Lz) = (-model.F0 * model.p * (-E)^(model.p - 1), 0.0)
