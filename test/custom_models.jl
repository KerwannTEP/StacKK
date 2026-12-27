# Models which only implement the required part of the AbstractStaeckelModel interface.

"A Kuzmin-Kutuzov cluster which relies on the default methods rather than on its closed forms."
struct GenericKuzminKutuzov <: AbstractStaeckelModel
    inner::KuzminKutuzov
end
StacKK.coordinates(model::GenericKuzminKutuzov) = StacKK.coordinates(model.inner)
StacKK.staeckel_function(model::GenericKuzminKutuzov, tau) = StacKK.staeckel_function(model.inner, tau)
StacKK.staeckel_derivative(model::GenericKuzminKutuzov, tau) = StacKK.staeckel_derivative(model.inner, tau)
StacKK.distribution_function(model::GenericKuzminKutuzov, E, Lz) = distribution_function(model.inner, E, Lz)
StacKK.df_derivatives(model::GenericKuzminKutuzov, E, Lz) = StacKK.df_derivatives(model.inner, E, Lz)

include("../examples/two_component_model.jl")
