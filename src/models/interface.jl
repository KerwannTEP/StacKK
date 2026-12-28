"""
    AbstractStaeckelModel

An oblate Stäckel system, separable in [`SpheroidalCoordinates`](@ref). Its potential reads

    ψ(u, v) = (U(u) - V(v)) / (sinh²u + sin²v),
    U(u) = cosh²(u) G(λ),    V(v) = cos²(v) G(ν),

so that it is fully specified by a single function `G(τ)`.

# Defining a new model

Create a subtype and implement:

| Method                                         | Meaning                       |
|:-----------------------------------------------|:------------------------------|
| `StacKK.coordinates(model)`                    | its `SpheroidalCoordinates`   |
| `StacKK.staeckel_function(model, tau)`         | `G(τ)`                        |
| `StacKK.staeckel_derivative(model, tau)`       | `dG/dτ`                       |
| `StacKK.distribution_function(model, E, Lz)`   | non-rotating DF, `F(E, Lz)`   |
| `StacKK.df_derivatives(model, E, Lz)`          | the tuple `(∂F/∂E, ∂F/∂Lz)`   |

The distribution function must be normalised such that `∫ F d³x d³v` is the total mass, and
even in `Lz`: rotation is added through the parameter `alpha`. If it is not even, but is
continuous at `Lz = 0`, only the part `A` of the matrix is meaningful: use `alpha = 0` and
`rotation = false`. Everything else has a default. These defaults may be overridden, e.g. to use
closed forms which are numerically better behaved:
`gravitational_constant`, `central_potential`, `potential`, `radial_force_term`,
`angular_force_term`.

See `examples/custom_model.jl` for a complete example.
"""
abstract type AbstractStaeckelModel end

"""
    Base.broadcastable(model::AbstractStaeckelModel)

Treat a model as a scalar in broadcasts, e.g. `potential.(model, us, v)`.
"""
Base.broadcastable(model::AbstractStaeckelModel) = Ref(model)

"""
    coordinates(model) -> SpheroidalCoordinates

Coordinates in which the model is separable. Required for any
[`AbstractStaeckelModel`](@ref).
"""
function coordinates end

"""
    staeckel_function(model, tau)

The function `G(τ)` which defines the potential, for `τ ≥ c²`. Required for any
[`AbstractStaeckelModel`](@ref).
"""
function staeckel_function end

"""
    staeckel_derivative(model, tau)

The derivative `dG/dτ` of [`staeckel_function`](@ref StacKK.staeckel_function). Required for any
[`AbstractStaeckelModel`](@ref).
"""
function staeckel_derivative end

"""
    distribution_function(model, E, Lz)

Distribution function `F(E, Lz)` of the non-rotating system, for a bound orbit (`E < 0`). Required
for any [`AbstractStaeckelModel`](@ref).
"""
function distribution_function end

"""
    df_derivatives(model, E, Lz) -> (dFdE, dFdLz)

Derivatives `∂F/∂E` (at fixed `Lz`) and `∂F/∂Lz` (at fixed `E`) of
[`distribution_function`](@ref). Required for any [`AbstractStaeckelModel`](@ref).
"""
function df_derivatives end

"""
    density(model, u, v)

Mass density at `(u, v)`. Optional for custom models: the response matrix does not use it.
"""
function density end

"""
    gravitational_constant(model)

Gravitational constant, in the units of the model. The default is 1.
"""
gravitational_constant(::AbstractStaeckelModel) = 1.0

"""
    central_potential(model)

Potential at the origin, i.e. the lowest energy available in the system. The default is `G(a²)`.
"""
central_potential(model::AbstractStaeckelModel) = staeckel_function(model, coordinates(model).a^2)

"""
    energy_scale(model)

Unit of the energies in the numerical parameters: the depth `|ψ(0)|` of the
[`central_potential`](@ref StacKK.central_potential).
"""
energy_scale(model::AbstractStaeckelModel) = abs(central_potential(model))

"""
    action_scale(model)

Unit of the actions in the action grids and in the numerical parameters, `(a + c) √|ψ(0)|`. For a
[`KuzminKutuzov`](@ref) cluster, it is `√(G M (a + c))`.
"""
function action_scale(model::AbstractStaeckelModel)
    (; a, c) = coordinates(model)
    return (a + c) * sqrt(energy_scale(model))
end

"""
    U_function(model, u)

The function `U(u) = cosh²(u) G(λ)` of the Stäckel potential.
"""
function U_function(model::AbstractStaeckelModel, u)
    return cosh(u)^2 * staeckel_function(model, lambda_from_u(coordinates(model), u))
end

"""
    U_derivative(model, u)

The derivative `dU/du` of [`U_function`](@ref StacKK.U_function).
"""
function U_derivative(model::AbstractStaeckelModel, u)
    coords = coordinates(model)
    lambda = lambda_from_u(coords, u)
    dlambda = 2.0 * coords.Delta^2 * cosh(u) * sinh(u)
    return 2.0 * cosh(u) * sinh(u) * staeckel_function(model, lambda) +
           cosh(u)^2 * dlambda * staeckel_derivative(model, lambda)
end

"""
    V_function(model, v)

The function `V(v) = cos²(v) G(ν)` of the Stäckel potential.
"""
function V_function(model::AbstractStaeckelModel, v)
    return cos(v)^2 * staeckel_function(model, nu_from_v(coordinates(model), v))
end

"""
    V_derivative(model, v)

The derivative `dV/dv` of [`V_function`](@ref StacKK.V_function).
"""
function V_derivative(model::AbstractStaeckelModel, v)
    coords = coordinates(model)
    nu = nu_from_v(coords, v)
    dnu = -2.0 * coords.Delta^2 * sin(v) * cos(v)
    return -2.0 * sin(v) * cos(v) * staeckel_function(model, nu) +
           cos(v)^2 * dnu * staeckel_derivative(model, nu)
end

"""
    potential(model, u, v)

Gravitational potential `ψ(u, v) = (U(u) - V(v)) / (sinh²u + sin²v)`. The default expression is
singular at the foci, `u = 0` and `v = 0` or `π`.
"""
function potential(model::AbstractStaeckelModel, u, v)
    return (U_function(model, u) - V_function(model, v)) / (sinh(u)^2 + sin(v)^2)
end

"""
    radial_force_term(model, u)

Contribution `-2 Δ² dU/du` of the potential to `d(p_u²)/du`. It may be overridden with a closed form
in which the large factors `cosh(u)` are simplified.
"""
radial_force_term(model::AbstractStaeckelModel, u) =
    -2.0 * coordinates(model).Delta^2 * U_derivative(model, u)

"""
    angular_force_term(model, v)

Contribution `2 Δ² dV/dv` of the potential to `d(p_v²)/dv`.
"""
angular_force_term(model::AbstractStaeckelModel, v) =
    2.0 * coordinates(model).Delta^2 * V_derivative(model, v)
