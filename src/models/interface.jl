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

The distribution function must be even in `Lz`, and normalised such that `∫ F d³x d³v` is
the total mass. Everything else has a default. These defaults may be overridden, e.g. to use
closed forms which are numerically better behaved:
`gravitational_constant`, `central_potential`, `potential`, `radial_force_term`,
`angular_force_term`.

See `examples/custom_model.jl` for a complete example.
"""
abstract type AbstractStaeckelModel end

Base.broadcastable(model::AbstractStaeckelModel) = Ref(model)

function coordinates end
function staeckel_function end
function staeckel_derivative end

"""
    distribution_function(model, E, Lz)

Distribution function `F(E, Lz)` of the non-rotating system.
"""
function distribution_function end

function df_derivatives end

"""
    density(model, u, v)

Mass density at `(u, v)`. Optional for custom models: the response matrix does not use it.
"""
function density end

gravitational_constant(::AbstractStaeckelModel) = 1.0

"Potential at the origin, i.e. the lowest energy available in the system."
central_potential(model::AbstractStaeckelModel) = staeckel_function(model, coordinates(model).a^2)

"The function `U(u)` of the Stäckel potential."
function U_function(model::AbstractStaeckelModel, u)
    return cosh(u)^2 * staeckel_function(model, lambda_from_u(coordinates(model), u))
end

"The derivative `dU/du`."
function U_derivative(model::AbstractStaeckelModel, u)
    coords = coordinates(model)
    lambda = lambda_from_u(coords, u)
    dlambda = 2.0 * coords.Delta^2 * cosh(u) * sinh(u)
    return 2.0 * cosh(u) * sinh(u) * staeckel_function(model, lambda) +
           cosh(u)^2 * dlambda * staeckel_derivative(model, lambda)
end

"The function `V(v)` of the Stäckel potential."
function V_function(model::AbstractStaeckelModel, v)
    return cos(v)^2 * staeckel_function(model, nu_from_v(coordinates(model), v))
end

"The derivative `dV/dv`."
function V_derivative(model::AbstractStaeckelModel, v)
    coords = coordinates(model)
    nu = nu_from_v(coords, v)
    dnu = -2.0 * coords.Delta^2 * sin(v) * cos(v)
    return -2.0 * sin(v) * cos(v) * staeckel_function(model, nu) +
           cos(v)^2 * dnu * staeckel_derivative(model, nu)
end

"""
    potential(model, u, v)

Gravitational potential at `(u, v)`.
"""
function potential(model::AbstractStaeckelModel, u, v)
    return (U_function(model, u) - V_function(model, v)) / (sinh(u)^2 + sin(v)^2)
end

# Contributions of the potential to d(p_u²)/du and d(p_v²)/dv.
radial_force_term(model::AbstractStaeckelModel, u) =
    -2.0 * coordinates(model).Delta^2 * U_derivative(model, u)
angular_force_term(model::AbstractStaeckelModel, v) =
    2.0 * coordinates(model).Delta^2 * V_derivative(model, v)
