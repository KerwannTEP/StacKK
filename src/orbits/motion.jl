# Separable motion in u and v, at fixed integrals of motion (E, Lz, I3).

###############################################################
# Squared momenta and their gradients
###############################################################

"""
    centrifugal_term(numerator, sin2)

The ratio `numerator / sin2`, or zero if `Lz` and hence `numerator` vanish, including on the axis where
`sin2 = 0`.
"""
centrifugal_term(numerator, sin2) = iszero(numerator) ? 0.0 : numerator / sin2

"""
    pu_squared(model, u, E, Lz, I3)

Squared momentum `p_u² = 2Δ² (E sinh²u - I3 - U(u)) - Lz²/sinh²u`. It is negative outside of the
turning points.
"""
function pu_squared(model, u, E, Lz, I3)
    Delta = coordinates(model).Delta
    sinhu2 = sinh(u)^2
    return 2.0 * Delta^2 * (E * sinhu2 - I3 - U_function(model, u)) - centrifugal_term(Lz^2, sinhu2)
end

"""
    pv_squared(model, v, E, Lz, I3)

Squared momentum `p_v² = 2Δ² (E sin²v + I3 + V(v)) - Lz²/sin²v`. It is negative outside of the
turning points.
"""
function pv_squared(model, v, E, Lz, I3)
    Delta = coordinates(model).Delta
    sinv2 = sin(v)^2
    return 2.0 * Delta^2 * (E * sinv2 + I3 + V_function(model, v)) - centrifugal_term(Lz^2, sinv2)
end

"""
    pu_squared_gradient(model, u, E, Lz)

Gradient `d(p_u²)/du`, which does not depend on `I3`.
"""
function pu_squared_gradient(model, u, E, Lz)
    Delta = coordinates(model).Delta
    return 4.0 * Delta^2 * E * sinh(u) * cosh(u) + radial_force_term(model, u) +
           2.0 * Lz^2 / (sinh(u)^2 * tanh(u))
end

"""
    pv_squared_gradient(model, v, E, Lz)

Gradient `d(p_v²)/dv`, which does not depend on `I3`.
"""
function pv_squared_gradient(model, v, E, Lz)
    Delta = coordinates(model).Delta
    sinv, cosv = sincos(v)
    return 4.0 * Delta^2 * E * sinv * cosv + angular_force_term(model, v) +
           2.0 * cosv * Lz^2 / sinv^3
end

###############################################################
# Turning points
###############################################################

"""
    effective_potential(model, u, Lz, I3)

Effective potential of the `u`-motion,

    Ueff(u) = Lz² / (2Δ² sinh⁴u) + (U(u) + I3) / sinh²u

The motion is allowed (`p_u² ≥ 0`) where `Ueff(u) ≤ E`.
"""
function effective_potential(model, u, Lz, I3)
    coords = coordinates(model)
    Glambda = staeckel_function(model, lambda_from_u(coords, u))
    return Lz^2 / (2.0 * coords.Delta^2 * sinh(u)^4) + (Glambda / tanh(u)^2 + I3 / sinh(u)^2)
end

"""
    effective_potential_gradient(model, u, Lz, I3)

Derivative of [`effective_potential`](@ref StacKK.effective_potential) with respect to `u`.
"""
function effective_potential_gradient(model, u, Lz, I3)
    Delta = coordinates(model).Delta
    return -4.0 * Lz^2 * cosh(u) / (2.0 * Delta^2 * sinh(u)^5) +
           (sinh(u) * U_derivative(model, u) - (U_function(model, u) + I3) * 2.0 * cosh(u)) / sinh(u)^3
end

"""
    shell_orbit(model, Lz, I3; tolerances...) -> (Es, us)

Energy and radius of the shell orbit, for which `u = us` is constant. `Es` is the minimum of the
effective potential, i.e. the lowest energy available at `(Lz, I3)`. The keywords are those of
[`scaled_bisection`](@ref StacKK.scaled_bisection).
"""
function shell_orbit(model, Lz, I3; tolerances...)
    gradient(u) = effective_potential_gradient(model, u, Lz, I3)
    ulow = 1.0
    while gradient(ulow) >= 0.0
        ulow /= 2.0
    end
    uhigh = 1.0
    while gradient(uhigh) <= 0.0
        uhigh *= 2.0
    end
    us = scaled_bisection(gradient, ulow, uhigh, energy_scale(model); tolerances...)
    return effective_potential(model, us, Lz, I3), us
end

"""
    radial_turning_points(model, E, Lz, I3; tolerances...) -> (u0, u1)

Turning points of the `u`-motion, or `(-1.0, -1.0)` if there is no such orbit, i.e. if `E` does not
exceed the energy of the [`shell_orbit`](@ref StacKK.shell_orbit).
"""
function radial_turning_points(model, E, Lz, I3; tolerances...)
    Es, us = shell_orbit(model, Lz, I3; tolerances...)
    E <= Es && return -1.0, -1.0

    excess(u) = effective_potential(model, u, Lz, I3) - E
    ulow = us
    while effective_potential(model, ulow, Lz, I3) < E
        ulow /= 2.0
    end
    uhigh = us
    while effective_potential(model, uhigh, Lz, I3) < E
        uhigh *= 2.0
    end
    scale = energy_scale(model)
    return scaled_bisection(excess, ulow, us, scale; tolerances...),
           scaled_bisection(excess, us, uhigh, scale; tolerances...)
end

"""
    angular_turning_points(model, E, Lz, I3; tolerances...) -> (v0, v1)

Turning points of the `v`-motion, symmetric with respect to the equator `v = π/2`. Both are equal to
`π/2` if `2Δ² (E + I3) ≤ Lz²`: there is no vertical motion.
"""
function angular_turning_points(model, E, Lz, I3; tolerances...)
    2.0 * coordinates(model).Delta^2 * (E + I3) <= Lz^2 && return 0.5 * pi, 0.5 * pi
    v0 = scaled_bisection(v -> pv_squared(model, v, E, Lz, I3), 0.0, 0.5 * pi, action_scale(model)^2; tolerances...)
    return v0, pi - v0
end

"""
    Orbit(model, E, Lz, I3; tolx = 1e-10, tolf = 1e-10)

An orbit, given by its integrals of motion. Its turning points are computed on creation, with the
tolerances `tolx` and `tolf` of [`scaled_bisection`](@ref StacKK.scaled_bisection).
See [`orbit_from_actions`](@ref) to obtain an orbit from its actions.

# Fields
- `E`, `Lz`, `I3`: energy, angular momentum, and third integral.
- `u0`, `u1`: turning points in `u`, `u0 ≤ u ≤ u1` (`-1` if there is no such orbit).
- `v0`, `v1`: turning points in `v`, `v0 ≤ v ≤ v1`, with `v1 = π - v0`.

An orbit with `Lz = 0` crosses the axis. It is obtained from
[`inner_meridional_orbit`](@ref StacKK.inner_meridional_orbit), with `u0 = -u1`, or
[`outer_meridional_orbit`](@ref StacKK.outer_meridional_orbit), with `v0 = 0`.
"""
struct Orbit
    E::Float64
    Lz::Float64
    I3::Float64
    u0::Float64
    u1::Float64
    v0::Float64
    v1::Float64
end

function Orbit(model::AbstractStaeckelModel, E, Lz, I3; tolerances...)
    return Orbit(E, Lz, I3, radial_turning_points(model, E, Lz, I3; tolerances...)...,
                 angular_turning_points(model, E, Lz, I3; tolerances...)...)
end

###############################################################
# Effective anomalies
###############################################################

# Both motions are parametrised by an anomaly θ in [-π/2, π/2],
#     x(θ) = (x0 + x1)/2 + (x1 - x0)/2 sin(θ),
# such that the regularised momentum  p̃(θ) = p / (dx/dθ)  is finite and non-zero at the turning
# points. Orbital integrals then read ∫ dx/p = ∫ dθ/p̃.

"""
    from_anomaly(theta, x0, x1)

Position `x = (x0 + x1)/2 + (x1 - x0)/2 sin(θ)` between the turning points `x0` and `x1`, for an
anomaly `θ` in `[-π/2, π/2]`.
"""
from_anomaly(theta, x0, x1) = 0.5 * (x1 - x0) * sin(theta) + 0.5 * (x0 + x1)

"""
    ANOMALY_CUTOFF

Distance in anomaly to a turning point below which
[`regularised_momentum`](@ref StacKK.regularised_momentum) is interpolated linearly.
"""
const ANOMALY_CUTOFF = 0.01

"""
    regularised_momentum(p2, dp2, theta, x0, x1)

Regularised momentum `p̃ = p / (dx/dθ)` at the anomaly `theta`, for a motion between `x0` and `x1`.
Contrary to `dx/dθ`, it does not vanish at the turning points, so that orbital integrals
`∫ dx/p = ∫ dθ/p̃` are regular.

`p2` and `dp2` are functions of the position: the squared momentum and its gradient. Close to the
turning points, where `p̃` is a ratio of vanishing quantities, it is interpolated up to its exact
limit `√(|dp2| / |x1 - x0|)`.
"""
function regularised_momentum(p2, dp2, theta, x0, x1)
    bulk(th) = sqrt(abs(p2(from_anomaly(th, x0, x1)))) / (0.5 * (x1 - x0) * cos(th))
    limit(x) = sqrt(abs(dp2(x))) / sqrt(abs(x1 - x0))    # value of p̃ at a turning point
    theta_c = 0.5 * pi - ANOMALY_CUTOFF

    if -theta_c < theta < theta_c
        return bulk(theta)
    elseif theta <= -theta_c
        lim = limit(x0)
        return lim + (bulk(-theta_c) - lim) / ANOMALY_CUTOFF * (theta + 0.5 * pi)
    else
        edge = bulk(theta_c)
        return edge + (limit(x1) - edge) / ANOMALY_CUTOFF * (theta - theta_c)
    end
end

"""
    radial_momentum(model, orbit, theta)

Regularised momentum of the `u`-motion at the anomaly `theta`, see
[`regularised_momentum`](@ref StacKK.regularised_momentum).
"""
function radial_momentum(model, orbit::Orbit, theta)
    (; E, Lz, I3, u0, u1) = orbit
    return regularised_momentum(u -> pu_squared(model, u, E, Lz, I3),
                                u -> pu_squared_gradient(model, u, E, Lz), theta, u0, u1)
end

"""
    angular_position(orbit, theta)

Position `v` at the anomaly `theta`. If the orbit crosses the axis at `v = 0`, there is no turning point, and
the anomaly is `v - π/2`.
"""
angular_position(orbit::Orbit, theta) =
    iszero(orbit.v0) ? max(theta + 0.5 * pi, 0.0) : from_anomaly(theta, orbit.v0, orbit.v1)

"""
    angular_momentum(model, orbit, theta)

Regularised momentum of the `v`-motion at the anomaly `theta`, see
[`regularised_momentum`](@ref StacKK.regularised_momentum). Not to be confused with `Lz`.
"""
function angular_momentum(model, orbit::Orbit, theta)
    (; E, Lz, I3, v0, v1) = orbit
    iszero(v0) && return sqrt(pv_squared(model, angular_position(orbit, theta), E, Lz, I3))
    return regularised_momentum(v -> pv_squared(model, v, E, Lz, I3),
                                v -> pv_squared_gradient(model, v, E, Lz), theta, v0, v1)
end
