"""
    DISTANT_ENERGY

Fraction of the central potential below which the energy of an orbit is considered as small, see
[`turning_point_tolerances`](@ref StacKK.turning_point_tolerances).
"""
const DISTANT_ENERGY = 1e-3

"""
    turning_point_tolerances(model, Ju, Jv, Lz) -> (; tolx, tolf)

Tolerances of the [`scaled_bisection`](@ref StacKK.scaled_bisection) giving the turning points of an orbit, when
searching for that of actions `(Ju, Jv, Lz)`.

The default `tolf` is relative to the depth of the potential. It is too coarse for the weakly bound orbits, of large actions: their
energy and its variations are so small that the search would stop far from the turning points, and
the inversion would not converge. Their turning points are searched down to rounding errors instead.

The energy is estimated by that of the equatorial shell orbit of angular momentum `Ju + Jv + |Lz|`. The
tolerances only depend on the actions, and not on the current step of the inversion.
"""
function turning_point_tolerances(model, Ju, Jv, Lz)
    centrifugal = (Ju + Jv + abs(Lz))^2 / (2.0 * coordinates(model).Delta^2)
    E, _ = shell_orbit(model, Ju + Jv + abs(Lz), centrifugal - central_potential(model))
    distant = abs(E) < DISTANT_ENERGY * abs(central_potential(model))
    return distant ? (tolx = 0.0, tolf = 0.0) : (tolx = 1e-10, tolf = 1e-10)
end

"""
    orbit_from_actions(model, Ju, Jv, Lz; nbu = 100, tol = 1e-5, maxiter = 50) -> Orbit
    orbit_from_actions(model, Ju, Jv, Lz, params::NumericalParameters) -> Orbit

Orbit of actions `(Ju, Jv, Lz)`, with `Lz ≠ 0`. The inverse operation is [`actions`](@ref).

The integrals of motion `(E, I3)` are found with Newton's method, whose steps are shortened to remain
in the region of bound orbits. It stops once the distance to `(Ju, Jv)` is lower than `tol`, in
units of [`action_scale`](@ref StacKK.action_scale), or after `maxiter` steps. Both `Ju` and `Jv` are sampled with `nbu` nodes.
"""
function orbit_from_actions(model::AbstractStaeckelModel, Ju, Jv, Lz; nbu = 100, tol = 1e-5, maxiter = 50)
    Delta = coordinates(model).Delta
    centrifugal = Lz^2 / (2.0 * Delta^2)
    tol *= action_scale(model)
    tolerances = turning_point_tolerances(model, Ju, Jv, Lz)

    # Orbits exist for Es(Lz, I3) <= E < 0 and E + I3 >= Lz²/(2Δ²)
    is_allowed(E, I3) = E >= shell_orbit(model, Lz, I3; tolerances...)[1] && E + I3 >= centrifugal

    I3 = centrifugal - central_potential(model)
    E = shell_orbit(model, Lz, I3; tolerances...)[1] / 2.0
    orbit = Orbit(model, E, Lz, I3; tolerances...)
    dJu, dJv = actions(model, orbit; nbu, nbv = nbu) .- (Ju, Jv)

    iter = 0
    while dJu^2 + dJv^2 > tol^2 && iter < maxiter
        dJudE, dJudI3 = radial_action_gradient(model, orbit, nbu)
        dJvdE, dJvdI3, _ = angular_action_gradient(model, orbit, nbu)
        det = dJudE * dJvdI3 - dJudI3 * dJvdE

        next_E = E - (dJvdI3 / det * dJu + -dJudI3 / det * dJv)
        next_I3 = I3 - (-dJvdE / det * dJu + dJudE / det * dJv)

        # Shorten the step until it remains in the allowed region
        while !is_allowed(next_E, next_I3)
            next_E = 0.5 * (next_E + E)
            next_I3 = 0.5 * (next_I3 + I3)
        end
        while next_E >= 0
            next_E = 0.5 * (next_E + E)
            next_I3 = 0.5 * (next_I3 + I3)
        end

        E, I3 = next_E, next_I3
        orbit = Orbit(model, E, Lz, I3; tolerances...)
        dJu, dJv = actions(model, orbit; nbu, nbv = nbu) .- (Ju, Jv)
        iter += 1
    end
    return orbit
end

orbit_from_actions(model, Ju, Jv, Lz, params::NumericalParameters) =
    orbit_from_actions(model, Ju, Jv, Lz; params.nbu, tol = params.inversion_tol,
                       maxiter = params.inversion_maxiter)
