"""
    orbit_from_actions(model, Ju, Jv, Lz; nbu = 100, tol = 1e-5, maxiter = 50) -> Orbit
    orbit_from_actions(model, Ju, Jv, Lz, params::NumericalParameters) -> Orbit

Orbit of actions `(Ju, Jv, Lz)`, with `Lz ≠ 0`. The inverse operation is [`actions`](@ref).

The integrals of motion `(E, I3)` are found with Newton's method, whose steps are shortened to remain
in the region of bound orbits. It stops once the distance to `(Ju, Jv)` is lower than `tol`, or
after `maxiter` steps. Both `Ju` and `Jv` are sampled with `nbu` nodes.
"""
function orbit_from_actions(model::AbstractStaeckelModel, Ju, Jv, Lz; nbu = 100, tol = 1e-5, maxiter = 50)
    Delta = coordinates(model).Delta
    centrifugal = Lz^2 / (2.0 * Delta^2)

    # Orbits exist for Es(Lz, I3) <= E < 0 and E + I3 >= Lz²/(2Δ²)
    is_allowed(E, I3) = E >= shell_orbit(model, Lz, I3)[1] && E + I3 >= centrifugal

    I3 = centrifugal - central_potential(model)
    E = shell_orbit(model, Lz, I3)[1] / 2.0
    orbit = Orbit(model, E, Lz, I3)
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
        orbit = Orbit(model, E, Lz, I3)
        dJu, dJv = actions(model, orbit; nbu, nbv = nbu) .- (Ju, Jv)
        iter += 1
    end
    return orbit
end

orbit_from_actions(model, Ju, Jv, Lz, params::NumericalParameters) =
    orbit_from_actions(model, Ju, Jv, Lz; params.nbu, tol = params.inversion_tol,
                       maxiter = params.inversion_maxiter)
