# Actions, their gradients, and the orbital frequencies.

"""
    actions(model, orbit; nbu = 100, nbv = 100)

Actions `(Ju, Jv)` of an orbit. The third action is `Lz` itself.
"""
function actions(model::AbstractStaeckelModel, orbit::Orbit; nbu = 100, nbv = 100)
    (; E, Lz, I3, u0, u1, v0, v1) = orbit
    Ju = midpoint_action(u -> pu_squared(model, u, E, Lz, I3), u0, u1, nbu)
    Jv = midpoint_action(v -> pv_squared(model, v, E, Lz, I3), v0, v1, nbv)
    return Ju, Jv
end

# (1/π) ∫ p dx between the turning points
function midpoint_action(p2, x0, x1, nb)
    x0 == x1 && return 0.0
    dx = (x1 - x0) / nb
    total = 0.0
    for i in 1:nb
        total += sqrt(abs(p2(x0 + dx * (i - 0.5))))
    end
    return total * dx * (1.0 / pi)
end

"Gradients `(∂Ju/∂E, ∂Ju/∂I3)`."
function radial_action_gradient(model, orbit::Orbit, nbu)
    Delta = coordinates(model).Delta
    dJudE = dJudI3 = 0.0
    for i in 1:nbu
        theta = -0.5 * pi + pi / nbu * (i - 0.5)
        u = from_anomaly(theta, orbit.u0, orbit.u1)
        p = radial_momentum(model, orbit, theta)
        dJudE += Delta^2 * sinh(u)^2 / p
        dJudI3 += Delta^2 / p
    end
    return dJudE * (1.0 / nbu), dJudI3 * (-1.0 / nbu)
end

"""
Gradient `∂Ju/∂Lz`.

For small `Lz`, the integrand peaks sharply close to the inner turning point. The integral is
therefore sampled uniformly in `log(θ + π/2)`.
"""
function radial_action_gradient_Lz(model, orbit::Orbit, nbu, eps)
    (; Lz, I3, u0, u1) = orbit
    Delta = coordinates(model).Delta

    integrand(theta) =
        Lz / (radial_momentum(model, orbit, theta) * sinh(from_anomaly(theta, u0, u1))^2)

    # Width of the peak
    tmax = log(pi)
    barrier = -2.0 * Delta^2 * (central_potential(model) + I3)
    tmin = if barrier > 0
        log(eps) - log(u1) + 3.0 * log(abs(Lz)) - 1.5 * log(abs(barrier))
    else
        log(pi / nbu)
    end
    tstart = min(tmin, log(pi / nbu))

    dt = (tmax - tstart) / nbu
    total = 0.0
    for i in 1:nbu
        t = tstart + dt * (i - 0.5)
        total += -dt * exp(t) * integrand(-0.5 * pi + exp(t))
    end

    # Remaining interval next to the turning point
    dtheta = exp(tmin)
    total += -dtheta * integrand(-0.5 * pi + 0.5 * dtheta)
    return total * (1 / pi)
end

"Gradients `(∂Jv/∂E, ∂Jv/∂I3, ∂Jv/∂Lz)`."
function angular_action_gradient(model, orbit::Orbit, nbv)
    Delta = coordinates(model).Delta
    dJvdE = dJvdI3 = dJvdLz = 0.0
    for i in 1:nbv
        theta = -0.5 * pi + pi / nbv * (i - 0.5)
        v = from_anomaly(theta, orbit.v0, orbit.v1)
        p = angular_momentum(model, orbit, theta)
        dJvdE += Delta^2 * sin(v)^2 / p
        dJvdI3 += Delta^2 / p
        dJvdLz += orbit.Lz / (p * sin(v)^2)
    end
    return dJvdE * (1.0 / nbv), dJvdI3 * (1.0 / nbv), dJvdLz * (-1.0 / nbv)
end

"""
    OrbitFrequencies

Gradients of the integrals of motion with respect to the actions:
the frequencies `Omega = (∂E/∂Ju, ∂E/∂Jv, ∂E/∂Lz)`, and `dI3 = (∂I3/∂Ju, ∂I3/∂Jv, ∂I3/∂Lz)`.
`jacobian` is `|∂(Ju, Jv)/∂(E, I3)|`.
"""
struct OrbitFrequencies
    Omega::NTuple{3, Float64}
    dI3::NTuple{3, Float64}
    jacobian::Float64
end

"""
    frequencies(model, orbit; nbu = 100, nbv = 100, eps_dJudLz = 0.01)

Orbital frequencies of an orbit, as an [`OrbitFrequencies`](@ref StacKK.OrbitFrequencies).
"""
function frequencies(model::AbstractStaeckelModel, orbit::Orbit; nbu = 100, nbv = 100, eps_dJudLz = 0.01)
    dJudE, dJudI3 = radial_action_gradient(model, orbit, nbu)
    dJudLz = radial_action_gradient_Lz(model, orbit, nbu, eps_dJudLz)
    dJvdE, dJvdI3, dJvdLz = angular_action_gradient(model, orbit, nbv)

    # Inverse of the Jacobian matrix ∂(Ju, Jv, Lz)/∂(E, I3, Lz)
    det = dJudE * dJvdI3 - dJudI3 * dJvdE
    Omega = (dJvdI3 / det, -dJudI3 / det, (dJudI3 * dJvdLz - dJudLz * dJvdI3) / det)
    dI3 = (-dJvdE / det, dJudE / det, (dJudLz * dJvdE - dJudE * dJvdLz) / det)
    return OrbitFrequencies(Omega, dI3, abs(det))
end

frequencies(model, orbit, params::NumericalParameters) =
    frequencies(model, orbit; params.nbu, params.nbv, params.eps_dJudLz)
