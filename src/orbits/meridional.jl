# Meridional orbits, of angular momentum Lz = 0 exactly.
#
# They cross the axis of symmetry, in one of two ways:
# - between the foci, where u = 0. The motion in u is described over a full oscillation, between
#   -u1 and u1: such an orbit has u0 = -u1;
# - beyond the foci, where v = 0 or π. The motion in v is then a rotation, and the orbit has v0 = 0.
# Both families are separated by the orbits which go through the foci.
#
# The conditions p_u² = 0 and p_v² = 0 at the turning points are linear in (E, I3), which are thus known in
# closed form. With s = sinh²u and q = sin²v:  s E - I3 = U(u)  and  q E + I3 = -V(v).

"""
    crosses_between_foci(orbit)

Whether a meridional orbit crosses the axis between the foci, where `u = 0`.
"""
crosses_between_foci(orbit::Orbit) = iszero(orbit.Lz) && orbit.u0 < 0

"""
    radial_fraction(orbit)

Number of radial periods in an oscillation of `u` between `u0` and `u1`: 1, or 1/2 for the orbits which
cross the axis between the foci, described from `-u1` to `u1`.
"""
radial_fraction(orbit::Orbit) = crosses_between_foci(orbit) ? 0.5 : 1.0

"""
    inner_meridional_orbit(model, s1, q, p) -> (orbit, jacobian)

Orbit with `Lz = 0` which crosses the axis between the foci, of turning points `s1 = sinh²u1` and
`q = sin²v0`, and the determinant `|∂(E, I3)/∂(s1, q)|`. The argument `p = cos²v0 = 1 - q` keeps the accuracy
of the orbits close to the equator.
"""
function inner_meridional_orbit(model, s1, q, p)
    Delta = coordinates(model).Delta
    u1 = asinh(sqrt(s1))
    v0 = q < 0.5 ? asin(sqrt(q)) : acos(sqrt(p))
    U1 = U_function(model, u1)
    E = (U1 - V_function(model, v0)) / (s1 + q)
    gradients = pu_squared_gradient(model, u1, E, 0.0) / sinh(2.0 * u1) *
                pv_squared_gradient(model, v0, E, 0.0) / sin(2.0 * v0) / (2.0 * Delta^2)^2
    return Orbit(E, 0.0, s1 * E - U1, -u1, u1, v0, pi - v0), abs(gradients) / (s1 + q)
end

"""
    outer_meridional_orbit(model, s0, s1) -> (orbit, jacobian)

Orbit with `Lz = 0` which crosses the axis beyond the foci, of turning points `s0, s1 = sinh²u0, sinh²u1`,
and the determinant `|∂(E, I3)/∂(s0, s1)|`.
"""
function outer_meridional_orbit(model, s0, s1)
    Delta = coordinates(model).Delta
    u0, u1 = asinh(sqrt(s0)), asinh(sqrt(s1))
    U0 = U_function(model, u0)
    E = (U_function(model, u1) - U0) / (s1 - s0)
    gradients = pu_squared_gradient(model, u0, E, 0.0) / sinh(2.0 * u0) *
                pu_squared_gradient(model, u1, E, 0.0) / sinh(2.0 * u1) / (2.0 * Delta^2)^2
    return Orbit(E, 0.0, s0 * E - U0, u0, u1, 0.0, 1.0 * pi), abs(gradients) / (s1 - s0)
end

"""
    meridional_action_gradients(orbit) -> (dJudLz, dJvdLz)

Limits of `∂Ju/∂Lz` and `∂Jv/∂Lz` when `Lz → 0⁺`. The azimuth jumps by `π` at each crossing of the axis: once per
radial period between the foci, hence `Ωϕ = Ωu/2`, and twice per vertical period beyond them, hence
`Ωϕ = Ωv`.
"""
meridional_action_gradients(orbit::Orbit) = crosses_between_foci(orbit) ? (-0.5, 0.0) : (0.0, -1.0)
