"""
    SpheroidalCoordinates(a, c)

Prolate spheroidal coordinates `(u, v, ϕ)` of an oblate Stäckel system, of scale parameters
`a > c > 0`:

    R = Δ sinh(u) sin(v),    z = Δ cosh(u) cos(v),    Δ² = a² - c²

The associated Stäckel coordinates are `λ = c² + Δ² cosh²(u)` and `ν = c² + Δ² cos²(v)`.

# Fields
- `a`, `c`: scale parameters.
- `Delta`: focal distance `Δ`.
"""
struct SpheroidalCoordinates
    a::Float64
    c::Float64
    Delta::Float64

    function SpheroidalCoordinates(a::Real, c::Real)
        a > c > 0 || throw(ArgumentError("oblate coordinates require a > c > 0, got a = $a, c = $c"))
        return new(a, c, sqrt(a^2 - c^2))
    end
end

"""
    lambda_from_u(coords, u)

Stäckel coordinate `λ(u) = a² + Δ² sinh²(u)`, which is at least `a²`.
"""
lambda_from_u(coords::SpheroidalCoordinates, u) = coords.a^2 + coords.Delta^2 * sinh(u)^2

"""
    nu_from_v(coords, v)

Stäckel coordinate `ν(v) = c² sin²(v) + a² cos²(v)`, between `c²` and `a²`.
"""
nu_from_v(coords::SpheroidalCoordinates, v) = coords.c^2 * sin(v)^2 + coords.a^2 * cos(v)^2

"""
    cylindrical_from_uv(coords, u, v)

Cylindrical coordinates `(R, z)` of the point `(u, v)`.
"""
function cylindrical_from_uv(coords::SpheroidalCoordinates, u, v)
    return coords.Delta * sinh(u) * sin(v), coords.Delta * cosh(u) * cos(v)
end
