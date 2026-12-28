"""
    DFRule

Nodes of the integral over `0 < t < 1` which gives the distribution function of a
[`KuzminKutuzov`](@ref) cluster: `t`, `√(1 - t²)`, and their weights.
"""
struct DFRule
    t::Vector{Float64}
    root::Vector{Float64}
    weight::Vector{Float64}
end

"""
    DFRule(quadrature::Symbol, nb)

Rule with `nb` nodes: `:midpoint`, uniform in `t`, or `:gauss_legendre` in `θ`, with `t = sin(θ)`. The
latter removes the singularity of `√(1 - t²)` at `t = 1`: its error decreases exponentially with `nb`.
"""
function DFRule(quadrature::Symbol, nb)
    nb >= 1 || throw(ArgumentError("the number of nodes must be positive, got $nb"))
    if quadrature === :gauss_legendre
        x, w = gauss_legendre(nb)
        theta = 0.5 * pi .* x
        return DFRule(sin.(theta), cos.(theta), 0.5 * pi .* w .* cos.(theta))
    elseif quadrature === :midpoint
        t = [(k - 0.5) / nb for k in 1:nb]
        return DFRule(t, sqrt.(1.0 .- t .^ 2), fill(1.0 / nb, nb))
    end
    throw(ArgumentError("df_quadrature must be :gauss_legendre or :midpoint, got :$quadrature"))
end

"""
    KuzminKutuzov(; a = 0.9, c = 0.1, G = 1.0, M = 1.0, nbK = 100, nbK_F = 100,
                  df_quadrature = :gauss_legendre)

The Kuzmin-Kutuzov Stäckel cluster, for which `G(τ) = -G M / (c + √τ)`. Its potential is

    ψ = -G M / (√λ + √ν)

# Keywords
- `a`, `c`: scale parameters, with `a > c > 0`. The cluster is flatter for smaller `c/a`.
- `G`, `M`: gravitational constant and total mass.
- `nbK_F`, `nbK`: number of nodes of the integrals giving the distribution function, and its
  derivatives, respectively.
- `df_quadrature`: rule of these integrals. `:gauss_legendre` is accurate to about 12 digits with the
  default number of nodes for `c/a ≥ 0.08`. `:midpoint`, for the same cost, is accurate to 0.01 % for most
  orbits, but its error exceeds 10 % for some almost circular orbits of a flattened cluster.

The distribution function is the integral representation of
[Batsleer & Dejonghe (1993)](https://ui.adsabs.harvard.edu/abs/1993A%26A...271..104B/abstract).

# Examples
```jldoctest
julia> model = KuzminKutuzov(a = 0.75, c = 0.25);

julia> potential(model, 0.0, pi / 2)    # at the centre, -G M / (a + c)
-1.0
```
"""
struct KuzminKutuzov <: AbstractStaeckelModel
    coords::SpheroidalCoordinates
    G::Float64
    M::Float64
    nbK::Int
    nbK_F::Int
    df_quadrature::Symbol
    rule::DFRule                  # for the derivatives of the distribution function
    rule_F::DFRule                # for the distribution function
end

function KuzminKutuzov(; a = 0.9, c = 0.1, G = 1.0, M = 1.0, nbK = 100, nbK_F = 100,
                       df_quadrature::Symbol = :gauss_legendre)
    return KuzminKutuzov(SpheroidalCoordinates(a, c), G, M, nbK, nbK_F, df_quadrature,
                         DFRule(df_quadrature, nbK), DFRule(df_quadrature, nbK_F))
end

# The rules follow from the other fields: they are neither compared nor displayed
parameters((; coords, G, M, nbK, nbK_F, df_quadrature)::KuzminKutuzov) =
    (; coords.a, coords.c, G, M, nbK, nbK_F, df_quadrature)
Base.:(==)(x::KuzminKutuzov, y::KuzminKutuzov) = parameters(x) == parameters(y)
Base.hash(model::KuzminKutuzov, h::UInt) = hash(parameters(model), hash(KuzminKutuzov, h))
Base.show(io::IO, model::KuzminKutuzov) = print(io, "KuzminKutuzov", parameters(model))

"""
    coordinates(model::KuzminKutuzov)

Coordinates of the cluster, given by its scale parameters `a` and `c`.
"""
coordinates(model::KuzminKutuzov) = model.coords

"""
    gravitational_constant(model::KuzminKutuzov)

The constant `G` given when creating the cluster.
"""
gravitational_constant(model::KuzminKutuzov) = model.G

###############################################################
# Potential and density
###############################################################

"""
    staeckel_function(model::KuzminKutuzov, tau)

`G(τ) = -G M / (c + √τ)`.
"""
staeckel_function(model::KuzminKutuzov, tau) =
    -model.G * model.M / (model.coords.c + sqrt(tau))

"""
    staeckel_derivative(model::KuzminKutuzov, tau)

`dG/dτ = G M / (2 √τ (c + √τ)²)`.
"""
staeckel_derivative(model::KuzminKutuzov, tau) =
    model.G * model.M * (0.5 / sqrt(tau)) / (model.coords.c + sqrt(tau))^2

"""
    central_potential(model::KuzminKutuzov)

`-G M / (a + c)`.
"""
central_potential(model::KuzminKutuzov) =
    -model.G * model.M / (model.coords.a + model.coords.c)

"""
    potential(model::KuzminKutuzov, u, v)

Closed form `-G M / (√λ + √ν)`, regular everywhere.
"""
function potential(model::KuzminKutuzov, u, v)
    lambda, nu = lambda_from_u(model.coords, u), nu_from_v(model.coords, v)
    return -model.G * model.M / (sqrt(lambda) + sqrt(nu))
end

"""
    density(model::KuzminKutuzov, u, v)

Closed form of the density of the cluster,

    ρ = M c² / (4π) * (λν + a² (λ + 3 √(λν) + ν)) / ((λν)^(3/2) (√λ + √ν)³)
"""
function density(model::KuzminKutuzov, u, v)
    (; a, c) = model.coords
    lambda, nu = lambda_from_u(model.coords, u), nu_from_v(model.coords, v)
    num = lambda * nu + a^2 * (lambda + 3.0 * sqrt(lambda * nu) + nu)
    den = (lambda * nu)^(3/2) * (sqrt(lambda) + sqrt(nu))^3
    return model.M * c^2 / (4.0 * pi) * num / den
end

"""
    radial_force_term(model::KuzminKutuzov, u)

Closed form in which the large factors `cosh(u)` are simplified, to avoid `Inf * 0` at large `u`.
"""
function radial_force_term(model::KuzminKutuzov, u)
    (; c, Delta) = model.coords
    GM = model.G * model.M
    sinhu, coshu = sinh(u), cosh(u)
    root = sqrt(c^2 / coshu^2 + Delta^2)     # √λ / cosh(u)
    return 4.0 * Delta^2 * sinhu * GM / (c / coshu + root) -
           Delta^2 * GM * (2.0 * Delta^2 * sinhu / root) / (c / coshu + root)^2
end

###############################################################
# Distribution function F(E, Lz) = f(-1) + f(+1)
###############################################################

"""
    df_variables(model::KuzminKutuzov, E, Lz)

Quantities shared by the distribution function and its derivatives, as a named tuple:
- `ta = a / (a + c)`;
- `tE = -(a + c) E / (G M)` and `tLz = Lz / √((a + c) G M)`, the dimensionless energy and angular
  momentum;
- `h = 1 - c²/a²`, the squared eccentricity;
- `f0`, the prefactor of the distribution function;
- `z = 2 h tE tLz²`.
"""
function df_variables(model::KuzminKutuzov, E, Lz)
    (; a, c) = model.coords
    GM = model.G * model.M
    ta, tc = a / (a + c), c / (a + c)
    tE = -(a + c) * E / GM
    tLz = Lz / sqrt((a + c) * GM)
    h = (a^2 - c^2) / a^2                    # squared eccentricity
    f0 = model.M / (GM * (a + c))^(3/2) * tc^2 / (2^(3/2) * pi^3 * ta)
    return (; ta, tE, tLz, h, f0, z = 2.0 * h * tE * tLz^2)
end

"""
    distribution_function(model::KuzminKutuzov, E, Lz)

Distribution function of the cluster, computed as an integral over `0 < t < 1` with `model.nbK_F` nodes and
the rule `model.df_quadrature`. It is even in `Lz`.
"""
function distribution_function(model::KuzminKutuzov, E, Lz)
    (; ta, tE, f0, z) = df_variables(model, E, Lz)
    (; t, root, weight) = model.rule_F
    total = 0.0
    @inbounds for eps in (-1.0, 1.0), k in eachindex(t)
        root2 = root[k]^2
        s = 2.0 * ta * t[k] * root[k]
        q = eps * sqrt(z) * t[k]
        x = s * tE / (1.0 + q)
        num = (3.0 + 4.0 * x - x^2) * (1.0 - x) * root2 + 12.0 * t[k]^2
        den = 1.0 - s * tE + q
        total += weight[k] * root2 * num / den^5
    end
    return f0 * tE^(5/2) * total
end

"""
    df_derivatives(model::KuzminKutuzov, E, Lz) -> (dFdE, dFdLz)

Derivatives of the distribution function, obtained by differentiating its integrand and sampled
with `model.nbK` nodes.
"""
function df_derivatives(model::KuzminKutuzov, E, Lz)
    (; a, c) = model.coords
    GM = model.G * model.M
    (; ta, tE, tLz, h, f0) = df_variables(model, E, Lz)
    (; t, root, weight) = model.rule

    # The sum over both signs is even in √z, which can therefore be given the sign of Lz: it is then
    # regular at Lz = 0
    dsqrtz_dtLz = sqrt(2.0 * h * tE)
    sqrtz = dsqrtz_dtLz * tLz
    dsqrtz_dtE = sqrtz / (2.0 * tE)

    total = dtotal_dtE = dtotal_dtLz = 0.0
    @inbounds for eps in (-1.0, 1.0), k in eachindex(t)
        root2 = root[k]^2
        s = 2.0 * ta * t[k] * root[k]
        q = eps * sqrtz * t[k]
        x = s * tE / (1.0 + q)
        num = (3.0 + 4.0 * x - x^2) * (1.0 - x) * root2 + 12.0 * t[k]^2
        den = 1.0 - s * tE + q
        dnum_dx = ((4.0 - 2.0 * x) * (1.0 - x) - (3.0 + 4.0 * x - x^2)) * root2

        dq_dtE = eps * t[k] * dsqrtz_dtE
        dq_dtLz = eps * t[k] * dsqrtz_dtLz
        dx_dtE = s / (1.0 + q) - s * tE * dq_dtE / (1.0 + q)^2
        dx_dtLz = -s * tE * dq_dtLz / (1.0 + q)^2

        factor = weight[k] * root2 / den^5
        total += factor * num
        dtotal_dtE += factor * (dnum_dx * dx_dtE - 5.0 * num * (dq_dtE - s) / den)
        dtotal_dtLz += factor * (dnum_dx * dx_dtLz - 5.0 * num * dq_dtLz / den)
    end

    dF_dtE = f0 * (2.5 * tE^(3/2) * total + tE^(5/2) * dtotal_dtE)
    dF_dtLz = f0 * tE^(5/2) * dtotal_dtLz
    return -(a + c) / GM * dF_dtE, dF_dtLz / sqrt((a + c) * GM)
end
