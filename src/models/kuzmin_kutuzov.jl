"""
    KuzminKutuzov(; a = 0.9, c = 0.1, G = 1.0, M = 1.0, nbK = 100, nbK_F = 100)

The Kuzmin-Kutuzov Stäckel cluster of scale parameters `a > c`, for which
`G(τ) = -G M / (c + √τ)`.

Its distribution function is the integral representation of
[Batsleer & Dejonghe (1993)](https://ui.adsabs.harvard.edu/abs/1993A%26A...271..104B/abstract),
sampled with `nbK_F` nodes for `F` and `nbK` nodes for its derivatives.
"""
struct KuzminKutuzov <: AbstractStaeckelModel
    coords::SpheroidalCoordinates
    G::Float64
    M::Float64
    nbK::Int
    nbK_F::Int
end

function KuzminKutuzov(; a = 0.9, c = 0.1, G = 1.0, M = 1.0, nbK = 100, nbK_F = 100)
    return KuzminKutuzov(SpheroidalCoordinates(a, c), G, M, nbK, nbK_F)
end

coordinates(model::KuzminKutuzov) = model.coords
gravitational_constant(model::KuzminKutuzov) = model.G

###############################################################
# Potential and density
###############################################################

staeckel_function(model::KuzminKutuzov, tau) =
    -model.G * model.M / (model.coords.c + sqrt(tau))

staeckel_derivative(model::KuzminKutuzov, tau) =
    model.G * model.M * (0.5 / sqrt(tau)) / (model.coords.c + sqrt(tau))^2

central_potential(model::KuzminKutuzov) =
    -model.G * model.M / (model.coords.a + model.coords.c)

function potential(model::KuzminKutuzov, u, v)
    lambda, nu = lambda_from_u(model.coords, u), nu_from_v(model.coords, v)
    return -model.G * model.M / (sqrt(lambda) + sqrt(nu))
end

function density(model::KuzminKutuzov, u, v)
    (; a, c) = model.coords
    lambda, nu = lambda_from_u(model.coords, u), nu_from_v(model.coords, v)
    num = lambda * nu + a^2 * (lambda + 3.0 * sqrt(lambda * nu) + nu)
    den = (lambda * nu)^(3/2) * (sqrt(lambda) + sqrt(nu))^3
    return model.M * c^2 / (4.0 * pi) * num / den
end

# Closed forms in which the large cosh(u) factors are simplified, to avoid Inf * 0 at large u.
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

# Quantities shared by F and its derivatives.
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

function distribution_function(model::KuzminKutuzov, E, Lz)
    (; ta, tE, f0, z) = df_variables(model, E, Lz)
    total = 0.0
    for eps in (-1.0, 1.0), k in 1:model.nbK_F
        t = (k - 0.5) / model.nbK_F
        s = 2.0 * ta * t * sqrt(1.0 - t^2)
        q = eps * sqrt(z) * t
        x = s * tE / (1.0 + q)
        num = (3.0 + 4.0 * x - x^2) * (1.0 - x) * (1.0 - t^2) + 12.0 * t^2
        den = 1.0 - s * tE + q
        total += (1.0 - t^2) * num / den^5
    end
    return f0 * tE^(5/2) * total / model.nbK_F
end

function df_derivatives(model::KuzminKutuzov, E, Lz)
    (; a, c) = model.coords
    GM = model.G * model.M
    (; ta, tE, tLz, h, f0, z) = df_variables(model, E, Lz)
    dsqrtz_dtE = h * tLz^2 / sqrt(z)
    dsqrtz_dtLz = 2.0 * h * tE * tLz / sqrt(z)

    total = dtotal_dtE = dtotal_dtLz = 0.0
    for eps in (-1.0, 1.0), k in 1:model.nbK
        t = (k - 0.5) / model.nbK
        s = 2.0 * ta * t * sqrt(1.0 - t^2)
        q = eps * sqrt(z) * t
        x = s * tE / (1.0 + q)
        num = (3.0 + 4.0 * x - x^2) * (1.0 - x) * (1.0 - t^2) + 12.0 * t^2
        den = 1.0 - s * tE + q
        dnum_dx = ((4.0 - 2.0 * x) * (1.0 - x) - (3.0 + 4.0 * x - x^2)) * (1.0 - t^2)

        dq_dtE = eps * t * dsqrtz_dtE
        dq_dtLz = eps * t * dsqrtz_dtLz
        dx_dtE = s / (1.0 + q) - s * tE * dq_dtE / (1.0 + q)^2
        dx_dtLz = -s * tE * dq_dtLz / (1.0 + q)^2

        weight = (1.0 - t^2) / den^5
        total += weight * num
        dtotal_dtE += weight * (dnum_dx * dx_dtE - 5.0 * num * (dq_dtE - s) / den)
        dtotal_dtLz += weight * (dnum_dx * dx_dtLz - 5.0 * num * dq_dtLz / den)
    end

    dF_dtE = f0 * (2.5 * tE^(3/2) * total + tE^(5/2) * dtotal_dtE) / model.nbK
    dF_dtLz = f0 * tE^(5/2) * dtotal_dtLz / model.nbK
    return -(a + c) / GM * dF_dtE, dF_dtLz / sqrt((a + c) * GM)
end
