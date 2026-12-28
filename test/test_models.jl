difference(f, x; h = 1e-5) = (f(x + h) - f(x - h)) / (2h)

model = KuzminKutuzov(a = 0.8, c = 0.3, G = 1.2, M = 0.7)
generic = GenericKuzminKutuzov(model)
two = TwoComponentModel(SpheroidalCoordinates(0.9, 0.1), 0.5, 0.7, 0.3, 0.02, 3.5)

@testset "Coordinates" begin
    coords = SpheroidalCoordinates(0.8, 0.3)
    @test coords.Delta^2 ≈ 0.8^2 - 0.3^2
    @test_throws ArgumentError SpheroidalCoordinates(0.3, 0.8)
    u, v = 0.7, 1.1
    R, z = cylindrical_from_uv(coords, u, v)
    # λ and ν are the roots of R²/(τ-a²) + z²/(τ-c²) = 1
    for tau in (lambda_from_u(coords, u), nu_from_v(coords, v))
        @test R^2 / (tau - coords.a^2) + z^2 / (tau - coords.c^2) ≈ 1
    end
end

@testset "Potential" begin
    for u in (0.1, 1.0, 3.0), v in (0.2, 1.0, pi / 2)
        @test potential(model, u, v) ≈ potential(generic, u, v)
    end
    @test StacKK.central_potential(model) ≈ StacKK.central_potential(generic)
    @test StacKK.central_potential(two) ≈ potential(two, 1e-6, pi / 2)
    # Poisson's equation at large radius: total mass
    @test potential(model, 12.0, 1.0) * model.coords.Delta * cosh(12.0) ≈ -1.2 * 0.7 rtol = 1e-3
end

@testset "Gradients" begin
    for u in (0.3, 1.0, 2.5), mod in (model, two)
        @test StacKK.U_derivative(mod, u) ≈ difference(x -> StacKK.U_function(mod, x), u) rtol = 1e-7
        @test StacKK.V_derivative(mod, u / 2) ≈ difference(x -> StacKK.V_function(mod, x), u / 2) rtol = 1e-7
        for m in (mod, generic)
            @test StacKK.pu_squared_gradient(m, u, -0.3, 0.2) ≈
                  difference(x -> StacKK.pu_squared(m, x, -0.3, 0.2, 0.1), u) rtol = 1e-6
            @test StacKK.pv_squared_gradient(m, u / 2, -0.3, 0.2) ≈
                  difference(x -> StacKK.pv_squared(m, x, -0.3, 0.2, 0.1), u / 2) rtol = 1e-6
        end
    end
    @test StacKK.radial_force_term(model, 2.0) ≈ StacKK.radial_force_term(generic, 2.0)
end

@testset "Distribution function" begin
    for E in (-0.6, -0.2), Lz in (-0.3, 0.1)
        dFdE, dFdLz = StacKK.df_derivatives(model, E, Lz)
        @test dFdE ≈ difference(x -> distribution_function(model, x, Lz), E) rtol = 1e-5
        @test dFdLz ≈ difference(x -> distribution_function(model, E, x), Lz) rtol = 1e-5
        @test distribution_function(model, E, Lz) ≈ distribution_function(model, E, -Lz)
    end
end

@testset "Quadrature of the distribution function" begin
    @test model.df_quadrature === :gauss_legendre
    @test_throws ArgumentError KuzminKutuzov(df_quadrature = :never)
    @test_throws ArgumentError KuzminKutuzov(nbK = 0)

    values(mod, E, Lz) = (distribution_function(mod, E, Lz), StacKK.df_derivatives(mod, E, Lz)...)
    for a in (0.62, 0.9)
        cluster(quadrature, nb) = KuzminKutuzov(; a, c = 1 - a, nbK = nb, nbK_F = nb, df_quadrature = quadrature)
        # An ordinary, a deeply bound, and an almost circular distant orbit
        for (E, Lz) in ((-0.4, 0.3), (-0.95, 0.01), (-0.05, 3.1))
            exact = values(cluster(:gauss_legendre, 400), E, Lz)
            @test all(isapprox.(values(cluster(:gauss_legendre, 100), E, Lz), exact; rtol = 1e-10))
            @test all(isapprox.(values(cluster(:midpoint, 40_000), E, Lz), exact; rtol = 1e-4))
        end
        # Even in Lz, and regular at Lz = 0
        for quadrature in (:gauss_legendre, :midpoint)
            dFdE, dFdLz = StacKK.df_derivatives(cluster(quadrature, 50), -0.4, 0.0)
            @test isfinite(dFdE) && abs(dFdLz) < 1e-12 * abs(dFdE)
        end
    end

    @test KuzminKutuzov() == KuzminKutuzov() != KuzminKutuzov(df_quadrature = :midpoint)
    @test hash(KuzminKutuzov()) == hash(KuzminKutuzov())
    @test length(repr(model)) < 200
end

@testset "Density from the distribution function" begin
    u, v = 0.8, 1.2
    R, _ = cylindrical_from_uv(model.coords, u, v)
    psi = potential(model, u, v)
    # ρ = 4π ∫∫ F dE dvϕ, with 0 < vϕ < sqrt(2(E-ψ))
    n = 200
    rho = 0.0
    for i in 1:n
        E = psi - psi * (i - 0.5) / n
        vmax = sqrt(2 * (E - psi))
        rho += sum(distribution_function(model, E, R * vmax * (j - 0.5) / n) for j in 1:n) * vmax / n
    end
    @test 4pi * rho * (-psi / n) ≈ density(model, u, v) rtol = 2e-3
end

@testset "Total mass" begin
    # d³r = Δ³ (ξ² - η²) dξ dη dϕ, with ξ = cosh(u) = (1+x)/(1-x) and η = cos(v)
    n = 300
    mass = sum(Iterators.product(1:n, 1:n)) do (i, j)
        x, eta = (i - 0.5) / n, 2 * (j - 0.5) / n - 1
        xi = (1 + x) / (1 - x)
        density(model, acosh(xi), acos(eta)) * (xi^2 - eta^2) * 2 / (1 - x)^2
    end
    @test 2pi * model.coords.Delta^3 * mass * 2 / n^2 ≈ model.M rtol = 1e-3
end
