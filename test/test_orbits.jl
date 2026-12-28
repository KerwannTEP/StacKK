models = (KuzminKutuzov(a = 0.9, c = 0.1), KuzminKutuzov(a = 0.6, c = 0.4),
          TwoComponentModel(SpheroidalCoordinates(0.9, 0.1), 0.5, 0.7, 0.3, 0.02, 3.5))

@testset "Bisection" begin
    @test StacKK.bisection(x -> x^2 - 2, 0.0, 2.0) ≈ sqrt(2) atol = 1e-9
    @test_throws ErrorException StacKK.bisection(x -> x^2 + 1, 0.0, 2.0)
end

@testset "Turning points" for model in models
    orbit = orbit_from_actions(model, 0.4, 0.3, -0.3)
    (; E, Lz, I3, u0, u1, v0, v1) = orbit
    @test 0 < u0 < u1 && 0 < v0 < pi / 2 < v1
    for u in (u0, u1)
        @test StacKK.pu_squared(model, u, E, Lz, I3) ≈ 0 atol = 1e-7
    end
    @test StacKK.pv_squared(model, v0, E, Lz, I3) ≈ 0 atol = 1e-7
    @test StacKK.pu_squared(model, (u0 + u1) / 2, E, Lz, I3) > 0

    # E + I3 below the centrifugal barrier: no vertical motion
    @test StacKK.angular_turning_points(model, -0.5, 1.0, 0.1) == (pi / 2, pi / 2)
    # Energy below that of the shell orbit: no radial motion
    Es, _ = StacKK.shell_orbit(model, Lz, I3)
    @test StacKK.radial_turning_points(model, Es - 0.01, Lz, I3) == (-1.0, -1.0)
end

@testset "Actions" for model in models
    for Ju in (0.1, 1.5), Jv in (0.05, 1.0), Lz in (-0.7, 0.2)
        orbit = orbit_from_actions(model, Ju, Jv, Lz)
        @test orbit.Lz == Lz
        @test all(isapprox.(actions(model, orbit), (Ju, Jv); atol = 2e-5))
    end
end

@testset "Meridional orbits" for model in models
    params = NumericalParameters(nbt = 400, nbu = 1000, nbv = 1000)
    for (orbit, jacobian, construct, x) in (
            (StacKK.inner_meridional_orbit(model, 0.8, 0.3, 0.7)..., x -> StacKK.inner_meridional_orbit(model, x[1], x[2], 1 - x[2]), [0.8, 0.3]),
            (StacKK.outer_meridional_orbit(model, 0.5, 2.0)..., x -> StacKK.outer_meridional_orbit(model, x[1], x[2]), [0.5, 2.0]))
        (; E, I3, u0, u1, v0) = orbit
        inner = StacKK.crosses_between_foci(orbit)
        @test iszero(orbit.Lz) && E < 0 && (inner ? u0 == -u1 && v0 > 0 : u0 > 0 && v0 == 0)
        @test abs(StacKK.pu_squared(model, u1, E, 0.0, I3)) < 1e-12
        @test abs(inner ? StacKK.pv_squared(model, v0, E, 0.0, I3) : StacKK.pu_squared(model, u0, E, 0.0, I3)) < 1e-12

        # Determinants ∂(E, I3)/∂(turning points) and ∂(Ju, Jv)/∂(E, I3)
        gradient(f) = reduce(hcat, (d = 1e-5 .* (1:2 .== i); (f(x + d) - f(x - d)) / 2e-5) for i in 1:2)
        determinant = abs(det(gradient(x -> (o = construct(x)[1]; [o.E, o.I3]))))
        @test determinant ≈ jacobian rtol = 1e-6
        freq = frequencies(model, orbit, params)
        @test freq.jacobian * jacobian ≈ abs(det(gradient(x -> [actions(model, construct(x)[1]; nbu = 4000, nbv = 4000)...]))) rtol = 1e-3

        # The azimuth jumps by π at each crossing of the axis
        @test freq.Omega[3] ≈ (inner ? freq.Omega[1] / 2 : freq.Omega[2])

        # Limit of the orbits of the same actions when Lz → 0
        Ju, Jv = actions(model, orbit; nbu = 4000, nbv = 4000)
        near = orbit_from_actions(model, Ju, Jv, 1e-4; nbu = 4000, tol = 1e-9)
        @test near.E ≈ E rtol = 1e-3
        limit = frequencies(model, near; nbu = 4000, nbv = 4000)
        @test all(isapprox.(limit.Omega, freq.Omega; rtol = 1e-2))
    end
end

@testset "Large actions" for model in models
    # Nearly circular, flat and eccentric orbits, whose energies are as low as 1e-7
    small, large = (1e-7, 1e-5, 1e-2), (50.0, 130.0, 600.0)
    for Ju in (small..., large...), Jv in (small..., large...), Lz in large
        orbit = orbit_from_actions(model, Ju, Jv, Lz)
        @test 0 < orbit.u0 < orbit.u1 && 0 < orbit.v0 < pi / 2
        @test hypot((actions(model, orbit) .- (Ju, Jv))...) <= 1e-5
        @test all(isfinite, frequencies(model, orbit).Omega)
    end
    # Here, p_v² used to vanish exactly at a node of the integrals over v
    @test orbit_from_actions(model, 0.016053872760046318, 2.269915096326282e-8, 49.34949725413637).E < 0
end

@testset "Frequencies" for model in models
    J = (0.4, 0.3, 0.35)
    step(i, h) = ntuple(j -> J[j] + (i == j) * h, 3)
    orbit_at(J) = orbit_from_actions(model, J...; nbu = 400, tol = 1e-10)
    freq = frequencies(model, orbit_at(J); nbu = 400, nbv = 400)
    for i in 1:3
        plus, minus = orbit_at(step(i, 1e-3)), orbit_at(step(i, -1e-3))
        @test freq.Omega[i] ≈ (plus.E - minus.E) / 2e-3 rtol = 2e-3
        @test freq.dI3[i] ≈ (plus.I3 - minus.I3) / 2e-3 rtol = 2e-3
    end
end

@testset "Azimuthal frequency close to the centrifugal barrier" begin
    # The peak of the integrand of ∂Ju/∂Lz is wider than the first step of its sampling
    model, (Ju, Jv, Lz) = models[1], (0.1, 0.34, 0.35)
    orbit_at(Lz) = orbit_from_actions(model, Ju, Jv, Lz; nbu = 400, tol = 1e-10)
    Omega_phi = frequencies(model, orbit_at(Lz); nbu = 400, nbv = 400).Omega[3]
    @test Omega_phi ≈ (orbit_at(Lz + 1e-3).E - orbit_at(Lz - 1e-3).E) / 2e-3 rtol = 1e-3
end

@testset "Gradient of F with respect to the actions" begin
    model, J = models[1], (0.4, 0.3, 0.35)
    orbit_at(J) = orbit_from_actions(model, J...; nbu = 400, tol = 1e-10)
    F(J) = (o = orbit_at(J); distribution_function(model, o.E, o.Lz))
    orbit = orbit_at(J)
    dFdE, dFdLz = StacKK.df_derivatives(model, orbit.E, orbit.Lz)
    gradient = dFdE .* frequencies(model, orbit; nbu = 400, nbv = 400).Omega .+ (0.0, 0.0, dFdLz)
    for i in 1:3
        shift = ntuple(j -> (i == j) * 1e-3, 3)
        @test gradient[i] ≈ (F(J .+ shift) - F(J .- shift)) / 2e-3 rtol = 5e-3
    end
end
