const RE, IM = (0.0, 1.2), (0.05, 0.4)

@testset "Fits" begin
    omegas = StacKK.halton_frequencies(RE, IM, 30)
    @test allunique(omegas) && all(w -> RE[1] < real(w) < RE[2] && IM[1] < imag(w) < IM[2], omegas)

    # Symmetric matrices of functions with cuts or poles on the real axis, one of which vanishes
    f(w) = [1/(w-0.3)+w log(w - 2); log(w - 2) 0]
    df(w) = [1-1/(w-0.3)^2 1/(w-2); 1/(w-2) 0]
    Y = cat(f.(omegas)...; dims = 3)
    for (F, tol) in ((StacKK.RationalFit, 1e-7), (StacKK.AAAMatrixFit, 1e-9)), w in (0.41 + 0.2im, 0.9 + 0.11im)
        value, derivative = StacKK.value_and_derivative(F(omegas, Y), w)
        @test value ≈ f(w) rtol = tol
        @test derivative ≈ df(w) rtol = 100 * tol
    end
    # At a frequency of the sample, where the barycentric formula is singular
    fit = StacKK.AAAFit(omegas, [f(w)[1, 1] for w in omegas])
    value, derivative = StacKK.value_and_derivative(fit, fit.z[1])
    @test value == f(fit.z[1])[1, 1]
    @test derivative ≈ df(fit.z[1])[1, 1] rtol = 1e-7

    # Zeros of a fit
    g(w) = (w - 0.5 - 0.2im) * (w - 0.8 - 0.1im) / (w + 0.3im)
    for fit in (StacKK.AAAFit(omegas, g.(omegas)), StacKK.RationalFit(omegas, reshape(g.(omegas), 1, 1, :)))
        @test all(minimum(abs.(StacKK.zeros_of(fit) .- z)) < 1e-9 for z in (0.5 + 0.2im, 0.8 + 0.1im))
    end
    @test sort(StacKK.polynomial_roots([6.0, -5.0, 1.0]), by = real) ≈ [2, 3]
end

@testset "Search of the zeros" begin
    # det(I - M) vanishes at the eigenvalues of H
    H = [0.5+0.2im 0.1 0.0; 0.1 0.9+0.3im 0.2; 0.0 0.2 0.3-0.5im]
    M(w) = I - (w * I - H)
    dM = Matrix{ComplexF64}(-I, 3, 3)
    modes = filter(z -> imag(z) > 0, eigvals(H))
    D(w) = det(I - M(w))
    z = modes[1]

    # The first one is exact for a matrix linear in ω. The others converge
    start = z + 0.02 + 0.01im
    @test start + StacKK.linear_step(M(start), dM) ≈ z
    w = start
    for _ in 1:6
        w += StacKK.newton_step(M(w), dM)
    end
    @test w ≈ z
    for (step, offsets) in ((StacKK.secant_step, [0.01, 0]), (StacKK.muller_step, [0.01, 0.01im, 0]))
        x = start .+ offsets
        for _ in 1:6
            x = [x[2:end]; x[end] + step(x, D.(x))]
        end
        @test x[end] ≈ z
    end

    xs, ys = range(0, 1.4, length = 30), range(0.02, 0.8, length = 20)
    guesses, count, jump = StacKK.locate_zeros([D(complex(x, y)) for x in xs, y in ys], xs, ys)
    @test count == length(modes) && jump < pi
    @test all(minimum(abs.(guesses .- z)) < 0.05 for z in modes)

    # Only the modes inside the contour
    nodes, weights = StacKK.ellipse((0.0, 1.4), (0.02, 0.8), 200)
    @test sum(weights ./ (nodes .- z)) ≈ 1 && abs(sum(weights)) < 1e-12
    found = StacKK.contour_modes(M.(nodes), nodes, weights)
    @test all(minimum(abs.(found .- z)) < 1e-8 for z in modes)
end

model = KuzminKutuzov(a = 0.7, c = 0.3)
basis = SpheroidalBasis(lmax = 4, mmax = 2, nmax = 4)
grid = GaussLegendreGrid(nbJu = 10, nbJv = 10, nbLz = 10)
params = NumericalParameters(kmax = 4, nbt = 40, nbu = 40, nbv = 40)
fit = fit_response(model, basis, 2; re = RE, im = IM, grid, params)

@testset "Fitted response matrix" begin
    omegas = [0.33 + 0.3im, 0.81 + 0.2im]
    R = response_matrix(model, basis, 2, omegas; grid, params)
    aaa = fit_response(model, basis, 2; re = RE, im = IM, grid, params, method = :aaa)
    for f in (fit, aaa), alpha in (0.0, 0.7)
        @test total_matrix(f, omegas[1]; alpha) ≈ total_matrix(R; alpha)[:, :, 1] rtol = 1e-5
        @test dielectric_determinant(f, omegas; alpha) ≈ dielectric_determinant(R; alpha) rtol = 1e-5
    end
    @test occursin("40 frequencies", sprint(show, fit))
    @test_throws ArgumentError fit_response(model, basis, 2; re = RE, im = (0.0, 0.4), grid, params)
    @test_throws ArgumentError fit_response(model, basis, 2; re = (1, 0), im = IM, grid, params)
    @test_throws ArgumentError fit_response(model, basis, 2; re = RE, im = IM, grid, params, method = :spline)
end

@testset "Modes" begin
    modes = find_modes(fit; alpha = [0, 1])
    @test !isempty(modes) && all(mode -> mode.alpha == 1, modes)
    mode = modes[1]
    @test mode.parity === :symmetric && mode.residual < 1e-6 && norm(mode.components) ≈ 1

    # The determinant vanishes, and the components are those of an eigenvector
    R = response_matrix(model, basis, 2, mode.omega; grid, params)
    @test abs(dielectric_determinant(R; alpha = 1)) < 1e-6
    @test total_matrix(R; alpha = 1) * mode.components ≈ mode.components rtol = 1e-5
    @test all(iszero, mode.components[[isodd(l) for (l, n) in basis_elements(basis, 2)]])
    @test occursin("symmetric", sprint(show, mode))

    # All the methods agree
    same(others) = length(others) == length(modes) && all(abs(x.omega - y.omega) < 1e-5 for (x, y) in zip(modes, others))
    for search in (:newton, :muller, :secant, :determinant, :contour)
        @test same(find_modes(fit; alpha = 1, search))
    end
    @test same(find_modes(fit; alpha = 1, correct = false))
    kwargs = (; re = RE, im = IM, alpha = 1, grid, params)
    @test same(find_modes(model, basis, 2; kwargs..., evaluation = :aaa))
    for search in (:linear, :muller)
        direct = @test_logs (:warn, r"too coarse") find_modes(model, basis, 2; kwargs..., evaluation = :direct, search,
                                                              scan_grid = grid, nre = 25, nim = 12)
        @test same(direct)
    end

    # Frequencies change sign with m and alpha
    opposite = find_modes(model, basis, -2; re = (-1.2, 0.0), im = IM, alpha = 1, grid, params)
    @test opposite[1].omega ≈ -conj(mode.omega) rtol = 1e-4

    @test isempty(find_modes(fit; alpha = 1, re = (0.0, 0.1), im = (0.3, 0.35)))
    @test_throws ArgumentError find_modes(fit; alpha = 2)
    @test_throws ArgumentError find_modes(fit; search = :bisection)
    @test_throws ArgumentError find_modes(fit; re = (0, 5))
    @test_throws ArgumentError find_modes(model, basis, 2; kwargs..., evaluation = :direct, search = :contour)
    @test_throws ArgumentError find_modes(model, basis, 2; kwargs..., evaluation = :exact)
    still = fit_response(model, basis, 2; re = RE, im = IM, grid, params, rotation = false, nfit = 5)
    @test_throws ArgumentError find_modes(still; alpha = 1)
end

@testset "Refinement of the modes" begin
    modes = find_modes(fit; alpha = 1)
    again = refine_modes(model, basis, 2, modes; grid, params)
    @test [mode.omega for mode in again] ≈ [mode.omega for mode in modes]
    finer = refine_modes(model, basis, 2, modes[1:1]; params, grid = GaussLegendreGrid(nbJu = 12, nbJv = 12, nbLz = 12))
    # Both grids are coarse: the mode is only known within about 0.07
    @test 0 < abs(finer[1].omega - modes[1].omega) < 0.15

    # Same modes in other units
    scaled = KuzminKutuzov(a = 7.0, c = 3.0, G = 2.0, M = 5.0)
    unit = StacKK.frequency_scale(scaled) / StacKK.frequency_scale(model)
    others = find_modes(scaled, basis, 2; re = RE .* unit, im = IM .* unit, alpha = 1, grid, params)
    @test [mode.omega for mode in others] ≈ unit .* [mode.omega for mode in modes] rtol = 1e-4
end
