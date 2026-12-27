model = KuzminKutuzov(a = 0.9, c = 0.1)
basis = SpheroidalBasis(lmax = 3, mmax = 2, nmax = 2)
grid = ActionGrid(nbJu = 3, nbJv = 3, nbLz = 4)
params = NumericalParameters(kmax = 3, nbt = 20, nbu = 30, nbv = 30)
omega = -0.1 + 0.08im
parts(R) = (R.A, R.B, R.C)

@testset "Grids" begin
    @test frequency_grid([0, 1], [2, 3]) == [2im, 3im, 1 + 2im, 1 + 3im]
    g = ActionGrid(nbJu = 2, nbJv = 3, nbLz = 4, cutoff = 0)
    @test length(g) == 24
    nodes = [StacKK.action_node(g, i)[1:3] for i in 1:24]
    @test allunique(nodes)
    @test nodes[1][1:2] == nodes[4][1:2] != nodes[5][1:2]
    @test nodes[1][3] ≈ -nodes[4][3]
    @test_throws ArgumentError ActionGrid(nbLz = 5)
    # Symmetric in Lz, also with a cutoff
    g = ActionGrid(nbJu = 1, nbJv = 1, nbLz = 6, cutoff = 0.01)
    @test all(StacKK.action_node(g, i)[3] ≈ -StacKK.action_node(g, 7 - i)[3] for i in 1:6)
end

@testset "Cosines of the resonant angles" begin
    kmax, angles = 4, (0.7, -1.9, 2.3)
    cosines = zeros(StacKK.resonance_count(kmax))
    for m in (-2, 0, 3)
        StacKK.fill_cosines!(cosines, kmax, m, angles)
        for k1 in -kmax:kmax, k2 in -kmax:kmax
            @test cosines[StacKK.resonance_index(k1, k2, kmax)] ≈ cos(sum((k1, k2, m) .* angles)) atol = 1e-13
        end
    end
end

@testset "Symmetries, m = $m" for m in 0:2
    after = response_matrix(model, basis, m, omega; grid, params)
    before = response_matrix(model, basis, m, omega; grid, params, gram_schmidt = :before)
    for (X, Y) in zip(parts(after), parts(before))
        @test all(isfinite, X)
        @test X ≈ transpose(X)
        @test X ≈ Y rtol = 1e-10 atol = 1e-10 * norm(after.A)    # B vanishes for m = 0
    end
    # Elements of opposite parity in l do not couple
    ls = first.(basis_elements(basis, m))
    @test all(abs(after.A[p, q]) < 1e-14 for p in eachindex(ls), q in eachindex(ls) if isodd(ls[p] + ls[q]))
end

@testset "Symmetry in Lz" begin
    # Without azimuthal dependence, both directions of rotation are equivalent
    R = response_matrix(model, basis, 0, omega; grid, params)
    @test norm(R.B) < 1e-8 * norm(R.A)
end

@testset "Threads" begin
    # The result depends neither on the thread, nor on the threaded context, of the call
    reference = response_matrix(model, basis, 1, omega; grid, params)
    results = Vector{Any}(undef, 4)
    Threads.@threads for i in 1:4
        results[i] = response_matrix(model, basis, 1, omega; grid, params)
    end
    @test all(all(parts(R) .≈ parts(reference)) for R in results)
end

@testset "Fourier series of a basis element" begin
    # ψ(u, v) = Σ_k W_k exp(i k⋅θ), with θ the angles at (u, v)
    m, kmax, nbt = 1, 12, 200
    p = NumericalParameters(; kmax, nbt, nbu = 400, nbv = 400, inversion_tol = 1e-9)
    setup = StacKK.ResponseSetup(model, basis, m, [omega], grid, p, :before)
    ws = StacKK.FourierWorkspace(setup)
    orbit, freq = StacKK.prepare_orbit!(ws, setup, 0.3, 0.3, 0.6)

    # Angles after half of the RK4 steps, from the known values at the first node
    function angles_at_middle(tab, start, span)
        d(i) = StacKK.angle_increments(tab, i, freq, span / nbt)
        return start .- reduce((a, b) -> a .+ b,
            (d(2i - 1) .+ 4 .* d(2i) .+ d(2i + 1)) ./ 6 for i in 1:nbt÷2)
    end
    theta = angles_at_middle(ws.u, (1.0pi, 0.0, 0.0), pi) .+
            angles_at_middle(ws.v, (0.0, pi / 2, 0.0), pi / 2)

    for (q, (l, _)) in enumerate(basis_elements(basis, m))
        n, il = setup.radial_column[q], setup.angular_column[q]
        series = sum((k1, k2) for k1 in -kmax:kmax for k2 in -kmax:kmax if iseven(l + m + k2)) do (k1, k2)
            k = StacKK.resonance_index(k1, k2, kmax)
            (ws.Wu[k, n] * ws.WvJ[k, il] + ws.WuJ[k, n] * ws.Wv[k, il]) * cis(sum((k1, k2, m) .* theta))
        end
        @test series ≈ ws.u.functions[nbt+1, n] * ws.v.functions[nbt+1, il] atol = 1e-3
    end
end

@testset "Negative m" begin
    # Changing the signs of m and of the resonance vector amounts to that of the frequency
    minus = response_matrix(model, basis, -1, omega; grid, params)
    plus = response_matrix(model, basis, 1, -omega; grid, params)
    @test all(parts(minus) .≈ parts(plus))
end

@testset "Frequencies" begin
    omegas = frequency_grid([-0.2, 0.3], [0.05, 0.1])
    R = response_matrix(model, basis, 2, omegas; grid, params)
    @test size(R.A, 3) == 4
    single = response_matrix(model, basis, 2, omegas[3]; grid, params)
    @test R.A[:, :, 3] ≈ single.A
    @test dielectric_determinant(R; alpha = 0.4)[3] ≈ dielectric_determinant(single; alpha = 0.4)
    @test total_matrix(single; alpha = 0.4) ≈ single.A + 0.4 * (single.B + single.C)
end

@testset "Split of the action grid" begin
    whole = response_matrix(model, basis, 1, omega; grid, params)
    split = response_matrix(model, basis, 1, omega; grid, params, nodes = 1:10, nodes2d = 1:2) +
            response_matrix(model, basis, 1, omega; grid, params, nodes = 11:36, nodes2d = 3:9)
    @test all(parts(whole) .≈ parts(split))
end

@testset "Arguments" begin
    @test iszero(response_matrix(model, basis, 1, omega; grid, params, rotation = false).C)
    @test_throws ArgumentError response_matrix(model, basis, 3, omega; grid, params)
    @test_throws ArgumentError response_matrix(model, basis, 1, omega; grid, params, gram_schmidt = :never)
    @test_throws ArgumentError response_matrix(model, basis, 1, omega; grid, params, nodes = 1:37)
end

@testset "Other models" begin
    # The default methods of the interface are equivalent to the closed forms of the cluster
    reference = response_matrix(model, basis, 2, omega; grid, params)
    generic = response_matrix(GenericKuzminKutuzov(model), basis, 2, omega; grid, params)
    @test all(isapprox.(parts(generic), parts(reference); rtol = 1e-6))

    # A mass M1 in the first component only: back to the potential of a single cluster
    coords = SpheroidalCoordinates(0.9, 0.1)
    two = TwoComponentModel(coords, 0.5, 0.7, 0.3, 0.02, 3.5)
    R = response_matrix(two, basis, 2, omega; grid, params)
    @test all(isfinite, R.A) && R.A ≈ transpose(R.A) && !iszero(R.A)
    same = TwoComponentModel(coords, 0.1, 0.7, 0.3, 0.02, 3.5)
    @test StacKK.staeckel_function(same, 1.3) ≈ StacKK.staeckel_function(model, 1.3)
end
