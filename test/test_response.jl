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

@testset "Gauss-Legendre grid" begin
    t, w = StacKK.gauss_legendre(5)
    @test all(sum(w .* t .^ k) ≈ 1 / (k + 1) for k in 0:9)
    @test_throws ArgumentError GaussLegendreGrid(nbLz = 5)

    # Same numbering as ActionGrid, symmetric in Lz
    g = GaussLegendreGrid(nbJu = 2, nbJv = 3, nbLz = 6)
    @test length(g) == 36
    @test all(StacKK.action_node(g, i)[3] ≈ -StacKK.action_node(g, 7 - i)[3] for i in 1:6)
    @test StacKK.action_node(g, 6)[1:2] == StacKK.action_node(g, 1)[1:2] != StacKK.action_node(g, 7)[1:2]

    # ∫ dJu dJv dLz / ((1 + Ju)³ (1 + Jv)³ (1 + |Lz|)³) = 1/4
    g = GaussLegendreGrid(nbJu = 20, nbJv = 20, nbLz = 40, Jmax = Inf)
    total = sum(1:length(g)) do i
        Ju, Jv, Lz, weight = StacKK.action_node(g, i)
        weight / ((1 + Ju) * (1 + Jv) * (1 + abs(Lz)))^3
    end
    @test total ≈ 1 / 4 rtol = 1e-8

    # With a cutoff, the volume is that of the box
    g = GaussLegendreGrid(nbJu = 30, nbJv = 30, nbLz = 60, Jmax = 2.0)
    @test sum(StacKK.action_node(g, i)[4] for i in 1:length(g)) ≈ 2 * 2.0^3 rtol = 1e-8
    @test maximum(g.Ju) < 2 && maximum(g.Lz) < 2

    R = response_matrix(model, basis, 2, omega; grid = GaussLegendreGrid(nbJu = 3, nbJv = 3, nbLz = 4), params)
    @test all(all(isfinite, X) && X ≈ transpose(X) for X in parts(R))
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

@testset "Default grid" begin
    part = (; params, nodes = 1:500:16*32*64, nodes2d = 1:50:16*32)
    R = response_matrix(model, basis, 2, omega; part...)
    default = GaussLegendreGrid(nbJu = 16, nbJv = 32, nbLz = 64)
    @test parts(R) == parts(response_matrix(model, basis, 2, omega; grid = default, part...))
end

@testset "Symmetries, m = $m" for m in 0:2
    shared = response_matrix(model, basis, m, omega; grid, params)
    orthonormal = response_matrix(model, basis, m, omega; grid, params, integrands = :orthonormal)
    for (X, Y) in zip(parts(shared), parts(orthonormal))
        @test all(isfinite, X)
        @test X ≈ transpose(X)
        @test X ≈ Y rtol = 1e-10 atol = 1e-10 * norm(shared.A)    # B vanishes for m = 0
    end
    # Elements of opposite parity in l do not couple
    ls = first.(basis_elements(basis, m))
    @test all(abs(shared.A[p, q]) < 1e-14 for p in eachindex(ls), q in eachindex(ls) if isodd(ls[p] + ls[q]))
end

@testset "Large nmax" begin
    # The coefficients over the bare functions exceed 1e13, those over the Jacobi polynomials do not
    large = SpheroidalBasis(lmax = 3, mmax = 2, nmax = 20)
    shared = response_matrix(model, large, 2, omega; grid, params)
    orthonormal = response_matrix(model, large, 2, omega; grid, params, integrands = :orthonormal)
    @test all(isapprox.(parts(shared), parts(orthonormal); rtol = 1e-11))

    # The basis :monomial agrees within its rounding errors
    monomial = SpheroidalBasis(lmax = 3, mmax = 2, nmax = 10, radial = :monomial)
    jacobi = SpheroidalBasis(lmax = 3, mmax = 2, nmax = 10)
    reference = response_matrix(model, jacobi, 2, omega; grid, params)
    for integrands in (:shared, :orthonormal)
        R = response_matrix(model, monomial, 2, omega; grid, params, integrands)
        @test all(isapprox.(parts(R), parts(reference); rtol = 1e-8))
    end

    # The first functions do not depend on nmax
    small = SpheroidalBasis(lmax = 3, mmax = 2, nmax = 4)
    first_ones = findall(((l, n),) -> n <= 4, basis_elements(large, 2))
    truncated = response_matrix(model, small, 2, omega; grid, params)
    @test all(X[first_ones, first_ones] ≈ Y for (X, Y) in zip(parts(shared), parts(truncated)))
end

@testset "Symmetry in Lz" begin
    # Without azimuthal dependence, both directions of rotation are equivalent
    R = response_matrix(model, basis, 0, omega; grid, params)
    @test norm(R.B) < 1e-8 * norm(R.A)
end

@testset "Pairs of orbits of opposite Lz" begin
    g = ActionGrid(nbJu = 2, nbJv = 3, nbLz = 4)
    for i in 1:length(g)
        node, mirror = StacKK.action_node(g, i), StacKK.action_node(g, StacKK.mirror_node(g, i))
        @test mirror[1:2] == node[1:2] && mirror[3] ≈ -node[3]
    end
    @test StacKK.mirrored_pairs(g, 1:5) == [(3, true), (4, true), (5, false)]
    @test StacKK.mirrored_pairs(g, [1, 4, 4]) == [(1, false), (4, false), (4, false)]

    # Same result as with one orbit per node
    for m in 0:2, grid in (grid, GaussLegendreGrid(nbJu = 2, nbJv = 2, nbLz = 4))
        nodes = 1:length(grid)
        negative = filter(i -> StacKK.action_node(grid, i)[3] < 0, nodes)
        paired = response_matrix(model, basis, m, omega; grid, params, nodes, nodes2d = 1:0)
        single = response_matrix(model, basis, m, omega; grid, params, nodes = negative, nodes2d = 1:0) +
                 response_matrix(model, basis, m, omega; grid, params, nodes = setdiff(nodes, negative), nodes2d = 1:0)
        @test paired.A ≈ single.A rtol = 1e-9
        @test norm(paired.B - single.B) < 1e-9 * norm(single.A)
    end

    # A is even in ω, B and C are odd
    R = response_matrix(model, basis, 2, [omega, -omega]; grid, params)
    @test R.A[:, :, 1] ≈ R.A[:, :, 2]
    @test R.B[:, :, 1] ≈ -R.B[:, :, 2]
    @test R.C[:, :, 1] ≈ -R.C[:, :, 2]
end

"A cluster whose distribution function is multiplied by tanh(Lz / width)."
struct SmoothRotation <: AbstractStaeckelModel
    inner::KuzminKutuzov
    width::Float64
end
StacKK.coordinates(model::SmoothRotation) = StacKK.coordinates(model.inner)
StacKK.staeckel_function(model::SmoothRotation, tau) = StacKK.staeckel_function(model.inner, tau)
StacKK.staeckel_derivative(model::SmoothRotation, tau) = StacKK.staeckel_derivative(model.inner, tau)
StacKK.distribution_function(model::SmoothRotation, E, Lz) = distribution_function(model.inner, E, Lz) * tanh(Lz / model.width)
function StacKK.df_derivatives(model::SmoothRotation, E, Lz)
    dFdE, dFdLz = StacKK.df_derivatives(model.inner, E, Lz)
    step = tanh(Lz / model.width)
    return dFdE * step, dFdLz * step + distribution_function(model.inner, E, Lz) * (1 - step^2) / model.width
end

@testset "Boundary term" begin
    cluster = KuzminKutuzov(a = 0.7, c = 0.3)
    small = SpheroidalBasis(lmax = 3, mmax = 2, nmax = 1)
    fine = NumericalParameters(kmax = 3, nbt = 100)
    @test_throws ArgumentError response_matrix(cluster, small, 2, omega; grid, params, boundary = :never)

    # The orbits at Lz = 0 and those at a small Lz give the same limit
    boundary(nbJu, nbJv, option) = response_matrix(cluster, small, 2, 0.3 + 0.3im; params = fine, nodes = 1:0,
        grid = GaussLegendreGrid(; nbJu, nbJv, nbLz = 2), boundary = option).C
    exact = boundary(24, 24, :exact)
    @test exact ≈ transpose(exact)
    @test boundary(16, 32, :exact) ≈ exact rtol = 3e-3
    @test boundary(32, 64, :offset) ≈ exact rtol = 5e-3

    # Without using the expression of C: sign(Lz) is the limit of a smooth function, whose response
    # tends to B + C. Its distribution function is odd in Lz.
    om = 0.3 + 0.3im
    R = response_matrix(cluster, small, 2, om; params = fine, grid = GaussLegendreGrid(nbJu = 8, nbJv = 12, nbLz = 48))
    g = GaussLegendreGrid(nbJu = 8, nbJv = 12, nbLz = 80, scale_Lz = 0.03)
    smooth = response_matrix(SmoothRotation(cluster, 0.01), small, 2, om; params = fine, rotation = false, grid = g).A
    @test norm(smooth - (R.B + exact)) < 0.03 * norm(R.B + exact)
    @test norm(smooth - R.B) > 0.3 * norm(R.B + exact)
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

@testset "Sum over the resonances" begin
    # Same as the explicit sum, element by element, for a single orbit
    for m in (-1, 0, 2), kmax in (0, 3), omega in (0.2 + 0.1im, -0.4 + 0.3im)
        p = NumericalParameters(; kmax, nbt = 20, nbu = 30, nbv = 30)
        setup = StacKK.ResponseSetup(model, basis, m, [omega], grid, p, :orthonormal)
        ws = StacKK.OrbitWorkspace(setup)
        _, freq = StacKK.prepare_orbit!(ws.fourier, setup, 0.3, 0.2, 0.4)
        sums = StacKK.BlockSum.(setup.blocks, 1)
        numerator(k1, k2) = 1.0 + 2k1 - 3k2
        StacKK.add_resonances!((k1, k2) -> (numerator(k1, k2), 0.0), (StacKK.sum_of_terms,), (sums,), ws, setup, freq, 0.7)

        ls = first.(basis_elements(basis, m))
        W(q, k1, k2) = iseven(ls[q] + m + k2) ? begin
            k, n, l = StacKK.resonance_index(k1, k2, kmax), setup.radial_column[q], setup.angular_column[q]
            (; Wu, WuJ, Wv, WvJ) = ws.fourier
            Wu[k, n] * WvJ[k, l] + WuJ[k, n] * Wv[k, l]
        end : 0.0
        expected = [sum(0.7 * numerator(k1, k2) * W(p, k1, k2) * W(q, k1, k2) /
                        (omega - sum((k1, k2, m) .* freq.Omega)) for k1 in -kmax:kmax, k2 in -kmax:kmax)
                    for p in eachindex(ls), q in eachindex(ls)]
        found = zeros(ComplexF64, size(expected))
        for (block, total) in zip(setup.blocks, sums)
            found[block.elements, block.elements] = complex.(total.real, total.imag)[:, :, 1]
        end
        @test found ≈ expected rtol = 1e-12
    end
end

@testset "BLAS threads" begin
    before = BLAS.get_num_threads()
    BLAS.set_num_threads(2)
    Threads.@threads for _ in 1:4
        response_matrix(model, basis, 1, omega; grid, params)
    end
    @test BLAS.get_num_threads() == 2
    @test_throws ErrorException StacKK.with_serial_blas(() -> error("restored in case of an error"))
    @test BLAS.get_num_threads() == 2
    BLAS.set_num_threads(before)
end

@testset "Fourier series of a basis element" begin
    # ψ(u, v) = Σ_k W_k exp(i k⋅θ), with θ the angles at (u, v)
    m, kmax, nbt = 1, 12, 200
    p = NumericalParameters(; kmax, nbt, nbu = 400, nbv = 400, inversion_tol = 1e-9)
    setup = StacKK.ResponseSetup(model, basis, m, [omega], grid, p, :orthonormal)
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

@testset "Parts of a grid" begin
    parts_of_grid = [grid_part(grid, i, 4) for i in 1:4]
    @test sort(reduce(vcat, part.nodes for part in parts_of_grid)) == 1:length(grid)
    @test all(all(last, StacKK.mirrored_pairs(grid, part.nodes)) for part in parts_of_grid)
    R = sum(response_matrix(model, basis, 2, omega; grid, params, part...) for part in parts_of_grid)
    @test all(parts(R) .≈ parts(response_matrix(model, basis, 2, omega; grid, params)))
    @test_throws ArgumentError grid_part(grid, 5, 4)
end

@testset "Units" begin
    # The matrix is dimensionless: with ω in the units of the model, it does not depend on them
    @test StacKK.action_scale(model) ≈ StacKK.energy_scale(model) ≈ 1
    small = GaussLegendreGrid(nbJu = 2, nbJv = 2, nbLz = 4)
    for grid in (small, ActionGrid(nbJu = 2, nbJv = 2, nbLz = 4))
        reference = response_matrix(model, basis, 2, omega; grid, params)
        # Among others: kpc, km/s and solar masses; SI units; very low and very high energies
        for (L, G, M) in ((2.0, 1.0, 1.0), (1.0, 7.0, 3.0), (5.0, 4.30091e-6, 1e11), (1e17, 6.674e-11, 2e35),
                          (1e6, 1.0, 1.0), (1.0, 1.0, 1e-8))
            scaled = KuzminKutuzov(; a = model.coords.a * L, c = model.coords.c * L, G, M)
            @test StacKK.action_scale(scaled) ≈ sqrt(G * M * L)
            R = response_matrix(scaled, basis, 2, omega * sqrt(G * M / L^3); grid, params)
            @test all(isapprox.(parts(R), parts(reference); rtol = 1e-5))
        end
    end
end

@testset "Arguments" begin
    @test iszero(response_matrix(model, basis, 1, omega; grid, params, rotation = false).C)
    @test_throws ArgumentError response_matrix(model, basis, 3, omega; grid, params)
    @test_throws ArgumentError response_matrix(model, basis, 1, omega; grid, params, integrands = :never)

    # Former names of the keyword `integrands`
    for (old, new) in ((:after, :shared), (:before, :orthonormal))
        R = @test_logs (:warn, r"deprecated") response_matrix(model, basis, 1, omega; grid, params, gram_schmidt = old)
        @test parts(R) == parts(response_matrix(model, basis, 1, omega; grid, params, integrands = new))
    end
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
