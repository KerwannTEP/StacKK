coords = SpheroidalCoordinates(0.9, 0.1)
basis = SpheroidalBasis(lmax = 3, mmax = 2, nmax = 4)

@testset "Elements" begin
    @test basis_elements(SpheroidalBasis(lmax = 2, mmax = 1, nmax = 2), 1) == [(1, 1), (1, 2), (2, 1), (2, 2)]
    @test length(basis_elements(basis, 0)) == 4 * 5
    @test length(basis_elements(basis, -2)) == length(basis_elements(basis, 2)) == 2 * 4
    @test_throws ArgumentError SpheroidalBasis(nmax = -1)
    @test_throws ArgumentError potential_function(basis, coords, 2, 1, 0, 1.5)
end

@testset "Coefficients" begin
    @test StacKK.parse_coefficient("-19*sqrt(2/949)") ≈ -19 * sqrt(2 / 949)
    # Integers beyond Int64
    @test StacKK.parse_coefficient("sqrt(100589038851412289355576798/7027388952718956926179837)") ≈
          sqrt(1.00589038851412289355576798e26 / 7.027388952718956926179837e24)
    @test_throws ErrorException StacKK.parse_coefficient("run(`ls`)")
end

# Bare functions and densities of Tep et al. (2025), appendix D
bare_radial(n, xi) = (xi - 1)^n / (xi + 1)^(n + 1)
function bare_density(l, m, n, xi)
    C1, C2 = 2 * (1 + 2n * (n + 1) - 3 * (2n + 1)), 2 * (1 - 2 * (n + 1))
    return (xi - 1)^n / (xi + 1)^(n + 3) * (8n^2 / (xi - 1) + C1 + C2 * (xi - 1)) -
           (xi - 1)^n / (xi + 1)^(n + 1) * (l * (l + 1) + m^2 / (xi^2 - 1))
end

@testset "Accuracy of the radial functions" begin
    # Compared with the exact combinations of the bare functions, in high precision
    nmax = 30
    mktempdir() do path
        StacKK.generate_gram_schmidt(path; lmin = 3, lmax = 3, mmax = 2, nmax)
        for m in (0, 1, 2)
            Y = StacKK.load_gram_schmidt(path, 3, m, nmax, :jacobi)
            @test istriu(Y) && maximum(abs, Y) < 10
            large = SpheroidalBasis(3, 2, nmax, :jacobi, Dict((3, m) => Y))
            ns = StacKK.radial_indices(large, m)
            setprecision(BigFloat, 1024) do
                exact = [x.sign * sqrt(BigFloat(x.square)) for x in StacKK.exact_gram_schmidt(3, m, nmax)]
                for xi in (1 + 1e-6, 1.01, 1.5, 4.0, 100.0)
                    F = [bare_radial(n, big(xi)) for n in ns]
                    D = [bare_density(3, m, n, big(xi)) for n in ns]
                    scale = sqrt(coords.Delta)
                    @test [potential_function(large, coords, 3, m, n, xi) for n in ns] ≈ scale * (exact' * F) rtol = 1e-12
                    @test [density_function(large, coords, 3, m, n, xi) for n in ns] ≈ scale * (exact' * D) rtol = 1e-12
                end
            end
        end
    end
end

@testset "Choice of the radial functions" begin
    @test basis.radial === :jacobi
    @test_throws ArgumentError SpheroidalBasis(radial = :legendre)
    monomial = SpheroidalBasis(lmax = 3, mmax = 2, nmax = 4, radial = :monomial)
    # Its coefficients are those of the tables, e.g. for l = m = 0 in Tep et al. (2025)
    @test monomial.gram_schmidt[(0, 0)][1:3, 3] ≈ [2, -16, 20] ./ sqrt(3)
    # Both choices define the same functions
    for m in 0:2, (l, n) in basis_elements(basis, m), xi in (1.01, 1.5, 4.0, 100.0)
        for f in (potential_function, density_function)
            @test f(monomial, coords, l, m, n, xi) ≈ f(basis, coords, l, m, n, xi) rtol = 1e-9
        end
    end
end

@testset "Bi-orthogonality" begin
    # -∫ F D dξ / Δ = δ, using ξ = (1+x)/(1-x)
    nbx = 5000
    function product(l, m, n1, n2)
        return -sum(1:nbx) do i
            x = (i - 0.5) / nbx
            xi = (1 + x) / (1 - x)
            2 / (1 - x)^2 * potential_function(basis, coords, l, m, n1, xi) *
            density_function(basis, coords, l, m, n2, xi)
        end / nbx / coords.Delta
    end
    for (l, m) in ((0, 0), (2, 0), (2, 1), (3, 2))
        ns = StacKK.radial_indices(basis, m)
        @test [product(l, m, n1, n2) for n1 in ns, n2 in ns] ≈ I atol = 1e-4
    end
end

@testset "Angular functions" begin
    # ∫ |Y_lm|² dΩ = 1
    n = 2000
    for (l, m) in ((0, 0), (2, 0), (3, 2), (3, -2))
        norm2 = 2pi * sum(StacKK.angular_function(l, m, v)^2 * sin(v) for v in pi / n .* ((1:n) .- 0.5)) * pi / n
        @test norm2 ≈ 1 rtol = 1e-5
    end
end

@testset "Interaction potential" begin
    # -1/|r-r'| = -Σ ψ(r)* ψ(r'), with ψ = sqrt(4π)/Δ F(ξ) Y(v, ϕ)
    big = SpheroidalBasis(lmax = 10, mmax = 10, nmax = 10)
    (u1, v1, phi1), (u2, v2, phi2) = (0.4, 0.8, 0.0), (1.6, 1.9, 1.0)
    (R1, z1), (R2, z2) = cylindrical_from_uv(coords, u1, v1), cylindrical_from_uv(coords, u2, v2)
    distance = sqrt(R1^2 + R2^2 - 2R1 * R2 * cos(phi1 - phi2) + (z1 - z2)^2)
    series = sum((l, m, n) for m in 0:10 for (l, n) in basis_elements(big, m)) do (l, m, n)
        F(u) = potential_function(big, coords, l, m, n, cosh(u))
        Y(v) = StacKK.angular_function(l, m, v)
        (m == 0 ? 1 : 2) * 4pi / coords.Delta^2 * F(u1) * F(u2) * Y(v1) * Y(v2) * cos(m * (phi1 - phi2))
    end
    @test series ≈ 1 / distance rtol = 1e-2
end

# Exact value of a tabulated coefficient, as (sign, square)
exact_value(str::AbstractString) = exact_value(Meta.parse(str))
exact_value(x::Integer) = (sign(x), big(x)^2 // big(1))
function exact_value(ex::Expr)
    if ex.head === :macrocall
        return exact_value(parse(BigInt, ex.args[end]))
    end
    op, args = ex.args[1], exact_value.(ex.args[2:end])
    if op === :sqrt    # of a rational number: the square root of its square must be exact
        s, sq = args[1]
        root = isqrt(numerator(sq)) // isqrt(denominator(sq))
        @assert root^2 == sq && s >= 0
        return (s, root)
    end
    op === :- && return (-args[1][1], args[1][2])
    return (prod(first, args), op === :* ? prod(last, args) : args[1][2] // args[2][2])
end

@testset "Exact orthogonalisation" begin
    @test StacKK.radial_integral(1, 4) == 1 // 24
    # Strictly equal to the coefficients computed with Mathematica
    for (l, m) in ((0, 0), (3, 0), (5, 3), (20, 10))
        file = StacKK.coefficients_file(StacKK.default_coefficients_path(), l, m)
        reference = permutedims(exact_value.(h5read(file, "tabY")))
        @test [(x.sign, x.square) for x in StacKK.exact_gram_schmidt(l, m, 20)] == reference
    end
    @test_throws ArgumentError StacKK.exact_gram_schmidt(1, 2, 5)

    mktempdir() do path
        StacKK.generate_gram_schmidt(path; lmax = 2, mmax = 1, nmax = 22)
        extended = SpheroidalBasis(lmax = 2, mmax = 1, nmax = 22; path)
        shipped = SpheroidalBasis(lmax = 2, mmax = 1, nmax = 20)
        for (key, Y) in shipped.gram_schmidt
            @test extended.gram_schmidt[key][axes(Y)...] ≈ Y rtol = 1e-14
        end
        file = StacKK.coefficients_file(path, 0, 0)
        before = mtime(file)
        @test_logs (:warn,) StacKK.generate_gram_schmidt(path; lmax = 0, mmax = 0)
        @test mtime(file) == before
    end
end

@testset "Automatic computation of the coefficients" begin
    shipped = SpheroidalBasis(lmax = 2, mmax = 1, nmax = 4)
    same(b) = all(b.gram_schmidt[key] ≈ Y for (key, Y) in shipped.gram_schmidt)
    mktempdir() do path
        load(nmax = 4) = SpheroidalBasis(; lmax = 2, mmax = 1, nmax, path)
        file = StacKK.coefficients_file(path, 2, 1)

        # Missing files: computed, saved, and then read again
        @test same(@test_logs (:info,) (:info,) (:info,) (:info,) (:info,) load())
        @test same(@test_logs load())

        # Not orthonormal, unreadable, or not triangular
        good = h5read(file, "tabY")
        wrong, lower = copy(good), copy(good)
        wrong[2, 1] = "1/3"
        lower[1, 2] = "1/3"
        for bad in (wrong, lower, fill("x+", 4, 4))
            StacKK.save_coefficients(file, bad)
            @test same(@test_logs (:info,) load())
            @test h5read(file, "tabY") == good
        end
        write(file, "not an HDF5 file")
        @test same(@test_logs (:info,) load())

        # A larger nmax extends the tables
        extended = @test_logs (:info,) (:info,) (:info,) (:info,) (:info,) load(6)
        @test size(extended.gram_schmidt[(2, 1)]) == (6, 6)
        @test same(@test_logs load())
        @test readdir(dirname(file)) == [basename(file)]    # no temporary file left
    end
end

@testset "Default directories" begin
    # Beyond the tables of the package, which are left as they are
    shipped = StacKK.coefficients_file(StacKK.default_coefficients_path(), 0, 0)
    content = read(shipped)
    mktempdir() do depot
        with_scratch_directory(depot) do
            basis = @test_logs (:info,) SpheroidalBasis(lmax = 0, mmax = 0, nmax = 21)
            @test size(basis.gram_schmidt[(0, 0)]) == (22, 22)
            @test isfile(StacKK.coefficients_file(StacKK.user_coefficients_path(), 0, 0))
            @test_logs SpheroidalBasis(lmax = 0, mmax = 0, nmax = 21)
        end
    end
    @test read(shipped) == content
end
