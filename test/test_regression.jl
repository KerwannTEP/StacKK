# The package must reproduce the matrices computed with the scripts it derives from. The only
# change made to these scripts was to centre their grid in Lz on zero when there is a cutoff:
#     tLz = -pi/2.0*(1.0-epsJ) + dtLz*(iz-0.5)

@testset "Regression, $(basename(path)), $radial" for radial in (:jacobi, :monomial), path in
        filter(endswith(".hdf5"), readdir(joinpath(@__DIR__, "reference"); join = true))
    h5open(path) do file
        parameter(name) = read_attribute(file, name)
        model = KuzminKutuzov(a = parameter("a"), c = parameter("c"), nbK = parameter("nbK"),
                              df_quadrature = :midpoint)    # that of these scripts
        lmax, mmax, nmax = parameter("lmax"), parameter("mmax"), parameter("nmax")
        basis = SpheroidalBasis(; lmax, mmax, nmax, radial)
        params = NumericalParameters(kmax = parameter("kmax"), nbt = parameter("nbt"),
                                     nbu = parameter("nbu"), nbv = parameter("nbv"))

        omega = -0.1 + 0.08im
        omegas = frequency_grid(range(-0.5, 0.5, length = 3), range(0.05, 0.2, length = 2))
        grid = ActionGrid(nbJu = 3, nbJv = 4, nbLz = 6)
        cube = ActionGrid(nbJu = 4, nbJv = 4, nbLz = 4)
        nocutoff = ActionGrid(nbJu = 4, nbJv = 4, nbLz = 4, cutoff = 0)

        # `after` and `before`, in the names of the data, are the options :shared and :orthonormal
        cases = (("single_after", omega, (; grid, integrands = :shared)),
                 ("single_before", omega, (; grid, integrands = :orthonormal)),
                 ("grid_after", omegas, (; grid)),
                 ("nocutoff_after", omegas, (; grid = nocutoff, integrands = :shared)),
                 ("nocutoff_before", omegas, (; grid = nocutoff, integrands = :orthonormal)),
                 ("partial_after", omegas, (; grid, nodes = 11:37, nodes2d = 3:8)),
                 ("static_after", omega, (; grid = cube, integrands = :shared, rotation = false)),
                 ("static_before", omega, (; grid = cube, integrands = :orthonormal, rotation = false)))

        for m in 0:mmax, (name, frequencies, options) in cases
            # These scripts compute the orbits of each sign of Lz. Their nodes are only symmetric up to
            # rounding errors, which the inversion of the actions amplifies.
            nodes = get(options, :nodes, 1:length(options.grid))
            negative = filter(node -> StacKK.action_node(options.grid, node)[3] < 0, nodes)
            compute(; kwargs...) = response_matrix(model, basis, m, frequencies; params, boundary = :offset, options..., kwargs...)
            R = compute(nodes = negative) + compute(nodes = setdiff(nodes, negative), nodes2d = 1:0)
            for part in (:A, :B, :C)
                key = "m_$m/$(name)_$part"
                haskey(file, key) || continue
                reference = read(file[key])
                @test size(getfield(R, part)) == size(reference)
                # :shared amplifies rounding errors through the Gram-Schmidt transformation
                rtol = endswith(name, "after") ? 1e-9 : 1e-12
                # B vanishes by symmetry for m = 0: compare it to A
                atol = rtol * norm(read(file["m_$m/$(name)_A"]))
                @test isapprox(getfield(R, part), reference; rtol, atol)
            end
        end
    end
end
