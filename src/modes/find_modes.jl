"""
    Mode

Unstable mode, found by [`find_modes`](@ref). It varies as `exp(i(mϕ - ωt))`.

# Fields
- `omega`: its frequency. `real(omega) / m` is the pattern speed, and `imag(omega)` the growth rate.
- `alpha`: rotation parameter of the system.
- `parity`: `:symmetric` or `:antisymmetric` with respect to `z → -z`.
- `components`: its components over the [`basis_elements`](@ref). Their norm is 1, and the largest one is
  real and positive.
- `residual`: distance to 1 of the closest eigenvalue of the response matrix. It measures the accuracy of
  the search, not that of the matrix.
"""
struct Mode
    omega::ComplexF64
    alpha::Float64
    parity::Symbol
    components::Vector{ComplexF64}
    residual::Float64
end

"""
    show(io::IO, mode::Mode)

Print the frequency, the rotation parameter and the parity.
"""
Base.show(io::IO, mode::Mode) =
    print(io, "Mode(ω = ", round(mode.omega, digits = 6), ", alpha = ", mode.alpha, ", ", mode.parity, ")")

const LOCAL_SEARCHES = (:linear, :newton, :muller, :secant)
const GLOBAL_SEARCHES = (:determinant, :contour)

"""
    frequency_scale(model)

Unit of the numerical tolerances on frequencies: the ratio of the scales of energy and action.
"""
frequency_scale(model) = energy_scale(model) / action_scale(model)

"""
    find_modes(model, basis, m; re, im, alpha = 0, kwargs...) -> Vector{Mode}

Unstable modes of `model` whose frequency is in the region `re × im` of the complex plane, each given by its
bounds. They are sorted by `alpha`, then by decreasing growth rate.

```julia
model = KuzminKutuzov(a = 0.7, c = 0.3)
basis = SpheroidalBasis(lmax = 8, mmax = 2, nmax = 6)
modes = find_modes(model, basis, 2; re = (0.0, 1.5), im = (0.05, 0.7), alpha = [0.75, 1])
```

By default, the matrix is fitted from a few frequencies ([`fit_response`](@ref)). The modes are located
from the phase of the determinant of the fit, refined, and corrected with the matrix itself: the fit does
not affect the result. All the values of `alpha` share the same matrices.

A mode is only reliable if it does not move when the action grid is refined, see [`refine_modes`](@ref),
and with the size of the basis. The closer to the real axis, the finer the grid must be. The calculation is
made in an inertial frame: modes `m = 0` and `m = ±1` are approximate.

# Keywords
- `re`, `im`: bounds of the region, with `im` positive.
- `alpha = 0`: rotation parameter, or several of them.
- `grid`, `params`: see [`response_matrix`](@ref).
- `evaluation = :rational`: matrix in which the modes are searched, `:rational` or `:aaa` for a fit, see
  [`fit_response`](@ref), or `:direct` for the matrix itself, sampled over the region. This is slower, but
  assumes nothing on the matrix.
- `search = :linear`: method of refinement, from the most to the least efficient `:linear` (linearised
  matrix), `:muller`, `:newton` or `:secant`. With a fit, the modes can also be obtained without starting
  point: `:determinant` (zeros of a fit of the determinant) or `:contour` (integral along the ellipse
  inscribed in the region, which may miss the modes out of it).
- `nfit = 40`: number of frequencies of the fit.
- `scan_grid`, `nre = 16`, `nim = 8`: action grid, by default with 8 × 16 × 32 nodes, and numbers of
  frequencies used by `:direct` to locate the modes.
- `tol = 1e-6`: accuracy of the search, in units of the frequency scale of the model.
- `verbose = false`: whether to print the progress.
"""
function find_modes(model::AbstractStaeckelModel, basis::SpheroidalBasis, m::Integer; re, im, alpha = 0.0,
                    grid::AbstractActionGrid = GaussLegendreGrid(),
                    params::NumericalParameters = NumericalParameters(),
                    evaluation::Symbol = :rational, search::Symbol = :linear, nfit = 40,
                    scan_grid::AbstractActionGrid = GaussLegendreGrid(nbJu = 8, nbJv = 16, nbLz = 32),
                    nre = 16, nim = 8, tol = 1e-6, verbose::Bool = false)
    evaluation === :direct || haskey(FIT_METHODS, evaluation) ||
        throw(ArgumentError("evaluation must be :rational, :aaa or :direct, got :$evaluation"))
    check_search(search, evaluation === :direct ? LOCAL_SEARCHES : (LOCAL_SEARCHES..., GLOBAL_SEARCHES...))
    alphas = check_alphas(alpha)
    rotation = any(!iszero, alphas)

    if evaluation !== :direct
        verbose && println("Fitting the matrix from $nfit frequencies...")
        fit = fit_response(model, basis, m; re, im, nfit, method = evaluation, grid, params, rotation)
        return find_modes(fit; alpha, search, tol, verbose)
    end

    min(nre, nim) >= 2 || throw(ArgumentError("nre and nim must be at least 2"))
    re, im = check_region(re, im)
    region = Region(re, im)
    direct = DirectResponse(model, basis, m, grid, params, rotation)
    verbose && println("Sampling the determinant at $(nre * nim) frequencies...")
    candidates, counts = starting_points(DirectResponse(model, basis, m, scan_grid, params, rotation), region, nre, nim, alphas)
    verbose && println("Refining $(length(candidates)) candidates...")
    atol = tol * frequency_scale(model)
    refine!(candidates, direct, search, region.max_step, atol, omega -> is_near(region, omega); verbose)
    candidates = filter!(c -> is_in(region, c.omega), distinct(candidates, 100 * atol))
    warn_if_missing(candidates, counts, direct.families, true, "nre, nim and the size of scan_grid")
    return sort_modes(modes_from(direct, candidates))
end

"""
    find_modes(fit::FittedResponse; alpha = 0, re, im, search = :linear, tol = 1e-6, correct = true, verbose = false)

Modes of a matrix already fitted by [`fit_response`](@ref), for other values of `alpha` or in a part `re ×
im` of its region (all of it by default). They are corrected with the matrix itself, unless `correct` is
`false`: no orbit is then computed, and the result has the accuracy of the fit.
"""
function find_modes(fit::FittedResponse; alpha = 0.0, re = fit.re, im = fit.im, search::Symbol = :linear,
                    tol = 1e-6, correct::Bool = true, verbose::Bool = false)
    check_search(search, (LOCAL_SEARCHES..., GLOBAL_SEARCHES...))
    alphas = check_alphas(alpha)
    fit.direct.rotation || all(iszero, alphas) ||
        throw(ArgumentError("the matrix was fitted without rotation: alpha must be 0"))
    re, im = check_region(re, im)
    fit.re[1] <= re[1] && re[2] <= fit.re[2] && fit.im[1] <= im[1] && im[2] <= fit.im[2] ||
        throw(ArgumentError("the region must be within that of the fit"))
    region = Region(re, im)
    near(omega) = is_near(region, omega)
    atol = tol * frequency_scale(fit.direct.model)

    candidates, counts = starting_points(fit, region, 60, 30, alphas)
    if search in GLOBAL_SEARCHES
        zeros_in = search === :determinant ? determinant_zeros : contour_modes
        candidates = [Candidate(alpha, f, omega) for alpha in alphas for f in eachindex(fit.fits)
                      for omega in zeros_in(fit, alpha, f) if near(omega)]
        search = :linear
    end
    refine!(candidates, fit, search, region.max_step, atol, near)
    candidates = distinct(candidates, 100 * atol)
    if correct
        verbose && println("Correcting $(length(candidates)) modes with the matrix itself...")
        foreach(c -> c.converged = false, candidates)
        refine!(candidates, fit.direct, :linear, region.max_step, atol, near; verbose)
        candidates = distinct(candidates, 100 * atol)
    end
    filter!(c -> is_in(region, c.omega), candidates)
    warn_if_missing(candidates, counts, fit.direct.families, false, "nfit")
    return sort_modes(modes_from(correct ? fit.direct : fit, candidates))
end

"""
    refine_modes(model, basis, m, modes; grid, params, tol = 1e-6, max_step = 0.05, verbose = false)

Search the `modes` again, starting from their frequencies, with another grid, basis or model. Returns a
vector in the same order, with `nothing` for the modes which are not found. This is the way to check that
they are converged:

```julia
fine = refine_modes(model, basis, 2, modes; grid = GaussLegendreGrid(nbJu = 24, nbJv = 48, nbLz = 96))
```

Two modes which become the same one, or which move by much, are artefacts of the grid. `tol` and
`max_step`, the largest step of the search, are in units of the frequency scale of the model.
"""
function refine_modes(model::AbstractStaeckelModel, basis::SpheroidalBasis, m::Integer, modes::AbstractVector{Mode};
                      grid::AbstractActionGrid = GaussLegendreGrid(),
                      params::NumericalParameters = NumericalParameters(),
                      tol = 1e-6, max_step = 0.05, verbose::Bool = false)
    direct = DirectResponse(model, basis, m, grid, params, any(mode -> !iszero(mode.alpha), modes))
    candidates = map(modes) do mode
        family = findfirst(==(mode.parity) ∘ first, direct.families)
        family === nothing && throw(ArgumentError("the basis has no $(mode.parity) element"))
        Candidate(mode.alpha, family, mode.omega)
    end
    scale = frequency_scale(model)
    refine!(candidates, direct, :linear, max_step * scale, tol * scale, omega -> imag(omega) > 0; verbose)

    result = Vector{Union{Nothing, Mode}}(nothing, length(modes))
    found = findall(c -> c.converged, candidates)
    result[found] = modes_from(direct, candidates[found])
    return result
end

###############################################################
# Steps of the search
###############################################################

"""
    Region(re, im)

Region of the complex plane where the modes are searched, and largest step of the search.
"""
struct Region
    re::NTuple{2, Float64}
    im::NTuple{2, Float64}
    max_step::Float64
end

Region(re, im) = Region(re, im, max((re[2] - re[1]) / 15, (im[2] - im[1]) / 7))

"""
    is_in(region, omega)

Whether a frequency is in the region.
"""
is_in(region::Region, omega) =
    region.re[1] <= real(omega) <= region.re[2] && region.im[1] <= imag(omega) <= region.im[2]

"""
    is_near(region, omega)

Whether a frequency is in the region or close to it. Zeros slightly out of the region are followed, as they
may come back.
"""
is_near(region::Region, omega) =
    region.re[1] - region.max_step < real(omega) < region.re[2] + region.max_step &&
    region.im[1] / 2 < imag(omega) < region.im[2] + region.max_step

"""
    check_search(search, methods)

Throw an error if `search` is not one of the `methods`.
"""
check_search(search, methods) =
    search in methods || throw(ArgumentError("search must be one of $(join(repr.(methods), ", ")), got :$search"))

"""
    check_alphas(alpha)

Distinct values of the rotation parameter, as a vector.
"""
function check_alphas(alpha)
    alphas = unique(Float64.(vcat(alpha)))
    all(x -> abs(x) <= 1, alphas) || throw(ArgumentError("alpha must be between -1 and 1, got $alpha"))
    return alphas
end

"""
    starting_points(source, region, nre, nim, alphas) -> (candidates, counts)

Candidates located from the determinants over a grid of the region, and for each `(alpha, family)` the
number of zeros and largest variation of phase given by [`locate_zeros`](@ref StacKK.locate_zeros).
"""
function starting_points(source, region, nre, nim, alphas)
    re, im = range(region.re..., length = nre), range(region.im..., length = nim)
    D = scan(source, re, im, alphas)
    candidates, counts = Candidate[], Dict{Tuple{Float64, Int}, Tuple{Int, Float64}}()
    for (k, alpha) in enumerate(alphas), family in axes(D, 3)
        guesses, count, jump = locate_zeros(view(D, :, :, family, k), re, im)
        counts[(alpha, family)] = (count, jump)
        append!(candidates, Candidate(alpha, family, omega) for omega in guesses)
    end
    return candidates, counts
end

"""
    warn_if_missing(candidates, counts, families, coarse, settings)

Warn if the number of modes is not that of the argument principle, or if the latter is not reliable.
`settings` names those to increase.
"""
function warn_if_missing(candidates, counts, families, coarse, settings)
    for ((alpha, family), (expected, jump)) in sort!(collect(counts), by = first)
        found = count(c -> c.alpha == alpha && c.family == family, candidates)
        name = "alpha = $alpha, $(first(families[family])) modes"
        # A zero close to an edge of a cell is enough for a large jump: if the sampling is not coarse, it
        # only matters if the numbers differ
        if expected < 0 || (jump > 2.5 && (coarse || found != expected))
            @warn "$name: the sampling is too coarse to count them, some may be missed. Change re and im, or increase $settings"
        elseif found != expected
            @warn "$name: $found found, but the sampling suggests $expected. Some may be close to the edges of " *
                  "the region, or missed. Change re and im, or increase $settings"
        end
    end
end

"""
    modes_from(source, candidates)

The [`Mode`](@ref) of each candidate, from the eigenvector of the matrix whose eigenvalue is closest to 1.
"""
function modes_from(source, candidates)
    direct = source isa FittedResponse ? source.direct : source
    modes = Vector{Mode}(undef, length(candidates))
    foreach_matrix(source, [(c.alpha, c.family, c.omega) for c in candidates]) do i, M
        (; omega, alpha, family) = candidates[i]
        parity, elements = direct.families[family]
        F = eigen(M)
        k = argmin(abs.(F.values .- 1))
        vector = F.vectors[:, k]
        largest = vector[argmax(abs.(vector))]
        components = zeros(ComplexF64, length(basis_elements(direct.basis, direct.m)))
        components[elements] = vector .* (conj(largest) / (abs(largest) * norm(vector)))
        modes[i] = Mode(omega, alpha, parity, components, abs(F.values[k] - 1))
    end
    return modes
end

"""
    sort_modes(modes)

Sort by rotation parameter, then by decreasing growth rate.
"""
sort_modes(modes) = sort!(modes, by = mode -> (mode.alpha, -imag(mode.omega)))
