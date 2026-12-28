###############################################################
# Steps towards a zero of det(I - M)
###############################################################

"""
    secant_step(x, f)

Step from the last of two points to the zero of the straight line through them. Order 1.62.
"""
secant_step(x, f) = -f[2] * (x[2] - x[1]) / (f[2] - f[1])

"""
    muller_step(x, f)

Step from the last of three points to the closest zero of the parabola through them (Muller 1956).
Order 1.84.
"""
function muller_step(x, f)
    h1, h2 = x[2] - x[1], x[3] - x[2]
    d1, d2 = (f[2] - f[1]) / h1, (f[3] - f[2]) / h2
    a = (d2 - d1) / (h2 + h1)
    b = a * h2 + d2
    root = sqrt(b^2 - 4 * a * f[3])
    return -2 * f[3] / (abs(b + root) > abs(b - root) ? b + root : b - root)
end

"""
    newton_step(M, dM)

Step of the method of Newton for the determinant, from the matrix and its derivative. The logarithmic
derivative of the determinant is a trace. Order 2.
"""
newton_step(M, dM) = 1 / tr((I - M) \ dM)

"""
    linear_step(M, dM)

Step to the closest mode of the matrix linearised around the current frequency: the smallest `δ` such
that `(I - M) v = δ M' v` has a solution. Order 2.
"""
function linear_step(M, dM)
    inverses = eigvals((I - M) \ dM)
    return 1 / inverses[argmax(abs.(inverses))]
end

###############################################################
# Candidates, and their refinement
###############################################################

"""
    Candidate(alpha, family, omega)

Zero being searched, for the parity of index `family`.

# Fields
- `omega`: current frequency.
- `points`, `values`: last frequencies and their determinants, for the methods which need them.
- `converged`: whether the last step was small enough.
"""
mutable struct Candidate
    const alpha::Float64
    const family::Int
    omega::ComplexF64
    points::Vector{ComplexF64}
    values::Vector{ComplexF64}
    converged::Bool
end

Candidate(alpha, family, omega) = Candidate(alpha, family, omega, ComplexF64[], ComplexF64[], false)

"""
    foreach_matrix(f, source, requests)

Call `f(i, M)` with the block of the matrix for the `(alpha, family, omega)` of each request.
"""
function foreach_matrix(f, source::DirectResponse, requests)
    omegas = unique(last.(requests))
    index = Dict(omega => j for (j, omega) in enumerate(omegas))
    foreach_part(source, omegas) do positions, R
        for (i, (alpha, family, omega)) in enumerate(requests)
            index[omega] in positions || continue
            j, p = index[omega] - first(positions) + 1, last(source.families[family])
            f(i, @views R.A[p, p, j] .+ alpha .* (R.B[p, p, j] .+ R.C[p, p, j]))
        end
    end
end

function foreach_matrix(f, source::FittedResponse, requests)
    for (i, (alpha, family, omega)) in enumerate(requests)
        f(i, first(value_and_derivative(source.fits[family], alpha, omega)))
    end
end

"""
    determinants(source, requests)

Determinant `det(I - M)` for each request of [`foreach_matrix`](@ref StacKK.foreach_matrix).
"""
function determinants(source, requests)
    values = zeros(ComplexF64, length(requests))
    foreach_matrix((i, M) -> values[i] = det(I - M), source, requests)
    return values
end

"""
    matrices_and_derivatives(source, candidates, h)

Matrix at the frequency of each candidate, and its derivative. Those of a
[`DirectResponse`](@ref StacKK.DirectResponse) are differences of step `h`, computed in the same pass.
"""
function matrices_and_derivatives(source::DirectResponse, candidates, h)
    matrices = Vector{Matrix{ComplexF64}}(undef, 3 * length(candidates))
    requests = [(c.alpha, c.family, c.omega + shift) for c in candidates for shift in (0, h, -h)]
    foreach_matrix((i, M) -> matrices[i] = M, source, requests)
    return [(matrices[i], (matrices[i+1] .- matrices[i+2]) ./ 2h) for i in 1:3:length(matrices)]
end

matrices_and_derivatives(source::FittedResponse, candidates, h) =
    [value_and_derivative(source.fits[c.family], c.alpha, c.omega) for c in candidates]

"""
    next_steps(source, candidates, max_step, search)

Next step of each candidate with the method `search`. The methods `:linear` and `:newton` need the matrix
and its derivative. The methods `:muller` and `:secant` need the last determinants, kept in the candidate,
and one more.
"""
function next_steps(source, candidates, max_step, search)
    if search in (:linear, :newton)
        next_step = search === :linear ? linear_step : newton_step
        return [next_step(pair...) for pair in matrices_and_derivatives(source, candidates, max_step / 100)]
    end
    next_step, offsets = search === :muller ? (muller_step, (1, 1im, 0)) : (secant_step, (1, 0))
    if isempty(first(candidates).points)    # first step
        for c in candidates
            c.points = [c.omega + max_step / 20 * offset for offset in offsets]
        end
        requests = [(c.alpha, c.family, omega) for c in candidates for omega in c.points]
        values = reshape(determinants(source, requests), length(offsets), :)
        for (i, c) in enumerate(candidates)
            c.values = values[:, i]
        end
    else
        for (c, D) in zip(candidates, determinants(source, [(c.alpha, c.family, c.omega) for c in candidates]))
            c.points = [c.points[2:end]; c.omega]
            c.values = [c.values[2:end]; D]
        end
    end
    return [iszero(last(c.values)) ? 0.0im : next_step(c.points, c.values) for c in candidates]
end

"""
    refine!(candidates, source, search, max_step, tol, inside; maxiter = 15, verbose = false)

Refine the candidates all at once, until their steps are below `tol`: with the matrix itself, the cost is
one pass over the orbits per step. Those for which `inside(omega)` is false are abandoned, and are not
marked as converged. Steps are limited to `max_step`.
"""
function refine!(candidates, source, search, max_step, tol, inside; maxiter = 15, verbose = false)
    active = copy(candidates)
    for iteration in 1:maxiter
        isempty(active) && break
        verbose && println("  step $iteration: $(length(active)) left")
        for (c, step) in zip(active, next_steps(source, active, max_step, search))
            abs(step) > max_step && (step *= max_step / abs(step))
            c.omega += step
            c.converged = abs(step) < tol && inside(c.omega)
        end
        filter!(c -> !c.converged && inside(c.omega), active)    # also removes NaN
    end
    return candidates
end

"""
    distinct(candidates, tol)

The candidates which have converged, without duplicates closer than `tol`.
"""
function distinct(candidates, tol)
    result = Candidate[]
    for c in candidates
        same(other) = other.alpha == c.alpha && other.family == c.family && abs(other.omega - c.omega) < tol
        c.converged && !any(same, result) && push!(result, c)
    end
    return result
end

###############################################################
# Location of the zeros
###############################################################

"""
    locate_zeros(D, re, im) -> (guesses, count, jump)

Approximate zeros of an analytic function sampled on a grid, `D[re, im]`, and their number according to the
argument principle. `jump` is the largest variation of phase between neighbours: the number is not reliable
if it is close to `π`.
"""
function locate_zeros(D, re, im)
    guesses, count, jump = ComplexF64[], 0, 0.0
    for i in 1:length(re)-1, j in 1:length(im)-1
        corners = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
        values = [D[corner...] for corner in corners]
        any(iszero, values) && continue    # found below, as a local minimum
        phases = [angle(values[mod1(k + 1, 4)] / values[k]) for k in 1:4]
        winding = round(Int, sum(phases) / 2pi)
        jump = max(jump, maximum(abs, phases))
        count += winding
        if winding != 0
            # Mean of the corners, weighted towards the smallest determinants
            weights = 1 ./ abs.(values)
            push!(guesses, sum(weights .* [complex(re[x], im[y]) for (x, y) in corners]) / sum(weights))
        end
    end
    # Local minima, in case a pair of zeros or a coarse sampling hides a zero
    for i in 2:length(re)-1, j in 2:length(im)-1
        neighbours = @view D[i-1:i+1, j-1:j+1]
        abs(D[i, j]) == minimum(abs, neighbours) && push!(guesses, complex(re[i], im[j]))
    end
    return guesses, count, jump
end

"""
    scan(source, re, im, alphas) -> D

Determinants `D[re, im, family, alpha]` over a grid of frequencies.
"""
function scan(source::DirectResponse, re, im, alphas)
    families = eachindex(source.families)
    requests = [(alpha, f, complex(x, y)) for x in re, y in im, f in families, alpha in alphas]
    return reshape(determinants(source, vec(requests)), size(requests))
end

function scan(source::FittedResponse, re, im, alphas)
    D = zeros(ComplexF64, length(re), length(im), length(source.fits), length(alphas))
    with_serial_blas() do
        Threads.@threads for index in CartesianIndices((length(re), length(im)))
            omega = complex(re[index[1]], im[index[2]])
            for (f, fit) in enumerate(source.fits)    # a single evaluation for all the values of α
                A, _ = value_and_derivative(fit.A, omega)
                BC, _ = value_and_derivative(fit.BC, omega)
                for (k, alpha) in enumerate(alphas)
                    D[index, f, k] = det(I - A - alpha * BC)
                end
            end
        end
    end
    return D
end

###############################################################
# Searches without starting point
###############################################################

"""
    determinant_zeros(source::FittedResponse, alpha, family)

Zeros of a rational function fitted to the determinant. Some are not modes.
"""
function determinant_zeros(source::FittedResponse, alpha, family)
    D = determinants(source, [(alpha, family, omega) for omega in source.omegas])
    fit = source.method === :aaa ? AAAFit(source.omegas, D) : RationalFit(source.omegas, reshape(D, 1, 1, :))
    return zeros_of(fit)
end

"""
    ellipse(re, im, n) -> (nodes, weights)

Nodes and weights of `∮ dω / 2πi` along the ellipse inscribed in the rectangle `re × im`.
"""
function ellipse(re, im, n)
    centre, a, b = complex(sum(re), sum(im)) / 2, (re[2] - re[1]) / 2, (im[2] - im[1]) / 2
    angles = 2pi .* ((1:n) .- 0.5) ./ n
    return [centre + complex(a * cos(t), b * sin(t)) for t in angles],
           [complex(b * cos(t), a * sin(t)) / n for t in angles]
end

"""
    contour_modes(matrices, omegas, weights; probes = 10, rtol = 1e-8)

Modes inside a closed contour, from the matrices at its nodes (Beyn 2012). The integrals of `(I - M)⁻¹ V`
and `ω (I - M)⁻¹ V` along the contour, with `V` any matrix with more columns than there are modes, only
depend on the poles of `(I - M)⁻¹`, which are the modes: they are the eigenvalues of a small matrix. Some
of the values are not modes, especially out of the contour.
"""
function contour_modes(matrices, omegas, weights; probes = 10, rtol = 1e-8)
    nbp, centre = size(first(matrices), 1), sum(omegas) / length(omegas)
    V = [cos(1 + 7.3 * i * j + j^2) for i in 1:nbp, j in 1:min(probes, nbp)]
    S0, S1 = zeros(ComplexF64, size(V)), zeros(ComplexF64, size(V))
    for (M, omega, weight) in zip(matrices, omegas, weights)
        X = weight .* ((I - M) \ V)
        S0 .+= X
        S1 .+= (omega - centre) .* X
    end
    F = reliable_svd(S0)
    kept = F.S .> rtol * F.S[1]
    return centre .+ eigvals((F.U[:, kept]' * S1 * F.V[:, kept]) ./ transpose(F.S[kept]))
end

"""
    contour_modes(source::FittedResponse, alpha, family)

The same, along the ellipse inscribed in the region of the fit.
"""
function contour_modes(source::FittedResponse, alpha, family)
    nodes, weights = ellipse(source.re, source.im, 200)
    return contour_modes([first(value_and_derivative(source.fits[family], alpha, w)) for w in nodes], nodes, weights)
end
