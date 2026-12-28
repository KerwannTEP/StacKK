# Reading of the exact Gram-Schmidt coefficients, stored as strings such as "-19*sqrt(2/949)".
# They are computed in orthogonalisation.jl.

"""
    default_coefficients_path()

Directory `GS_coeffs` of the Gram-Schmidt coefficients shipped with the package.
"""
default_coefficients_path() = joinpath(pkgdir(@__MODULE__), "GS_coeffs")

"""
    user_coefficients_path()

Directory in which the coefficients absent from the package are saved: a scratch space of the Julia
depot, since the directory of an installed package is read-only. Delete it with
`Scratch.clear_scratchspaces!(StacKK)`.
"""
user_coefficients_path() = @get_scratch!("GS_coeffs")

"""
    COEFFICIENT_OPERATIONS

Operations accepted in the tabulated coefficients.
"""
const COEFFICIENT_OPERATIONS = Dict(:+ => +, :- => -, :* => *, :/ => /, :sqrt => sqrt)

"""
    parse_coefficient(str)
    parse_coefficient(str, number)

Value of a tabulated coefficient such as `"-19*sqrt(2/949)"`. Only numbers, `+ - * /` and `sqrt` are
accepted. The first form returns a `Float64`. In the second one, `number` is applied to the integers
of the expression, e.g. `BigFloat` for a high-precision evaluation.
"""
parse_coefficient(str::AbstractString) = Float64(evaluate_coefficient(Meta.parse(str)))
parse_coefficient(str::AbstractString, number) = evaluate_coefficient(Meta.parse(str), number)

"""
    evaluate_coefficient(expression, number = identity)

Recursive evaluation of the parsed expression of a coefficient, see
[`parse_coefficient`](@ref StacKK.parse_coefficient). Any other content is an error.
"""
evaluate_coefficient(x::Number, number = identity) = number(x)
function evaluate_coefficient(ex::Expr, number = identity)
    if ex.head === :call && haskey(COEFFICIENT_OPERATIONS, ex.args[1])
        return COEFFICIENT_OPERATIONS[ex.args[1]](evaluate_coefficient.(ex.args[2:end], number)...)
    elseif ex.head === :macrocall && ex.args[end] isa String    # integers beyond Int64
        return number(something(tryparse(Int128, ex.args[end]), parse(BigInt, ex.args[end])))
    end
    error("unexpected expression in a Gram-Schmidt coefficient: $ex")
end
evaluate_coefficient(x, number = identity) = error("unexpected term in a Gram-Schmidt coefficient: $x")

"""
    coefficient_precision(nmax)

Number of bits needed to combine the coefficients up to `nmax`, which grow as `10^(3 nmax / 4)`.
"""
coefficient_precision(nmax) = 512 + 16 * nmax

"""
    load_gram_schmidt(path, l, m, nmax, radial)

Orthonormal radial functions of the harmonic `(l, m)`: column `j` holds the components of the `j`-th
one over the functions of [`radial_functions!`](@ref StacKK.radial_functions!). For `radial = :monomial`,
they are the tabulated coefficients. For `radial = :jacobi`, they are deduced from them in high precision.

The coefficients are read from `path`. If they are missing, do not reach `nmax`, or do not give an
orthonormal basis, they are computed exactly and saved for the next time: in `path`, or in
[`user_coefficients_path`](@ref StacKK.user_coefficients_path) if `path` is the directory shipped
with the package, which is not modified.
"""
function load_gram_schmidt(path, l, m, nmax, radial)
    file = coefficients_file(path, l, m)
    data = suitable_coefficients(file, l, m, nmax)
    if data === nothing && path == default_coefficients_path()
        file = coefficients_file(user_coefficients_path(), l, m)
        data = suitable_coefficients(file, l, m, nmax)
    end
    if data === nothing
        data = recompute_coefficients(file, l, m, nmax)
    end
    nbn = nmax - first_radial_index(m) + 1
    radial === :monomial && return [parse_coefficient(data[j, i]) for i in 1:nbn, j in 1:nbn]
    return setprecision(BigFloat, coefficient_precision(nmax)) do
        Y = [parse_coefficient(data[j, i], BigFloat) for i in 1:nbn, j in 1:nbn]
        Float64.(BigFloat.(jacobi_components(m, nmax)) * Y)
    end
end

"""
    suitable_coefficients(file, l, m, nmax)

Coefficients of `file` if they reach `nmax` and give an orthonormal basis, and `nothing` otherwise.
"""
function suitable_coefficients(file, l, m, nmax)
    data = isfile(file) ? read_coefficients(file) : nothing
    data === nothing && return nothing
    nbn = nmax - first_radial_index(m) + 1
    return size(data, 1) >= nbn && is_orthonormal(data, l, m, nmax) ? data : nothing
end

"""
    read_coefficients(file)

Content of a file of coefficients, as a square matrix of strings, or `nothing` if the file is missing
or unreadable.
"""
function read_coefficients(file)
    data = try
        h5read(file, "tabY")
    catch
        nothing
    end
    return data isa Matrix{String} && size(data, 1) == size(data, 2) ? data : nothing
end

"""
    is_orthonormal(data, l, m, nmax)

Whether the functions of coefficients `data`, up to `nmax`, are orthonormal: `YᵀGY = I`, with `Y`
upper triangular and `G` the Gram matrix. Uses high-precision numbers, as `G` is ill-conditioned.
"""
function is_orthonormal(data, l, m, nmax)
    ns = first_radial_index(m):nmax
    return setprecision(BigFloat, coefficient_precision(nmax)) do
        Y = try
            BigFloat[parse_coefficient(data[j, i], BigFloat) for i in eachindex(ns), j in eachindex(ns)]
        catch
            return false
        end
        gram = BigFloat.(gram_matrix(l, m, nmax))
        return istriu(Y) && all(<(1e-12), abs.(transpose(Y) * gram * Y - I))
    end
end

"""
    recompute_coefficients(file, l, m, nmax)

Compute the coefficients of the harmonic `(l, m)`, save them in `file` if possible, and return them
as strings. Failing to write the file is not an error.
"""
function recompute_coefficients(file, l, m, nmax)
    @info "Computing the Gram-Schmidt coefficients of l = $l, m = $m up to nmax = $nmax" file
    data = coefficient_table(l, m, nmax)
    try
        save_coefficients(file, data)
    catch err
        @warn "The coefficients could not be saved, and will be computed again next time" file err
    end
    return data
end
