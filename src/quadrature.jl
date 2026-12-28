"""
    gauss_legendre(nb) -> (nodes, weights)

Gauss-Legendre rule with `nb` nodes over `[0, 1]`, from the eigenvectors of its Jacobi matrix
(Golub-Welsch).
"""
function gauss_legendre(nb)
    values, vectors = eigen(SymTridiagonal(zeros(nb), [k / sqrt(4.0 * k^2 - 1.0) for k in 1:nb-1]))
    return (1.0 .+ values) ./ 2.0, vectors[1, :] .^ 2
end
