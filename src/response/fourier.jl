# Fourier transform in angle of the basis elements, along an orbit.
#
# In spheroidal coordinates, the transform W of an element F(u) Y(v) splits into products of
# one-dimensional integrals:
#     W = Wu * WvJ + WuJ * Wv,
# where the "J" integrals include one part of the volume element, sinh²(u) or sin²(v).

"""
    resonance_count(kmax)

Number of resonances `(k1, k2)` with `|k1|, |k2| ≤ kmax`.
"""
resonance_count(kmax) = (2 * kmax + 1)^2

"""
    resonance_index(k1, k2, kmax)

Index of the resonance `(k1, k2)` in the tables, `k2` varying fastest.
"""
resonance_index(k1, k2, kmax) = 1 + (k2 + kmax) + (2 * kmax + 1) * (k1 + kmax)

"""
    MotionTable(nodes, nfunctions)

Integrands of the `u` or `v` integrals, tabulated along half a period on `nodes = 2 nbt + 1`
anomalies.

# Fields
- `functions`: basis functions, `[node, function]`.
- `momentum`: regularised momentum `p̃`.
- `dpdE`, `dpdI3`, `dpdLz`: gradients of the momentum `p`, per unit anomaly.
- `jacobian`: part of the volume element, `Δ⁴ sinh²u` or `Δ⁴ sin²v`, over `|∂(Ju, Jv)/∂(E, I3)|`.
"""
struct MotionTable
    functions::Matrix{Float64}    # basis functions, [node, function]
    momentum::Vector{Float64}     # regularised momentum p̃
    dpdE::Vector{Float64}         # gradients of the momentum p, per unit anomaly
    dpdI3::Vector{Float64}
    dpdLz::Vector{Float64}
    jacobian::Vector{Float64}     # part of the volume element
end

"""
    MotionTable(nodes::Int, nfunctions::Int)

Allocate a table filled with zeros.
"""
MotionTable(nodes::Int, nfunctions::Int) =
    MotionTable(zeros(nodes, nfunctions), (zeros(nodes) for _ in 1:5)...)

"""
    FourierWorkspace

Storage needed to compute the Fourier transforms along one orbit. Each task has its own.

# Fields
- `u`, `v`: a [`MotionTable`](@ref StacKK.MotionTable) for each motion.
- `radial`: radial functions before orthonormalisation, at one node.
- `cosines`: `cos(k1 θ1 + k2 θ2 + m θ3)`, `[resonance]`.
- `Wu`, `WuJ`: radial integrals, `[resonance, radial function]`.
- `Wv`, `WvJ`: angular integrals, `[resonance, harmonic]`.
"""
struct FourierWorkspace
    u::MotionTable
    v::MotionTable
    radial::Vector{Float64}       # radial functions before orthonormalisation, at one node
    cosines::Vector{Float64}      # cos(k1 θ1 + k2 θ2 + m θ3), [resonance]
    Wu::Matrix{Float64}           # [resonance, radial function]
    WuJ::Matrix{Float64}
    Wv::Matrix{Float64}           # [resonance, harmonic]
    WvJ::Matrix{Float64}
end

"""
    FourierWorkspace(nbt, kmax, nbn, nradial, nbl)

Allocate the storage for `nbt` steps, `nbn` radial functions before orthonormalisation, `nradial`
radial functions to integrate, and `nbl` harmonics.
"""
function FourierWorkspace(nbt, kmax, nbn, nradial, nbl)
    nodes, nbk = 2 * nbt + 1, resonance_count(kmax)
    return FourierWorkspace(MotionTable(nodes, nradial), MotionTable(nodes, nbl), zeros(nbn), zeros(nbk),
                            zeros(nbk, nradial), zeros(nbk, nradial), zeros(nbk, nbl), zeros(nbk, nbl))
end

"""
    tabulate_radial!(ws, model, basis, m, orbit, freq, nbt, transform)

Fill `ws.u` with the radial motion, from the apocentre to the pericentre, or to the axis `u = 0`. The columns of `transform`
are the components, over those of [`radial_functions!`](@ref StacKK.radial_functions!), of the radial
functions to consider.
"""
function tabulate_radial!(ws::FourierWorkspace, model, basis, m, orbit, freq, nbt, transform)
    Delta = coordinates(model).Delta
    tab = ws.u
    for i in 0:2*nbt
        theta = pi / 2 - radial_fraction(orbit) * pi / (2.0 * nbt) * i
        u = from_anomaly(theta, orbit.u0, orbit.u1)
        p = radial_momentum(model, orbit, theta)
        sinhu2 = sinh(u)^2

        tab.momentum[i+1] = p
        tab.dpdE[i+1] = Delta^2 * sinhu2 / p
        tab.dpdI3[i+1] = -Delta^2 / p
        tab.dpdLz[i+1] = -centrifugal_term(orbit.Lz, p * sinhu2)
        tab.jacobian[i+1] = Delta^4 / freq.jacobian * sinhu2

        radial_functions!(ws.radial, basis.radial, m, cosh(u))
        for f in axes(transform, 2)
            tab.functions[i+1, f] = dot(view(transform, :, f), ws.radial)
        end
    end
end

"""
    tabulate_angular!(ws, model, m, orbit, freq, nbt, harmonics)

Fill `ws.v` with the vertical motion, from the equator to the turning point `v0`, for the given
`harmonics` `l`.
"""
function tabulate_angular!(ws::FourierWorkspace, model, m, orbit, freq, nbt, harmonics)
    Delta = coordinates(model).Delta
    tab = ws.v
    for i in 0:2*nbt
        theta = -pi / 2.0 / (2.0 * nbt) * i
        v = angular_position(orbit, theta)
        p = angular_momentum(model, orbit, theta)
        sinv2 = sin(v)^2

        tab.momentum[i+1] = p
        tab.dpdE[i+1] = Delta^2 * sinv2 / p
        tab.dpdI3[i+1] = Delta^2 / p
        tab.dpdLz[i+1] = -centrifugal_term(orbit.Lz, p * sinv2)
        tab.jacobian[i+1] = Delta^4 / freq.jacobian * sinv2

        for (f, l) in enumerate(harmonics)
            tab.functions[i+1, f] = angular_function(l, m, v)
        end
    end
end

"""
    fill_cosines!(cosines, kmax, m, angles)

Fill `cosines` with `cos(k1 θ1 + k2 θ2 + m θ3)` for all the resonances `(k1, k2)`, by recurrence.
"""
function fill_cosines!(cosines, kmax, m, angles)
    s1, c1 = sincos(angles[1])
    s2, c2 = sincos(angles[2])
    s3, c3 = sincos(m * angles[3])

    ck1, sk1 = 1.0, 0.0                       # cos and sin of k1 θ1
    @inbounds for k1 in 0:kmax
        cplus, splus = ck1 * c3 - sk1 * s3, sk1 * c3 + ck1 * s3      # of  k1 θ1 + m θ3
        cminus, sminus = ck1 * c3 + sk1 * s3, ck1 * s3 - sk1 * c3    # of -k1 θ1 + m θ3

        ck2, sk2 = 1.0, 0.0                   # cos and sin of k2 θ2
        for k2 in 0:kmax
            cosines[resonance_index(k1, k2, kmax)] = cplus * ck2 - splus * sk2
            cosines[resonance_index(k1, -k2, kmax)] = cplus * ck2 + splus * sk2
            cosines[resonance_index(-k1, k2, kmax)] = cminus * ck2 - sminus * sk2
            cosines[resonance_index(-k1, -k2, kmax)] = cminus * ck2 + sminus * sk2
            ck2, sk2 = ck2 * c2 - sk2 * s2, sk2 * c2 + ck2 * s2
        end
        ck1, sk1 = ck1 * c1 - sk1 * s1, sk1 * c1 + ck1 * s1
    end
    return cosines
end

"""
    angle_increments(tab, node, freq, dtheta)

Increments of the three angles over the anomaly step `dtheta`, evaluated at a node:
`dθ_i = ∂p/∂J_i dx`.
"""
function angle_increments(tab::MotionTable, node, freq, dtheta)
    dpdE, dpdI3, dpdLz = tab.dpdE[node], tab.dpdI3[node], tab.dpdLz[node]
    (; Omega, dI3) = freq
    return (dtheta * (Omega[1] * dpdE + dI3[1] * dpdI3),
            dtheta * (Omega[2] * dpdE + dI3[2] * dpdI3),
            dtheta * (Omega[3] * dpdE + dI3[3] * dpdI3 + dpdLz))
end

"""
    fourier_integrals!(W, WJ, tab, cosines, freq, start, span, nbt, m, kmax)

Integrate all the functions of `tab` over the motion, jointly with the angles, with a RK4 scheme of
`nbt` steps. `W` and `WJ` receive the integrals without and with the volume element. `start` holds the
angles at the first node, and `span` is the range of anomalies covered.
"""
function fourier_integrals!(W, WJ, tab::MotionTable, cosines, freq, start, span, nbt, m, kmax)
    fill!(W, 0.0)
    fill!(WJ, 0.0)

    function add_node!(node, weight, angles)
        fill_cosines!(cosines, kmax, m, angles)
        @inbounds for f in axes(W, 2)
            prefactor = weight / nbt * tab.functions[node, f] / tab.momentum[node]
            prefactor_jacobian = prefactor * tab.jacobian[node]
            @simd for k in axes(W, 1)
                W[k, f] += prefactor * cosines[k]
                WJ[k, f] += prefactor_jacobian * cosines[k]
            end
        end
    end

    dtheta = span / nbt
    angles = start
    for step in 1:nbt
        first, middle, last = 2 * step - 1, 2 * step, 2 * step + 1
        d1 = angle_increments(tab, first, freq, dtheta)
        d2 = angle_increments(tab, middle, freq, dtheta)    # also the third RK4 increment
        d4 = angle_increments(tab, last, freq, dtheta)

        add_node!(first, 1 / 6, angles)
        add_node!(middle, 1 / 3, angles .- 0.5 .* d1)
        add_node!(middle, 1 / 3, angles .- 0.5 .* d2)
        add_node!(last, 1 / 6, angles .- d2)

        angles = angles .- (d1 .+ 4.0 .* d2 .+ d4) ./ 6.0
    end
end

"""
    fourier_transform!(ws, model, basis, m, orbit, freq, params, transform)

Compute the integrals `Wu`, `WuJ`, `Wv` and `WvJ` of `ws` along an orbit. The Fourier transform of the
element with radial function `n` and harmonic `l` is `Wu[k, n] WvJ[k, l] + WuJ[k, n] Wv[k, l]`.

For a meridional orbit, the azimuth only jumps on the axis, which is an end of the motions considered here:
`∂p/∂Lz` vanishes everywhere else.
"""
function fourier_transform!(ws::FourierWorkspace, model, basis, m, orbit, freq, params, transform)
    (; nbt, kmax) = params
    tabulate_radial!(ws, model, basis, m, orbit, freq, nbt, transform)
    tabulate_angular!(ws, model, m, orbit, freq, nbt, harmonic_indices(basis, m))
    fraction = radial_fraction(orbit)
    fourier_integrals!(ws.Wu, ws.WuJ, ws.u, ws.cosines, freq, (1.0 * pi, 0.0, 0.0), fraction * pi, nbt, m, kmax)
    if fraction != 1
        ws.Wu .*= fraction
        ws.WuJ .*= fraction
    end
    fourier_integrals!(ws.Wv, ws.WvJ, ws.v, ws.cosines, freq, (0.0, 0.5 * pi, 0.0), pi / 2, nbt, m, kmax)
    return ws
end
