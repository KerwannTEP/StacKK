"""
    NumericalParameters(; kwargs...)

Numerical parameters of the orbital integrals.

- `kmax = 10`: resonances `(k1, k2)` are summed over `-kmax:kmax`.
- `nbt = 100`: number of steps of the angular Fourier transforms.
- `nbu = 100`, `nbv = 100`: number of nodes of the integrals giving `Ju`, `Jv` and their gradients.
- `eps_dJudLz = 0.01`: controls the logarithmic sampling used for `∂Ju/∂Lz`.
- `inversion_tol = 1e-5`, `inversion_maxiter = 50`: tolerance on the actions, and number of steps, of
  the Newton inversion `(Ju, Jv, Lz) → (E, I3, Lz)`.
- `Lz_offset = 1e-3`: the `Lz = 0` boundary term of rotating systems is the mean of its values
  at `±Lz_offset`.

`inversion_tol` and `Lz_offset` are in units of the [`action_scale`](@ref StacKK.action_scale) of the
model: they do not depend on its units.
"""
Base.@kwdef struct NumericalParameters
    kmax::Int = 10
    nbt::Int = 100
    nbu::Int = 100
    nbv::Int = 100
    eps_dJudLz::Float64 = 0.01
    inversion_tol::Float64 = 1e-5
    inversion_maxiter::Int = 50
    Lz_offset::Float64 = 1e-3
end
