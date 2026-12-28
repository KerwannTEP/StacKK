"""
    bisection(f, xl, xu; tolx = 1e-10, tolf = 1e-10, maxiter = 50)

Root of the function `f` in the bracket `[xl, xu]`, at whose bounds `f` must have opposite signs.
Stops once the bracket is narrower than `tolx`, or `|f|` lower than `tolf`, or after `maxiter` steps.
"""
function bisection(f, xl::Float64, xu::Float64; tolx = 1.0e-10, tolf = 1.0e-10, maxiter = 50)
    fl, fu = f(xl), f(xu)
    fl * fu < 0.0 || error("bisection: not a bracket, f($xl) = $fl and f($xu) = $fu")
    iter = 0
    while true
        xm = 0.5 * (xl + xu)
        (abs(xu - xl) <= tolx || iter > maxiter) && return xm
        fm = f(xm)
        abs(fm) <= tolf && return xm
        if fm * fl < 0.0
            xu = xm
        else
            xl, fl = xm, fm
        end
        iter += 1
    end
end

"""
    scaled_bisection(f, xl, xu, scale; tolx = 1e-10, tolf = 1e-10, maxiter = 50)

Same as [`bisection`](@ref StacKK.bisection), with `tolf` relative to `scale`, the typical size of `f`.
The result does not depend on the units of `f`.
"""
scaled_bisection(f, xl, xu, scale; tolf = 1.0e-10, kwargs...) =
    bisection(f, xl, xu; tolf = tolf * scale, kwargs...)
