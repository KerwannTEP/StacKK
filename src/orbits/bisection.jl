"Root of `f` in the bracket `[xl, xu]`."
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
