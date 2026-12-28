# Unstable modes of the Kuzmin-Kutuzov cluster, from the command line.
#
#   julia --project=examples --threads=auto examples/find_modes.jl --a 0.7 --c 0.3 --alpha 0.75 1
#
# A mode varies as exp(i(mϕ - ωt)), where ω is a zero of det(I - M(ω)). Re(ω)/m is its pattern speed
# and Im(ω) > 0 its growth rate. Frequencies are in the units G = M = 1 of the cluster.
#
# The search itself is done by the function `find_modes` of the package. By default, the matrix is computed
# at `--nfit` frequencies of the rectangle `--re min max --im min max`, in one pass over the orbits, and
# fitted by rational functions. The modes are searched in this fit, then corrected with the matrix itself.
# With `--evaluation direct`, there is no fit: it is slower, but assumes nothing.
#
# All the values of `--alpha` share the same matrices: several cost about as much as one. A mode is only
# reliable if it no longer moves when increasing --lmax, --nmax, --kmax and --nodes. The option --check
# does it for --nodes. The closer to the real axis, the more nodes are needed, first in Lz.

using ArgParse, HDF5, Printf, StacKK

"Stop because of an incorrect option."
function fail(message)
    println(stderr, "Error: ", message)
    exit(1)
end

function parse_arguments(args)
    settings = ArgParseSettings(description = "Unstable modes of the Kuzmin-Kutuzov cluster")
    @add_arg_table! settings begin
        "--a"
        help = "scale parameter a"
        arg_type = Float64
        default = 0.9
        "--c"
        help = "scale parameter c"
        arg_type = Float64
        default = 0.1
        "--alpha"
        help = "rotation parameters, one or several"
        arg_type = Float64
        nargs = '+'
        default = [0.0]
        "--m"
        help = "azimuthal number"
        arg_type = Int
        default = 2
        "--re"
        help = "range of Re(ω) to search"
        arg_type = Float64
        nargs = 2
        default = [-0.15, 1.5]
        "--im"
        help = "range of Im(ω) to search, positive"
        arg_type = Float64
        nargs = 2
        default = [0.05, 0.7]
        "--nre"
        help = "number of samples in Re(ω), for --evaluation direct"
        arg_type = Int
        default = 16
        "--nim"
        help = "number of samples in Im(ω), for --evaluation direct"
        arg_type = Int
        default = 8
        "--lmax"
        help = "maximum harmonic number"
        arg_type = Int
        default = 10
        "--nmax"
        help = "maximum radial number"
        arg_type = Int
        default = 10
        "--kmax"
        help = "maximum resonance number"
        arg_type = Int
        default = 10
        "--nodes"
        help = "numbers of nodes in Ju, Jv and Lz (the last one is even)"
        arg_type = Int
        nargs = 3
        default = [16, 32, 64]
        "--nodes_scan"
        help = "numbers of nodes in Ju, Jv and Lz (the last one is even) to locate the modes, for --evaluation direct"
        arg_type = Int
        nargs = 3
        default = [8, 16, 32]
        "--tol"
        help = "accuracy of the search of the zeros"
        arg_type = Float64
        default = 1e-6
        "--evaluation"
        help = "matrix used to search the modes: rational (fit P/Q), aaa (fit by the AAA algorithm) or direct"
        arg_type = String
        default = "rational"
        "--nfit"
        help = "number of frequencies of the fit"
        arg_type = Int
        default = 40
        "--search"
        help = "from starting points: linear, newton, muller or secant. All at once, with a fit only: " *
               "determinant (zeros of a fit of the determinant) or contour (integral around the domain)"
        arg_type = String
        default = "linear"
        "--check"
        help = "compute the modes again with 1.5 times more nodes in each action"
        action = :store_true
        "--output"
        help = "HDF5 file in which to save the modes and their components over the basis"
        arg_type = String
        default = ""
    end
    args = parse_args(args, settings; as_symbols = true)
    args === nothing && exit()    # --help

    return args
end

"Action grid of the given numbers of nodes in `Ju`, `Jv` and `Lz`."
grid((nbJu, nbJv, nbLz)) = GaussLegendreGrid(; nbJu, nbJv, nbLz)

function main(arguments)
    args = parse_arguments(arguments)
    m = args[:m]
    @printf("Kuzmin-Kutuzov cluster, a = %g, c = %g (c/a = %.3f), m = %d\n", args[:a], args[:c], args[:c] / args[:a], m)
    abs(m) <= 1 && @warn "The calculation is made in an inertial frame: modes m = 0 and m = ±1 are approximate"

    params = NumericalParameters(kmax = args[:kmax])
    model, basis, modes = try
        model = KuzminKutuzov(a = args[:a], c = args[:c])
        basis = SpheroidalBasis(lmax = args[:lmax], mmax = abs(m), nmax = args[:nmax])
        modes = find_modes(model, basis, m; re = args[:re], im = args[:im], alpha = args[:alpha], grid = grid(args[:nodes]), params,
                           evaluation = Symbol(args[:evaluation]), search = Symbol(args[:search]), nfit = args[:nfit],
                           scan_grid = grid(args[:nodes_scan]), nre = args[:nre], nim = args[:nim], tol = args[:tol], verbose = true)
        model, basis, modes
    catch error    # incorrect value of an option
        error isa ArgumentError ? fail(error.msg) : rethrow()
    end
    if isempty(modes)
        println("\nNo mode found for Re(ω) in $(args[:re]) and Im(ω) in $(args[:im]).")
        return modes
    end

    shifts = fill(complex(NaN), length(modes))
    if args[:check]
        finer = 2 .* cld.(3 .* args[:nodes], 4)
        println("Checking the modes with $(join(finer, " × ")) nodes...")
        for (i, again) in enumerate(refine_modes(model, basis, m, modes; grid = grid(finer), params, tol = args[:tol], verbose = true))
            again === nothing || (shifts[i] = again.omega - modes[i].omega)
        end
    end

    println("\n  alpha   parity in z       Re(ω)      Im(ω)    |λ - 1|", args[:check] ? "   change with nodes" : "")
    for (mode, shift) in zip(modes, shifts)
        @printf("%7.3f   %-13s %10.5f %10.5f    %.0e", mode.alpha, mode.parity, reim(mode.omega)..., mode.residual)
        args[:check] && (isnan(shift) ? print("   not found again") : @printf("   %+.5f %+.5fi", reim(shift)...))
        println()
    end

    if !isempty(args[:output])
        elements = basis_elements(basis, m)
        h5open(args[:output], "w") do file
            write(file, "alpha", [mode.alpha for mode in modes])
            write(file, "omega", [mode.omega for mode in modes])
            write(file, "symmetric", [Int(mode.parity === :symmetric) for mode in modes])
            write(file, "l", first.(elements))
            write(file, "n", last.(elements))
            write(file, "components", stack(mode.components for mode in modes))    # [element, mode]
            args[:check] && write(file, "omega_check", [mode.omega for mode in modes] .+ shifts)
            for key in (:a, :c, :m, :lmax, :nmax, :kmax, :nodes)
                write_attribute(file, string(key), args[key])
            end
        end
        println("\nModes saved in ", args[:output])
    end
    return modes
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
