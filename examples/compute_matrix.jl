# Response matrix of the Kuzmin-Kutuzov cluster at one complex frequency, from the command line.
#
#   julia --project=examples --threads=auto examples/compute_matrix.jl --m 2 --nodes 16 32 64
#
# To distribute the calculation over N machines, run each with its own `--part i --nparts N`, and
# add up the matrices saved with `--output`. (The determinant of a single part is meaningless.)

using ArgParse, HDF5, StacKK

settings = ArgParseSettings(description = "Response matrix of the Kuzmin-Kutuzov cluster")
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
    help = "rotation parameter"
    arg_type = Float64
    default = 0.0
    "--re_omega"
    help = "real part of the frequency"
    arg_type = Float64
    default = -0.1
    "--im_omega"
    help = "imaginary part of the frequency"
    arg_type = Float64
    default = 0.08
    "--m"
    help = "azimuthal number"
    arg_type = Int
    default = 2
    "--lmax"
    help = "maximum harmonic number"
    arg_type = Int
    default = 3
    "--nmax"
    help = "maximum radial number"
    arg_type = Int
    default = 3
    "--radial"
    help = "radial functions of the basis, 'jacobi' (accurate) or 'monomial' (Tep et al. 2025)"
    arg_type = String
    default = "jacobi"
    "--kmax"
    help = "maximum resonance number"
    arg_type = Int
    default = 10
    "--grid"
    help = "sampling of the actions, 'gauss_legendre' or 'midpoint'"
    arg_type = String
    range_tester = in(("gauss_legendre", "midpoint"))
    default = "gauss_legendre"
    "--nodes"
    help = "numbers of nodes in Ju, Jv and Lz (the last one is even)"
    arg_type = Int
    nargs = 3
    default = [16, 32, 64]
    "--nbJ"
    help = "same number of nodes in each action (even), instead of --nodes"
    arg_type = Int
    default = 0
    "--nbt"
    help = "number of steps of the angular Fourier transforms"
    arg_type = Int
    default = 100
    "--nbu"
    help = "number of nodes of the integrals in u"
    arg_type = Int
    default = 100
    "--nbv"
    help = "number of nodes of the integrals in v"
    arg_type = Int
    default = 100
    "--integrands"
    help = "radial functions integrated along the orbits: 'shared' by all the harmonics (fast) or 'orthonormal'"
    arg_type = String
    range_tester = in(("shared", "orthonormal"))
    default = "shared"
    "--gram_schmidt"
    help = "deprecated: 'after' is now '--integrands shared', and 'before' is '--integrands orthonormal'"
    arg_type = String
    range_tester = in(("", "after", "before"))
    default = ""
    "--part"
    help = "part of the action grid to compute"
    arg_type = Int
    default = 1
    "--nparts"
    help = "number of parts of the action grid"
    arg_type = Int
    default = 1
    "--output"
    help = "HDF5 file in which to save A, B and C"
    arg_type = String
    default = ""
end
args = parse_args(settings; as_symbols = true)

model = KuzminKutuzov(; a = args[:a], c = args[:c])
basis = SpheroidalBasis(; lmax = args[:lmax], mmax = abs(args[:m]), nmax = args[:nmax],
                        radial = Symbol(args[:radial]))
params = NumericalParameters(; kmax = args[:kmax], nbt = args[:nbt], nbu = args[:nbu], nbv = args[:nbv])
Grid = args[:grid] == "midpoint" ? ActionGrid : GaussLegendreGrid
nbJu, nbJv, nbLz = args[:nbJ] > 0 ? fill(args[:nbJ], 3) : args[:nodes]
grid = Grid(; nbJu, nbJv, nbLz)

R = response_matrix(model, basis, args[:m], complex(args[:re_omega], args[:im_omega]);
                    grid, params, integrands = Symbol(args[:integrands]),
                    gram_schmidt = isempty(args[:gram_schmidt]) ? nothing : Symbol(args[:gram_schmidt]),
                    nodes = args[:part]:args[:nparts]:length(grid),
                    nodes2d = args[:part]:args[:nparts]:grid.nbJu*grid.nbJv)

display(total_matrix(R; alpha = args[:alpha]))
println("\ndet(I - M) = ", dielectric_determinant(R; alpha = args[:alpha]))

if !isempty(args[:output])
    h5open(args[:output], "w") do file
        write(file, "A", R.A)
        write(file, "B", R.B)
        write(file, "C", R.C)
    end
end
