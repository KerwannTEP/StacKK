# Build the documentation in docs/build/:
#
#   julia --project=docs -e 'using Pkg; Pkg.instantiate()'
#   julia --project=docs docs/make.jl

using Documenter
using StacKK

DocMeta.setdocmeta!(StacKK, :DocTestSetup, :(using StacKK); recursive = true)

# Functions which are not exported, but are part of the interface for users
const INTERFACE = [StacKK.coordinates, StacKK.staeckel_function, StacKK.staeckel_derivative,
                   StacKK.df_derivatives, StacKK.gravitational_constant, StacKK.central_potential,
                   StacKK.energy_scale, StacKK.action_scale,
                   StacKK.radial_force_term, StacKK.angular_force_term,
                   StacKK.OrbitFrequencies, StacKK.generate_gram_schmidt, Base.:+]
is_internal(object) = !(object in INTERFACE)

makedocs(;
    modules = [StacKK],
    sitename = "StacKK.jl",
    authors = "Kerwann Tep",
    repo = Remotes.GitHub("KerwannTEP", "StacKK.jl"),
    format = Documenter.HTML(;
        canonical = "https://KerwannTEP.github.io/StacKK.jl",
        prettyurls = get(ENV, "CI", "false") == "true",
        edit_link = "main"),
    pages = [
        "Home" => "index.md",
        "User guide" => "guide.md",
        "Other Stäckel models" => "models.md",
        "Theory and conventions" => "theory.md",
        "Biorthogonal basis" => "basis.md",
        "Reference" => ["Public interface" => "api.md", "Internal functions" => "internals.md"],
    ],
    checkdocs = :all)

deploydocs(; repo = "github.com/KerwannTEP/StacKK.jl", devbranch = "main")
