# Internal functions

```@meta
CurrentModule = StacKK
```

These functions are documented for those who wish to understand or modify the package. They may
change without notice.

## Models

```@autodocs
Modules = [StacKK]
Public = false
Filter = Main.is_internal
Pages = ["coordinates.jl", "models/interface.jl", "models/kuzmin_kutuzov.jl"]
```

## Orbits

```@autodocs
Modules = [StacKK]
Public = false
Filter = Main.is_internal
Pages = ["orbits/bisection.jl", "orbits/motion.jl", "orbits/meridional.jl", "orbits/actions.jl", "orbits/inversion.jl"]
```

## Basis

```@autodocs
Modules = [StacKK]
Public = false
Filter = Main.is_internal
Pages = ["basis/gram_schmidt.jl", "basis/orthogonalisation.jl", "basis/spheroidal_basis.jl"]
```

## Response matrix

```@autodocs
Modules = [StacKK]
Public = false
Filter = Main.is_internal
Pages = ["quadrature.jl", "response/grids.jl", "response/boundary.jl", "response/fourier.jl", "response/response_matrix.jl"]
```

## Modes

```@autodocs
Modules = [StacKK]
Public = false
Filter = Main.is_internal
Pages = ["modes/rational.jl", "modes/sources.jl", "modes/search.jl", "modes/find_modes.jl"]
```
