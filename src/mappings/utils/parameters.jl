

#####################################
# Default parameter values
#####################################
# recommendations for various default parameters:
const DEFAULT_TOLECC = 0.01
const DEFAULT_TOLA   = 0.1
const DEFAULT_EDGE   = 0.01
const DEFAULT_NINT   = 32
const DEFAULT_RC     = 1.
const DEFAULT_RMIN   = 0.
const DEFAULT_RMAX   = Inf
const DEFAULT_TOL    = 1.e-12
const DEFAULT_DA     = 1.e-5
const DEFAULT_DE     = 1.e-5
const DEFAULT_ITERMAX= 100


"""
    OrbitalParameters

Parameters of the numerical orbital computations (integrations, edge handling, numerical
derivatives and backward mappings). Create it with the keyword constructor
`OrbitalParameters(; kwargs...)`, where every field has a default value.

# Fields
- `rc::Float64 = 1.0`: radial scale of the system. Typically `radial_scale(model)`, to
  adapt the tolerances and searches below to the potential `model`.
- `rmin::Float64 = 0.0`, `rmax::Float64 = Inf`: range of radii considered. It bounds the
  frequencies of the resonance variables and the searches of the backward mappings.
- `EDGE::Float64 = 0.01`: anomaly distance to the pericentre and apocentre (`w = ±1`)
  under which the orbit integrands are interpolated.
- `TOLECC::Float64 = 0.01`: eccentricity tolerance. Within it of `e = 0` and `e = 1`,
  the mappings are interpolated.
- `TOLA::Float64 = 0.1`: semi-major axis tolerance. Under it (close to `a = 0`), the
  mappings are interpolated. Not rescaled by `rc`.
- `NINT::Int64 = 32`: number of integration steps for orbit-averaged quantities
  (frequencies, actions).
- `da::Float64 = 1e-5`, `de::Float64 = 1e-5`: steps of the numerical derivatives in
  semi-major axis and eccentricity.
- `ITERMAX::Int64 = 100`: maximal number of Newton-Raphson iterations of the backward
  mappings (e.g., frequencies or `(E,L)` to `(a,e)`).
- `invε::Float64 = 1e-12`: required accuracy of the backward mappings.

# Example
```julia
model = NumericalIsochrone()
params = OrbitalParameters(rc=radial_scale(model), NINT=64)
```
"""
struct OrbitalParameters

    rc::Float64       # radial scale of the system
    rmin::Float64     # the minimum radius considered for the system
    rmax::Float64     # the maximum radius considered for the system

    EDGE::Float64     # the guard against the edges of [-1,1] integration boundaries
    TOLECC::Float64   # the eccentricity tolerance
    # @IMPROVE: should be dimensionless semimajor axis !
    TOLA::Float64     # the semi-major axis tolerance 

    NINT::Int64       # step size number to compute orbit values (steps from pericentre to apocentre)

    da::Float64       # delta size in semi-major axis for numerical derivatives
    de::Float64       # delta size in eccentricity for numerical derivatives

    ITERMAX::Int64    # number of iterations to minimise inversions of frequency and (E,L) or (a,e)
    invε::Float64     # required accuracy on inversions
end

"""
    OrbitalParameters(; rc, rmin, rmax, EDGE, TOLECC, TOLA, NINT, da, de, ITERMAX, invε)

creates an [`OrbitalParameters`](@ref) structure. Every keyword argument is optional:
see [`OrbitalParameters`](@ref) for their meaning and default values.
"""
function OrbitalParameters(;
    rc::Float64=DEFAULT_RC,
    rmin::Float64=DEFAULT_RMIN,
    rmax::Float64=DEFAULT_RMAX,
    EDGE::Float64=DEFAULT_EDGE,
    TOLECC::Float64=DEFAULT_TOLECC,
    TOLA::Float64=DEFAULT_TOLA,
    NINT::Int64=DEFAULT_NINT,
    da::Float64=DEFAULT_DA,
    de::Float64=DEFAULT_DE,
    ITERMAX::Int64=DEFAULT_ITERMAX,
    invε::Float64=DEFAULT_TOL
)
    return OrbitalParameters(
        rc,
        rmin,
        rmax,
        EDGE,
        TOLECC,
        TOLA,
        NINT,
        da,
        de,
        ITERMAX,
        invε
    )
end
