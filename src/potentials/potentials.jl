#####################################
# Abstract types
#####################################
"""
Abstract type for the considered potential
"""
abstract type Potential end

"""
Abstract type for central potential, i.e. depending only on the radius r
(spherically symmetric 3d potential or razor-thin 2d disc).
"""
abstract type CentralPotential <: Potential end

"""
Abstract type for central potential with finite value in the center
"""
abstract type CentralCorePotential <: CentralPotential end

"""
Abstract type for central potential with infinite value in the center
"""
abstract type CentralCuspPotential <: CentralPotential end

#####################################
# Generic functions (not methods)
#####################################
"""
    ψ(r, model::CentralPotential)

Potential value for central potential `model` at radius `r`.
"""
function ψ(r::Number, model::CentralPotential)
    # ... [model specific implementation] ...
end

"""
    dψ(r, model::CentralPotential)

Potential derivative value for central potential `model` at radius `r`.
"""
function dψ(r::Number, model::CentralPotential)
    # ... [model specific implementation] ...
end

"""
    d2ψ(r, model::CentralPotential)

Potential second derivative for central potential `model` at radius `r`.
"""
function d2ψ(r::Number, model::CentralPotential)
    # ... [model specific implementation] ...
end

"""
    frequency_scale(model::CentralPotential)

Frequency scale associated to the potential `model`.
"""
function frequency_scale(model::CentralPotential)
    # ... [model specific implementation] ...
end

"""
    energy_scale(model::CentralPotential)

Energy scale associated to the potential `model`.
"""
function energy_scale(model::CentralPotential)
    # ... [model specific implementation] ...
end

"""
    momentum_scale(model::CentralPotential)

Angular momentum scale associated to the potential `model`.
"""
function momentum_scale(model::CentralPotential)
    # ... [model specific implementation] ...
end

"""
    radial_scale(model::CentralPotential)

Radial scale associated to the potential `model`.
"""
function radial_scale(model::CentralPotential)
    # ... [model specific implementation] ...
end

#####################################
# Include potentials
#####################################
include("isochrone.jl")
include("plummer.jl")
include("hernquist.jl")
include("mestelzang.jl")
