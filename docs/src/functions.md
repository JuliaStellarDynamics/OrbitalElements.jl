# Potentials

## Abstract types
```@docs
Potential
TwoIntegralCentralPotential
TwoIntegralCentralCorePotential
TwoIntegralCentralCuspPotential
```

## Models
```@docs
IsochronePotential
AnalyticIsochrone
NumericalIsochrone
PlummerPotential
SemiAnalyticPlummer
NumericalPlummer
HernquistPotential
NumericalHernquist
MestelPotential
TaperedMestel
KuzminKutuzovPotential
AnalyticKuzminKutuzov
```

## Potential and derivatives
```@docs
ψ
dψ
d2ψ
```

## Scales
```@docs
frequency_scale
energy_scale
momentum_scale
radial_scale
```

---
# Parameters
```@docs
OrbitalParameters
```

---
# Changes of coordinates

Model-specific methods (e.g. the analytic expressions for [`AnalyticIsochrone`](@ref) or
[`SemiAnalyticPlummer`](@ref)) are listed together with the generic function.

## Pericentre and apocentre ``(r_p, r_a)``
```@docs
rpra_from_ae
ae_from_rpra
ae_to_rpra_jacobian
rpra_to_ae_jacobian
```

## Energy and angular momentum ``(E, L)``
```@docs
EL_from_ae
ae_from_EL
EL_from_ae_derivatives
ae_to_EL_jacobian
```

## Actions ``(J_r, L)``
```@docs
actions_from_ae
ae_from_actions
```

## Frequencies ``(\Omega_1, \Omega_2)``
```@docs
frequencies_from_ae
ae_from_frequencies
frequencies_from_ae_derivatives
ae_to_frequencies_jacobian
```

## Frequency ratios ``(\alpha, \beta)``
```@docs
αβ_from_ae
ae_from_αβ
αβ_from_ae_derivatives
ae_to_αβ_jacobian
αβ_from_frequencies
frequencies_from_αβ
αβ_from_frequencies_derivatives
frequencies_from_αβ_derivatives
αβ_to_frequencies_jacobian
frequencies_to_αβ_jacobian
```

## Anomaly and angles
```@docs
radius_from_anomaly
angles_gradient
```

---
# Resonances

## Resonance structure
```@docs
Resonance
resonance_number
frequency_extrema
v_boundaries
```

## Resonance variables ``(u, v)``
```@docs
αβ_from_uv
uv_from_αβ
uv_to_αβ_jacobian
v_from_vp
vp_from_v
v_from_vp_derivative
```

## Resonance lines
```@docs
actions_resonance_line
actions_resonance_line!
```
