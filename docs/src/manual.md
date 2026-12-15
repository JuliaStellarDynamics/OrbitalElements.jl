---
# Potentials

`OrbitalElements` ships with a handful of simple potential models for testing purposes. These are located in `src/potentials`: (1) the 3d Isochrone potential, (2) the 3d Plummer potential (also corresponds to the in-plane 2d Kuzmin-Toomre potential), (3) the 3d Hernquist potential, and (4) the 2d Mestel-Zang disc (untapered and tapered). Distribution functions are provided by the separate [`DistributionFunctions.jl`](https://github.com/JuliaStellarDynamics/DistributionFunctions.jl) package.

---
## Obtaining Orbital Frequencies

The principal use for `OrbitalElements` is to provide descriptions of orbits. This means
1. Conversion from (semimajor axis, eccentricity) to (pericentre, apocentre) to (energy, angular momentum), to coordinates aligned with resonance vectors.
2. Additional support for actions and angles.

`frequencies_from_ae(a,e,model,params)` will compute frequencies (Ω₁,Ω₂) given a potential model, for an orbit described by semimajor axis and eccentricity.

---
## Obtaining resonant coordinates
`UVFromαβ(α,β,n₁,n₂,ωmin,ωmax)` will compute the resonant mappings (u,v) for a given frequency pair (α,β), resonance vector (n₁,n₂), and frequency limits.