
# OrbitalElements.jl

[![image](https://github.com/JuliaStellarDynamics/OrbitalElements.jl/actions/workflows/documentation.yml/badge.svg)](https://juliastellardynamics.github.io/OrbitalElements.jl/)
[![image](https://img.shields.io/badge/docs-dev-blue.svg)](https://juliastellardynamics.github.io/OrbitalElements.jl/dev/)
[![image](https://github.com/JuliaStellarDynamics/OrbitalElements.jl/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/JuliaStellarDynamics/OrbitalElements.jl/actions/workflows/ci.yml)
[![image](https://img.shields.io/badge/julia-stable-blue)](https://github.com/JuliaStellarDynamics/OrbitalElements.jl/actions/workflows/ci.yml)
[![codecov](https://codecov.io/gh/JuliaStellarDynamics/OrbitalElements.jl/branch/main/graph/badge.svg?token=TTEGFWZH7E)](https://codecov.io/gh/JuliaStellarDynamics/OrbitalElements.jl)
[![image](http://img.shields.io/badge/license-MIT-brightgreen.svg)](https://github.com/JuliaStellarDynamics/OrbitalElements.jl/blob/main/LICENSE)
[![DOI](https://img.shields.io/badge/DOI-10.1093%2Fmnras%2Fstae732-blue.svg)](https://doi.org/10.1093/mnras/stae732)

`OrbitalElements` is a Julia package providing high-precision mappings (and their Jacobians) between orbital constants of motion – semi-major axis and eccentricity, pericentre and apocentre, energy and angular momentum, actions, frequencies – in central potentials (spherical systems or razor-thin discs). It is tailored for linear response computations.

---
## Installation

[Install Julia](https://julialang.org/downloads/) (version 1.10 or later), then run
```
julia -e 'using Pkg; Pkg.add(url="https://github.com/JuliaStellarDynamics/OrbitalElements.jl.git")'
```

---
## Usage

```julia
using OrbitalElements

# Potential and parameters of the numerical computations
model = NumericalIsochrone()
params = OrbitalParameters(rc=radial_scale(model))

# Orbit given by its semi-major axis and eccentricity
a, e = 1.0, 0.5
E, L = EL_from_ae(a, e, model, params)            # energy and angular momentum
J, L = actions_from_ae(a, e, model, params)       # radial action and angular momentum
Ω1, Ω2 = frequencies_from_ae(a, e, model, params) # radial and azimuthal frequencies

# ... and back
a, e = ae_from_frequencies(Ω1, Ω2, model, params)
```

Every mapping comes with its inverse and, for most of them, with their derivatives and Jacobian.
The library ships with the isochrone, Plummer, Hernquist and Mestel (untapered and tapered) potentials. You can also define your own potential.

See the [documentation](https://juliastellardynamics.github.io/OrbitalElements.jl/) for the full list of mappings and their options.

---
## Examples

An introduction example is given in `examples/test_OrbitalElements.jl`. Run it from a clone of the repository
```
git clone https://github.com/JuliaStellarDynamics/OrbitalElements.jl.git
julia OrbitalElements.jl/examples/test_OrbitalElements.jl
```
or as a standalone file
```
wget https://raw.githubusercontent.com/JuliaStellarDynamics/OrbitalElements.jl/main/examples/test_OrbitalElements.jl
julia test_OrbitalElements.jl
```
It sets up its own environment (with `Plots` and `LaTeXStrings`, the first run takes a few minutes), leaving your other environments untouched, and saves two plots next to the script: the isochrone frequencies

![`Isochrone frequencies`](examples/IsochroneFrequencies_original.png)

and the errors of the frequency mappings.

![`Forward+backward errors`](examples/ForwardBackwardErrors_original.png)

A more complete, interactive example is given in the notebook [`examples/test_OrbitalElements.ipynb`](examples/test_OrbitalElements.ipynb) (requires [`IJulia`](https://github.com/JuliaLang/IJulia.jl)).

---
## Uninstall

```
julia -e 'using Pkg; Pkg.rm("OrbitalElements"); using Dates; Pkg.gc(collect_delay=Day(0))'
```
If you ran the example as a standalone file, also remove its environment: `rm -r ~/.julia/environments/OrbitalElementsExamples`.

---
## Citing

If you use `OrbitalElements` in your research, please cite [Petersen et al. (2024), MNRAS, 530, 4378](https://doi.org/10.1093/mnras/stae732), where the library is presented as part of the [`LinearResponse.jl`](https://github.com/JuliaStellarDynamics/LinearResponse.jl) framework:
```bibtex
@article{Petersen2024,
    author = {Petersen, Michael S. and Roule, Mathieu and Fouvry, Jean-Baptiste and Pichon, Christophe and Tep, Kerwann},
    title = {Predicting the linear response of self-gravitating stellar spheres and discs with LinearResponse.jl},
    journal = {Monthly Notices of the Royal Astronomical Society},
    volume = {530},
    number = {4},
    pages = {4378-4394},
    year = {2024},
    doi = {10.1093/mnras/stae732}
}
```

---
## Authors

Mathieu Roule -  [@MathieuRoule](https://github.com/MathieuRoule) - roule@iap.fr

Mike Petersen -  [@michael-petersen](https://github.com/michael-petersen) - michael.petersen@roe.ac.uk
