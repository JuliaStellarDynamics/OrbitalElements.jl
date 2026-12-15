# Does not test :
#   - Kuzmin-Kutuzov potential

########################################################################
# Expected values for the default parameters (G = M = bc = 1, R0 = V0 = 1)
# For each function, pairs radius => expected value.
########################################################################
const isochrone_values = (
    ψ => (0. => -0.5, 1. => 1 - sqrt(2), Inf => 0.),
    dψ => (0. => 0., 1. => 3 / sqrt(2) - 2, Inf => 0.),
    d2ψ => (0. => 0.25, 1. => 6 - 17sqrt(2) / 4, Inf => 0.),
)
const plummer_values = (
    ψ => (0. => -1., 1. => -1 / sqrt(2), Inf => 0.),
    dψ => (0. => 0., 1. => sqrt(2) / 4, Inf => 0.),
    d2ψ => (0. => 1., 1. => -sqrt(2) / 8, Inf => 0.),
)
const hernquist_values = (
    ψ => (0. => -1., 1. => -0.5, Inf => 0.),
    dψ => (0. => 1., 1. => 0.25, Inf => 0.),
    d2ψ => (0. => -2., 1. => -0.25, Inf => 0.),
)
const mestel_values = (
    ψ => (0. => -Inf, 1. => 0., Inf => Inf),
    dψ => (0. => Inf, 1. => 1., Inf => 0.),
    d2ψ => (0. => -Inf, 1. => -1., Inf => 0.),
)
# Default taper ε0 = 1.e-5
const tapered_mestel_values = (
    ψ => (0. => -5log(10), 1. => 5.e-11, Inf => Inf),
    dψ => (0. => 0., 1. => 1., Inf => 0.),
    d2ψ => (0. => 1.e10, 1. => -1., Inf => 0.),
)

const spherical_scales = (
    frequency_scale => 1., energy_scale => -1., momentum_scale => 1., radial_scale => 1.
)
const plummer_scales = (
    frequency_scale => 2., energy_scale => -1., momentum_scale => 1., radial_scale => 1.
)
const mestel_scales = (
    frequency_scale => 1., energy_scale => 1., momentum_scale => 1., radial_scale => 1.
)

# Keyword arguments that must be rejected by the constructors
const GMbc_invalid = ((M=-1.,), (bc=0.,))
const R0V0_invalid = ((R0=0.,), (R0=-1.,), (V0=0.,), (V0=-1.,))

@testset "potentials" begin
    @testset "$family" for (family, constructors, invalid, values, scales, rtol) in [
        (
            "isochrone", (AnalyticIsochrone, NumericalIsochrone),
            GMbc_invalid, isochrone_values, spherical_scales, sqrt(eps(Float64))
        ),
        (
            "plummer", (SemiAnalyticPlummer, NumericalPlummer),
            GMbc_invalid, plummer_values, plummer_scales, sqrt(eps(Float64))
        ),
        (
            "hernquist", (NumericalHernquist,),
            GMbc_invalid, hernquist_values, spherical_scales, sqrt(eps(Float64))
        ),
        (
            "mestel", (MestelPotential,),
            R0V0_invalid, mestel_values, mestel_scales, sqrt(eps(Float64))
        ),
        (
            "tapered mestel", (TaperedMestel,),
            (R0V0_invalid..., (ε0=0.,), (ε0=-1.e-5,)), tapered_mestel_values, mestel_scales, 1.e-5
        ),
    ]
        @testset "$(nameof(constructor))" for constructor in constructors
            # Wrong model characteristic values
            for kwargs in invalid
                @test_throws DomainError constructor(; kwargs...)
            end
            model = constructor()
            # Potential and derivatives: negative radius, then expected values
            @testset "$(nameof(f))" for (f, expected) in values
                @test_throws DomainError f(-1., model)
                for (r, value) in expected
                    @test f(r, model) ≈ value rtol=rtol
                end
            end
            # Scale functions
            for (scale, value) in scales
                @test scale(model) ≈ value
            end
        end
    end
end
