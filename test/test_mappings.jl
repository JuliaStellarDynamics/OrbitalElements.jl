########################################################################
#
# Mappings tests
#
# 1. Model independent mappings: (a,e) ↔ (rp,ra), v ↔ v'.
# 2. For every potential model, self-consistency of
#    - the constants of motion mappings: (a,e) ↔ (E,L), (Jr,L), (Ω1,Ω2), (α,β) round trips,
#      derivatives (vs finite differences), jacobians (vs |det| of the derivatives),
#      (α,β) ↔ (Ω1,Ω2) consistency;
#    - the resonant mappings: frequency extrema, (u,v) ↔ (α,β), resonance lines.
# 3. For potentials with an analytic version (isochrone, Plummer): analytic vs numerical.
#
# See testutils.jl for how checks are evaluated and reported. Resonant checks add the
# borders u = ±1 and ω = 0.
#
# Not tested here: anomalies and angles.
#
########################################################################
isdefined(@__MODULE__, :test_max_error) || include("testutils.jl")

########################################################################
# Known issues
#
# Checks known to fail, run as `@test_broken`. Each check is identified by its label
# (as printed when it fails; `{a,b}` expands to both alternatives).
# - To test a fix: remove the issue (or some of its checks) from this list.
# - A listed check that passes is reported as an "Unexpected Pass" error: remove it.
# - A listed check that does not exist (typo, renamed check) makes the suite fail.
########################################################################
const MAPPINGS_KNOWN_ISSUES = [
    (
        name = "small orbits borders",
        issue = "", # bug report URL
        summary = "Small orbits (a ≤ 0.1 rc): mappings fail at a = 0 and e = 0 or 1, wrong derivatives",
        details = """
            Round trips are accurate for 0 < a ≤ 0.1 and 0.1 ≤ e ≤ 0.9. They fail:
            - at a = 0: (E,L) = (ψ(0), 0) is not mapped back to a = 0 (numerical models, error
              up to 7e-3); non-finite values for the analytic isochrone (round trips through
              (E,L), frequencies, αβ, and the frequencies/αβ jacobians);
            - at e = 0 (actions, frequencies, αβ) and e = 0 or 1 ((E,L)): ~1e-3 for the numerical
              isochrone and Plummer, 4e-2 to 0.5 for semi-analytic Plummer ((0.04, 0.0)), 0.69
              for Hernquist ((0.01, 0.0)), 0.3 to 0.94 for tapered Mestel ((0.01, 0.0)).
            Analytic vs numerical derivatives/jacobians (both from the library finite
            differences, which are accurate on each function: the numerical functions are wrong):
            - for a < TOLA, EL_from_ae returns exact values at e = 0 and e = 1 (early return
              branches) but values interpolated in a for 0 < e < 1: E jumps (numerical
              isochrone, a = 0.01: -0.4999750 at e = 0, -0.4999655 at e = 1e-8), so that the
              e-derivatives at e = 0 and 1 are (jump)/de: ∂E/∂e = 0.95 at (0.01, 0.0) instead of 0;
            - for a < TOLA, the slopes of the a-interpolated (E,L) differ from the exact ones:
              Plummer ∂E/∂a off by 4% at (0.09, 0.7), ∂E/∂e by 50% at (0.03, 0.5). The interpolated
              values themselves are consistent with the backward mappings.""",
        checks = [
            "Isochrone analytic {EL,frequencies,αβ} backward [centre]",
            "Isochrone analytic {frequencies,αβ} jacobian [centre]",
            "Isochrone numerical {EL,actions,frequencies,αβ} backward [centre]",
            "Isochrone {EL,frequencies,αβ}_from_ae_derivatives [centre]",
            "Isochrone ae_to_{EL,frequencies,αβ}_jacobian [centre]",
            "Plummer analytic {actions,frequencies,αβ} backward [centre]",
            "Plummer numerical {EL,actions,frequencies,αβ} backward [centre]",
            "Plummer EL_from_ae_derivatives [centre]",
            "Plummer ae_to_EL_jacobian [centre]",
            "Hernquist {EL,actions} backward [centre]",
            "TaperedMestel EL backward [centre]",
            "TaperedMestel {frequencies,αβ} backward [{eborders,centre}]",
        ],
    ),
    (
        name = "isochrone radial",
        issue = "",
        summary = "Isochrone at e = 1: analytic jacobians infinite, numerical e-derivatives wrong",
        details = """
            Analytic: ae_to_frequencies_jacobian and ae_to_αβ_jacobian are Inf at e = 1 (chained
            through (E,L), singular at L = 0).
            Numerical: close to e = 1, the frequencies are interpolated in e; their values are
            accurate but not their slope: at (1.1, 1.0), ∂Ω2/∂e = -0.160 instead of -0.178 and
            ∂β/∂e = -0.136 instead of -0.177 (second order finite differences on each function
            give the same values: not due to the library finite differences).""",
        checks = [
            "Isochrone analytic {frequencies,αβ} jacobian [eborders]",
            "Isochrone {frequencies,αβ}_from_ae_derivatives [eborders]",
            "Isochrone ae_to_{frequencies,αβ}_jacobian [eborders]",
        ],
    ),
    (
        name = "plummer semi-analytic",
        issue = "",
        summary = "Semi-analytic Plummer: kink at e = 0.9 (TOLECC switch), inaccurate near e = 0 and 1",
        details = """
            Semi-analytic Plummer (TOLECC = 0.1) vs numerical:
            - at e = 0.9 = 1 - TOLECC, the semi-analytic frequencies have a kink (switch to the
              e-interpolation): at a = 10.1, ∂Ω1/∂e = -8.6e-5 below e = 0.9 and -3.7e-3 above. The
              library finite differences step into the interpolated side at e = 1 - tole
              (`_derivatives_points_ae` flips the step only for e < 1 - tole), so that the
              derivatives at e = 0.9 are those of the interpolation: ∂Ω1/∂e off by 1e-2 and ∂β/∂e
              by 0.12 at (10.1, 0.9), jacobians by up to 7e-4. The derivative from below matches
              the numerical Plummer;
            - close to e = 1: frequency derivatives off by 3e-2 at (1.1, 1.0) (slope of the
              e-interpolation, as for the isochrone);
            - round trips off by up to 8e-3 at e = 0 (actions, frequencies, αβ); actions and αβ
              off by 6e-3 at e = 0.95.""",
        checks = [
            "Plummer analytic {actions,frequencies,αβ} backward [eborders]",
            "Plummer {actions,αβ}_from_ae [eborders]",
            "Plummer {frequencies,αβ}_from_ae_derivatives [{regular,eborders}]",
            "Plummer ae_to_{frequencies,αβ}_jacobian [{regular,eborders}]",
        ],
    ),
    (
        name = "resonance boundaries",
        issue = "",
        summary = "Resonance v boundaries and lines differ between analytic and numerical versions",
        details = """
            Isochrone: v_boundaries wrong at u = ±1 (110/242 points, see @IMPROVE in
            boundaries.jl), resonance lines off by 2.5e-2 at ω = 0.
            Plummer: resonance lines off by 6e-2 (regular) and 0.65 (ω = 0), v_boundaries off by
            1.3e-5 (regular) and 6.5e-4 (u = ±1).""",
        checks = [
            "Isochrone {v_boundaries,actions_resonance_line} [borders]",
            "Plummer {v_boundaries,actions_resonance_line} [{regular,borders}]",
        ],
    ),
    (
        name = "cusps",
        issue = "",
        summary = "Cuspy models (Hernquist, Mestel): frequencies cannot be inverted, no Resonance",
        details = """
            Anything needing the circular frequencies at r = 0 throws
            `AssertionError: d2ψ unexpectedly negative`: (frequencies, αβ) → (a,e) and
            Resonance construction fail everywhere. Mestel (E,L) → (a,e) also fails in the
            regular domain (0.4 at (a,e) = (0.1, 0.9)).""",
        checks = [
            "{Hernquist,Mestel} {frequencies,αβ} backward [{regular,eborders,centre}]",
            "{Hernquist,Mestel} {frequencies,αβ} jacobian [centre]",
            "{Hernquist,Mestel} Resonance construction",
            "Mestel EL backward [{regular,eborders,centre}]",
            "Mestel EL jacobian [centre]",
        ],
    ),
    (
        name = "tapered mestel",
        issue = "",
        summary = "Tapered Mestel (ε0 = 1e-5): resonance line points not on the resonance",
        details = """
            The central frequency is huge (ωmax ≈ 1e5): some points returned by
            actions_resonance_line do not satisfy n⋅Ω = ω (error ~1), e.g. for n = (2, -3).
            (Its round trip failures at a ≤ 0.1, e = 0 are listed in "small orbits borders".)""",
        checks = [
            "TaperedMestel lines on resonance [{regular,borders}]",
        ],
    ),
]
register_known_issues!(MAPPINGS_KNOWN_ISSUES)

########################################################################
# Helpers
########################################################################
# Round trip error on (a,e). At the centre (a = 0), all eccentricities are the same orbit:
# only a can be recovered.
ae_error(aeback, a, e) = a == 0 ? relative_error(aeback[1], a) : relative_error(aeback, (a, e))

# The mappings switch to specific treatments (interpolations, expansions) for a < TOLA and
# e < TOLECC or e > 1 - TOLECC. Finite differences across these switches measure the
# (small) discontinuity, not the derivative: only use points away from them.
function away_from_switches(points, params; h::Float64=1.e-3)
    return filter(points) do (a, e)
        a * (1 - h) > params.TOLA && e * (1 - h) > params.TOLECC && e * (1 + h) < 1 - params.TOLECC
    end
end

########################################################################
# Points
########################################################################
# (a,e) points: see testutils.jl
# Resonances, resonant variable u and frequencies ω
const resonance_numbers = grid(-5:5, -5:5)
const u_points = (regular = -0.995:0.25:0.995, borders = (-1.0, 1.0))
const ω_points = (regular = -2.0:0.6:2.0, borders = (0.0,))
# fractions of the [vmin, vmax] interval
const v_fractions = (0.05, 0.5, 0.95)
# number of points along resonance lines
const Kv_lines = 10

########################################################################
# Mappings to test
########################################################################
# name, forward, backward, derivatives (or nothing), jacobian (or nothing)
const ae_mappings = (
    ("EL", EL_from_ae, ae_from_EL, EL_from_ae_derivatives, ae_to_EL_jacobian),
    ("actions", actions_from_ae, ae_from_actions, nothing, nothing),
    (
        "frequencies", frequencies_from_ae, ae_from_frequencies,
        frequencies_from_ae_derivatives, ae_to_frequencies_jacobian
    ),
    ("αβ", αβ_from_ae, ae_from_αβ, αβ_from_ae_derivatives, ae_to_αβ_jacobian),
)

# All (a,e) ↦ ... functions, compared between analytic and numerical versions
# (function, tolerance key)
const ae_functions = (
    (EL_from_ae, :mappings), (actions_from_ae, :mappings),
    (frequencies_from_ae, :mappings), (αβ_from_ae, :mappings),
    (EL_from_ae_derivatives, :derivatives), (frequencies_from_ae_derivatives, :derivatives),
    (αβ_from_ae_derivatives, :derivatives),
    (ae_to_EL_jacobian, :derivatives), (ae_to_frequencies_jacobian, :derivatives),
    (ae_to_αβ_jacobian, :derivatives),
)

########################################################################
# Self-consistency tests (any model)
########################################################################
"""
    test_constants_of_motion(name, model, params, tol)

round trips, derivatives and jacobians of the (a,e) ↔ constants of motion mappings.
"""
function test_constants_of_motion(name, model, params, tol)
    for (mapping, forward, backward, derivatives, jacobian) in ae_mappings
        @testset "$mapping" begin
            @testset "backward" begin
                for (set, points) in pairs(ae_points)
                    test_max_error(
                        (a, e) -> ae_error(
                            backward(forward(a, e, model, params)..., model, params), a, e
                        ),
                        points, tol.backward[set], "$name $mapping backward [$set]"
                    )
                end
            end
            isnothing(derivatives) && continue
            @testset "derivatives" begin
                # Values consistent with the mapping
                test_max_error(
                    (a, e) -> relative_error(
                        derivatives(a, e, model, params)[1:2], forward(a, e, model, params)
                    ),
                    ae_points.regular, tol.values, "$name $mapping derivatives values"
                )
                # Derivatives vs finite differences
                test_max_error(
                    (a, e) -> relative_error(
                        derivatives(a, e, model, params)[3:6],
                        finite_differences((x, y) -> forward(x, y, model, params), a, e)
                    ),
                    away_from_switches(ae_points.regular, params), tol.derivatives,
                    "$name $mapping derivatives"
                )
            end
            isnothing(jacobian) && continue
            @testset "jacobian" begin
                for (set, points) in pairs(ae_points)
                    test_max_error(
                        (a, e) -> relative_error(
                            jacobian(a, e, model, params),
                            jacobian_from_derivatives(derivatives(a, e, model, params))
                        ),
                        points, tol.jacobian, "$name $mapping jacobian [$set]"
                    )
                end
            end
        end
    end
    @testset "αβ ↔ frequencies" begin
        points = ae_points.regular
        αβ(a, e) = αβ_from_ae(a, e, model, params)
        Ω(a, e) = frequencies_from_ae(a, e, model, params)
        test_max_error(
            (a, e) -> relative_error(frequencies_from_αβ(αβ(a, e)..., model), Ω(a, e)),
            points, tol.values, "$name frequencies_from_αβ"
        )
        test_max_error(
            (a, e) -> relative_error(αβ_from_frequencies(Ω(a, e)..., model), αβ(a, e)),
            points, tol.values, "$name αβ_from_frequencies"
        )
        for (fun, derivatives, args) in (
            (frequencies_from_αβ, frequencies_from_αβ_derivatives, αβ),
            (αβ_from_frequencies, αβ_from_frequencies_derivatives, Ω),
        )
            test_max_error(
                (a, e) -> begin
                    x, y = args(a, e)
                    d = derivatives(x, y, model)
                    max(
                        relative_error(d[1:2], fun(x, y, model)),
                        relative_error(
                            d[3:6], finite_differences((p, q) -> fun(p, q, model), x, y)
                        )
                    )
                end,
                points, tol.derivatives, "$name $(nameof(derivatives))"
            )
        end
        # Jacobians: inverse of each other, |det| of the derivatives, chain rule
        test_max_error(
            (a, e) -> begin
                (α, β), (Ω1, Ω2) = αβ(a, e), Ω(a, e)
                Jαβ = αβ_to_frequencies_jacobian(α, β, model)
                JΩ = frequencies_to_αβ_jacobian(Ω1, Ω2, model)
                max(
                    relative_error(Jαβ * JΩ, 1.0),
                    relative_error(
                        Jαβ, jacobian_from_derivatives(frequencies_from_αβ_derivatives(α, β, model))
                    ),
                    relative_error(
                        JΩ, jacobian_from_derivatives(αβ_from_frequencies_derivatives(Ω1, Ω2, model))
                    ),
                    relative_error(
                        ae_to_frequencies_jacobian(a, e, model, params),
                        ae_to_αβ_jacobian(a, e, model, params) * Jαβ
                    )
                )
            end,
            points, tol.jacobian, "$name αβ ↔ frequencies jacobians"
        )
    end
end

"""
    test_resonant(name, model, params, tol)

frequency extrema, (u,v) ↔ (α,β) mapping and resonance lines.
"""
function test_resonant(name, model, params, tol)
    # (0,0) is degenerate: ωmin = ωmax, the u variable is undefined
    numbers = filter(n -> n != (0, 0), resonance_numbers)
    test_max_error(
        (n1, n2) -> resonance_number(Resonance(n1, n2, model, params)) == (n1, n2) ? 0.0 : Inf,
        numbers, 0.0, "$name Resonance construction"
    )
    resonances = try
        [Resonance(n1, n2, model, params) for (n1, n2) in numbers]
    catch
        return # Resonance construction failed: other resonant tests cannot run
    end
    @testset "frequency extrema" begin
        # n⋅Ω/Ω0 = n1 α + n2 α β is within [ωmin, ωmax] for every orbit
        test_max_error(
            (a, e) -> begin
                α, β = αβ_from_ae(a, e, model, params)
                maximum(resonances) do res
                    (n1, n2), (ωmin, ωmax) = res.number, res.frequency_extrema
                    ω = n1 * α + n2 * α * β
                    max(ωmin - ω, ω - ωmax, 0.0) / max(1.0, abs(ω))
                end
            end,
            ae_points.regular, tol.extrema, "$name frequency extrema bound n⋅Ω"
        )
    end
    @testset "(u,v) ↔ (α,β)" begin
        αmin, αmax = OrbitalElements.αminmax(model, params)
        h = 1.e-6
        points = [
            (res, u, t) for res in resonances for u in u_points.regular for t in v_fractions
        ]
        function uv_αβ(res, u, t)
            vmin, vmax = v_boundaries(u, res, model, params)
            v = vmin + t * (vmax - vmin)
            return v, αβ_from_uv(u, v, res)
        end
        test_max_error(
            (res, u, t) -> begin
                v, (α, β) = uv_αβ(res, u, t)
                ub, vb = uv_from_αβ(α, β, res)
                max(
                    relative_error((ub, vb), (u, v)),
                    relative_error(αβ_from_uv(ub, vb, res), (α, β))
                )
            end,
            points, tol.uv, "$name (u,v) ↔ (α,β) round trips"
        )
        # v_boundaries define the physical domain αmin ≤ α ≤ αmax, 1/2 ≤ β ≤ βc(α)
        test_max_error(
            (res, u, t) -> begin
                _, (α, β) = uv_αβ(res, u, t)
                βc = OrbitalElements._β_from_α_circular(α, model, params)
                max(αmin - α, α - αmax, 0.5 - β, β - βc, 0.0)
            end,
            points, 0.0, "$name (u,v) in physical domain"
        )
        test_max_error(
            (res, u, t) -> begin
                v, _ = uv_αβ(res, u, t)
                fd = finite_differences((x, y) -> αβ_from_uv(x, y, res), u, v; h=h)
                relative_error(
                    uv_to_αβ_jacobian(u, v, res), abs(fd[1] * fd[4] - fd[3] * fd[2])
                )
            end,
            points, tol.uv_jacobian, "$name uv_to_αβ_jacobian"
        )
    end
    @testset "lines" begin
        # In place and allocating versions agree
        res = first(resonances)
        line = zeros(2, Kv_lines)
        actions_resonance_line!(line, 0.1, res, model, params)
        @test line == actions_resonance_line(0.1, res, model, params; Kv=Kv_lines)
        # Every point (J,L) of the line is on the resonance n⋅Ω = ω
        for (set, ωs) in pairs(ω_points)
            test_max_error(
                (res, ω) -> begin
                    n1, n2 = res.number
                    line = actions_resonance_line(ω, res, model, params; Kv=Kv_lines)
                    err = 0.0
                    for (J, L) in eachcol(line)
                        (J == 0 && L == 0) && continue # no resonance at this ω
                        a, e = ae_from_actions(J, L, model, params)
                        Ω1, Ω2 = frequencies_from_ae(a, e, model, params)
                        err = max(err, relative_error(n1 * Ω1 + n2 * Ω2, ω))
                    end
                    err
                end,
                [(res, ω) for res in resonances for ω in ωs],
                tol.lines, "$name lines on resonance [$set]"
            )
        end
    end
end

########################################################################
# Analytic vs numerical tests
########################################################################
"""
    test_analytic_vs_numerical(name, ana, anaparams, num, numparams, tol)

compare all (a,e) mappings and the resonant boundaries/lines of analytic and numerical
versions of the same potential.
"""
function test_analytic_vs_numerical(name, ana, anaparams, num, numparams, tol)
    for (fun, key) in ae_functions
        @testset "$(nameof(fun))" begin
            for (set, points) in pairs(ae_points)
                test_max_error(
                    (a, e) -> relative_error(fun(a, e, ana, anaparams), fun(a, e, num, numparams)),
                    points, tol[key][set], "$name $(nameof(fun)) [$set]"
                )
            end
        end
    end
    @testset "resonant" begin
        resonances(n1, n2) = (Resonance(n1, n2, ana, anaparams), Resonance(n1, n2, num, numparams))
        test_max_error(
            (n1, n2) -> relative_error(frequency_extrema.(resonances(n1, n2))...),
            resonance_numbers, tol.extrema, "$name frequency_extrema"
        )
        for (set, us) in pairs(u_points)
            test_max_error(
                (n1, n2, u) -> begin
                    resana, resnum = resonances(n1, n2)
                    relative_error(
                        v_boundaries(u, resana, ana, anaparams),
                        v_boundaries(u, resnum, num, numparams)
                    )
                end,
                [(n1, n2, u) for (n1, n2) in resonance_numbers for u in us],
                tol.vboundaries, "$name v_boundaries [$set]"
            )
        end
        for (set, ωs) in pairs(ω_points)
            test_max_error(
                (n1, n2, ω) -> begin
                    resana, resnum = resonances(n1, n2)
                    relative_error(
                        actions_resonance_line(ω, resana, ana, anaparams; Kv=Kv_lines),
                        actions_resonance_line(ω, resnum, num, numparams; Kv=Kv_lines)
                    )
                end,
                [(n1, n2, ω) for (n1, n2) in resonance_numbers for ω in ωs],
                tol.lines, "$name actions_resonance_line [$set]"
            )
        end
    end
end

########################################################################
# Tolerances
########################################################################
const default_self_tol = (
    backward = (regular = 1.e-6, eborders = 1.e-3, centre = 1.e-3),
    values = 1.e-10,
    derivatives = 1.e-4,
    jacobian = 1.e-6,
    extrema = 1.e-10,
    uv = 1.e-12,
    uv_jacobian = 1.e-6,
    lines = 1.e-6,
)
const default_comparison_tol = (
    mappings = (regular = 1.e-6, eborders = 1.e-3, centre = 1.e-3),
    derivatives = (regular = 1.e-4, eborders = 1.e-2, centre = 1.e-2),
    extrema = 1.e-6,
    vboundaries = 1.e-5,
    lines = 1.e-3,
)

# Tolerances of the analytic vs numerical comparison (default_comparison_tol if not listed)
const comparison_tol = Dict(
    "Plummer" => merge(
        default_comparison_tol, (mappings = (regular = 1.e-3, eborders = 1.e-3, centre = 1.e-3),)
    ),
)

########################################################################
# Tests
########################################################################
@testset "mappings" begin
    @testset "model independent" begin
        @testset "(a,e) ↔ (rp,ra)" begin
            @test all(rpra_from_ae(1.0, 0.0) .≈ (1.0, 1.0))
            points = vcat(ae_points...)
            test_max_error(
                (a, e) -> relative_error(ae_from_rpra(rpra_from_ae(a, e)...), (a, e)),
                filter(p -> p[1] > 0, points), 1.e-12, "(a,e) ↔ (rp,ra) round trip"
            )
            test_max_error(
                (a, e) -> begin
                    rp, ra = rpra_from_ae(a, e)
                    fd = finite_differences(rpra_from_ae, a, e)
                    max(
                        relative_error(rpra_to_ae_jacobian(rp, ra) * ae_to_rpra_jacobian(a, e), 1.0),
                        relative_error(ae_to_rpra_jacobian(a, e), abs(fd[1] * fd[4] - fd[3] * fd[2]))
                    )
                end,
                ae_points.regular, 1.e-6, "(a,e) ↔ (rp,ra) jacobians"
            )
        end
        @testset "v ↔ v'" begin
            vmin, vmax = 0.3, 1.7
            points = grid(1:3, 0.05:0.1:0.95)
            test_max_error(
                (n, vp) -> begin
                    v, dvdvp = v_from_vp_derivative(vp, vmin, vmax; n=n)
                    fd = finite_differences(
                        (x, _) -> (v_from_vp(x, vmin, vmax; n=n), 0.0), vp, 1.0
                    )[1]
                    max(
                        relative_error(v, v_from_vp(vp, vmin, vmax; n=n)),
                        relative_error(vp_from_v(v, vmin, vmax; n=n), vp),
                        relative_error(dvdvp, fd) * 1.e-4 # finite differences accuracy
                    )
                end,
                points, 1.e-10, "v ↔ v'"
            )
        end
    end
    for (name, model, params) in all_potential_versions
        @testset "$name" begin
            @testset "constants of motion" begin
                test_constants_of_motion(name, model, params, default_self_tol)
            end
            @testset "resonant" begin
                test_resonant(name, model, params, default_self_tol)
            end
        end
    end
    for p in analytic_potentials
        @testset "$(p.name) analytic vs numerical" begin
            test_analytic_vs_numerical(
                p.name, p.analytic, p.analytic_params, p.numerical, p.numerical_params,
                get(comparison_tol, p.name, default_comparison_tol)
            )
        end
    end
    test_known_issues_list(MAPPINGS_KNOWN_ISSUES)
end
