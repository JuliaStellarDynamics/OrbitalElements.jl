########################################################################
#
# Shared test utilities: checks on sets of points, known issues, points and potentials.
#
# Each check is evaluated on a set of points and reported as a single test on the maximal
# error, where
#     relative_error(x, y) = max_i |x_i - y_i| / max(1, |x_i|, |y_i|),
# i.e. `relative_error(x, y) ≤ tol` ⇔ `isapprox(x, y, atol=tol, rtol=tol)`.
# A point throwing an exception counts as an infinite error. Failing checks report their
# worst point. Set ENV["ORBITALELEMENTS_TEST_VERBOSE"] = "true" to report every check.
#
# Points are split into a regular domain and borders (e → 0 or 1, a → 0, ...), so that
# failures at the borders are identified as such.
#
# Known issues: each test file lists the checks known to fail at its beginning (see
# `register_known_issues!`). They are run as `@test_broken`.
#
########################################################################
using OrbitalElements
using Test

const VERBOSE_TESTS = get(ENV, "ORBITALELEMENTS_TEST_VERBOSE", "false") == "true"

########################################################################
# Known issues
########################################################################
# Brace expansion of the known issues labels: "x{a,b}y" → ["xay", "xby"]
function expand_braces(s::AbstractString)::Vector{String}
    m = match(r"\{([^{}]*)\}", s)
    isnothing(m) && return [String(s)]
    pre = SubString(s, 1, prevind(s, m.offset))
    post = SubString(s, m.offset + ncodeunits(m.match))
    return [x for alt in split(m.captures[1], ",") for x in expand_braces(pre * alt * post)]
end

known_issues_labels(issues) = [
    label for issue in issues for pattern in issue.checks for label in expand_braces(pattern)
]

# check label => known issue name
const KNOWN_FAILING_CHECKS = Dict{String,String}()
# labels of the checks which have been run
const CHECKS_RUN = Set{String}()

"""
    register_known_issues!(issues)

mark the checks of `issues` (vector of `(name, checks, ...)` named tuples, where `checks`
are check labels with brace expansion) as known to fail.
"""
function register_known_issues!(issues)
    for issue in issues, label in known_issues_labels([issue])
        KNOWN_FAILING_CHECKS[label] = issue.name
    end
end

"""
    test_known_issues_list(issues)

every check of `issues` has been run, and is listed once.
"""
function test_known_issues_list(issues)
    @testset "known issues list" begin
        listed = known_issues_labels(issues)
        @test allunique(listed)
        missing_checks = setdiff(listed, CHECKS_RUN)
        for label in missing_checks
            @info "Known issue check \"$label\" does not exist"
        end
        @test isempty(missing_checks)
    end
end

########################################################################
# Checks
########################################################################
function relative_error(x::Number, y::Number)::Float64
    x == y && return 0.0 # includes equal infinities
    (isfinite(x) && isfinite(y)) || return Inf
    return abs(x - y) / max(1.0, abs(x), abs(y))
end
relative_error(x, y)::Float64 = maximum(relative_error.(x, y))

"""
    test_max_error(errfun, points, tol, label)

single test that `errfun(point...) ≤ tol` for every point, broken if `label` is a known
issue (see `register_known_issues!`). `label` identifies the check: it must be unique.
"""
function test_max_error(errfun::Function, points, tol::Float64, label::String)
    label in CHECKS_RUN && error("Duplicate check label: $label")
    push!(CHECKS_RUN, label)
    known_issue = get(KNOWN_FAILING_CHECKS, label, nothing)
    maxerr, worst, nfail, exception = 0.0, first(points), 0, nothing
    for p in points
        err = try
            Float64(errfun(p...))
        catch exc
            exc isa InterruptException && rethrow()
            isnothing(exception) && (exception = (p, exc))
            Inf
        end
        isnan(err) && (err = Inf)
        nfail += err > tol
        if err > maxerr
            maxerr, worst = err, p
        end
    end
    passed = maxerr ≤ tol
    # Unexpected outcome: failure of a check not listed, or pass of a listed check.
    # Known failures are reported only in verbose mode.
    unexpected = passed != isnothing(known_issue)
    if VERBOSE_TESTS || unexpected
        msg = "$label: max error $maxerr (tol $tol) at $worst, " *
              "$nfail/$(length(points)) points above tol"
        if !isnothing(exception)
            msg *= ", first exception at $(exception[1]): " *
                   first(sprint(showerror, exception[2]), 200)
        end
        if !isnothing(known_issue)
            msg *= passed ? " — now passes: remove it from known issue \"$known_issue\"" :
                   " (known issue \"$known_issue\")"
        end
        @info msg
    end
    if isnothing(known_issue)
        @test maxerr ≤ tol
    else
        @test_broken maxerr ≤ tol
    end
end

"""
    finite_differences(f, x, y; h)

central finite differences of a (x,y) ↦ (f1,f2) mapping, with relative steps, in the
derivatives layout of the package: (∂f1/∂x, ∂f2/∂x, ∂f1/∂y, ∂f2/∂y).
"""
function finite_differences(f::Function, x::Float64, y::Float64; h::Float64=1.e-3)
    hx, hy = h * abs(x), h * abs(y)
    fxp, fxm = f(x + hx, y), f(x - hx, y)
    fyp, fym = f(x, y + hy), f(x, y - hy)
    return (
        (fxp[1] - fxm[1]) / (2hx), (fxp[2] - fxm[2]) / (2hx),
        (fyp[1] - fym[1]) / (2hy), (fyp[2] - fym[2]) / (2hy)
    )
end

# |det| of the jacobian matrix from the derivatives layout (f1, f2, ∂1x, ∂2x, ∂1y, ∂2y)
jacobian_from_derivatives(d) = abs(d[3] * d[6] - d[5] * d[4])

########################################################################
# Points
########################################################################
grid(xs, ys) = vec(collect(Iterators.product(xs, ys)))

# Semi-major axis and eccentricity (in units of the potential radial scale)
const aregular = 0.1:1.0:10.1
const aborder = 0.:0.01:0.1
const eregular = 0.1:0.1:0.9
const eborder = (0.:0.05:0.1..., 0.9:0.05:1.0...)
const ae_points = (
    regular = grid(aregular, eregular),
    eborders = grid(aregular, eborder),
    centre = vcat(grid(aborder, eregular), grid(aborder, eborder)),
)

########################################################################
# Potentials
########################################################################
default_params(model) = OrbitalParameters(rc=radial_scale(model))

# Potentials with analytic (or semi-analytic) and numerical versions
const analytic_potentials = [
    (
        name = "Isochrone",
        analytic = AnalyticIsochrone(), numerical = NumericalIsochrone(),
        analytic_params = default_params(AnalyticIsochrone()),
        numerical_params = default_params(NumericalIsochrone()),
    ),
    (
        name = "Plummer",
        analytic = SemiAnalyticPlummer(), numerical = NumericalPlummer(),
        # For semi-analytical computations (K.Tep's CARP-like), use an increased tolerance
        # on eccentricity to prevent wrong computations of the frequency ratio β close to
        # radial orbits.
        analytic_params = OrbitalParameters(rc=radial_scale(SemiAnalyticPlummer()), TOLECC=0.1),
        numerical_params = default_params(NumericalPlummer()),
    ),
]

# Potentials with numerical versions only
const numerical_potentials = [
    (name = "Hernquist", model = NumericalHernquist()),
    (name = "Mestel", model = MestelPotential()),
    (name = "TaperedMestel", model = TaperedMestel()),
]

# Every version of every potential: (label, model, params)
const all_potential_versions = [
    [
        (
            ("$(p.name) analytic", p.analytic, p.analytic_params),
            ("$(p.name) numerical", p.numerical, p.numerical_params),
        )[i] for p in analytic_potentials for i in 1:2
    ];
    [(p.name, p.model, default_params(p.model)) for p in numerical_potentials]
]
