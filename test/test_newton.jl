using Test
import Roots.newton,
    Roots.halley, Roots.superhalley, Roots.quadratic_inverse, Roots.chebyshev_like

@testset "Test Newton, Halley, Schroder methods" begin
    # find_zero calls
    @test find_zero((x -> x^2 - 2x - 1, x -> 2x - 2), 3.0, Roots.Newton()) ≈
          2.414213562373095
    @test find_zero((x -> x^2 - 2x - 1, x -> 2x - 2, x -> 2), 3.0, Roots.Halley()) ≈
          2.414213562373095
    @test find_zero((x -> x^2 - 2x - 1, x -> 2x - 2, x -> 2), 3.0, Roots.SuperHalley()) ≈
          2.414213562373095
    @test find_zero((x -> x^2 - 2x - 1, x -> 2x - 2, x -> 2), 3.0, Roots.ChebyshevLike()) ≈
          2.414213562373095
    @test find_zero(
        (x -> x^2 - 2x - 1, x -> 2x - 2, x -> 2),
        3.0,
        Roots.QuadraticInverse(),
    ) ≈ 2.414213562373095
    @test find_zero((x -> x^2 - 2x - 1, x -> 2x - 2, x -> 2), 3.0, Roots.Schroder()) ≈
          2.414213562373095

    ## test with Complex input
    @test real(find_zero((x -> x^3 - 1, x -> 3x^2), 1 + im, Roots.Newton())) ≈ 1.0
    @test real(find_zero((x -> x^3 - 1, x -> 3x^2), 1 + 10im, Roots.Newton())) ≈ (-1 / 2)

    fdf = x -> (sin(x), sin(x) / cos(x))  # (f, f/f')
    @test Roots.find_zero(fdf, 3.0, Roots.Newton()) ≈ π # uses find_zero
    Roots.newton(fdf, 3.0) ≈ π # uses simple

    fdfdf = x -> (sin(x), sin(x) / cos(x), -cos(x) / sin(x), sin(x) / cos(x))   # (f, f/f', f'/f'', f''/f''')
    @test Roots.find_zero(fdfdf, 3.0, Roots.Halley()) ≈ π

    # check that functions with multiple return values can work with other
    # methods
    for M in [
        Roots.Schroder(),
        Roots.Halley(),
        Roots.Newton(),
        Roots.Order1(),
        Roots.Order0(),
        Roots.QuadraticInverse(),
        Roots.SuperHalley(),
        Roots.ChebyshevLike(),
    ]
        @test Roots.find_zero(fdfdf, 3.0, M) ≈ π  # can pass function to others
    end

    for M in [Roots.Bisection(), Roots.A42(), Roots.AlefeldPotraShi()]
        @test Roots.find_zero(fdfdf, (3.0, 4.0), M) ≈ π  # can pass function to others
    end

    @test find_zero(
        x -> (x^2 - 2, (x^2 - 2) / 2x),
        1.0,
        Roots.Newton(),
        Roots.Bisection(),
    ) ≈ sqrt(2)

    # no duplicate function evaluations after unshortened steps (#531)
    xs = Float64[]
    f = x -> (push!(xs, x); (exp(x) - 2, (exp(x) - 2) / exp(x)))
    @test find_zero(f, 1.0, Roots.Newton(), Roots.ITP()) ≈ log(2)
    @test all(!iszero, diff(xs))

    # no extra evaluations compared to Newton alone (#557) when
    # - short Newton steps near the root would be lengthened past it (exp)
    # - the last Newton step crosses the root within the tolerance of Newton (x^2)
    for (g, x0, α) in (
        (x -> (exp(x) - 2, (exp(x) - 2) / exp(x)), 1.0, log(2)),
        (x -> (x^2 - 2, (x^2 - 2) / 2x), 3.0, sqrt(2)),
    )
        xs_hybrid, xs_newton = Float64[], Float64[]
        @test find_zero(x -> (push!(xs_hybrid, x); g(x)), x0, Roots.Newton(), Roots.ITP()) ≈ α
        @test find_zero(x -> (push!(xs_newton, x); g(x)), x0, Roots.Newton()) ≈ α
        @test length(xs_hybrid) == length(xs_newton)
    end

    # a step that rounds to zero away from a root does not stop the hybrid method,
    # e.g., after a wild initial guess (cf. Kahan, HP Journal, Dec. 1979, Fig. 7)
    M, N = Secant(), Roots.AlefeldPotraShi()
    @test find_zero(x -> x^3 - 2, (1e10, 2.0), M, N) ≈ cbrt(2)
    @test find_zero(x -> exp(x) - 2, (700.0, 5.0), M, N) ≈ log(2)

    # a far-off step without a sign change is not accepted as a zero by the
    # relative tolerance |f(x)| ≤ |x|⋅rtol before its size is limited
    f, fp = x -> 1 + atan(1e6x)^2, x -> 2atan(1e6x) * 1e6 / (1 + 1e12x^2) # no zero
    @test isnan(find_zero((f, fp), 1e-5, Roots.Newton(), Roots.ITP()))
    @test_throws Roots.ConvergenceFailed find_zero(f, 1e-5, Roots.Order0())

    # trace display when the bracketing method is never used
    tracks = Roots.Tracks()
    find_zero((x -> exp(x) - 2, exp), 1.0, Roots.Newton(), Roots.ITP(); tracks)
    @test occursin("Converged", sprint(Base.show, MIME("text/plain"), tracks))

    # quadratic vertex step of the hybrid method with multiple return values
    @test isnan(
        find_zero(
            (x -> x^4 - x + 1, x -> 4x^3 - 1),
            0.5,
            Roots.Newton(),
            Roots.Bisection(),
        ),
    )

    @test_throws Roots.ConvergenceFailed Roots.newton((x -> x^2 + 1, x -> 2x), 0)
end

@testset "bracketed Halley" begin
    x₀, x̃₀, α = 1.0, 1.1, 1.1673039782614187
    f(x) = x^5 - x - 1
    fp(x) = 5x^4 - 1
    fpp(x) = 20x^3

    for M in (Roots.BracketedHalley(), Roots.BracketedChebyshev())
        @test find_zero((f, fp, fpp), (1, 2), M) ≈ α
    end
end

@testset "Lith Boonkkamp IJzerman methods" begin
    x₀, x̃₀, α = 1.0, 1.1, 1.1673039782614187
    f(x, p=1) = x^5 - x - p
    fp(x) = 5x^4 - 1
    fpp(x) = 20x^3
    fppp(x) = 60x
    fpppp(x) = 60

    function fdf1(x, p=1)
        fx = f(x, p)
        ∂fx = fp(x)
        return fx, fx / ∂fx
    end

    function fdf2(x, p=1)
        fx = f(x, p)
        ∂fx = fp(x)
        ∂2fx = fpp(x)
        return fx, fx / ∂fx, ∂fx / ∂2fx
    end

    function fdf3(x, p=1)
        fx = f(x, p)
        ∂fx = fp(x)
        ∂2fx = fpp(x)
        ∂3fx = fppp(x)
        return fx, fx / ∂fx, ∂fx / ∂2fx, ∂2fx / ∂3fx
    end

    function fdf4(x, p=1)
        fx = f(x, p)
        ∂fx = fp(x)
        ∂2fx = fpp(x)
        ∂3fx = fppp(x)
        ∂4fx = fpppp(x)
        return fx, fx / ∂fx, ∂fx / ∂2fx, ∂2fx / ∂3fx, ∂3fx / ∂4fx
    end

    @test solve(ZeroProblem((f,), x₀), Roots.LithBoonkkampIJzerman(3, 0)) ≈ α
    @test solve(ZeroProblem(f, x₀), Roots.LithBoonkkampIJzerman(3, 0)) ≈ α
    @test solve(ZeroProblem((f,), x₀), Roots.LithBoonkkampIJzerman(4, 0)) ≈ α
    @test solve(ZeroProblem(f, x₀), Roots.LithBoonkkampIJzerman(4, 0)) ≈ α
    @test solve(ZeroProblem((f,), x₀), Roots.LithBoonkkampIJzerman(3, 0), 1) ≈ α
    @test solve(ZeroProblem(f, x₀), Roots.LithBoonkkampIJzerman(3, 0), 1) ≈ α

    @test solve(ZeroProblem((f, fp), x₀), Roots.LithBoonkkampIJzerman(2, 1)) ≈ α
    @test solve(ZeroProblem((f, fp), x₀), Roots.LithBoonkkampIJzerman(3, 1)) ≈ α
    @test solve(ZeroProblem(fdf1, x₀), Roots.LithBoonkkampIJzerman(2, 1)) ≈ α
    @test solve(ZeroProblem(fdf1, x₀), Roots.LithBoonkkampIJzerman(2, 1), 1) ≈ α

    @test solve(ZeroProblem((f, fp, fpp), x₀), Roots.LithBoonkkampIJzerman(1, 2)) ≈ α
    @test solve(ZeroProblem((f, fp, fpp), x₀), Roots.LithBoonkkampIJzerman(2, 2)) ≈ α
    @test solve(ZeroProblem(fdf2, x₀), Roots.LithBoonkkampIJzerman(1, 2)) ≈ α
    @test solve(ZeroProblem(fdf2, x₀), Roots.LithBoonkkampIJzerman(1, 2), 1) ≈ α

    @test solve(ZeroProblem((f, fp, fpp, fppp), x₀), Roots.LithBoonkkampIJzerman(1, 3)) ≈ α
    @test solve(ZeroProblem((f, fp, fpp, fppp), x₀), Roots.LithBoonkkampIJzerman(2, 3)) ≈ α
    @test solve(ZeroProblem(fdf3, x₀), Roots.LithBoonkkampIJzerman(1, 3)) ≈ α
    @test solve(ZeroProblem(fdf3, x₀), Roots.LithBoonkkampIJzerman(1, 3), 1) ≈ α

    @test solve(ZeroProblem(fdf4, x₀), Roots.LithBoonkkampIJzerman(1, 4)) ≈ α
    @test solve(ZeroProblem(fdf4, x₀), Roots.LithBoonkkampIJzerman(1, 4), 1) ≈ α

    @test solve(
        ZeroProblem((f, fp, fpp, fppp, fpppp), x₀),
        Roots.LithBoonkkampIJzerman(1, 4),
    ) ≈ α
    @test solve(
        ZeroProblem((f, fp, fpp, fppp, fpppp), x̃₀),
        Roots.LithBoonkkampIJzerman(2, 4),
    ) ≈ α # needs closer

    # bracketing
    @test solve(ZeroProblem((f, fp), (1, 2)), Roots.LithBoonkkampIJzermanBracket()) ≈ α
    @test solve(ZeroProblem(fdf1, (1, 2)), Roots.LithBoonkkampIJzermanBracket()) ≈ α
    @test solve(ZeroProblem(fdf1, (1, 2)), Roots.LithBoonkkampIJzermanBracket(), 1) ≈ α
end

@testset "Lith Boonkkamp IJzerman local order" begin
    # one step from points within h of the root should have error O(h^((1+D)S));
    # halving h should reduce the error by 2^((1+D)S)
    setprecision(BigFloat, 2048) do
        α = log(big(2))
        function err(S, D, h)
            xs = ntuple(i -> α + h * i, S)
            fs = map(x -> exp(x) - 2, xs)
            ds = ntuple(_ -> map(exp, xs), D)
            abs(Roots.lmm(Roots.LithBoonkkampIJzerman{S,D}(), xs, fs, ds...) - α)
        end
        h = big(1) / 10^6
        for (S, D) in ((1, 1), (1, 2), (1, 3), (1, 4), (1, 5), (1, 6),
                       (2, 1), (2, 2), (2, 3), (2, 4), (2, 5), (2, 6))
            @test log2(err(S, D, h) / err(S, D, h / 2)) ≈ (1 + D) * S atol = 0.1
        end
    end
end

@testset "f and x of different types" begin
    # Δs in ThukralB hold x-values
    f, fp, fpp = x -> Float32(sin(x)), x -> Float32(cos(x)), x -> -Float32(sin(x))
    @test find_zero((f, fp, fpp), 3.0, Roots.Thukral2B()) ≈ π atol = 1e-6
end

@testset "hybrid: zero bracketed by the initial step (#577)" begin
    # first Newton step goes from x = 1 (g(1) = 3) to x = -2 (g(-2) = -Inf)
    g(x) = x <= 0 ? -Inf : log(x) + 3
    dg(x) = x <= 0 ? NaN : 1 / x
    for N in (Roots.ITP(), Roots.Bisection())
        @test find_zero((g, dg), 1.0, Roots.Newton(), N) ≈ exp(-3)
        @test find_zero((x -> -g(x), x -> -dg(x)), 1.0, Roots.Newton(), N) ≈ exp(-3)
    end

    # with finite values, the bracket is used without another Newton step; the
    # derivative is only evaluated at the two points of the initial state
    xs = Float64[]
    h(x) = atan(x - 1)
    dh(x) = (push!(xs, x); 1 / (1 + (x - 1)^2))
    @test find_zero((h, dh), 3.0, Roots.Newton(), Roots.ITP()) ≈ 1
    @test length(xs) == 2
end
