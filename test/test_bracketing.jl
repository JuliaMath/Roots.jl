using Roots
using Test
using Printf

## testing bracketing methods
## Originally by John Travers
#
#
## This set of tests is very useful for benchmarking the number of function
## calls, failures, and max errors for the various bracketing methods.
## Table 1 from TOMS748 by Alefeld, Potra, Shi

mutable struct Func
    name::Symbol
    val::Function
    bracket::Function
    params::Vector{Any}
end
function show(io::IO, f::Func)
    @printf io "Func(%s)" f.name
end

## Construct a function object, and check root brackets
macro Func(name)
    @gensym f p b
    esc(quote
        $f = Func($name, val, bracket, params)
        for $p in params
            $b = bracket($p)
            @assert val($p, $b[1]) * $f.val($p, $b[2]) < 0 "Invalid bracket"
        end
        push!(known_functions, $f)
        $f
    end)
end

known_functions = Func[]

## This set of tests is very useful for benchmarking the number of function
## calls, failures, and max errors for the various bracketing methods.

## Table 1 from TOMS748 by Alefeld, Potra, Shi

func1 = let
    val = (_, x) -> sin(x) - x / 2
    bracket(_) = [0.5pi, pi]
    params = [()]
    @Func :func1
end

func2 = let
    val = (n, x) -> -2 * sum([(2i - 5)^2 / (x - i * i)^3 for i in 1:20])
    bracket(n) = [n^2 + 1e-9, (n + 1)^2 - 1e-9]
    params = 1:10
    @Func :func2
end

func3 = let
    val = (p, x) -> p[1] * x * exp(p[2] * x)
    bracket(p) = [-9.0, 31.0]
    params = [(-40.0, -1.0), (-100.0, -2.0), (-200.0, -3.0)]
    @Func :func3
end

func4 = let
    val = (p, x) -> x^p[2] - p[1]
    bracket(p) = p[3]
    params = Tuple{Float64,Float64,Vector{Float64}}[]
    for a_ in [0.2, 1.0], n in 4:2:12
        push!(params, (a_, n, [0.0, 5.0]))
    end
    for n in 8:2:14
        push!(params, (1.0, n, [-0.95, 4.05]))
    end
    @Func :func4
end

func5 = let
    val = (p, x) -> sin(x) - 0.5
    bracket(p) = [0.0, 1.5]
    params = [()]
    @Func :func5
end

func6 = let
    val = (n, x) -> 2x * exp(-n) - 2exp(-n * x) + 1.0
    bracket(n) = [0.0, 1.0]
    params = vcat(1:5, 20:20:100)
    @Func :func6
end

func7 = let
    val = (n, x) -> (1 + (1 - n)^2) * x - (1 - n * x)^2
    bracket(n) = [0.0, 1.0]
    params = [5.0, 10.0, 20.0]
    @Func :func7
end

func8 = let
    val = (n, x) -> x^2 - (1 - x)^n
    bracket(n) = [0.0, 1.0]
    params = [2.0, 5.0, 10.0, 15.0, 20.0]
    @Func :func8
end

func9 = let
    val = (n, x) -> (1 + (1 - n)^4) * x - (1 - n * x)^4
    bracket(n) = [0.0, 1.0]
    params = [1.0, 2.0, 4.0, 5.0, 8.0, 15.0, 20.0]
    @Func :func9
end

func10 = let
    val = (n, x) -> exp(-n * x) * (x - 1) + x^n
    bracket(n) = [0.0, 1.0]
    params = [1, 5, 10, 15, 20]
    @Func :func10
end

func11 = let
    val = (n, x) -> (n * x - 1) / ((n - 1) * x)
    bracket(n) = [0.01, 1.0]
    params = [2, 5, 15, 20]
    @Func :func11
end

func12 = let
    val = (n, x) -> x^(1 / n) - n^(1 / n)
    bracket(n) = [1.0, 100.0]
    params = vcat(2:6, 7:2:33)
    @Func :func12
end

func13 = let
    val = (n, x) -> x == 0.0 ? 0.0 : x / exp(1 / (x * x))
    bracket(n) = [-1.0, 4.0]
    params = [()]
    @Func :func13
end

func14 = let
    val = (n, x) -> x >= 0 ? n / 20 * (x / 1.5 + sin(x) - 1) : -n / 20
    bracket(n) = [-1e4, 0.5pi]
    params = 1:40
    @Func :func14
end

func15 = let
    val = (n, x) -> begin
        if x > 2e-3 / (1 + n)
            exp(1) - 1.859
        elseif x < 0
            -0.859
        else
            exp(0.5e3(n + 1)x) - 1.859
        end
    end
    bracket(n) = [-1e4, 1e-4]
    params = vcat(20:40, 100:100:1000)
    @Func :func15
end

mutable struct MethodResults
    name
    evalcount::Int
    maxresidual::Float64
    failures::Vector{Tuple{Func,Int}}
end
MethodResults() = MethodResults(nothing, 0, 0.0, Tuple{Func,Int}[])
show(io::IO, results::MethodResults) = print(
    io,
    "MethodResults($(results.name), evalcount=$(results.evalcount), numfailures=$(length(results.failures)), maxresidual=$(results.maxresidual))",
)

## Run a method on all known functions.
function run_tests(method; verbose=false, trace=false, name=nothing, abandon=false)
    results = MethodResults()
    results.name = name
    for f in known_functions
        for i in 1:length(f.params)
            p = f.params[i]
            evalcount = 0
            function feval(x)
                evalcount += 1
                result = f.val(p, x)
                trace && @printf "%s[%d]: %s ⇒ %s\n" f i x result
                result
            end
            result, residual = nothing, nothing
            try
                result = method(feval, f.bracket(p))
                isnan(result) && error("NaN")
                residual = f.val(p, result)
                verbose &&
                    @printf "%s[%d] ⇒ %d / %s, residual %.5e\n" f i evalcount result residual
            catch ex
                verbose && @printf "%s[%d] ⇒ FAILED: %s\n" f i ex
                push!(results.failures, (f, i))
                abandon && rethrow(ex)
            end
            results.evalcount += evalcount
            ## Some functions might return non-real values on failures
            if isa(result, AbstractFloat) &&
               isa(residual, AbstractFloat) &&
               isfinite(residual)
                results.maxresidual = max(results.maxresidual, abs(residual))
            end
        end
    end
    results
end

## Run a method on all known functions.
function run_test(f, M; verbose=false, trace=false, name=nothing, abandon=false, kwargs...)
    d = DataFrame(
        i=Int[],
        cnt=Int[],
        steps=Int[],
        Δ=Float64[],
        residual=Float64[],
        result=Float64[],
    )
    for (i, p) in enumerate(f.params)
        evalcount = 0
        function feval(x)
            evalcount += 1
            result = f.val(p, x)
            result
        end
        result, residual = nothing, nothing
        l = Roots.Tracks()
        try
            result = find_zero(feval, f.bracket(p), M; tracks=l, kwargs...)
            isnan(result) && error("NaN")
            residual = f.val(p, result)
        catch ex
            result = NaN
            residual = NaN
        end
        𝑀 = nameof(typeof(M))
        _, abₛ = get(l.h, 𝑀)
        Δ = isempty(abₛ) ? NaN : -(abₛ[end]...)
        push!(d, (i=i, cnt=evalcount, steps=l.steps, Δ=Δ, residual=residual, result=result))
    end
    d
end

function get_stats(M; kwargs...)
    d = DataFrame(
        fn=Int[],
        i=Int[],
        cnt=Int[],
        steps=Int[],
        Δ=Float64[],
        residual=Float64[],
        result=Float64[],
    )
    for (j, fn) in enumerate(known_functions)
        dⱼ = run_test(fn, M; kwargs...)
        dⱼ.fn .= j
        append!(d, dⱼ)
    end
    d = transform(d, 5:7 => ByRow((Δ, ϵ, a) -> min(abs(a)^(-1) * abs(Δ), abs(ϵ))) => :min)
end

# used to test BracketedHalley
# function rt(f, M)
#     for i in 1:length(f.params)
#         p = f.params[i]
#         fn = x ->f.val(p,x)
#         try
#             x = find_zero((fn, fn', fn''), f.bracket(p), M)#; atol=0.0, rtol=0.0)
#                    @show x, fn(x)
#         catch err
#             @show :err
#         end
#     end
# end

@testset "bracketing methods" begin
    Ms = (
        Roots.A42(),
        Roots.AlefeldPotraShi(),
        Roots.Chandrupatla(),
        Roots.Bisection(),
        Roots.ModAB(),
        Roots.Brent(),
        Roots.Ridders(),
        Roots.ITP(),
        [Roots.FalsePosition(i) for i in 1:12]...,
        [
            Roots.RegulaFalsi(m) for
            m in (:Illinois, :Pegasus, :AndersonBjork, :Ford3, :Ford4)
        ]...,
    )

    ## Test for failures, ideally all of these would be 0
    ## test for residual, ideally small
    ## test for evaluation counts, ideally not so low for these problems
    results = [run_tests((f, b) -> find_zero(f, b, M), name="$M") for M in Ms]
    failures = [length(result.failures) for result in results]
    residuals = [result.maxresidual for result in results]
    cnts = [result.evalcount for result in results]

    @test maximum(failures) == 0
    @test maximum(residuals) <= 5e-14
    @test avg(cnts) <= 4000

    ## issue 412 check for bracket in bracketing methods
    for M in Ms
        @test_throws ArgumentError find_zero(x -> x - 1, (-3, 0), M)
        @test_throws ArgumentError find_zero(x -> 1 + x^2, (10, 20), M)
    end
end

## Some tests for FalsePosition methods
@testset "FalsePosition" begin
    galadino_probs = [
        (x -> x^3 - 1, [0.5, 1.5]),
        (x -> x^2 * (x^2 / 3 + sqrt(2) * sin(x)) - sqrt(3) / 18, [0.1, 1]),
        (x -> 11x^11 - 1, [0.1, 1]),
        (x -> x^3 + 1, [-1.8, 0]),
        (x -> x^3 - 2x - 5, [2.0, 3]),
        ((x, n=5) -> 2x * exp(-n) + 1 - 2exp(-n * x), [0, 1]),
        ((x, n=10) -> 2x * exp(-n) + 1 - 2exp(-n * x), [0, 1]),
        ((x, n=20) -> 2x * exp(-n) + 1 - 2exp(-n * x), [0, 1]),
        ((x, n=5) -> (1 + (1 - n)^2) * x^2 - (1 - n * x)^2, [0, 1]),
        ((x, n=10) -> (1 + (1 - n)^2) * x^2 - (1 - n * x)^2, [0, 1]),
        ((x, n=20) -> (1 + (1 - n)^2) * x^2 - (1 - n * x)^2, [0, 1]),
        ((x, n=5) -> x^2 - (1 - x)^n, [0, 1]),
        ((x, n=10) -> x^2 - (1 - x)^n, [0, 1]),
        ((x, n=20) -> x^2 - (1 - x)^n, [0, 1]),
        ((x, n=5) -> (1 + (1 - n)^4) * x - (1 - n * x)^4, [0, 1]),
        ((x, n=10) -> (1 + (1 - n)^4) * x - (1 - n * x)^4, [0, 1]),
        ((x, n=20) -> (1 + (1 - n)^4) * x - (1 - n * x)^4, [0, 1]),
        ((x, n=5) -> exp(-n * x) * (x - 1) + x^n, [0, 1]),
        ((x, n=10) -> exp(-n * x) * (x - 1) + x^n, [0, 1]),
        ((x, n=20) -> exp(-n * x) * (x - 1) + x^n, [0, 1]),
        ((x, n=5) -> x^2 + sin(x / n) - 1 / 4, [0, 1]),
        ((x, n=10) -> x^2 + sin(x / n) - 1 / 4, [0, 1]),
        ((x, n=20) -> x^2 + sin(x / n) - 1 / 4, [0, 1]),
    ]

    for (no, (fn_, ab)) in enumerate(galadino_probs)
        for i in vcat(1, 3:12) # issue with 2 not converging
            M = FalsePosition(i)
            g = Cnt(fn_)
            x0_ = find_zero(g, ab, M)
            @test abs(fn_(x0_)) <= 1e-7
            @test g.cnt <= 60
        end
    end
    for (fn_, ab) in galadino_probs
        Ms = [
            Roots.RegulaFalsi(m) for
            m in (:Illinois, :Pegasus, :AndersonBjork, :Ford3, :Ford4)
        ]
        for M in Ms
            g = Cnt(fn_)
            x0_ = find_zero(g, ab, M)
            @test abs(fn_(x0_)) <= 1e-14
            @test g.cnt <= 60
        end
    end

    # convergence must use f(a), not the scaled value used to interpolate
    fn_ = x -> 1 - (1 - x)^6 - 0.99
    Ms = [
        [FalsePosition(i) for i in 1:12]...,
        [Roots.RegulaFalsi(m) for m in Roots._regula_falsi_names]...,
    ]
    for M in Ms
        x0_ = find_zero(fn_, (0.2, 1.0), M; atol=1e-3, xatol=1e-6)
        @test abs(fn_(x0_)) <= 1e-3
    end

    for M in Ms
        # zero at an endpoint
        @test find_zero(x -> x - 1.0, (1.0, 2.0), M) == 1.0
        @test find_zero(x -> x - 2.0, (1.0, 2.0), M) == 2.0

        # `x` and `f(x)` have different types
        x0_ = find_zero(x -> x^2 - 2.0, (1.0f0, 2.0f0), M)
        @test x0_ isa Float32
        @test x0_ ≈ sqrt(2.0f0)
    end
end

@testset "Bracketing edge cases" begin
    Ms = (Bisection(), Roots.A42(), Roots.AlefeldPotraShi())

    # Endpoints can be infinite
    for M in Ms
        @test find_zero(sign, (-Inf, Inf), M) ≈ 0 atol = 1e-16
    end

    # Function can be infinite for Bisection and Float64
    @test @inferred(find_zero(x -> Inf * sign(x - pi), (-Inf, Inf), Bisection())) ≈ pi

    # finds discontinuities, not necessarily zeros
    f = (x, p=0.0) -> 1 / (x - p) #avoid issue with `0` being identified by `_middle`
    for M in Ms
        @test find_zero(f, (-1, 1), M, p=eps()) ≈ eps() atol = 2eps()
    end

    @test iszero(@inferred(find_zero(f, (-1, 1), Roots.Bisection()))) # too fiddly to get zero, might get eps(0.0)
    # XXX changes with relaxed tolerance (adding non-zero xatol)
    #@test_throws Roots.ConvergenceFailed find_zero(f, (-1, 1), Roots.A42())
    #@test_throws Roots.ConvergenceFailed find_zero(f, (-1, 1), Roots.AlefeldPotraShi())

    # subnormals should still be okay

    α = nextfloat(nextfloat(0.0))
    f = x -> x - α
    for M in (Bisection(),) #Ms XXX NOT A42, AlefeldPotraShi with xatol !==0
        @test find_zero(f, (-1, 1), M) == α
    end

    # with NaN, not Inf
    f = x -> abs(x) / x
    for M in Ms
        @test find_zero(f, (-1, 1), M) ≈ 0 atol = eps()
    end

    # points are not evaluated outside boundary; issue #233
    a, b = -1, 1
    f = x -> abs(x) > 1 ? error("out of bounds") : 1.0 - x
    for M in Ms
        @test find_zero(f, (a, b), M) ≈ 1
    end

    f = x -> abs(x) > 1 ? error("out of bounds") : prevfloat(1.0) - x
    for M in Ms
        @test find_zero(f, (a, b), M) ≈ 1
    end

    # check if fa*fb ≥ 0
    for M in (
        Roots.Bisection(),
        Roots.A42(),
        Roots.AlefeldPotraShi(),
        Roots.Brent(),
        Roots.Ridders(),
        Roots.Chandrupatla(),
        Roots.ITP(),
        Roots.FalsePosition(),
    )
        x = find_zero(x -> sin(x), (0, 1))
        @test iszero(x)
        @test_throws ArgumentError find_zero(x -> sin(x), (2, 3)) # no bracket
    end

    # last bit of accuracy, when close issue #368
    @test find_zero(x -> sinpi(-1 / 40 + x / 40) + 1 - x, (0, 2), A42()) == 1.0

    # sloppy bug using isfinite (#373)
    f = x -> 1 - x / (x - 1)^2
    xleft = 1 + eps(BigFloat)
    xright = 3 * xleft
    x = find_zero(f, (xleft, xright))
    @test abs(f(x)) <= 2eps(BigFloat)

    # simple a42()
    m = run_tests(Roots.a42)
    VERSION >= v"1.6" && @test isempty(m.failures)
    @test m.evalcount <= 3000 # paper says 2884, this has 2877

    # ITP: step rounded to an endpoint of a wide bracket
    let y = 1.990066234815331
        x = find_zero(x -> 1e5 * min(x, 1000.0) - y, (0.0, 2000.0), Roots.ITP())
        @test x ≈ y / 1e5 rtol = 4eps()
    end

    # ITP: zero much smaller than the initial bracket needs more than 60 steps
    for y in (0.01, 0.02521155961431425)
        x = find_zero(x -> (x / 100)^0.2 - y, (0.0, 1e9), Roots.ITP())
        @test x ≈ 100 * y^5 rtol = 1e-14
    end

    # ITP: default κ₁ is scaled by the width of the initial bracket (#566)
    for λ in (2.0^-20, 1.0, 2.0^20)
        g = Cnt(x -> (x / λ)^3 - 2)
        x = find_zero(g, (λ, 2λ), Roots.ITP())
        h = Cnt(x -> x^3 - 2)
        x₁ = find_zero(h, (1.0, 2.0), Roots.ITP())
        @test x == λ * x₁ && g.cnt == h.cnt
        @test x == find_zero(g, (λ, 2λ), Roots.ITP(; κ₁=0.2 / λ))
    end
    let g = Cnt(x -> 0.01 * x - 0.7)
        @test find_zero(g, (0.0, 1e4), Roots.ITP()) ≈ 70
        @test g.cnt <= 12
    end
    @test Roots.ITP(; κ₁=0.2).κ₁ == 0.2 # no scaling if specified
    @test_throws ArgumentError Roots.ITP(; κ₁=-1)

    # ITP: stops at adjacent floating-point numbers if the tolerances are smaller than their distance
    let x = find_zero(x -> x^2 - 2, (1.0, 2.0), Roots.ITP(); xatol=1e-30, xrtol=0.0)
        @test x ≈ sqrt(2) rtol = eps()
    end

    # ITP, ModAB: with zero `xatol` and `xrtol`, stop at adjacent floating-point numbers (#572)
    for (f, ab) in (
        (x -> (x >= 1234.5 ? 2.0 : 0.0) - 1.0, (0.0, 1e6)),
        (x -> 1e5 * max(x - 1000.0, 0.0) - 1.990066234815331, (0.0, 2000.0)),
    )
        x₀ = find_zero(f, ab, Bisection())
        for M in (Roots.ITP(), Roots.ModAB())
            x = find_zero(f, ab, M; xatol=0.0, xrtol=0.0)
            @test prevfloat(x₀) ≤ x ≤ nextfloat(x₀)
            @test f(prevfloat(x)) * f(x) < 0 || f(x) * f(nextfloat(x)) < 0
        end
    end
end

@testset "ModAB" begin
    evals(f, ab; kwargs...) = begin
        g = Cnt(f)
        x = find_zero(g, ab, Roots.ModAB(); kwargs...)
        x, g.cnt
    end

    # secant step rounded to an endpoint should not be evaluated again (#567)
    for y in exp10.(range(-1, 20, length=2000))
        x₀ = 10 * log1p(10y)
        x, n = evals(x -> 0.1 * expm1(0.1 * x) - y, (0.9x₀, 1.2x₀); atol=0.0, rtol=0.0)
        @test x ≈ x₀ rtol = 1e-12
        @test n <= 20
    end

    # fast convergence is not interrupted by a switch to bisection
    for n in func15.params
        @test last(evals(x -> func15.val(n, x), Tuple(func15.bracket(n)))) <= 45
    end

    # bounded number of steps for difficult problems
    for (f, ab) in (
        (x -> sign(x - eps(0.0)), (-Inf, Inf)),
        (x -> sign(x - pi), (-Inf, Inf)),
        (x -> x < 1e-300 ? -1.0 : 1.0, (0.0, 1.0)),
    )
        x, n = evals(f, ab)
        @test f(prevfloat(x, 2)) * f(nextfloat(x, 2)) <= 0
        @test n <= 52 + 64 + 4
    end

    # other number types
    for T in (Float16, Float32, BigFloat)
        x = @inferred find_zero(x -> x^2 - 2, (T(1), T(2)), Roots.ModAB())
        @test x isa T
        @test abs(x^2 - 2) <= 8eps(T)
    end
end

@testset "Brent guard with large finite endpoints" begin
    s = floatmax(Float64)
    for sign in (-1, 1)
        r = sign * 0.545
        f(x) = (y = x / s - r; y * abs(y))
        ab = minmax(sign * 0.1 * s, sign * 0.99 * s)
        x = solve(ZeroProblem(f, ab), Roots.Brent(); atol=0.0, rtol=0.0, strict=true)
        @test x / s ≈ r rtol=4eps(Float64)
    end
end
