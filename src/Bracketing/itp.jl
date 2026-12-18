"""
    Roots.ITP(;[κ₁=nothing, κ₂=2, n₀=20])

Use the [ITP](https://en.wikipedia.org/wiki/ITP_method) bracketing
method.  This method claims it "is the first root-finding algorithm
that achieves the superlinear convergence of the secant method
while retaining the optimal worst-case performance of the bisection
method."

The values `κ₁`, `κ₂`, and `n₀` are tuning parameters.

By default, `κ₁` is scaled by the width of the initial bracket,
`[a,b]`, so that the steps do not depend on the units of `x`: the
[suggested](https://docs.rs/kurbo/0.8.1/kurbo/common/fn.solve_itp.html)
value of `0.2/(b-a)` is used when `κ₂` is `2`, its default, and
`0.2/(b-a)^(κ₂-1)` in general. If a number is specified for `κ₁`, it is
used without scaling.

The default value of `n₀` is `20`. Larger values allow more
interpolation steps before bisection steps are forced, but also allow
up to `n₀` steps more than bisection would need.

The defaults were chosen by comparing function evaluations over the
problems in the package's `test/test_bracketing.jl` file. They may be
adjusted should a broader set of problems suggest better values.

## Note:

Suggested on
[discourse](https://discourse.julialang.org/t/julia-implementation-of-the-interpolate-truncate-project-itp-root-finding-algorithm/77739)
by `@TheLateKronos`, who supplied the original version of the code.

"""
struct ITP{T,S} <: AbstractNonStrictBracketingMethod
    κ₁::T
    κ₂::S
    n₀::Int
    function ITP(κ₁::T′, κ₂::S, n₀::Int) where {T′,S}
        κ₁ === nothing ||
            0 ≤ κ₁ < Inf || throw(ArgumentError("κ₁ must be between 0 and ∞"))
        1 ≤ κ₂ < (3 + √5) / 2 ||
            throw(ArgumentError("κ₂ must be between 1 and 1 plus the golden ratio"))
        0 < n₀ < Inf || throw(ArgumentError("n₀ must be between 0 and ∞"))
        κ = κ₁ === nothing ? nothing : float(κ₁)

        ## κ₂ == 2 || throw(ArgumentError("κ₂ is hardcoded to be 2"))

        new{typeof(κ),S}(κ, κ₂, n₀)
    end
end
ITP(; κ₁=nothing, κ₂=2, n₀=20) = ITP(κ₁, κ₂, n₀)

# default for κ₁ is scaled by width of the initial bracket
_itp_κ₁(M::ITP, a, b) = M.κ₁
function _itp_κ₁(M::ITP{Nothing}, a, b)
    Δ = float(_unitless(b - a))
    return one(Δ) / 5 / Δ^(M.κ₂ - 1)
end

struct ITPState{T,S,R,K} <: AbstractUnivariateZeroState{T,S}
    xn1::T
    xn0::T
    fxn1::S
    fxn0::S
    j::Int
    ϵ2n₁₂::R
    κ₁::K
    d::T
end

# As for other bracketing methods, but with a higher limit on the number of steps: like the bisection
# method, ITP can need more than 60 steps if the zero is much smaller than the initial bracket
function default_tolerances(::ITP, ::AbstractUnivariateZeroState{T,S}) where {T,S}
    xatol = eps(one(real(T)))^3 * oneunit(real(T))
    xrtol = eps(one(real(T)))  # unitless
    atol = zero(oneunit(real(S)))
    rtol = zero(one(real(S)))
    maxiters = 1000
    strict = false
    (xatol, xrtol, atol, rtol, maxiters, strict)
end

function init_state(M::ITP, F, x₀, x₁, fx₀, fx₁)
    if x₀ > x₁
        x₀, x₁, fx₀, fx₁ = x₁, x₀, fx₁, fx₀
    end

    ## we compute this once the options and initial state are known
    ϵ2n₁₂ = zero(float(x₁) / x₁) # ϵ*2^(ceil(Int, log2((b-a)/(2*ϵ))) + n₀)
    κ₁ = _itp_κ₁(M, x₀, x₁)

    # handle interval if fa*fb ≥ 0 (explicit, but also not needed)
    (iszero(fx₀) || iszero(fx₁)) &&
        return ITPState(promote(x₁, x₀)..., promote(fx₁, fx₀)..., 0, ϵ2n₁₂, κ₁, x₁)
    assert_bracket(fx₀, fx₁)

    a, b, fa, fb = x₀, x₁, fx₀, fx₁

    ITPState(promote(b, a)..., promote(fb, fa)..., 0, ϵ2n₁₂, κ₁, a)
end

function update_state(M::ITP, F, o::ITPState{T,S,R}, options, l=NullTracks()) where {T,S,R}
    a, b = o.xn0, o.xn1
    fa, fb = o.fxn0, o.fxn1
    j, ϵ2n₁₂ = o.j, o.ϵ2n₁₂
    κ₁, κ₂ = o.κ₁, M.κ₂

    if iszero(ϵ2n₁₂)
        # we need the options to set the ϵ⋅2^n₁₂ part of r.
        ϵ = max(options.xabstol, max(abs(a), abs(b)) * options.xreltol)
        # n₁₂ = ⌈log₂((b-a)/2ϵ)⌉ is infinite if ϵ is zero; use the lower bound (b-a)/2
        # of ϵ⋅2^n₁₂ then, and narrow the bracket until a and b are adjacent
        ϵ2n₁₂ = if iszero(ϵ)
            (b - a) / 2 * exp2(M.n₀)
        else
            ϵ * exp2(ceil(Int, log2((b - a) / (2ϵ))) + M.n₀)
        end
        @reset o.ϵ2n₁₂ = ϵ2n₁₂
    end

    Δ = b - a
    x₁₂ = a + Δ / 2  # middle must be (a+b)/2
    r = ϵ2n₁₂ * exp2(-j) - Δ / 2
    δ′ = κ₁ * Δ^κ₂ # a numeric literal for  κ₂ is faster
    δ = δ′ / oneunit(δ′)
    # δ = κ₁ * Δ^2
    xᵣ = (b * fa - a * fb) / (fa - fb)

    σ = sign(x₁₂ - xᵣ)
    xₜ = δ ≤ abs(x₁₂ - xᵣ) / oneunit(xᵣ) ? xᵣ + σ * δ * oneunit(xᵣ) : x₁₂

    c::T = xᵢₜₚ = abs(xₜ - x₁₂) ≤ r ? xₜ : x₁₂ - σ * r

    if !(a < c < b)
        if nextfloat(a) ≥ b
            log_message(l, "Algorithm stopped narrowing bracketing interval")
            return (o, true)
        end
        # `c` was rounded to an endpoint of a bracket that can still be narrowed
        c = clamp(c, nextfloat(a), prevfloat(b))
    end

    fc::S = F(c)
    incfn(l)

    if sign(fa) * sign(fc) < 0
        b, fb = c, fc
    else
        a, fa = c, fc
    end

    o = _set(o, (b, fb), (a, fa))
    @reset o.j = j + 1

    return o, false
end
