# Thanks to Proektsoftbg for opening https://github.com/JuliaMath/Roots.jl/issues/487
# and for providing the basic code!!!

"""
    Roots.modAB()

Implementation of a modified Anderson-Bjork method by N Ganchovski and A Traykov.

The method is advertised as intended to be fast and stable enough for solving non-linear equations in structural mechanics.

This method is a "hybrid" method which chooses between Anderson-Bjork or simple bisection, starting with bisection and moving to Anderson-Bjork when a condition is met. The condition used is a measure of the relative deviation of the function from a straight line at the middle point between the bracketing values. If the Anderson-Bjork steps do not shrink the bracket fast enough, the method returns to bisection, from which it may move to Anderson-Bjork again. If too many steps are taken, the more robust bisection method is used for the remaining steps to ensure convergence in a bounded number of steps.

Andeson-Bjork is a false-position method with adjustments to avoid endpoints that don't move. It has super-linear convergence with a factor of `≈ 1.7`.

## Examples

```
julia> mutable struct Cnt
           cnt::Int
           f
           Cnt(f) = new(0, f)
       end

julia> (f::Cnt)(x) = (f.cnt += 1; f.f(x))

julia> f(x) = (sin(x) - x / 4)^3; (a,b) = (2,4); # multiplicity at root

julia> F = Cnt(f); x = find_zero(F, (a,b), Roots.Bisection()); (x, F.cnt)
(2.4745767873698292, 54)

julia> F = Cnt(f); x = find_zero(F, (a,b), Roots.Ridders()); (x, F.cnt)
(2.474576787369829, 85)

julia> F = Cnt(f); x = find_zero(F, (a,b), Roots.FalsePosition(:anderson_bjork)); (x, F.cnt)
(2.4745666938402757, 40)

julia> F = Cnt(f); x = find_zero(F, (a,b), Roots.ModAB()); (x, F.cnt)
(2.474578857421875, 18)
```

## Notes

* Unlike some other bracketing methods, this implementation stops on a small residual (small `f(xₙ)`, by default with only an absolute tolerance) in addition to a small bracket (small `|xₙ - xₙ₋₁|`). All of `xabstol`, `xreltol`, `abstol`, and `reltol` may be specified. The method, unlike `Bisection`, does not expect that `nextfloat(a) ≥ b` for the last identified bracketing interval `[a,b]`. If `xatol` and `xrtol` are both zero, it stops when `a` and `b` are adjacent floating point values.

* Over `Float64`, this method should handle infinite intervals (likely falling back to the method of `Bisection`).

* This method seems to perform quite efficiently when the root has multiplicities, as in the example.

* That the value found in the example by `ModAB` and `Bisection` agree only through the first 5 decimal points is due to the `ModAB` algorithm stopping on small `f(xₙ)` values, as `Bisection` iterates up to the last floating point bit unless it finds an exact numeric zero.

## References

N Ganchovski and A Traykov 2023 IOP Conf. Ser.: Mater. Sci. Eng. 1276 012010

DOI 10.1088/1757-899X/1276/1/012010

[https://iopscience.iop.org/article/10.1088/1757-899X/1276/1/012010](https://iopscience.iop.org/article/10.1088/1757-899X/1276/1/012010)

Improvements to the Modified Anderson–Björck (modAB) Root-Finding Algorithm
by Nedelcho Ganchovski, Oscar Smith,Christopher Rackauckas, Lachezar Tomov, and Alexander Traykov
[https://doi.org/10.3390/a19050332](https://doi.org/10.3390/a19050332)


A new high order method of regula falsi type for computing a root of an equation; Ned Anderson & Åke Björck. [https://link.springer.com/article/10.1007/BF01951936](https://link.springer.com/article/10.1007/BF01951936).

## Hat tip:

Thanks much to `Proektsoftbg` for suggesting the method and providing an implementation (https://github.com/Proektsoftbg/Numerical/tree/main/Numerical-Julia)

"""
struct ModAB <: AbstractSecantMethod end

# init state
# * `xn1` is the most recent point, `xn0` the other endpoint of the bracket
# * `fxn1`, `fxn0` are the function values at these points
# * `y0` is `fxn0` or, during Anderson-Björck steps, its modified value
# * `Δ` is the width of the bracket Anderson-Björck steps must achieve to avoid bisection
# * `algo` is one of `:bisection`, `:ab` (no previous step), `:ab_left`, `:ab_right` (endpoint last moved)
struct ModABState{T,S} <: AbstractUnivariateZeroState{T,S}
    xn1::T
    xn0::T
    fxn1::S
    fxn0::S
    y0::S
    Δ::T
    cnt::Int
    algo::Symbol
end

function init_state(M::ModAB, F::Callable_Function, x)
    x₀, x₁ = adjust_bracket(x)
    fx₀, fx₁ = first(F(x₀)), first(F(x₁))

    state = init_state(M, F, x₀, x₁, fx₀, fx₁)
end

function init_state(::ModAB, F, x₀::T, x₁::T, fx₀, fx₁) where {T}
    assert_bracket(fx₀, fx₁)
    a, b = promote(x₀, x₁)
    fa, fb = promote(fx₀, fx₁)
    ModABState(b, a, fb, fa, fa, abs(b - a), 0, :bisection)
end

initial_fncalls(M::ModAB) = 2

# adjust to stop on smallish Δx
# xatol is small, but allows convergence of extreme case:
# find_zero(x ->  x < eps(0.0) ? -1.0 : 1.0, (-Inf, Inf), Roots.ModAB())
# maxiters for T ∈ (Float16, Float32, Float64) need only be N + X, roughly,
# where X is 16, 32, or 64 and N is -Int(log2(eps(T))), as in update_state
function default_tolerances(::ModAB, ::AbstractUnivariateZeroState{T,S}) where {T,S}
    xatol = 2 * eps(zero(one(real(T)))) * oneunit(real(T)) # not quite 0
    xrtol = eps(one(real(T)))  # unitless
    atol = 4 * eps(one(real(float(S)))) * oneunit(real(S))
    rtol = zero(real(S))
    maxiters = 3 * (-Int(log2(eps(one(real(T))))) + 1)
    strict = true
    (xatol, xrtol, atol, rtol, maxiters, strict)
end

# with zero `xatol` and `xrtol` the endpoints are only close if they agree, so
# also stop when they are adjacent floating-point numbers, as Bisection does
function assess_convergence(M::ModAB, state::AbstractUnivariateZeroState, options)
    val, stopped = _assess_convergence(M, state, options)
    if !stopped && options.exact == :xexact && iszero_Δx_xexact(M, state, options)
        return (:x_converged, true)
    end
    return (val, stopped)
end

function update_state(
    ::ModAB,
    F,
    o::AbstractUnivariateZeroState{T,S},
    options,
    l=NullTracks(),
) where {T,S}
    x1, x2 = o.xn0, o.xn1
    f1, f2 = o.fxn0, o.fxn1 # function values
    y1, y2 = o.y0, o.fxn1   # values used for the secant step, possibly modified

    if x1 > x2 # the last point is stored in xn1; fix order
        x1, x2 = x2, x1
        f1, f2 = f2, f1
        y1, y2 = y2, y1
    end

    cnt::Int = o.cnt + 1
    algo::Symbol = o.algo
    Δ::T = o.Δ

    # N ordinary bisection steps reduce a bracket to about eps times its initial width.
    # If more are needed, only use bisection with __middle. For Float16, Float32, and
    # Float64 this bisects over the unsigned integers, so takes at most 16, 32, or 64
    # more steps, roughly. Other types use the ordinary midpoint.
    N = -Int(log2(eps(one(real(T)))))
    bisection_only = cnt > N
    bisecting = bisection_only || algo == :bisection

    x3::T = if bisection_only
        sign(x1) * sign(x2) < 0 ? zero(x1) : __middle(x1, x2)
    elseif bisecting
        x1/2 + x2/2
    else
        _modab_secant(x1, x2, y1, y2)
    end

    y3::S = first(F(x3))
    incfn(l)

    moves_left = sign(f1) == sign(y3) # x3 replaces the left endpoint, x1

    if bisection_only
        algo = :bisection
    elseif bisecting
        ym = f1/2 + f2/2
        r = 1 - abs(ym / (f2 - f1)) # Symmetry factor
        κ = r*r                     # factor to check if we switch algorithms from bisection
        if abs(ym - y3) < κ * (abs(ym) + abs(y3))
            algo = :ab
            Δ = 2 * (x2 - x1)       # allow for an initial slow step
        end
        y1, y2 = f1, f2
    else
        # Anderson-Björck modification when the same endpoint moves twice in a row
        if moves_left
            algo == :ab_left && (y2 *= _modab_factor(y3, y1))
            algo = :ab_left
        else
            algo == :ab_right && (y1 *= _modab_factor(y3, y2))
            algo = :ab_right
        end

        # return to bisection if neither the bracket nor the residual is halved, roughly
        Δ = Δ / 2
        width = moves_left ? x2 - x3 : x3 - x1
        if width > Δ && abs(y3) > min(abs(f1), abs(f2)) / 2
            algo = :bisection
        end
    end

    # endpoint to keep
    x0, f0, y0 = moves_left ? (x2, f2, y2) : (x1, f1, y1)

    # store and return
    @reset o.xn0 = x0
    @reset o.xn1 = x3
    @reset o.fxn0 = f0
    @reset o.fxn1 = y3
    @reset o.y0 = y0
    @reset o.Δ = Δ
    @reset o.cnt = cnt
    @reset o.algo = algo

    return o, false
end

# The secant step can be rounded to an endpoint, which would be evaluated again.
# Use an adjacent floating point value in the bracket in that case.
function _modab_secant(x1, x2, y1, y2)
    x3 = (x1*y2 - y1*x2) / (y2 - y1)
    x1 < x3 < x2 && return x3
    isfinite(x3) || return x1/2 + x2/2
    # nextfloat, prevfloat may not be defined for values with units
    u, R = oneunit(x3), typeof(one(x3))
    a, b = convert(R, _unitless(x1)), convert(R, _unitless(x2))
    return clamp(x3, nextfloat(a) * u, prevfloat(b) * u)
end

function _modab_factor(y3, y)
    m = 1 - y3 / y
    return m ≤ 0 ? one(m) / 2 : m
end
