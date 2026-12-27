struct RegulaFalsi{R} <: AbstractRegulaFalsiMethod end

"""
    RegulaFalsi{M}
    ScalingFactorRegulaFalsi(M::Symbol=AndersonBjork)
    SCRF{M}

Implements several different *scaling factor* *regula falsi* methods following Diaz and Perez. The *regula falsi* method uses the secant method to find the next value with a bracketing interval providing the history. This is a linearly convergent method. By scaling, or adjusting, the ``f(x_i)`` values, superlinear convergence can be achieved.

The scaling factor refers to the `f(xᵢ)` values being scaled by `γ` which is dynamically computed based on `ξ = f(xᵢ₊₁}) / f(xᵢ)` and `ζ = - f(xᵢ₊₁}) / f(xᵢ₋₁)`.

The value for `M` is one of `Roots._regula_falsi_names` or  `(:classic, :Illinois, :GIll01, :Pegasus, :AndersonBjork, :AB_GIll01, :Ford3, :Ford4)`. The default is :AndersonBjork.

# Examples

```
find_zero(x -> x^5 - x - 1, (-2, 2), RegulaFalsi())           # default :AndersonBjork
find_zero(x -> x^5 - x - 1, (-2, 2), RegulaFalsi(:Illinois))
```

New scaling factors can be introduced by defining a method for `Fᵧ(::ScalingFactorRegulaFalsi{M},  ξ::T, ζ::T) where T` and then calling with `ScalingFactorRegulaFalsi{M}` for `M` a symbol.

Convergence rates from the reference paper are:

1. `:classic`---Classic *regula falsi*: p = 1 (linear).
2. `:Illinois`---Illinois method: p = 1.442.
3. `:Pegasus`---Pegasus method: p = 1.642.
4. `:AndersonBjork`---A&B method: 1.681 < p < 1.710.
5. `:Ford4`---Ford fourth method: p = 1.681.


# References:

*A common framework for modified Regula Falsi methods and new methods of this kind* by Julio M. Fernández-Díaz, César O. Menéndez-Pérez [url](https://digibuo.uniovi.es/dspace/bitstream/handle/10651/66581/1-s2.0-S0378475422004335-main.pdf)

!!! note
    Compared to similar methods in `FalsePosition` the parameterization used here has fewer issues with floating point differences and should be preferred.

"""
RegulaFalsi
RegulaFalsi(x=:AndersonBjork) = RegulaFalsi{x}()
const ScalingFactorRegulaFalsi{R} = RegulaFalsi{R}
const SCRF{R} = RegulaFalsi{R}

# for testing, this might be helpful
_regula_falsi_names =
    (:classic, :Illinois, :GIll01, :Pegasus, :AndersonBjork, :AB_GIll01, :Ford3, :Ford4)

# factors
Fᵧ(::RegulaFalsi{:classic}, ξ::T, ζ::T) where {T}       = one(T)
Fᵧ(::RegulaFalsi{:Illinois}, ξ::T, ζ::T) where {T}      = one(T)/2
Fᵧ(::RegulaFalsi{:GIll01}, ξ::T, ζ::T) where {T}        = one(T)/10 # Generalized Illinois method with γ = 0.1
Fᵧ(::RegulaFalsi{:Pegasus}, ξ::T, ζ::T) where {T}       = one(T) / (one(T) + ξ)
Fᵧ(::RegulaFalsi{:AndersonBjork}, ξ::T, ζ::T) where {T} = ξ < 1 ? (one(T) - ξ) : one(T)/2
Fᵧ(::RegulaFalsi{:AB_GIll01}, ξ::T, ζ::T) where {T}     = max(one(T) - ξ, one(T)/10) # AB + Generalized Illinois method with γ = 0.1, though paper conditions on no. of steps
Fᵧ(::RegulaFalsi{:Ford3}, ξ::T, ζ::T) where {T}         = (one(T) - ξ + ζ) / (one(T) - ζ)
Fᵧ(::RegulaFalsi{:Ford4}, ξ::T, ζ::T) where {T}         = one(T) - ξ + ζ

# State for the regula falsi methods. `fxn0` is `f(xn0)`, which the convergence checks and the
# choice of answer rely on; `f̂xn0` is the scaled value that the next interpolation uses.
struct RegulaFalsiState{T,S} <: AbstractUnivariateZeroState{T,S}
    xn1::T
    xn0::T
    fxn1::S
    fxn0::S
    f̂xn0::S
end

# take one step so the :right/:left is set up
function init_state(
    M::AbstractRegulaFalsiMethod,
    F,
    x₀::T,
    x₁::T,
    fx₀::S,
    fx₁::S,
) where {T,S}
    (iszero(fx₀) || iszero(fx₁)) && return RegulaFalsiState(x₁, x₀, fx₁, fx₀, fx₀)
    assert_bracket(fx₀, fx₁)

    c::T = (x₀ * fx₁ - x₁ * fx₀) / (fx₁ - fx₀)
    fc::S = F(c)

    if sign(fx₀) * sign(fc) < 0
        a, fa = x₀, fx₀
    else
        a, fa = x₁, fx₁
    end
    RegulaFalsiState(c, a, fc, fa, fa)
end

# promote mixed types (e.g. f is an Int at one end, a Float64 at the other), else these fall
# through to the generic bracketing `init_state`, which builds a plain `UnivariateZeroState`
init_state(M::AbstractRegulaFalsiMethod, F, x₀, x₁, fx₀, fx₁) =
    init_state(M, F, promote(x₀, x₁)..., promote(fx₀, fx₁)...)

initial_fncalls(M::AbstractRegulaFalsiMethod) = 3

function default_tolerances(
    ::AbstractRegulaFalsiMethod,
    ::AbstractUnivariateZeroState{T,S},
) where {T,S}
    xatol = eps(one(T))^3 * oneunit(T)
    xrtol = eps(one(T)) # unitless
    atol = 0 * oneunit(S)
    rtol = 0 * one(S)
    maxiters = 250
    strict = false
    (xatol, xrtol, atol, rtol, maxiters, strict)
end

function update_state(
    M::RegulaFalsi,
    fs,
    o::RegulaFalsiState{T,S},
    options,
    l=NullTracks(),
) where {T,S}
    xₙ₋₁::T, xₙ::T = o.xn0, o.xn1
    fxₙ₋₁::S, fxₙ::S = o.fxn0, o.fxn1
    f̂xₙ₋₁::S, f̂xₙ::S = o.f̂xn0, o.fxn1

    c::T = (xₙ₋₁ * f̂xₙ - xₙ * f̂xₙ₋₁) / (f̂xₙ - f̂xₙ₋₁)

    ϵ = abs(xₙ - xₙ₋₁) * sqrt(eps(one(T))) # some engineering to avoid short moves
    if abs(c - xₙ) ≤ ϵ || abs(c - xₙ₋₁) ≤ ϵ
        c = xₙ₋₁/2 + xₙ/2
    end

    fc::S = fs(c)
    incfn(l)

    iszero(fc) && return (_set(o, (c, fc)), true)

    xₙ₊₁, f̂xₙ₊₁ = c, fc

    if sign(f̂xₙ) * sign(fc) > 0 # stuck on same side as last time, scale other side
        ξ = fc / f̂xₙ     # \xi
        ζ = - fc / f̂xₙ₋₁ # \zeta
        γ = Fᵧ(M, ξ, ζ)
        γ = max(zero(ξ), min(one(ξ), γ))

        xₙ, fxₙ = xₙ₋₁, fxₙ₋₁
        f̂xₙ = γ * f̂xₙ₋₁
        iszero(f̂xₙ) && (f̂xₙ = f̂xₙ₋₁/2) # with a zero scale the next step would bisect; halve instead
    end

    o = RegulaFalsiState(xₙ₊₁, xₙ, f̂xₙ₊₁, fxₙ, f̂xₙ)

    return (o, false)
end
