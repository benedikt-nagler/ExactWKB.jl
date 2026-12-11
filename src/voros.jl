# Voros symbols / quantum periods. The Voros symbol of a cycle is ∮ S_odd dz, i.e. the
# integral of the *odd* part of the WKB solution around the cycle - the even periods
# vanish (S_even is a total z-derivative of a single-valued function, so ∮S_even = 0),
# which is exactly why one works with ∮S_odd alone. The result is
#
#   a(ħ) = v₋₁ ħ⁻¹ + v₁ ħ + v₃ ħ³ + …,   v_m = ∮ S_m dz,
#
# an odd-only Laurent series. The leading v₋₁ = ∮√Q is the classical period (the classical action) and is stored apart; the ħ¹-and-up tail is a FormalSeries
# with power offset 1 and alternating-zero coefficients - exactly the shape of
# Resurgence's Euler series, so it feeds `borel`/`pade`/`laplace_sum` unchanged.

using Resurgence: FormalSeries, coefficients

"""
    VorosSymbol{F}

The Voros symbol (quantum period) of a cycle: `classical_period` ``v_{-1} = ∮√Q``
stored separately, and `series` the quantum tail ``v₁ħ + v₃ħ³ + …`` as a
`Resurgence.FormalSeries` in `:ħ` with `power_offset = 1` and zero even coefficients.
Build with [`voros_symbol`](@ref).
"""
struct VorosSymbol{F}
    classical_period::Complex{F}
    series::FormalSeries{Complex{F}}
end

Base.:(==)(a::VorosSymbol, b::VorosSymbol) =
    a.classical_period == b.classical_period && a.series == b.series
Base.hash(vs::VorosSymbol, h::UInt) =
    hash(vs.series, hash(vs.classical_period, hash(:VorosSymbol, h)))

"""
    classical_period(vs::VorosSymbol) -> Complex

The classical period ``v_{-1} = ∮√Q`` (the coefficient of ``ħ^{-1}``).
"""
classical_period(vs::VorosSymbol) = vs.classical_period

"""
    quantum_series(vs::VorosSymbol) -> FormalSeries

The quantum tail ``v₁ħ + v₃ħ³ + …`` (power offset 1, even coefficients zero). This is
the object to hand to Resurgence's `borel`/`pade`/`laplace_sum`. Because the odd-only
coefficients alternate with exact zeros, an equal-degree `[n/n]` Padé is degenerate -
pass `order` or `reduce = true` to `pade`.
"""
quantum_series(vs::VorosSymbol) = vs.series

"""
    full_series(vs::VorosSymbol) -> FormalSeries

The complete Voros symbol ``∮S_odd = v_{-1}ħ^{-1} + v₁ħ + v₃ħ³ + …`` as one
`FormalSeries` with `power_offset = -1` (the ``ħ^0`` Maslov slot is zero - that index
is carried by the quantization convention, not the summable series).
"""
function full_series(vs::VorosSymbol)
    FormalSeries(vcat(vs.classical_period, zero(vs.classical_period),
                      coefficients(vs.series)), :ħ; power_offset = -1 // 1)
end

"""
    voros_symbol(w::WKBExpansion, contour; closed = true, atol = nothing,
                 rtol = nothing) -> VorosSymbol

The Voros symbol of the cycle `contour`: computes the quantum periods
`v_m = ∮ S_m dz` for `m = -1, 1, …, order` with the shared √Q branch tracking of
[`wkb_period`](@ref). The even periods `v₂, v₄, …` are asserted `≈ 0` (tolerance
`atol`, default scaled to the period magnitudes) and stored as exact zero. `rtol`
passes through to the quadrature of each period (default `√eps` of the working
float - override to trade precision for speed in energy sweeps).

Given a [`WKBDerivative`](@ref), construct the formal parameter-derivative symbol.
Summing that series is generally different from differentiating a finite Padé approximation
of the primal symbol. No numerical derivative identity is asserted here.
"""
function voros_symbol(w::Union{WKBExpansion,WKBDerivative}, contour::AbstractVector;
                      closed::Bool = true, atol = nothing, rtol = nothing)
    order(w) ≥ 1 ||
        throw(Resurgence.InvalidArgument("voros_symbol needs a WKBExpansion of order ≥ 1"))
    closed || throw(ContourError(
        "voros_symbol requires a closed contour (even WKB periods only vanish around closed cycles)"))
    prep = _prepare_contour(_wkb_prob(w), contour, true)
    classical = _wkb_period_prepared(w, prep, -1; rtol)
    F = typeof(real(classical))
    rt = rtol === nothing ? sqrt(eps(F)) : F(rtol)
    v = Vector{Complex{F}}(undef, order(w))
    oddscale = abs(classical)
    for m in 1:2:order(w)
        v[m] = _wkb_period_prepared(w, prep, m; rtol = rt, atol = rt * (1 + abs(classical)))
        oddscale = max(oddscale, abs(v[m]))
    end
    evtol = F(1e-3) * (1 + oddscale)
    for m in 2:2:order(w)
        v[m] = _wkb_period_prepared(w, prep, m; rtol = F(1e-2), atol = evtol,
                                    maxevals = 10^5)
    end
    tol = atol === nothing ?
          F(1e-3) * (1 + abs(classical) + maximum(abs, v; init = zero(F))) : F(atol)
    for m in 2:2:order(w)
        abs(v[m]) ≤ tol || throw(Resurgence.InvalidArgument(
            "even quantum period v_$m ≈ $(v[m]) is not ≈ 0 (|·| > $tol); check the " *
            "contour / branch"))
        v[m] = 0
    end
    VorosSymbol{F}(classical, FormalSeries(v, :ħ; power_offset = 1 // 1))
end

# Summation belongs to Voros data, independently of the cluster dictionary.
using Resurgence: borel, pade, laplace_sum

# Borel–Padé approximant of the quantum tail. reduce = true is mandatory: the odd-only
# Voros series has alternating zero coefficients, so the equal-degree Padé system is
# always degenerate (documented at quantum_series).
function _voros_approximant(vs::VorosSymbol; order = nothing)
    B = borel(quantum_series(vs))
    B, pade(B; order, reduce = true)
end

# Numerical sector rays are explicit. No contour-deformation identity for a noisy
# finite approximant is assumed. Check tilt/order stability before physical interpretation.
function _tail_sum(B, r, ħ; theta, side, tilt, rtol)
    T = typeof(float(real(ħ)))
    isfinite(tilt) && 0 < T(tilt) < T(pi) / 2 || throw(Resurgence.InvalidArgument(
        "tilt must be finite and lie in (0, pi/2)"))
    value(sign) = laplace_sum(B, r, ħ; θ = T(theta) + sign * T(tilt), rtol)
    side === :median && return (value(1) + value(-1)) / 2
    value(side === :plus ? 1 : -1)
end

_value_type(ħ) = Complex{typeof(float(real(ħ)))}

# log V = v₋₁/ħ + s(tail): the exponent of the Voros symbol. All jump arithmetic
# happens here in log space (no overflow, and jumps compose additively).
function _log_voros(vs::VorosSymbol, ħ::Number; theta::Real = 0, side::Symbol = :median,
                    order = nothing, tilt::Real = 1 // 100, rtol = nothing)
    side in (:plus, :minus, :median) || throw(Resurgence.InvalidArgument(
        "side must be :plus, :minus or :median, got :$side"))
    B, r = _voros_approximant(vs; order)
    _value_type(ħ)(classical_period(vs) / ħ + _tail_sum(B, r, ħ; theta, side, tilt, rtol))
end

"""
    voros_value(vs::VorosSymbol, ħ; theta = 0, side = :median, tilt = 1//100, kwargs...)

Estimate `exp(classical_period/hbar + summed_tail)` on explicit regular rays.
`:plus` and `:minus` use `theta + tilt` and `theta - tilt`.
`:median` averages their logarithmic tail sums before exponentiation.
These finite-approximant samples are not certified physical lateral sums.
Order and tilt stability require independent checks; no exact deformation is assumed.
"""
function voros_value(vs::VorosSymbol, ħ::Number; theta::Real = 0, side::Symbol = :median,
                     order = nothing, tilt::Real = 1 // 100, rtol = nothing)
    exp(_log_voros(vs, ħ; theta, side, order, tilt, rtol))
end
