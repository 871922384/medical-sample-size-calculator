"""High-precision standard normal distribution helpers (standard library only).

The inverse CDF uses the Acklam rational approximation followed by one
Halley refinement step evaluated with ``math.erfc``.  The resulting absolute
error is below 1e-14 over the practical range used in power calculations,
which is comfortably better than the 1e-9 required by the test suite.
"""

from __future__ import annotations

import math

__all__ = ["norm_cdf", "norm_pdf", "norm_ppf", "z_alpha", "z_power"]

_SQRT_2 = math.sqrt(2.0)
_SQRT_2PI = math.sqrt(2.0 * math.pi)

# Peter J. Acklam's inverse normal CDF coefficients.
_A = (
    -3.969683028665376e01,
    2.209460984245205e02,
    -2.759285104469687e02,
    1.383577518672690e02,
    -3.066479806614716e01,
    2.506628277459239e00,
)
_B = (
    -5.447609879822406e01,
    1.615858368580409e02,
    -1.556989798598866e02,
    6.680131188771972e01,
    -1.328068155288572e01,
)
_C = (
    -7.784894002430293e-03,
    -3.223964580411365e-01,
    -2.400758277161838e00,
    -2.549732539343734e00,
    4.374664141464968e00,
    2.938163982698783e00,
)
_D = (
    7.784695709041462e-03,
    3.224671290700398e-01,
    2.445134137142996e00,
    3.754408661907416e00,
)
_P_LOW = 0.02425
_P_HIGH = 1.0 - _P_LOW


def norm_pdf(x: float) -> float:
    """Standard normal probability density function."""
    return math.exp(-0.5 * x * x) / _SQRT_2PI


def norm_cdf(x: float) -> float:
    """Standard normal cumulative distribution function via ``math.erfc``."""
    return 0.5 * math.erfc(-x / _SQRT_2)


def norm_ppf(p: float) -> float:
    """Inverse standard normal CDF (quantile function).

    Parameters
    ----------
    p:
        Probability strictly between 0 and 1.

    Returns
    -------
    float
        ``x`` such that ``norm_cdf(x) == p`` to about 1e-14.
    """
    if not isinstance(p, (int, float)) or isinstance(p, bool):
        raise TypeError("p must be a real number")
    p = float(p)
    if not 0.0 < p < 1.0:
        raise ValueError(f"p must satisfy 0 < p < 1, got {p!r}")

    if p < _P_LOW:
        q = math.sqrt(-2.0 * math.log(p))
        x = (
            ((((_C[0] * q + _C[1]) * q + _C[2]) * q + _C[3]) * q + _C[4]) * q
            + _C[5]
        ) / ((((_D[0] * q + _D[1]) * q + _D[2]) * q + _D[3]) * q + 1.0)
    elif p <= _P_HIGH:
        q = p - 0.5
        r = q * q
        x = (
            (((((_A[0] * r + _A[1]) * r + _A[2]) * r + _A[3]) * r + _A[4]) * r
             + _A[5]) * q
            / (((((_B[0] * r + _B[1]) * r + _B[2]) * r + _B[3]) * r + _B[4]) * r
               + 1.0)
        )
    else:
        q = math.sqrt(-2.0 * math.log1p(-p))
        x = -(
            ((((_C[0] * q + _C[1]) * q + _C[2]) * q + _C[3]) * q + _C[4]) * q
            + _C[5]
        ) / ((((_D[0] * q + _D[1]) * q + _D[2]) * q + _D[3]) * q + 1.0)

    # One Halley refinement step against the exact erfc-based CDF.
    error = norm_cdf(x) - p
    u = error * _SQRT_2PI * math.exp(0.5 * x * x)
    x -= u / (1.0 + 0.5 * x * u)
    return x


def z_alpha(alpha: float, two_sided: bool = True) -> float:
    """Critical value for a hypothesis test.

    ``two_sided=True`` returns ``z_{1-alpha/2}``; otherwise ``z_{1-alpha}``.
    """
    alpha = float(alpha)
    if not 0.0 < alpha < 1.0:
        raise ValueError(f"alpha must satisfy 0 < alpha < 1, got {alpha!r}")
    return norm_ppf(1.0 - alpha / 2.0) if two_sided else norm_ppf(1.0 - alpha)


def z_power(power: float) -> float:
    """Standard normal quantile ``z_{power}`` used for type II error."""
    power = float(power)
    if not 0.0 < power < 1.0:
        raise ValueError(f"power must satisfy 0 < power < 1, got {power!r}")
    return norm_ppf(power)
