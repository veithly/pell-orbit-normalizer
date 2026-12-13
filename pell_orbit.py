"""Exact balancing of totally positive real-quadratic unit orbits."""

from math import isqrt


def _sign(x):
    return (x > 0) - (x < 0)


def _compare_zero(d, a, b):
    """Sign of a+b*sqrt(d), using only integer operations."""
    sa, sb = _sign(a), _sign(b)
    if sa == 0:
        return sb
    if sb == 0 or sa == sb:
        return sa
    return sa * _sign(a*a - d*b*b)


def _mul(d, x, y):
    a, b = x
    c, e = y
    return a*c + d*b*e, a*e + b*c


def _power(d, unit, n):
    result = (1, 0)
    while n:
        if n & 1:
            result = _mul(d, result, unit)
        n >>= 1
        if n:
            unit = _mul(d, unit, unit)
    return result


def balance(d, a, b, u, v):
    """Return (a', b', k) for (a+b√d)*(u+v√d)^k = a'+b'√d.

    The norm-one unit ε=u+v√d must be greater than one, with u,v positive.
    The unique normalized positive x has ε⁻¹ <= x/conj(x) < ε.
    """
    if any(type(x) is not int for x in (d, a, b, u, v)):
        raise TypeError("all inputs must be integers")
    if d < 2 or isqrt(d)**2 == d:
        raise ValueError("d must be positive and nonsquare")
    if u <= 1 or v <= 0 or u*u - d*v*v != 1:
        raise ValueError("provide a positive norm-one unit greater than one")
    norm = a*a - d*b*b
    if a <= 0 or norm <= 0:
        raise ValueError("input must be totally positive")

    def relative(z, sign):
        x, y = z
        return _compare_zero(d, x*x + d*y*y - norm*u, 2*x*y - sign*norm*v)

    z = (a, b)
    if relative(z, 1) >= 0:
        step, sign = (u, -v), -1
        def done(z):
            return relative(z, 1) < 0
    elif relative(z, -1) < 0:
        step, sign = (u, v), 1
        def done(z):
            return relative(z, -1) >= 0
    else:
        return a, b, 0

    def apply(n):
        return _mul(d, z, _power(d, step, n))

    lo, hi = 0, 1
    while not done(apply(hi)):
        lo, hi = hi, 2 * hi
    while hi - lo > 1:
        m = (lo + hi) // 2
        if done(apply(m)):
            hi = m
        else:
            lo = m
    ans = apply(hi)
    if not relative(ans, -1) >= 0 or not relative(ans, 1) < 0:
        raise ArithmeticError("orbit normalization verification failed")
    return ans[0], ans[1], sign * hi
