"""Minimal exact arithmetic for Laurent polynomials in u, v with polynomial
coefficients in t, using only the Python standard library.

A polynomial is a dict mapping exponent triples (i, j, k) to nonzero
rational coefficients (int or fractions.Fraction); it represents
sum c * u**i * v**j * t**k.  Exponents i, j may be negative, k >= 0.
"""

from fractions import Fraction


def clean(p):
    return {e: c for e, c in p.items() if c != 0}


def const(c):
    return {(0, 0, 0): c} if c else {}


def mono(i, j, k, c=1):
    return {(i, j, k): c}


def add(*ps):
    r = {}
    for p in ps:
        for e, c in p.items():
            r[e] = r.get(e, 0) + c
    return clean(r)


def scale(p, c):
    return clean({e: c * x for e, x in p.items()})


def sub(p, q):
    return add(p, scale(q, -1))


def mul(p, q):
    r = {}
    for (a, b, c), x in p.items():
        for (d, e, f), y in q.items():
            key = (a + d, b + e, c + f)
            r[key] = r.get(key, 0) + x * y
    return clean(r)


def power(p, n):
    r = const(1)
    for _ in range(n):
        r = mul(r, p)
    return r


def theta_t(p):
    """t d/dt with u, v held fixed."""
    return clean({(i, j, k): k * c for (i, j, k), c in p.items()})


def d_t(p):
    """d/dt with u, v held fixed."""
    return clean({(i, j, k - 1): k * c for (i, j, k), c in p.items() if k})


def delta_u(p):
    """u d/du."""
    return clean({(i, j, k): i * c for (i, j, k), c in p.items()})


def delta_v(p):
    """v d/dv."""
    return clean({(i, j, k): j * c for (i, j, k), c in p.items()})


def swap_uv(p):
    return {(j, i, k): c for (i, j, k), c in p.items()}


def t_poly(coeffs):
    """Polynomial in t alone from a coefficient list [c0, c1, ...]."""
    return clean({(0, 0, k): c for k, c in enumerate(coeffs)})


def t_power_series_coeffs(p):
    """Return {k: c} for a polynomial known to involve only t."""
    assert all(i == 0 and j == 0 for (i, j, _) in p), "u or v present"
    return {k: c for (_, _, k), c in p.items()}


# Frequently used building blocks -------------------------------------------

T = mono(0, 0, 1)
U = mono(1, 0, 0)
V = mono(0, 1, 0)
U_INV = mono(-1, 0, 0)
V_INV = mono(0, -1, 0)
ONE = const(1)


def lin_t(*coeffs):
    return t_poly(list(coeffs))


def from_rows(rows):
    """Decode rows (i, j, k, [d0, d1, ...]) into a polynomial."""
    p = {}
    for i, j, k, ds in rows:
        for r, d in enumerate(ds):
            key = (i, j, k + r)
            p[key] = p.get(key, 0) + d
    return clean(p)


__all__ = [n for n in dir() if not n.startswith('_')] + ['Fraction']
