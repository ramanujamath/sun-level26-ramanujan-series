"""Truncated q-series arithmetic (lists of coefficients, index = power of q)."""

from fractions import Fraction as Fr


def mul_trunc(a, b, N):
    c = [0] * (N + 1)
    for i, x in enumerate(a[:N + 1]):
        if x:
            for j, y in enumerate(b[:N + 1 - i]):
                if y:
                    c[i + j] += x * y
    return c


def inv_trunc(a, N):
    assert a[0] == 1
    c = [1] + [0] * N
    for n in range(1, N + 1):
        c[n] = -sum(a[j] * c[n - j] for j in range(1, n + 1) if j < len(a))
    return c


def euler_product(step, N):
    """prod_{n>=1} (1 - q^{step*n}) mod q^{N+1}."""
    c = [1] + [0] * N
    n = step
    while n <= N:
        for k in range(N, n - 1, -1):
            c[k] -= c[k - n]
        n += step
    return c


def w_series(N):
    """w = eta(t)^2 eta(26t)^2 / (eta(2t)^2 eta(13t)^2)
         = q prod (1+q^{13n})^2 / (1+q^n)^2, coefficients mod q^{N+1}."""
    # prod (1+q^n) = prod (1-q^{2n}) / prod (1-q^n)
    p1 = mul_trunc(euler_product(2, N), inv_trunc(euler_product(1, N), N), N)
    p13 = mul_trunc(euler_product(26, N),
                    inv_trunc(euler_product(13, N), N), N)
    ratio = mul_trunc(p13, inv_trunc(p1, N), N)
    ratio = mul_trunc(ratio, ratio, N)
    return [0] + ratio[:N]


def X_series(N):
    w = w_series(N)
    one_minus_w = [1] + [-c for c in w[1:]]
    inv = inv_trunc(one_minus_w, N)
    return mul_trunc(w, mul_trunc(inv, inv, N), N)


def binomial_power(y, alpha, N):
    """(1 + y)^alpha mod q^{N+1} for a series y with y[0] = 0, alpha rational."""
    assert y[0] == 0
    result = [Fr(0)] * (N + 1)
    result[0] = Fr(1)
    term = [Fr(1)] + [Fr(0)] * N
    coeff = Fr(1)
    for k in range(1, N + 1):
        term = mul_trunc(term, y, N)
        if not any(term):
            break
        coeff = coeff * (alpha - k + 1) / k
        for n in range(N + 1):
            result[n] += coeff * term[n]
    return result
