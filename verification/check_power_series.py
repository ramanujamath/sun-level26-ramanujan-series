"""Independent coefficient checks of the formal identities, made directly
from the definitions and not from the certificates.

  (a) Z(t) = CT_{u,v} D^{-1/2} agrees with the solution of LZ = 0, Z(0)=1,
      computed from recurrence (3.4).
  (b) G(t) = sum_n S_n(t/(1+2t)) t^n equals (1+2t) Z(t).          [(2.6)]
  (c) H(t) = sum_n n S_n(t/(1+2t)) t^n satisfies (1.5).
  (d) The eta quotient Zmod(tau) = eta(t)eta(2t)eta(13t)eta(26t)/X^{7/4}
      equals Z(X(tau)) as q-series, and (D_q X)^2 = X^2 g(X) Zmod^2.
                                                             [(4.2), (4.3)]
Exact rational arithmetic throughout.
"""

from fractions import Fraction as Fr
from math import comb
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qseries import (mul_trunc, inv_trunc, euler_product, X_series,
                     binomial_power)
import laurent as L
from check_certificates import building_blocks

ORDER = 40          # t-adic order for (a)-(c)
CT_ORDER = 10       # order for the direct constant-term expansion
Q_ORDER = 60        # q-adic order for (d)

G_POLY = [1, 2, -23, -76, -64]   # (1+4t)(1-2t-15t^2-16t^3)
H_POLY = [0, -2, 31, 196, 252]  # -t(1+2t)(2-35t-126t^2)


def poly_coeffs_check():
    a = [1, 4]; b = [1, -2, -15, -16]
    g = [sum(a[i] * b[k - i] for i in range(len(a)) if 0 <= k - i < len(b))
         for k in range(5)]
    assert g == G_POLY
    c = [0, -1, -2]; d = [2, -35, -126]
    h = [sum(c[i] * d[k - i] for i in range(len(c)) if 0 <= k - i < len(d))
         for k in range(5)]
    assert h == H_POLY


def Z_from_recurrence(N):
    z = [Fr(1)]
    for n in range(1, N + 1):
        s = Fr(0)
        for j in range(1, min(4, n) + 1):
            s += (n - Fr(j, 2)) * (H_POLY[j] - n * (n - j) * G_POLY[j]) * z[n - j]
        z.append(s / n ** 3)
    return z


def Z_from_constant_term(N):
    """CT_{u,v} (1+E)^{-1/2}, E = D - 1, truncated at t^N."""
    D = building_blocks()['D']
    E = L.sub(D, L.ONE)
    trunc = lambda p: {e: c for e, c in p.items() if e[2] <= N}
    total, term, coeff = dict(L.ONE), dict(L.ONE), Fr(1)
    for k in range(1, N + 1):
        term = trunc(L.mul(term, E))
        coeff = coeff * (Fr(-1, 2) - k + 1) / k
        total = L.add(total, L.scale(term, coeff))
    z = [Fr(0)] * (N + 1)
    for (i, j, k), c in total.items():
        if i == 0 and j == 0:
            z[k] += c
    return z


def S_coeffs(n):
    """Coefficients of S_n(x) = sum_{i,j} C(n,i)^2 C(n,j)^2 C(i+j,i) x^{i+j}."""
    c = [0] * (2 * n + 1)
    for i in range(n + 1):
        bi = comb(n, i) ** 2
        for j in range(n + 1):
            c[i + j] += bi * comb(n, j) ** 2 * comb(i + j, i)
    return c


def G_and_H(N):
    """Power series G, H in t to order N from the defining sums."""
    # (1+2t)^{-k} coefficients
    inv_r = [Fr((-2) ** k) for k in range(N + 1)]
    pow_inv = [[Fr(1)] + [Fr(0)] * N]
    for _ in range(N):
        pow_inv.append(mul_trunc(pow_inv[-1], inv_r, N))
    G = [Fr(0)] * (N + 1)
    H = [Fr(0)] * (N + 1)
    for n in range(N + 1):
        for k, s in enumerate(S_coeffs(n)):
            if n + k > N or s == 0:
                continue
            for m in range(N - n - k + 1):
                v = s * pow_inv[k][m]
                G[n + k + m] += v
                H[n + k + m] += n * v
    return G, H


def check_t_series():
    poly_coeffs_check()
    z = Z_from_recurrence(ORDER)
    assert all(x.denominator == 1 for x in z)
    zc = Z_from_constant_term(CT_ORDER)
    assert zc == z[:CT_ORDER + 1], "constant-term expansion disagrees"
    print(f"(a) CT_(u,v) D^(-1/2) = recurrence solution to O(t^{CT_ORDER + 1});"
          f" first coefficients {[int(x) for x in z[:8]]}.")
    G, H = G_and_H(ORDER)
    rZ = [z[n] + (2 * z[n - 1] if n else 0) for n in range(ORDER + 1)]
    assert G == rZ
    print(f"(b) G = (1+2t) Z to O(t^{ORDER + 1}).")
    thG = [n * G[n] for n in range(ORDER + 1)]
    lhs = mul_trunc([2, 2, 2], H, ORDER)
    rhs = [ (G[n - 1] if n else 0) for n in range(ORDER + 1)]
    rhs = [a + b for a, b in zip(rhs, mul_trunc([1, 3, 2], thG, ORDER))]
    assert lhs == rhs
    print(f"(c) 2(1+t+t^2)H = tG + (1+t)(1+2t) theta G to O(t^{ORDER + 1}).")
    return z


def check_q_series(z):
    N = Q_ORDER
    X = X_series(N + 1)
    Xq = X[1:N + 2]                         # X/q
    y = [Fr(0)] + [Fr(c) for c in Xq[1:]]   # X/q - 1
    eta = [1] + [0] * N
    for step in (1, 2, 13, 26):
        eta = mul_trunc(eta, euler_product(step, N), N)
    Zmod = mul_trunc(eta, binomial_power(y, Fr(-7, 4), N), N)
    # Z(X(q)) by Horner
    Xs = [Fr(c) for c in X[:N + 1]]
    zz = Z_from_recurrence(N)
    comp = [Fr(0)] * (N + 1)
    for k in range(N, -1, -1):
        comp = mul_trunc(comp, Xs, N)
        comp[0] += zz[k]
    assert comp == Zmod, "Zmod != Z(X)"
    print(f"(d) eta(t)eta(2t)eta(13t)eta(26t)/X^(7/4) = Z(X(q)) "
          f"to O(q^{N + 1}).")
    DX = [n * c for n, c in enumerate(Xs)]
    lhs = mul_trunc(DX, DX, N)
    gX = [Fr(0)] * (N + 1)
    for k in range(4, -1, -1):
        gX = mul_trunc(gX, Xs, N)
        gX[0] += G_POLY[k]
    rhs = mul_trunc(mul_trunc(mul_trunc(Xs, Xs, N), gX, N),
                    mul_trunc(Zmod, Zmod, N), N)
    assert lhs == rhs
    print(f"    (D_q X)^2 = X^2 g(X) Zmod^2 to O(q^{N + 1}).")


def main():
    z = check_t_series()
    check_q_series(z)


if __name__ == '__main__':
    main()
