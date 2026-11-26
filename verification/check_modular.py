"""Exact checks for Section 4 (modular equations, special values, multipliers).

1. The q-expansion of X = w/(1-w)^2, w = q prod (1+q^{13n})^2/(1+q^n)^2,
   satisfies f_m(X(q), X(q^m)) = O(q^301) for m = 3, 5, and 301 exceeds the
   pole bound 8(m+1)^2.
2. Factorisations of the diagonal polynomials f_m(t, t) (4.8), (4.9) and
   the root analysis used to identify X(tau_*).
3. The multipliers lambda_m of (4.10), the values g(1/9), g(1/16), and the
   final normalisation constants in the proof of Theorem 1.1.
Integer and rational arithmetic only.
"""

from fractions import Fraction as Fr
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from data.modular_polynomials import MATRICES, modular_polynomial
from qseries import X_series, mul_trunc

N = 300


def poly_mul1(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def poly_eval1(p, x):
    return sum(c * x ** k for k, c in enumerate(p))


def check_modular_equation(m, X):
    f = modular_polynomial(m)
    d = m + 1
    assert max(i for i, _ in f) <= d and max(j for _, j in f) <= d
    assert all(f.get((j, i)) == c for (i, j), c in f.items())   # symmetric
    Y = [X[n // m] if n % m == 0 else 0 for n in range(N + 1)]
    px, py = [[1] + [0] * N], [[1] + [0] * N]
    for _ in range(d):
        px.append(mul_trunc(px[-1], X, N))
        py.append(mul_trunc(py[-1], Y, N))
    res = [0] * (N + 1)
    for (i, j), c in f.items():
        prod = mul_trunc(px[i], py[j], N)
        for n in range(N + 1):
            res[n] += c * prod[n]
    assert not any(res), f"f_{m} residual nonzero"
    bound = 8 * d * d
    assert N + 1 > bound
    print(f"f_{m}(X(q), X(q^{m})) = O(q^{N + 1}); pole bound 8(m+1)^2 = "
          f"{bound} < {N + 1}.")
    return f


def diagonal(f):
    deg = max(i + j for i, j in f)
    p = [0] * (deg + 1)
    for (i, j), c in f.items():
        p[i + j] += c
    return p


def check_diagonals(f3, f5):
    # (4.8): t^2 (t+1)(9t-1)(t^2+t+1)(9t^2+7t+1)
    rhs3 = [1]
    for fac in ([0, 0, 1], [1, 1], [-1, 9], [1, 1, 1], [1, 7, 9]):
        rhs3 = poly_mul1(rhs3, fac)
    # (4.9): t^2 (t-1)(2t+1)^2 (3t+1)^2 (16t-1)(4t^2-7t-1)
    rhs5 = [1]
    for fac in ([0, 0, 1], [-1, 1], [1, 2], [1, 2], [1, 3], [1, 3],
                [-1, 16], [-1, -7, 4]):
        rhs5 = poly_mul1(rhs5, fac)
    strip = lambda p: p[:max(k for k, c in enumerate(p) if c) + 1]
    assert strip(diagonal(f3)) == strip(rhs3), "(4.8) fails"
    assert strip(diagonal(f5)) == strip(rhs5), "(4.9) fails"
    print("Diagonal factorisations (4.8) and (4.9) verified.")
    # 9t^2+7t+1 has discriminant 13 > 0 and both roots negative;
    # t^2+t+1 has no real roots; so 1/9 is the only positive root of (4.8).
    assert 7 * 7 - 4 * 9 == 13 and 7 > 0 and 1 > 0
    assert 1 - 4 < 0
    # 4t^2-7t-1: roots (7 -+ sqrt(65))/8; one negative, one > 1.
    assert poly_eval1([-1, -7, 4], 0) < 0 and poly_eval1([-1, -7, 4], 1) < 0
    print("Root analysis: 1/9 is the only positive root of f_3(t,t); "
          "1/16 is the only root of f_5(t,t) in (0,1).")


def partial(f, dx, dy):
    r = {}
    for (i, j), c in f.items():
        if i < dx or j < dy:
            continue
        cc = c
        for k in range(dx):
            cc *= i - k
        for k in range(dy):
            cc *= j - k
        key = (i - dx, j - dy)
        r[key] = r.get(key, 0) + cc
    return r


def ev(f, x, y):
    return sum(c * x ** i * y ** j for (i, j), c in f.items())


G_POLY = poly_mul1([1, 4], [1, -2, -15, -16])          # g(t)
G_DER = [k * c for k, c in enumerate(G_POLY)][1:]       # g'(t)


def check_multipliers(f3, f5):
    table = {3: (Fr(1, 9), Fr(-99, 13), Fr(-9, 13), Fr(1, 2)),
             5: (Fr(1, 16), Fr(-9, 5), Fr(-87, 10), Fr(2, 5))}
    for m, f in ((3, f3), (5, f5)):
        t0, gg, ratio, lam = table[m]
        assert ev(f, t0, t0) == 0
        fy = ev(partial(f, 0, 1), t0, t0)
        assert fy != 0
        assert poly_eval1(G_POLY, t0) != 0
        assert poly_eval1(G_DER, t0) / poly_eval1(G_POLY, t0) == gg
        r = (ev(partial(f, 2, 0), t0, t0) - ev(partial(f, 1, 1), t0, t0)) / fy
        assert r == ratio
        assert 1 + t0 * gg / 2 + t0 * r == lam
        print(f"m={m}: t0={t0}, g'/g={gg}, (fxx-fxy)/fy={r}, lambda={lam}.")
    assert poly_eval1(G_POLY, Fr(1, 9)) == Fr(5408, 6561)
    assert poly_eval1(G_POLY, Fr(1, 16)) == Fr(65, 64)
    print("g(1/9) = 5408/6561 and g(1/16) = 65/64.")


def check_final_normalisation():
    """(7H+G)(1/9) = 605/117 (theta+1/2)Z(1/9) and
    (1365H+181G)(1/16) = 6885/8 (theta+2/5)Z(1/16), using G = rZ and
    2(1+t+t^2) H = tG + (1+t)(1+2t) theta G."""
    for t0, a, b, scale, lam in ((Fr(1, 9), 7, 1, Fr(605, 117), Fr(1, 2)),
                                 (Fr(1, 16), 1365, 181, Fr(6885, 8),
                                  Fr(2, 5))):
        r, Vt = 1 + 2 * t0, 1 + t0 + t0 * t0
        # aH + bG = c0 G + c1 theta G
        c0 = b + a * t0 / (2 * Vt)
        c1 = a * (1 + t0) * r / (2 * Vt)
        # G = rZ, theta G = 2t Z + r theta Z
        coeff_Z = c0 * r + c1 * 2 * t0
        coeff_thZ = c1 * r
        assert coeff_thZ == scale and coeff_Z == scale * lam
        assert t0 / (1 + 2 * t0) in (Fr(1, 11), Fr(1, 18))
    # scale * value of (theta+lambda)Z equals the target constants:
    #   605/117 * 81/(8 sqrt39 pi) = 5445/(104 sqrt39 pi)
    #   6885/8 * 8/(5 sqrt2 pi)   = 1377/(sqrt2 pi)
    assert Fr(605, 117) * Fr(81, 8) == Fr(5445, 104)
    assert Fr(6885, 8) * Fr(8, 5) == 1377
    # (4.14): sqrt(26/m)/(2 pi sqrt g(t0)); squares of the pi-free parts:
    #   m=3: (26/3)/(4 g(1/9)) = (81/(8 sqrt39))^2 * 4 ... compare squares
    assert Fr(26, 3) / (4 * Fr(5408, 6561)) == Fr(81, 8) ** 2 / 39
    assert Fr(26, 5) / (4 * Fr(65, 64)) == Fr(8, 5) ** 2 / 2
    print("Final normalisations in the proof of Theorem 1.1 verified.")


def main():
    X = X_series(N)
    assert X[0] == 0 and X[1] == 1 and X[2] == 0
    print("X = q + O(q^3) confirmed.")
    f3 = check_modular_equation(3, X)
    f5 = check_modular_equation(5, X)
    check_diagonals(f3, f5)
    check_multipliers(f3, f5)
    check_final_normalisation()


if __name__ == '__main__':
    main()
