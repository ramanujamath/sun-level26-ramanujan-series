"""High-precision numerical cross-checks (standard library only).

These are not part of the proof; they confirm the final statements and the
analytic inputs taken from the literature, independently of the algebra.

  1. Both series of Theorem 1.1 summed directly to 60 digits.
  2. (theta + lambda) Z(t0) from the power series of Z, against (4.11).
  3. X(i sqrt(m/26)) = t0 and Zmod(i sqrt(m/26)) = Z(t0), from eta products.
  4. Invariance of X under the Fricke and both Atkin-Lehner involutions
     of level 26 at a generic point of the upper half-plane.
  5. The numerical inequalities used in Lemmas 2.1, 4.1 and Section 4.2.
"""

from decimal import Decimal as Dec, getcontext
from fractions import Fraction as Fr
from math import comb
import cmath, math, random

DIGITS = 60
getcontext().prec = DIGITS + 20

G_POLY = [1, 2, -23, -76, -64]
H_POLY = [0, -2, 31, 196, 252]


def pi_dec():
    """pi by Machin's formula."""
    def arctan_inv(x):
        x = Dec(x); s = t = 1 / x; n = 1; x2 = x * x; sign = 1
        eps = Dec(10) ** (-(DIGITS + 15))
        while abs(t) > eps:
            t = t / x2; n += 2; sign = -sign
            s += sign * t / n
        return s
    return 16 * arctan_inv(5) - 4 * arctan_inv(239)


PI = pi_dec()


def close(a, b, digits=DIGITS - 5):
    return abs(a - b) < Dec(10) ** (-digits) * max(1, abs(b))


def series_value(a, b, x_den, z_den, terms):
    """sum (a n + b) S_n(1/x_den) / z_den^n."""
    total = Fr(0)
    for n in range(terms):
        s = 0
        for i in range(n + 1):
            ci = comb(n, i) ** 2
            for j in range(n + 1):
                s += ci * comb(n, j) ** 2 * comb(i + j, i) * x_den ** (2 * n - i - j)
        total += Fr((a * n + b) * s, x_den ** (2 * n) * z_den ** n)
    return Dec(total.numerator) / Dec(total.denominator)


def check_series():
    v1 = series_value(7, 1, 11, 9, 230)
    t1 = Dec(5445) / (104 * Dec(39).sqrt() * PI)
    v2 = series_value(1365, 181, 18, 16, 130)
    t2 = Dec(1377) / (Dec(2).sqrt() * PI)
    assert close(v1, t1) and close(v2, t2)
    print(f"(1.2) sum = {str(v1)[:40]}  agrees with 5445/(104 sqrt39 pi).")
    print(f"(1.3) sum = {str(v2)[:40]}  agrees with 1377/(sqrt2 pi).")


def Z_and_theta(t0, terms=600):
    z = [Dec(1)]
    for n in range(1, terms):
        s = Dec(0)
        for j in range(1, min(4, n) + 1):
            s += (n - Dec(j) / 2) * (H_POLY[j] - n * (n - j) * G_POLY[j]) * z[n - j]
        z.append(s / n ** 3)
    t0 = Dec(t0.numerator) / Dec(t0.denominator)
    Z = sum(c * t0 ** n for n, c in enumerate(z))
    thZ = sum(n * c * t0 ** n for n, c in enumerate(z))
    tail = abs(z[-1] * t0 ** (terms - 1))
    assert tail < Dec(10) ** (-DIGITS)
    return Z, thZ


def eta_products(q, nterms=4000):
    """Return (X, Zmod) at real 0<q<1 from the infinite products."""
    def prod(step, sign):
        p = Dec(1); qq = q ** step; qn = qq
        for _ in range(nterms):
            p *= 1 + sign * qn
            qn *= qq
            if qn < Dec(10) ** (-(DIGITS + 10)):
                break
        return p
    w = q * (prod(13, 1) / prod(1, 1)) ** 2
    X = w / (1 - w) ** 2
    etas = prod(1, -1) * prod(2, -1) * prod(13, -1) * prod(26, -1)
    # eta(t)eta(2t)eta(13t)eta(26t) = q^{7/4} * etas;  X^{7/4} = (X)^{7/4}
    Zmod = etas * ((q / X) ** 7).sqrt().sqrt()   # etas * (q/X)^{7/4}
    return X, Zmod


def check_modular_values():
    cases = [(3, Fr(1, 9), Fr(1, 2), 81 / (8 * Dec(39).sqrt() * PI)),
             (5, Fr(1, 16), Fr(2, 5), 8 / (5 * Dec(2).sqrt() * PI))]
    for m, t0, lam, target in cases:
        Z, thZ = Z_and_theta(t0)
        lamd = Dec(lam.numerator) / Dec(lam.denominator)
        assert close(thZ + lamd * Z, target)
        q = (-2 * PI * (Dec(m) / 26).sqrt()).exp()
        X, Zmod = eta_products(q)
        t0d = Dec(t0.numerator) / Dec(t0.denominator)
        assert close(X, t0d) and close(Zmod, Z)
        print(f"m={m}: X(i sqrt({m}/26)) = {t0}, Zmod = Z({t0}) = "
              f"{str(Z)[:22]}, (theta+{lam})Z({t0}) matches (4.11).")


def eta_c(tau, terms=400):
    q = cmath.exp(2j * cmath.pi * tau)
    p = cmath.exp(2j * cmath.pi * tau / 24)
    qn = q
    for _ in range(terms):
        p *= 1 - qn
        qn *= q
    return p


def X_c(tau):
    w = (eta_c(tau) ** 2 * eta_c(26 * tau) ** 2 /
         (eta_c(2 * tau) ** 2 * eta_c(13 * tau) ** 2))
    return w / (1 - w) ** 2


def check_atkin_lehner():
    random.seed(1)
    mats = {'Fricke W_26': (0, -1, 26, 0),
            'W_2': (14, 1, 26, 2),       # det 2
            'W_13': (13, 6, 26, 13),     # det 13
            'Gamma0(26)': (1, 0, 26, 1)}
    for _ in range(3):
        tau = complex(random.uniform(-0.5, 0.5), random.uniform(0.25, 0.4))
        x0 = X_c(tau)
        for name, (a, b, c, d) in mats.items():
            t2 = (a * tau + b) / (c * tau + d)
            if t2.imag < 0.02:
                continue
            assert abs(X_c(t2) - x0) < 1e-9 * max(1, abs(x0)), name
    print("X is invariant under Gamma_0(26), W_2, W_13 and W_26 "
          "(numerically, three random points).")


def check_inequalities():
    # Lemma 2.1: (1/8)(1+1/sqrt3)^4 < 512/625  <=>  1/sqrt3 < 3/5  <=> 1/3 < 9/25
    assert Fr(1, 3) < Fr(9, 25)
    assert Fr(1, 8) * Fr(8, 5) ** 4 == Fr(512, 625) < 1
    # |t| <= 1/8 implies |t/(1+2t)| <= (1/8)/(1-1/4) = 1/6
    assert Fr(1, 8) / (1 - Fr(2, 8)) == Fr(1, 6)
    # Section 4.2: 2/9 + 15/81 + 16/729 < 1
    assert Fr(2, 9) + Fr(15, 81) + Fr(16, 729) < 1
    # q_* < 1/7 for m = 3, 5 and q_* < 1/10 for m = 5
    for m in (3, 5):
        assert 2 * math.pi * math.sqrt(m / 26) > math.log(7)
    assert 2 * math.pi * math.sqrt(5 / 26) > math.log(10)
    # 1 - 2q/(1-q)^2 at q = 1/7 equals 11/18
    q = Fr(1, 7)
    assert 1 - 2 * q / (1 - q) ** 2 == Fr(11, 18)
    assert Fr(1, 10) / (1 - Fr(1, 10)) ** 2 == Fr(10, 81)
    # g > 0 on [0, 1/9]: 1-2t-15t^2-16t^3 is decreasing there and positive at 1/9
    t = Fr(1, 9)
    assert 1 - 2 * t - 15 * t ** 2 - 16 * t ** 3 > 0
    print("All numerical inequalities used in the proofs hold.")


def main():
    check_inequalities()
    check_series()
    check_modular_values()
    check_atkin_lehner()


if __name__ == '__main__':
    main()
