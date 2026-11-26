"""Exact verification of the two algebraic certificates (Section 3).

Checks, as identities of Laurent polynomials in u, v over Q[t]:

  (3.3)  c0 N0 = 2 D (du a0 + dv b0) - 5 (a0 du D + b0 dv D),  c0 = 60 t (1+2t)^8
  (3.7)  c1 N1 = 2 D (du a1 + dv b1) - 3 (a1 du D + b1 dv D),  c1 = 12 t^2 (1+2t)^4

where du = u d/du, dv = v d/dv, b_nu(t,u,v) = a_nu(t,v,u), and

  N0 = 8 D^{7/2} L(D^{-1/2}),
  N1 = 2 D^{5/2} ((1+4t) theta + (1+6t)) (M D^{-3/2}).

Only exact integer/rational arithmetic is used.
"""

from fractions import Fraction as Fr
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from laurent import (add, sub, mul, scale, power, theta_t, d_t, delta_u,
                     delta_v, swap_uv, lin_t, const, T, U, V, U_INV, V_INV,
                     ONE, from_rows)
from data.certificates import ODE_DATA, TRANSVERSE_DATA


def building_blocks():
    r = lin_t(1, 2)                                   # 1 + 2t
    A = mul(add(ONE, U), add(ONE, V))                 # (1+u)(1+v)
    B = mul(A, add(r, mul(T, U_INV), mul(T, V_INV)))  # A (r + t/u + t/v)
    Q = sub(r, mul(T, B))                             # r - tB
    AJ = mul(A, mul(U_INV, V_INV))                    # A/(uv)
    D = sub(mul(Q, Q), scale(mul(power(T, 3), AJ), 4))
    g = mul(lin_t(1, 4), lin_t(1, -2, -15, -16))
    h = scale(mul(mul(T, lin_t(1, 2)), lin_t(2, -35, -126)), -1)
    return dict(r=r, A=A, B=B, Q=Q, AJ=AJ, D=D, g=g, h=h)


def N0_polynomial(bb):
    D, g, h = bb['D'], bb['g'], bb['h']
    # theta^j (D^{-1/2}) = P_j D^{-j-1/2}
    P = [ONE]
    for j in range(3):
        P.append(sub(mul(D, theta_t(P[j])),
                     scale(mul(theta_t(D), P[j]), Fr(2 * j + 1, 2))))
    tg, ttg, th = theta_t(g), theta_t(theta_t(g)), theta_t(h)
    inner = add(mul(g, P[3]),
                scale(mul(mul(tg, P[2]), D), Fr(3, 2)),
                mul(mul(sub(scale(ttg, Fr(1, 2)), h), P[1]), power(D, 2)),
                scale(mul(th, power(D, 3)), Fr(-1, 2)))
    return scale(inner, 8), P


def M_polynomial(bb):
    D, B, Q, AJ, r = bb['D'], bb['B'], bb['Q'], bb['AJ'], bb['r']
    Vt = lin_t(1, 1, 1)                               # 1 + t + t^2
    part1 = scale(mul(Vt, add(mul(B, Q), scale(mul(power(T, 2), AJ), 2))), 2)
    part2 = mul(lin_t(3, 2), D)
    part3 = scale(mul(mul(lin_t(1, 1), r), d_t(D)), Fr(1, 2))
    return add(part1, scale(part2, -1), part3)


def N1_polynomial(bb, M):
    D = bb['D']
    a = lin_t(1, 4)
    return add(scale(mul(mul(a, D), theta_t(M)), 2),
               scale(mul(mul(a, M), theta_t(D)), -3),
               scale(mul(mul(lin_t(1, 6), M), D), 2))


def certificate_rhs(a, D, kappa):
    b = swap_uv(a)
    return sub(scale(mul(D, add(delta_u(a), delta_v(b))), 2),
               scale(add(mul(a, delta_u(D)), mul(b, delta_v(D))), kappa))


def main():
    bb = building_blocks()
    D = bb['D']
    assert all(c != 0 for c in D.values())
    # D(0,u,v) = 1
    assert {e: c for e, c in D.items() if e[2] == 0} == {(0, 0, 0): 1}
    print(f"D has {len(D)} monomials; D(0,u,v) = 1.")

    N0, _ = N0_polynomial(bb)
    assert all(Fr(c).denominator == 1 for c in N0.values())
    c0 = scale(mul(T, power(lin_t(1, 2), 8)), 60)
    a0 = from_rows(ODE_DATA)
    lhs = mul(c0, N0)
    rhs = certificate_rhs(a0, D, 5)
    assert sub(lhs, rhs) == {}, "certificate (3.3) fails"
    print(f"(3.3) verified exactly: a0 has {len(a0)} monomials, "
          f"N0 has {len(N0)} monomials.")

    M = M_polynomial(bb)
    N1 = N1_polynomial(bb, M)
    c1 = scale(mul(power(T, 2), power(lin_t(1, 2), 4)), 12)
    a1 = from_rows(TRANSVERSE_DATA)
    assert sub(mul(c1, N1), certificate_rhs(a1, D, 3)) == {}, \
        "certificate (3.7) fails"
    print(f"(3.7) verified exactly: a1 has {len(a1)} monomials, "
          f"N1 has {len(N1)} monomials.")

    # Sanity: a corrupted certificate must fail.
    bad = dict(a0)
    key = next(iter(bad))
    bad[key] += 1
    assert sub(mul(c0, N0), certificate_rhs(bad, D, 5)) != {}
    print("Negative control: perturbing one coefficient of a0 breaks (3.3).")


if __name__ == '__main__':
    main()
