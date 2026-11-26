"""Upper-triangular coefficient arrays of the symmetric modular polynomials
f_3 and f_5 (Appendix A).  Row i lists c_{ij} for j = i, i+1, ..., m+1, and

    f_m(x, y) = sum_{i <= j} c_{ij} (x^i y^j + x^j y^i)   (i < j),
                             c_{ii} x^i y^i                (i = j).
"""

MATRICES = {
    3: [[0, 0, 0, 0, 1],
        [-1, 0, 12, 12],
        [30, 84, 54],
        [164, 108],
        [81]],
    5: [[0, 0, 0, 0, 0, 0, 1],
        [-1, 0, 20, 20, -30, -20],
        [130, 580, 795, 420, 150],
        [1255, -20, -1280, -500],
        [-2320, -820, 625],
        [1054, 0],
        [0]],
}


def modular_polynomial(m):
    """Return f_m as a dict {(i, j): c} of monomials x^i y^j."""
    f = {}
    for i, row in enumerate(MATRICES[m]):
        for j, c in enumerate(row, start=i):
            if c == 0:
                continue
            f[(i, j)] = f.get((i, j), 0) + c
            if i != j:
                f[(j, i)] = f.get((j, i), 0) + c
    return f
