"""Exact tests of the signed local-order rule by independent resultants."""

from itertools import product

import sympy as sp

x, y, s = sp.symbols("x y s")


def check(h, r, j, b, k):
    # F = H A + s^k, G = H B. All central branches at x=0 have y=0.
    # Multiple components occur when r is not coprime to h.
    H = y**h - x**r
    A = y - 2 * x**j
    B = y + 3 * x**b
    # An analytic translation in Y and a combination of the two equations.
    F = (H * A + s**k).subs(y, y + s)
    G = (H * B).subs(y, y + s) + s * F
    J = sp.Poly(sp.resultant(F, G, y), s, x)
    degree_s, degree_x = min(J.monoms())
    # On H=0 the first coefficient for G is -B/A on each sheet.
    i_ah = min(h * j, r)
    i_bh = min(h * b, r)
    i_ab = min(j, b)
    signed = i_bh - i_ah
    predicted = i_ab + i_ah + signed
    assert (degree_s, degree_x) == (h * k, predicted)
    assert degree_x != predicted - i_ab
    assert degree_x != predicted - i_ah
    if signed != 0:
        assert degree_x != predicted - signed
    return signed


def main():
    trials = poles = zeros = 0
    for values in product((1, 2, 3, 4), (2, 5), (1, 3), (1, 2), (1, 4, 7)):
        signed = check(*values)
        trials += 1
        poles += signed < 0
        zeros += signed > 0
    print(
        trials,
        "exact resultant checks with",
        poles,
        "poles and",
        zeros,
        "positive correction orders",
    )
    print(2 * trials + poles + zeros, "omitted local terms rejected")


if __name__ == "__main__":
    main()
