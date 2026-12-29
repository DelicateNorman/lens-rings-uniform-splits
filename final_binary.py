"""Independent symbolic checks for Sections 9–11."""

import sympy as sp


def main():
    x, z, b2, b3, K, n, m, L, A, B = sp.symbols("x z b2 b3 K n m L A B")

    def beta(x):
        return K * x - b2 * x**2 + b3 * x**3

    F = sp.expand(x + beta(-beta(x)))
    assert F.coeff(x, 1) == 1 - K**2
    assert sp.cancel(F.coeff(x, 2) - K * (1 - K) * b2) == 0
    assert sp.cancel(F.coeff(x, 3).subs(K, 1) + 2 * (b3 - b2**2)) == 0
    print("Linear, quadratic and neutral cubic coefficients passed")
    y = m * z / (z - n)
    v = -m / (z - 1)
    C = n * (z - 1) ** 2 + K * (z - n) ** 2
    W = (K + (1 - K**2) * (z - n) ** 2 / C) * (L + y) - (L + v)
    # Solve the first equation at first order and evaluate the second directly.
    h = sp.solve((A + K * B) * x - L - y, x)[0]
    actual = ((B + K * A) * h - L - v).subs(A, n * (z - 1) ** 2 * B / (z - n) ** 2)
    assert sp.cancel(W - actual) == 0
    assert sp.cancel(((z - 1) * W).cancel().subs(z, 1) - m) == 0
    assert sp.cancel(((z - n) * W).cancel().subs(z, n) - K * m * n) == 0
    assert sp.cancel(W - K * (L + y) + (L + v)) != 0
    assert sp.cancel(W + L + v) != 0
    assert (
        sp.cancel(W - (K + (1 - K**2) * n * (z - 1) ** 2 / C) * (L + y) + (L + v)) != 0
    )
    print("Displaced graph and both boundary residues passed, 3 mutations rejected")
    for r in (1, 3):
        charge = 15 * r + 6 * r + 4 * r + 2
        assert charge == {1: 27, 3: 77}[r]
        assert charge < 31 * r
    assert 27 + 2 * 31 + 2 * 33 == 155
    assert 3 * 31 + 2 * 33 == 159
    print("Simple and triple fiber counts passed")


if __name__ == "__main__":
    main()
