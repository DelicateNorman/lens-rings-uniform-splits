"""Check the exceptional boundary charts by rational functions and polynomial jets."""

import sympy as sp

z, n, t, d, x, K = sp.symbols("z n t d x K")
m = t * (1 - n)
C = 1 - d * t


def f(z):
    return n / z + m / (z - 1)


def g(y):
    return m / y + d * n * t**2 / (y - t)


def zero(expr):
    return sp.cancel(expr) == 0


def pivots():
    y = m * z / (z - n)
    gp = g(x).diff(x).subs(x, y)
    bracket = -d * (z - n) ** 2 - n * (z - 1) ** 2 * gp
    expected = n * (z - 1) ** 2 * (z - n) ** 2 / (m * z**2)
    assert zero(bracket - expected)
    assert not zero(bracket + expected)
    assert not zero(bracket + d * (z - n) ** 2 - expected)

    # v_z=K. Taylor coefficients of the two analytic rows at p=1.
    Y, h = sp.symbols("Y h")
    v = t + K * h
    row1 = sp.cancel(d * v - 1 - g(1 / Y) + C)
    row2 = sp.cancel(Y * (v - t) * (d / Y - (n + h) - g(v) + C))
    deriv = sp.Matrix([row1, row2]).jacobian([h, Y]).subs({Y: 0, h: 0})
    assert zero(deriv.det() - d * K * m)
    assert zero(deriv[0, 1] + m + d * n * t**2)
    assert not zero(deriv[0, 1] + d * n * t**2)
    print("p=1 multiplier and derivative determinant passed, 3 mutations rejected")


def cubic(a, b, c):
    # Independent test at p=n, using the one-variable graph at T=0.
    N, T, D = map(sp.Rational, (a, b, c))
    M = T * (1 - N)
    h, Y = sp.symbols("h Y")
    # z=1+h, w=n. Solve G=0 up to cubic degree from cleared coefficients.
    v = N - N / (1 + h) - M / h
    C0 = 1 - D * T
    poly = sp.cancel(
        h * (1 + h) * Y * (Y - T) * (D * v - N - M / Y - D * N * T**2 / (Y - T) + C0)
    )
    assert sp.cancel(poly.diff(Y).subs({h: 0, Y: T})) != 0
    yseries = T
    r = sp.Symbol("r")
    for j in (1, 2, 3):
        equation = sp.expand(poly.subs(Y, yseries + r * h**j)).coeff(h, j)
        yseries += sp.solve(equation, r)[0] * h**j
    F = sp.cancel(D * yseries - 1 - h - M / v - D * N * T**2 / (v - T) + C0)
    num, den = F.as_numer_denom()
    assert den.subs(h, 0) != 0
    assert all(num.coeff(h, j) == 0 for j in range(3))
    coeff = num.coeff(h, 3) / den.subs(h, 0)
    assert coeff == N * (M + N * T**2) / M**2
    assert coeff != N * M / M**2


def main():
    pivots()
    count = 0
    for N, T in [
        ("2", "-1"),
        ("3", "-2/5"),
        ("4/3", "-7/4"),
        ("1/2", "3"),
        ("4/9", "1"),
        ("1/7", "1/11"),
    ]:
        for D in ("2", "7/4", "37/3"):
            cubic(N, T, D)
            count += 1
    print(count, "independent cubic-order tests passed, dropped terms rejected")


if __name__ == "__main__":
    main()
