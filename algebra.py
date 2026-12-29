"""Exact algebra checks for Sections 2–4. Requires SymPy."""

import sympy as s


def zero(expr):
    return s.cancel(expr) == 0


def main():
    z, w, u, V, n, t, d, m, p, q, h, b, lam = s.symbols("z w u V n t d m p q h b lam")
    f = lambda x: n / x + m / (x - 1)
    g = lambda x: m / x + d * n * t**2 / (x - t)
    y = z - f(w) + lam * (z - u)
    v = w - f(z) + lam * (w - V)
    F = d * y - z - g(v) + 1 - d * t
    G = d * v - w - g(y) + 1 - d * t

    def ring(expr):
        return s.factor(expr.subs({w: n / z, m: t * (1 - n), lam: 0}))

    assert zero(ring(y) - ring(m * z / (z - n)))
    assert zero(ring(v) - ring(-m / (z - 1)))
    assert zero(ring(F)) and zero(ring(G))
    # Differentiate in w, not the z derivative used in the note.
    R = (
        (d - 1) * z**2 * (z - n) ** 2
        + (n * (z - 1) ** 2 + m * z**2) * ((z - n) ** 2 / m + d * n)
    ) / n
    A = ring(F.diff(w) / z)
    B = ring(G.diff(w) / z)
    assert zero(A - ring(R / (z * (z - n) ** 2)))
    assert zero(B - ring(R / (n * z * (z - 1) ** 2)))
    assert zero(A * (z - n) ** 2 - B * n * (z - 1) ** 2)
    assert not zero(A * (z - n) ** 2 - B * (z - 1) ** 2)
    derivative = ring(((z - n) ** 2 * F - n * (z - 1) ** 2 * G).diff(lam))
    E = -((z - 1) ** 2) * (z - n) ** 2 * (z**2 * V - n * u) / (m * z**2)
    assert zero(derivative - ring(E))
    assert not zero(derivative + ring(E))
    assert zero(E.subs({z: n / z, u: V, V: u}, simultaneous=True) + n * E / z**2)
    print("Ring identities, normal coefficients and coupling variation passed")

    # Implicit graph at infinity, through second order.
    M, N = s.symbols("M N")
    P = lambda x: M / (x - p) + N / (x - q)
    Vh = q - N * h + (M * N / (q - p) - N * b) * h**2
    assert zero(s.limit(P(Vh) + 1 / h, h, 0) - b)
    assert zero((Vh - n * b * h**2).coeff(h, 2) - (M * N / (q - p) - (N + n) * b))
    print("Second-order coefficient at infinity passed")

    # Test both tuned choices at once, leaving p unrestricted.
    R0 = n / p
    m_q = (R0 - p) * (q - p)
    m_p = n * (q - p) ** 2 / p**2
    U = q - m_q / (n / z - p)
    W = q - m_q / (z - p)
    tuned = {M: m_p, N: m_q}
    assert zero(U - P(W).subs(tuned) - z)
    assert zero(W - P(U).subs(tuned) - n / z)
    for wrong in ({M: -m_p, N: m_q}, {M: m_p, N: 2 * m_q}, {M: m_q, N: m_p}):
        assert not zero(U - P(W).subs(wrong) - z)
    for target in [1, n]:
        residual = s.factor(z**2 * E.subs({u: U, V: W}).subs(p, target))
        denom = s.denom(residual)
        assert z not in denom.free_symbols
        assert s.degree(residual, z) <= 6
        assert not zero(residual)
    print("Exceptional branch and polynomial test passed, 5 mutations rejected")


if __name__ == "__main__":
    main()
