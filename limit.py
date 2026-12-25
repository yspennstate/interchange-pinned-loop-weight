"""Exact-arithmetic brackets for the limit function Phi_theta(a, b) of the paper, theta >= 1, integers a, b.

A word of length n has weight a^(letters A) b^(letters B) / n!, times e^(-a-b), which cancels in the ratio.
r is the number of places where a B follows an A, read cyclically.
"""
from fractions import Fraction
from math import factorial


def brackets(a, b, thetas=(1, 2), K=90):
    """{theta: (lower, upper)} for Phi_theta(a, b)."""
    L = a + b
    assert K + 2 > L and min(thetas) >= 1
    num = {t: Fraction(t) for t in thetas}  # the empty word
    den = {t: Fraction(t) for t in thetas}
    words = {("A", "A", 0): a, ("B", "B", 0): b}  # (first letter, last letter, AB steps) -> weight
    for n in range(1, K + 1):
        assert sum(words.values()) == L ** n
        for t in thetas:
            nk, dk = Fraction(0), Fraction(0)
            for (first, last, m), x in words.items():
                r = m + (1 if first == "B" and last == "A" else 0)
                w = Fraction(1)
                for i in range(1, r + 1):
                    w *= Fraction(i) / (t + i - 1)
                dk += w * x
                if first == "B" and last == "B":
                    nk += w * Fraction(t) / (t + r) * x
            num[t] += nk / factorial(n)
            den[t] += dk / factorial(n)
        if n == K:
            break
        longer = {}
        for (first, last, m), x in words.items():
            for letter, rate in (("A", a), ("B", b)):
                key = (first, letter, m + (1 if last == "A" and letter == "B" else 0))
                longer[key] = longer.get(key, 0) + x * rate
        words = longer
    out = {}
    for t in thetas:
        tail = t * Fraction(L ** (K + 1), factorial(K + 1)) / (1 - Fraction(L, K + 2))
        out[t] = (num[t] / (den[t] + tail), (num[t] + tail) / den[t], den[t], num[t])
    return out


if __name__ == "__main__":
    from math import exp

    F = Fraction
    ts = (F(1), F(5, 4), F(2), F(20), F(100))
    br = brackets(12, 1, thetas=ts)
    for t in ts:
        lo, hi, den, _ = br[t]
        print("theta=%-5s Phi in [%.12f, %.12f]  D = %.6f" % (t, lo, hi, float(den) * exp(-13)))
    pairs = ((F(1), F(5, 4)), (F(2), F(5, 4)), (F(20), F(2)), (F(20), F(100)), (F(2), F(1)))
    for small, large in pairs:
        ok = br[small][1] < br[large][0]
        print("Phi at %s < Phi at %s: %s, margin %.3e" % (
            small, large, "CERTIFIED" if ok else "NOT CERTIFIED", float(br[large][0] - br[small][1])))
    # coupling bound of the paper: |Phi_pq - Phi| <= 2 theta eps / (D - theta eps), eps = a^2/(2p) + b^2/(2q)
    eps = F(144, 2 * 10 ** 9) + F(1, 2 * 10 ** 9)
    err = {t: float(2 * t * eps) / (float(br[t][2]) * exp(-13) - float(t * eps)) for t in ts}
    for small, large in pairs:
        ok = err[small] + err[large] < float(br[large][0] - br[small][1])
        print("p, q >= 1e9: error %.1e + %.1e below the margin: %s" % (err[small], err[large], ok))
