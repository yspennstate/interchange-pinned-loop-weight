"""Exact-arithmetic brackets for P_theta(H) on the two-clique graph of the paper, clique rates infinite.

No floating point enters the bounds (floats are used only to print them).  With L = a+b and integers a, b,
    L^k/k! * (law after k rings) = u_k / ((p q)^k k!),   u_k integer,
and e^{-L} cancels in P = num/den.  Each ring step has total probability 1 and the weight of a state is at
most theta when theta >= 1, so the terms beyond K add to num and to den at most
    theta * L^{K+1}/(K+1)! / (1 - L/(K+2)).

The state is (m, alpha, beta) as in the paper: m points of B are reached from A, alpha is the block of T(j),
beta the block of T^{-1}(j), "0" for both when T fixes j.
"""
from fractions import Fraction
from math import factorial


def step(state, X, N):
    """Pairs (count, new state) for a ring of j with a uniform point of block X, of size N."""
    m, alpha, beta = state
    Y = "B" if X == "A" else "A"
    hit = int(alpha == X)
    k = m if X == "B" else m + (beta == "A") - (alpha == "A")
    add = int(beta == "A" and X == "B")
    if hit:
        yield 1, (m + add, "0", "0")
    if k:
        cross = int(Y == "A" and X == "B")
        yield k, (m - cross + add, X if alpha == "0" else alpha, Y)
    rest = N - hit - k
    assert rest >= 0
    if rest:
        yield rest, (m + add, X if alpha == "0" else alpha, X)


def brackets(a, b, p, q, thetas=(1, 2), K=90):
    """{theta: (lower, upper)} for P_theta(H); theta >= 1."""
    L = a + b
    assert K + 2 > L and min(thetas) >= 1
    num = {t: Fraction(0) for t in thetas}
    den = {t: Fraction(0) for t in thetas}
    u = {(0, "0", "0"): 1}
    scale = 1
    for k in range(K + 1):
        if k:
            scale *= p * q * k
        assert sum(u.values()) == (L * p * q) ** k
        for t in thetas:
            nk, dk = Fraction(0), Fraction(0)
            for (m, alpha, beta), x in u.items():
                r = m + (1 if alpha == "B" and beta == "A" else 0)
                w = Fraction(1)
                for i in range(1, r + 1):
                    w *= Fraction(i) / (t + i - 1)
                if alpha == "0":
                    nk += w * t * x
                    dk += w * t * x
                else:
                    dk += w * x
                    if alpha == "B" and beta == "B":
                        nk += w * Fraction(t) / (t + r) * x
            num[t] += nk / scale
            den[t] += dk / scale
        if k == K:
            break
        v = {}
        for state, x in u.items():
            for X, rate, N, other in (("A", a, p, q), ("B", b, q, p)):
                for count, new in step(state, X, N):
                    v[new] = v.get(new, 0) + x * rate * count * other
        u = v
    out = {}
    for t in thetas:
        tail = t * Fraction(L ** (K + 1), factorial(K + 1)) / (1 - Fraction(L, K + 2))
        out[t] = (num[t] / (den[t] + tail), (num[t] + tail) / den[t])
    return out


if __name__ == "__main__":
    F = Fraction
    ts = (F(1), F(5, 4), F(2), F(7), F(20), F(100))
    br = brackets(12, 1, 10 ** 4, 100, thetas=ts)
    for t in ts:
        lo, hi = br[t]
        print("theta=%-5s P(H) in [%.12f, %.12f]  width %.1e" % (t, lo, hi, float(hi - lo)))
    for small, large in ((F(1), F(5, 4)), (F(2), F(5, 4)), (F(2), F(1)), (F(7), F(100)), (F(7), F(2))):
        ok = br[small][1] < br[large][0]
        print("P at %s < P at %s: %s" % (small, large, "CERTIFIED" if ok else "NOT CERTIFIED"))
    for p, q in ((10 ** 4, 40), (10 ** 5, 20)):
        br = brackets(12, 1, p, q)
        gap_lo, gap_hi = br[2][0] - br[1][1], br[2][1] - br[1][0]
        print("p=%d q=%d  P_2 - P_1 in [%.6e, %.6e]  %s" % (
            p, q, gap_lo, gap_hi, "CERTIFIED NEGATIVE" if gap_hi < 0 else "not certified"))
