"""Brute-force checks of Lemma 4 and Lemma 5 on small graphs, in exact arithmetic.

Points: 0 is j, 1..p is A (the pinned set), p+1..p+q is B.  A permutation is a tuple T with T[z] the image of z.
"""
from fractions import Fraction
from itertools import permutations, product
from math import factorial

import certify
import limit
from certify import step

THETAS = (Fraction(1), Fraction(5, 4), Fraction(2), Fraction(7))


def state_of(T, p):
    block = lambda z: "A" if 1 <= z <= p else "B"
    inv = {T[z]: z for z in range(len(T))}
    m = sum(1 for z in range(p + 1, len(T)) if 1 <= inv[z] <= p)
    if T[0] == 0:
        return (m, "0", "0")
    return (m, block(T[0]), block(inv[0]))


def cycles_of(S):
    seen, out = set(), []
    for z in range(len(S)):
        if z not in seen:
            cycle = set()
            while z not in cycle:
                cycle.add(z)
                z = S[z]
            seen |= cycle
            out.append(cycle)
    return out


def rising(t, r):
    value = Fraction(1)
    for i in range(r):
        value *= t + i
    return value


def check_two_evaluations(p=10 ** 12, q=10 ** 12):
    """The chain at huge p, q against the word sums, within the coupling bound of the paper."""
    ts = (Fraction(1), Fraction(5, 4), Fraction(2), Fraction(20), Fraction(100))
    a, b = certify.brackets(12, 1, p, q, thetas=ts), limit.brackets(12, 1, thetas=ts)
    for t in ts:
        assert abs(a[t][0] - b[t][0]) < Fraction(1, 10 ** 7), (t, float(a[t][0]), float(b[t][0]))
    print("chain at p=q=1e12 agrees with the word sums to 1e-7 at five values of theta")


def check_lemma4(p, q):
    n = 1 + p + q
    pins = set(range(1, p + 1))
    averaging = [(0,) + a + b for a in permutations(range(1, p + 1)) for b in permutations(range(p + 1, n))]
    for T in permutations(range(n)):
        m, alpha, beta = state_of(T, p)
        r = m + (1 if alpha == "B" and beta == "A" else 0)
        data = []
        for U in averaging:
            cycles = cycles_of(tuple(T[U[z]] for z in range(n)))
            free = sum(1 for c in cycles if not c & pins)
            data.append((free, not next(c for c in cycles if 0 in c) & pins))
        for t in THETAS:
            total = sum(t ** f for f, _ in data) / len(averaging)
            hit = sum(t ** f for f, h in data if h) / len(averaging)
            C = rising(t, q) / factorial(q)
            w = Fraction(factorial(r)) / rising(t, r) * (t if alpha == "0" else 1)
            h = 1 if alpha == "0" else (t / (t + r) if alpha == "B" and beta == "B" else 0)
            assert total == C * w and hit == C * w * h, (T, t, total, C * w, hit, C * w * h)
    print("Lemma 4 holds for p=%d q=%d, all %d permutations T" % (p, q, factorial(n)))


def check_lemma5(p, q, rings):
    points = list(range(1, p + q + 1))
    chain = {(0, "0", "0"): 1}
    for k in range(1, rings + 1):
        nxt = {}
        for state, x in chain.items():
            for X, N in (("A", p), ("B", q)):
                for count, new in step(state, X, N):
                    # weight each block ring by the block size, so that every single transposition counts once
                    nxt[new] = nxt.get(new, 0) + x * count
        chain = nxt
        direct = {}
        for word in product(points, repeat=k):
            T = list(range(p + q + 1))
            for x in word:
                T = [x if image == 0 else 0 if image == x else image for image in T]
            key = state_of(tuple(T), p)
            direct[key] = direct.get(key, 0) + 1
        assert direct == chain, (k, direct, chain)
    print("Lemma 5 holds for p=%d q=%d up to %d rings" % (p, q, rings))


if __name__ == "__main__":
    check_lemma4(2, 3)
    check_lemma4(3, 2)
    check_lemma4(3, 3)
    check_lemma5(2, 3, 6)
    check_lemma5(3, 2, 6)
    check_lemma5(4, 4, 5)
    check_two_evaluations()
    print("PASS")
