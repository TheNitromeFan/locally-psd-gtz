#!/usr/bin/env python3
"""Exact checks for the eight <=5-direction GTZ(7,3) equality frames.

Only Python's standard library is used.  Radical arithmetic is exact.
The classification theorem itself is in low_direction_equality.tex;
this program checks its finite endpoint inventory and all 35 block tests.
"""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import gcd, isqrt
import json


class Radical:
    def __init__(self, terms=None):
        if isinstance(terms, Radical):
            self.terms = dict(terms.terms)
        elif isinstance(terms, dict):
            self.terms = {r: F(c) for r, c in terms.items() if c}
        else:
            self.terms = {1: F(terms)} if terms else {}

    def __add__(self, other):
        d = dict(self.terms)
        for r, c in Radical(other).terms.items():
            d[r] = d.get(r, F(0)) + c
        return Radical(d)

    __radd__ = __add__

    def __neg__(self):
        return Radical({r: -c for r, c in self.terms.items()})

    def __sub__(self, other):
        return self + -Radical(other)

    def __rsub__(self, other):
        return Radical(other) + -self

    def __mul__(self, other):
        d = {}
        for r, c in self.terms.items():
            for s, e in Radical(other).terms.items():
                g = gcd(r, s)
                t = r * s // (g * g)
                d[t] = d.get(t, F(0)) + c * e * g
        return Radical(d)

    __rmul__ = __mul__

    def __truediv__(self, other):
        return self * (1 / F(other))

    def __eq__(self, other):
        return self.terms == Radical(other).terms

    def rational(self):
        assert set(self.terms) <= {1}, self.terms
        return self.terms.get(1, F(0))


def sqrt_fraction(x):
    x = F(x)
    assert x >= 0
    if not x:
        return Radical()
    n = x.numerator * x.denominator
    outside, inside, p = 1, 1, 2
    while p * p <= n:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        outside *= p ** (e // 2)
        if e % 2:
            inside *= p
        p += 1
    inside *= n
    return Radical({inside: F(outside, x.denominator)})


def matrix_product(a, b):
    return [[sum((a[i][k] * b[k][j] for k in range(len(b))), Radical())
             for j in range(len(b[0]))] for i in range(len(a))]


def transpose(a):
    return list(map(list, zip(*a)))


def determinant(a):
    n = len(a)
    ans = Radical()
    for pi in permutations(range(n)):
        sign = (-1) ** sum(pi[i] > pi[j] for i in range(n) for j in range(i+1, n))
        term = Radical(sign)
        for i in range(n):
            term = term * a[i][pi[i]]
        ans += term
    return ans


def rank_rational(a):
    a = [list(map(F, row)) for row in a]
    r = 0
    for c in range(len(a[0])):
        piv = next((i for i in range(r, len(a)) if a[i][c]), None)
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        v = a[r][c]
        a[r] = [x / v for x in a[r]]
        for i in range(len(a)):
            if i != r and a[i][c]:
                v = a[i][c]
                a[i] = [x - v*y for x, y in zip(a[i], a[r])]
        r += 1
        if r == len(a):
            break
    return r


def expand_groups(p, ms):
    rows = [i for i, m in enumerate(ms) for _ in range(m)]
    return [[p[i][j] * sqrt_fraction(F(1, ms[i] * ms[j])) for j in rows] for i in rows]


def four_directions(ms):
    aa = [F(7-m, 21) for m in ms]
    p = [[Radical(int(i == j)) - sqrt_fraction(aa[i]*aa[j])
          for j in range(4)] for i in range(4)]
    return expand_groups(p, ms)


def five_directions(ms):
    groups = ((0, 1), (2, 3), (4,))
    w = [F(m, 7) for m in ms]
    theta = [sum(w[i] for i in g) for g in groups]
    t = [len(g)-theta[a] for a, g in enumerate(groups)]
    q = [theta[a]*(1-theta[a])/t[a] for a in range(3)]
    c = [sqrt_fraction(qi/sum(q)) for qi in q]
    e = [[Radical() for _ in range(3)] for _ in range(5)]
    for a, group in enumerate(groups):
        for i in group:
            e[i][a] = sqrt_fraction((1-w[i])/t[a])
    r = [[Radical(int(a == b))-c[a]*c[b] for b in range(3)] for a in range(3)]
    qmat = matrix_product(matrix_product(e, r), transpose(e))
    p = [[Radical(int(i == j))-qmat[i][j] for j in range(5)] for i in range(5)]
    return expand_groups(p, ms)


def verify(p, expected_directions, expected_marks=None, expected_zeros=None):
    assert len(p) == 7
    assert p == transpose(p)
    assert matrix_product(p, p) == p
    d = [p[i][i].rational() for i in range(7)]
    assert sum(d) == 3
    assert all(F(1, 7) < x <= F(5, 7) for x in d)
    groups = []
    for i in range(7):
        for g in groups:
            j = g[0]
            if d[i]*d[j] == (p[i][j]*p[i][j]).rational():
                g.append(i)
                break
        else:
            groups.append([i])
    assert len(groups) == expected_directions
    outer = [[(p[i][j]*p[i][j]).rational() for j in range(7)] for i in range(7)]
    outer_rank = rank_rational(outer)
    assert outer_rank == expected_directions
    marked, zero, negative = [], [], []
    q = {}
    for S in combinations(range(7), 3):
        b = [[p[i][j] for j in S] for i in S]
        q[S] = determinant(b).rational()
        assert q[S] >= 0
        shifted = [[b[i][j]-F(int(i == j), 7) for j in range(3)] for i in range(3)]
        e1 = sum(shifted[i][i].rational() for i in range(3))
        e2 = sum(determinant([[shifted[i][i],shifted[i][j]],
                              [shifted[j][i],shifted[j][j]]]).rational()
                 for i,j in combinations(range(3),2))
        e3 = determinant(shifted).rational()
        assert e1 > 0
        if e3 > 0:
            # Every positive shifted determinant here is a rank-one triple,
            # hence a failed test with two eigenvalues below the threshold.
            assert q[S] == 0 and e2 < 0
            assert all((b[i][i]*b[j][j]-b[i][j]*b[j][i]).rational() == 0
                       for i,j in combinations(range(3),2))
            marked.append(tuple(i+1 for i in S))
        elif e3 == 0:
            # For a real symmetric 3x3 matrix, nonnegative elementary
            # symmetric coefficients imply nonnegative eigenvalues.
            assert e2 >= 0
            zero.append(tuple(i+1 for i in S))
        else:
            negative.append(tuple(i+1 for i in S))
    assert sum(q.values()) == 1
    assert zero
    if expected_marks is not None:
        assert marked == expected_marks, (marked, expected_marks)
    if expected_zeros is not None:
        assert len(zero) == expected_zeros
    return {"diagonals":list(map(str,d)),"directions":[[i+1 for i in g]for g in groups],
            "outer_product_span":outer_rank,"marked":marked,"zero_good":len(zero),
            "negative":len(negative),"min_diagonal":str(min(d)),
            "shifted_zero_triples":zero}


def main():
    results = []
    for ms in ((4,1,1,1),(3,2,1,1),(2,2,2,1)):
        r = verify(four_directions(ms),4)
        r.update(multiplicities=ms,kind="four_direction")
        results.append(r)
    cases = [((3,1,1,1,1),[(1,2,3)],18),
             ((1,1,1,1,3),[(5,6,7)],16),
             ((2,2,1,1,1),[],20),
             ((2,1,2,1,1),[],21),
             ((2,1,1,1,2),[],19)]
    for ms, marks, zeros in cases:
        r = verify(five_directions(ms),5,marks,zeros)
        r.update(multiplicities=ms,kind="five_direction")
        results.append(r)
    assert sorted(len(r["marked"]) for r in results) == [0,0,0,0,1,1,1,4]
    print(json.dumps({"status":"PASS","checked_endpoints":8,"results":results},indent=2))


if __name__ == "__main__":
    main()
