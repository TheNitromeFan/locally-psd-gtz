#!/usr/bin/env python3
"""Exact icosahedral attainment of tau=4*sqrt(5)-9 for (n,k,d)=(6,3,3).

Standard-library Python only. All proof calculations take place in Q(sqrt(5)).
No floating-point arithmetic is used, including in positivity decisions.

This verifies a feasible example (an upper bound on the minimum). It does not
prove the matching universal lower bound.
"""

if not __debug__:
    raise SystemExit("Run this verifier without -O or -OO.")

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
import json


@dataclass(frozen=True)
class Q5:
    a: Fraction = Fraction(0)
    b: Fraction = Fraction(0)

    def __post_init__(self):
        object.__setattr__(self, "a", Fraction(self.a))
        object.__setattr__(self, "b", Fraction(self.b))

    @staticmethod
    def coerce(value):
        return value if isinstance(value, Q5) else Q5(value)

    def __add__(self, other):
        other = Q5.coerce(other)
        return Q5(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Q5(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-Q5.coerce(other))

    def __rsub__(self, other):
        return Q5.coerce(other) - self

    def __mul__(self, other):
        other = Q5.coerce(other)
        return Q5(self.a * other.a + 5 * self.b * other.b,
                  self.a * other.b + self.b * other.a)

    __rmul__ = __mul__

    def inverse(self):
        denominator = self.a * self.a - 5 * self.b * self.b
        if denominator == 0:
            raise ZeroDivisionError("zero element of Q(sqrt(5))")
        return Q5(self.a / denominator, -self.b / denominator)

    def __truediv__(self, other):
        return self * Q5.coerce(other).inverse()

    def __rtruediv__(self, other):
        return Q5.coerce(other) / self

    def __pow__(self, exponent):
        if not isinstance(exponent, int):
            raise TypeError("integer exponent required")
        if exponent < 0:
            return self.inverse() ** (-exponent)
        result, base = Q5(1), self
        while exponent:
            if exponent & 1:
                result = result * base
            base = base * base
            exponent //= 2
        return result

    def sign(self):
        """Sign in the real embedding with sqrt(5)>0, using rational tests."""
        a, b = self.a, self.b
        if b == 0:
            return (a > 0) - (a < 0)
        if b > 0:
            if a >= 0:
                return 1
            difference = 5 * b * b - a * a
        else:
            if a <= 0:
                return -1
            difference = a * a - 5 * b * b
        return (difference > 0) - (difference < 0)

    def __bool__(self):
        return bool(self.a or self.b)

    def pair(self):
        return [str(self.a), str(self.b)]


ZERO = Q5()
ONE = Q5(1)
ROOT5 = Q5(0, 1)


def eye(n):
    return [[Q5(int(i == j)) for j in range(n)] for i in range(n)]


def transpose(A):
    return [list(row) for row in zip(*A)]


def matmul(A, B):
    BT = transpose(B)
    return [[sum((a * b for a, b in zip(row, col)), ZERO)
             for col in BT] for row in A]


def scale(scalar, A):
    return [[scalar * entry for entry in row] for row in A]


def add(A, B):
    return [[a + b for a, b in zip(row, other)]
            for row, other in zip(A, B)]


def determinant(A):
    A = [[Q5.coerce(entry) for entry in row] for row in A]
    n = len(A)
    result = ONE
    for j in range(n):
        pivot = next((i for i in range(j, n) if A[i][j]), None)
        if pivot is None:
            return ZERO
        if pivot != j:
            A[pivot], A[j] = A[j], A[pivot]
            result = -result
        value = A[j][j]
        result = result * value
        for i in range(j + 1, n):
            ratio = A[i][j] / value
            for k in range(j + 1, n):
                A[i][k] = A[i][k] - ratio * A[j][k]
            A[i][j] = ZERO
    return result


def principal(A, K):
    return [[A[i][j] for j in K] for i in K]


def column_minor(V, K):
    return determinant([[row[j] for j in K] for row in V])


def verify():
    phi = (ONE + ROOT5) / 2
    alpha = ROOT5 - 2
    tau = 4 * ROOT5 - 9
    assert alpha.sign() == 1 and tau.sign() == -1
    assert tau == -(alpha ** 2)

    C_int = [
        [0, 1, 1, 1, 1, -1],
        [1, 0, -1, -1, 1, -1],
        [1, -1, 0, 1, 1, 1],
        [1, -1, 1, 0, -1, -1],
        [1, 1, 1, -1, 0, 1],
        [-1, -1, 1, -1, 1, 0],
    ]
    C = [[Q5(entry) for entry in row] for row in C_int]
    I6, I3 = eye(6), eye(3)
    assert C == transpose(C)
    assert matmul(C, C) == scale(Q5(5), I6)
    assert sum(C[i][i] for i in range(6)) == ZERO

    # One member of each antipodal pair of vertices of a regular icosahedron.
    V = [[ZERO, ZERO, ONE, -ONE, phi, phi],
         [ONE, -ONE, phi, phi, ZERO, ZERO],
         [phi, phi, ZERO, ZERO, ONE, -ONE]]
    h = 5 + ROOT5
    assert matmul(V, transpose(V)) == scale(h, I3)
    P = scale(ONE / h, matmul(transpose(V), V))
    assert P == scale(Q5(Fraction(1, 2)), add(I6, scale(ONE / ROOT5, C)))
    assert matmul(P, P) == P
    assert P == transpose(P)
    assert sum(P[i][i] for i in range(6)) == Q5(3)

    A = scale(alpha, add(scale(Q5(2), I6), scale(Q5(-1), C)))
    assert A == add(I6, scale(tau - 1, P))
    assert matmul(add(A, scale(Q5(-1), I6)),
                  add(A, scale(-tau, I6))) == scale(ZERO, I6)
    assert sum(A[i][i] for i in range(6)) == 3 + 3 * tau
    # Symmetry, P^2=P, and trace(P)=3 give the exact spectral multiplicities.

    minors = {1: [], 2: [], 3: []}
    zero_triples, positive_triples = [], []
    for size in (1, 2, 3):
        for K in combinations(range(6), size):
            value = determinant(principal(A, K))
            assert value.sign() >= 0
            if size == 1:
                assert value == 2 * alpha
            elif size == 2:
                assert value == 3 * alpha ** 2
            else:
                i, j, k = K
                triangle_sign = C_int[i][j] * C_int[i][k] * C_int[j][k]
                expected = ZERO if triangle_sign == 1 else 4 * alpha ** 3
                assert value == expected
                (zero_triples if value == ZERO else positive_triples).append(
                    [i + 1 for i in K])
            minors[size].append(value.pair())
    assert len(zero_triples) == len(positive_triples) == 10

    # Work with unnormalized Plucker coordinates, all in Q(sqrt(5)).
    triples = list(combinations(range(6), 3))
    plucker = {J: column_minor(V, J) for J in triples}
    W = sum((x ** 2 for x in plucker.values()), ZERO)
    assert W == h ** 3 and W.sign() == 1
    plucker_relation_count = 0
    for I in combinations(range(6), 2):
        for J in combinations(range(6), 4):
            relation = sum(((-1) ** ell * column_minor(V, I + (j,))
                            * column_minor(V, J[:ell] + J[ell + 1:])
                            for ell, j in enumerate(J)), ZERO)
            assert relation == ZERO
            plucker_relation_count += 1
    for size in (1, 2, 3):
        for K in combinations(range(6), size):
            g = sum((tau ** len(set(J).intersection(K)) * x ** 2
                     for J, x in plucker.items()), ZERO)
            assert g / W == determinant(principal(A, K))
            assert g.sign() >= 0
    for J, x in plucker.items():
        i, j, k = J
        triangle_sign = C_int[i][j] * C_int[i][k] * C_int[j][k]
        assert x ** 2 / W == (5 + triangle_sign * ROOT5) / 100

    return {
        "verified": True,
        "claim": "Attainment only: theta_(6,3,3) <= 4*sqrt(5)-9",
        "field": "Q(sqrt(5)), positive embedding",
        "field_encoding": "[a,b] denotes a+b*sqrt(5), coefficients rational strings",
        "tau": tau.pair(),
        "conference_matrix": C_int,
        "projection_rank": 3,
        "spectrum": {"1": 3, "4*sqrt(5)-9": 3},
        "singleton_determinant": (2 * alpha).pair(),
        "pair_determinant": (3 * alpha ** 2).pair(),
        "positive_triple_determinant": (4 * alpha ** 3).pair(),
        "zero_triples_one_based": zero_triples,
        "positive_triples_one_based": positive_triples,
        "principal_minors_checked": 41,
        "plucker_relations_checked": plucker_relation_count,
        "unnormalized_plucker_W": W.pair(),
        "unnormalized_plucker": {
            "".join(str(i + 1) for i in J): x.pair()
            for J, x in plucker.items()
        },
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
