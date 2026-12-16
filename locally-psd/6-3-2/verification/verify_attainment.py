#!/usr/bin/env python3
"""Exact attainment of tau=sqrt(3)-2 for report order (n,d,k)=(6,3,2).

Python standard library only. All checks use rational arithmetic in
Q(sqrt(3)), in the embedding sqrt(3)>0. No floating-point proof tests.
This program verifies attainment; the global lower bound is a separate proof.
It does not read any data files.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
import json


def require(value, label):
    if not value:
        raise ValueError(label)


@dataclass(frozen=True)
class F:
    a: Q = Q(0)
    b: Q = Q(0)

    def __post_init__(self):
        object.__setattr__(self, 'a', Q(self.a))
        object.__setattr__(self, 'b', Q(self.b))

    @staticmethod
    def cast(v):
        return v if isinstance(v, F) else F(v)

    def __add__(self, v):
        v = F.cast(v)
        return F(self.a + v.a, self.b + v.b)

    __radd__ = __add__

    def __neg__(self):
        return F(-self.a, -self.b)

    def __sub__(self, v):
        return self + -F.cast(v)

    def __rsub__(self, v):
        return F.cast(v) + -self

    def __mul__(self, v):
        v = F.cast(v)
        return F(self.a*v.a + 3*self.b*v.b, self.a*v.b + self.b*v.a)

    __rmul__ = __mul__

    def inverse(self):
        den = self.a*self.a - 3*self.b*self.b
        if not den:
            raise ZeroDivisionError('zero quadratic-field denominator')
        return F(self.a/den, -self.b/den)

    def __truediv__(self, v):
        return self * F.cast(v).inverse()

    def __rtruediv__(self, v):
        return F.cast(v) * self.inverse()

    def __pow__(self, exponent):
        if exponent < 0:
            return self.inverse() ** (-exponent)
        out, base = F(1), self
        while exponent:
            if exponent & 1:
                out = out * base
            base = base * base
            exponent //= 2
        return out

    def __bool__(self):
        return bool(self.a or self.b)

    def sign(self):
        a, b = self.a, self.b
        if not b:
            return (a > 0) - (a < 0)
        if not a:
            return (b > 0) - (b < 0)
        if (a > 0) == (b > 0):
            return 1 if a > 0 else -1
        comparison = (a*a > 3*b*b) - (a*a < 3*b*b)
        return comparison if a > 0 else -comparison

    def pair(self):
        return [str(self.a), str(self.b)]


ZERO, ONE, S = F(), F(1), F(0, 1)


def eye(n):
    return [[F(int(i == j)) for j in range(n)] for i in range(n)]


def transpose(A):
    return [list(row) for row in zip(*A)]


def mm(A, B):
    return [[sum((A[i][k]*B[k][j] for k in range(len(B))), ZERO)
             for j in range(len(B[0]))] for i in range(len(A))]


def add(A, B):
    return [[x+y for x, y in zip(row, other)] for row, other in zip(A, B)]


def scale(c, A):
    return [[c*x for x in row] for row in A]


def trace(A):
    return sum((A[i][i] for i in range(len(A))), ZERO)


def principal(A, indices):
    return [[A[i][j] for j in indices] for i in indices]


def det(A):
    A = [[F.cast(x) for x in row] for row in A]
    result = ONE
    for j in range(len(A)):
        pivot = next((i for i in range(j, len(A)) if A[i][j]), None)
        if pivot is None:
            return ZERO
        if pivot != j:
            A[j], A[pivot] = A[pivot], A[j]
            result = -result
        value = A[j][j]
        result *= value
        for i in range(j+1, len(A)):
            multiplier = A[i][j]/value
            for k in range(j+1, len(A)):
                A[i][k] -= multiplier*A[j][k]
            A[i][j] = ZERO
    return result


def minor(W, indices):
    return det([[row[j] for j in indices] for row in W])


def spectral_check(A, eigenvalues, label):
    require(len(A) == len(eigenvalues), label + ': dimensions')
    for k in range(1, len(A)+1):
        actual = sum((det(principal(A, I))
                      for I in combinations(range(len(A)), k)), ZERO)
        expected = ZERO
        for I in combinations(range(len(A)), k):
            term = ONE
            for i in I:
                term *= eigenvalues[i]
            expected += term
        require(actual == expected, label + ': characteristic coefficient')


def verify():
    tau = S-2
    require(S*S == F(3) and S.sign() > 0, 'positive square root')
    require(tau*tau+4*tau+1 == ZERO, 'primitive minimal polynomial')
    require(tau.sign() < 0 and (tau+1).sign() > 0, 'endpoint interval')
    require(1/(1-tau) == (3+S)/6, 'threshold for largest triple eigenvalue')

    # W is a rational row basis; U has orthonormal columns and field entries.
    W = [[ONE, ONE, F(Q(1,2)), F(Q(1,2)), F(Q(-1,2)), F(Q(-1,2))],
         [ZERO, ZERO, ONE, ONE, ONE, ONE]]
    U = transpose([[S*x/3 for x in W[0]], [x/2 for x in W[1]]])
    require(mm(W, transpose(W)) == [[F(3), ZERO], [ZERO, F(4)]], 'rational row Gram matrix')
    require(mm(transpose(U), U) == eye(2), 'orthonormal columns')
    P = mm(U, transpose(U))
    D = [[F(Q(1,3)), ZERO], [ZERO, F(Q(1,4))]]
    require(P == mm(mm(transpose(W), D), W), 'rational projector from W')
    block = [[2, 1, -1], [1, 2, 1], [-1, 1, 2]]
    expectedP = [[F(Q(block[i//2][j//2], 6)) for j in range(6)] for i in range(6)]
    require(P == expectedP, 'explicit rational projector')
    require(P == transpose(P) and mm(P, P) == P and trace(P) == F(2), 'rank-two orthogonal projection')
    require(all(P[i][i] == F(Q(1,3)) for i in range(6)), 'equal vector lengths')

    A = add(eye(6), scale(tau-1, P))
    require(trace(A) == 4+2*tau, 'full spectral multiplicities from trace')
    require(mm(add(A, scale(-1, eye(6))), add(A, scale(-tau, eye(6)))) == [[ZERO]*6 for _ in range(6)], 'two-eigenvalue annihilating polynomial')
    require(all(A[i][i] == S/3 for i in range(6)), 'explicit diagonal')

    counts = {}
    for order in range(1, 4):
        values = [det(principal(A, I)) for I in combinations(range(6), order)]
        require(all(x.sign() >= 0 for x in values), 'all required principal minors')
        counts[str(order)] = {'count': len(values), 'zero_count': sum(not x for x in values)}
    require(counts == {'1': {'count': 6, 'zero_count': 0}, '2': {'count': 15, 'zero_count': 0}, '3': {'count': 20, 'zero_count': 12}}, 'exact singularity counts')

    paired_pairs, cross_pairs, singular_triples, transversal_triples = [], [], [], []
    for J in combinations(range(6), 2):
        if J[0]//2 == J[1]//2:
            expected = [ONE, (2*S-3)/3]
            paired_pairs.append([i+1 for i in J])
            require(det(principal(A, J)) == (2*S-3)/3, 'within-pair determinant')
        else:
            expected = [(S-1)/2, (3+S)/6]
            cross_pairs.append([i+1 for i in J])
            require(det(principal(A, J)) == S/6, 'cross-pair determinant')
        spectral_check(principal(A, J), expected, 'principal-pair eigenvalues')
        require(all(x.sign() > 0 for x in expected), 'strictly positive pair eigenvalues')

    for K in combinations(range(6), 3):
        groups = [sum(i//2 == g for i in K) for g in range(3)]
        if sorted(groups) == [0, 1, 2]:
            expectedA = [ZERO, S-1, ONE]
            expectedP = [ZERO, (3-S)/6, (3+S)/6]
            singular_triples.append([i+1 for i in K])
            require(det(principal(A, K)) == ZERO, 'singular triple determinant')
        else:
            require(groups == [1, 1, 1], 'only two triple orbit types')
            expectedA = [ONE, (S-1)/2, (S-1)/2]
            expectedP = [ZERO, F(Q(1,2)), F(Q(1,2))]
            transversal_triples.append([i+1 for i in K])
            require(det(principal(A, K)) == (2-S)/2, 'positive triple determinant')
        spectral_check(principal(A, K), expectedA, 'principal-triple eigenvalues')
        spectral_check(principal(P, K), expectedP, 'projection principal-triple eigenvalues')
        require(all(x.sign() >= 0 for x in expectedA), 'nonnegative triple eigenvalues')

    pairs = list(combinations(range(6), 2))
    p = {J: minor(W, J) for J in pairs}
    normalized = {J: minor(transpose(U), J) for J in pairs}
    norm = sum((v*v for v in p.values()), ZERO)
    require(norm == F(12), 'raw Plucker squared norm')
    require(all(p[J] == (ZERO if J[0]//2 == J[1]//2 else ONE) for J in pairs), 'zero/one Plucker pattern')
    require(all(normalized[J] == S*p[J]/6 for J in pairs), 'normalized Plucker coordinates in Q(sqrt3)')
    require(sum((v*v for v in normalized.values()), ZERO) == ONE, 'unit Plucker normalization')

    relation_count = 0
    for I in combinations(range(6), 1):
        for J in combinations(range(6), 3):
            value = sum(((-1)**ell*minor(W, I+(j,))*minor(W, J[:ell]+J[ell+1:])
                         for ell, j in enumerate(J)), ZERO)
            require(value == ZERO, 'indexed Plucker relation')
            relation_count += 1
    determinant_count = 0
    for order in range(1, 4):
        for K in combinations(range(6), order):
            poly = sum((tau**len(set(J)&set(K))*v*v for J, v in p.items()), ZERO)/norm
            require(poly == det(principal(A, K)), 'original determinant polynomial')
            determinant_count += 1

    # Exact complex coordinates z_j=(u_x+i*u_y)^2, represented by pairs.
    z = [(row[0]**2-row[1]**2, 2*row[0]*row[1]) for row in U]
    expectedz = [(F(Q(1,3)), ZERO)]*2 + [(F(Q(-1,6)), S/6)]*2 + [(F(Q(-1,6)), -S/6)]*2
    require(z == expectedz, 'doubled triangle complex edges')
    require(sum((x for x, y in z), ZERO) == ZERO and sum((y for x, y in z), ZERO) == ZERO, 'closed polygon')
    require(all(x*x+y*y == F(Q(1,9)) for x, y in z), 'equal edge lengths')
    vertices = [(ZERO, ZERO)]
    for x, y in z:
        vertices.append((vertices[-1][0]+x, vertices[-1][1]+y))
    require(vertices[-1] == vertices[0], 'closed six-edge path')
    for j in range(3):
        first, midpoint, last = vertices[2*j:2*j+3]
        require(midpoint == ((first[0]+last[0])/2, (first[1]+last[1])/2), 'each triangle side bisected')
        dx, dy = last[0]-first[0], last[1]-first[1]
        require(dx*dx+dy*dy == F(Q(4,9)), 'equal triangle side lengths')
        x, y = z[2*j]
        xx, yy = z[(2*j+2)%6]
        require(x*xx+y*yy == F(Q(-1,18)), '120-degree turn dot product')
        require(x*yy-y*xx == S/18, 'positive 120-degree turn orientation')

    return {
        'status': 'PASS',
        'claim': 'Exact attainment only for report order (n,d,k)=(6,3,2)',
        'field': 'Q(sqrt(3)), positive real embedding',
        'tau': tau.pair(),
        'primitive_polynomial': 'tau^2+4*tau+1=0',
        'rational_basis_W': [[x.pair() for x in row] for row in W],
        'orthonormal_frame_U': [[x.pair() for x in row] for row in U],
        'projection_P': [[x.pair() for x in row] for row in P],
        'matrix_A': [[x.pair() for x in row] for row in A],
        'principal_minor_counts': counts,
        'indexed_Plucker_relations_checked': relation_count,
        'determinant_polynomials_checked': determinant_count,
        'paired_pairs_one_based': paired_pairs,
        'singular_triples_one_based': singular_triples,
        'positive_triples_one_based': transversal_triples,
        'positive_triple_determinant': ((2-S)/2).pair(),
        'raw_Plucker_norm': norm.pair(),
        'raw_Plucker_coordinates': {''.join(str(i+1) for i in J): x.pair() for J, x in p.items()},
        'normalized_Plucker_coordinates': {''.join(str(i+1) for i in J): x.pair() for J, x in normalized.items()},
        'squared_complex_edges': [[x.pair(), y.pair()] for x, y in z],
        'geometry': 'An equilateral triangle with each side divided into two equal consecutive edge vectors',
    }


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2))
