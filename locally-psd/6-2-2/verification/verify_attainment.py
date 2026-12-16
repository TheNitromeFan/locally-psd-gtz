"""Exact standard-library verification of an attaining (6,2,2) matrix.

All entries are represented as pairs (a,b) meaning a+b*sqrt(6), with
rational a,b. No floating-point arithmetic or external package is used.
The checker proves attainment at tau=-2/3, not the global lower bound.
"""
from fractions import Fraction as Q
from itertools import combinations
import json


def q(a=0, b=0):
    return (Q(a), Q(b))


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def neg(x):
    return (-x[0], -x[1])


def mul(x, y):
    return (x[0]*y[0] + 6*x[1]*y[1], x[0]*y[1] + x[1]*y[0])


def scale(x, t):
    return (t*x[0], t*x[1])


def mm(A, B):
    return [[sumq(mul(A[i][k], B[k][j]) for k in range(len(B)))
             for j in range(len(B[0]))] for i in range(len(A))]


def sumq(xs):
    result = q()
    for x in xs:
        result = add(result, x)
    return result


def check(condition, message):
    if not condition:
        raise ValueError(message)


# B=6*A=6*I-V*V^T, where V has rows
# (sqrt(3),0),(sqrt(3),0),(0,sqrt(3)),(0,sqrt(3)),
# (sqrt(2),sqrt(2)),(sqrt(2),-sqrt(2)).
B = [[q() for _ in range(6)] for _ in range(6)]
for i in range(6):
    B[i][i] = q(3 if i < 4 else 2)
for i, j in [(0,1),(2,3)]:
    B[i][j] = B[j][i] = q(-3)
for i in range(4):
    for j in [4,5]:
        B[i][j] = B[j][i] = q(0, 1 if i in [2,3] and j == 5 else -1)

check(all(B[i][j] == B[j][i] for i in range(6) for j in range(6)),
      'Symmetry failed.')
B2 = mm(B, B)
check(all(B2[i][j] == add(scale(B[i][j],Q(2)),q(24 if i==j else 0))
          for i in range(6) for j in range(6)), 'B^2-2B-24I is not zero.')
traceB = sumq(B[i][i] for i in range(6))
check(traceB == q(16), 'Wrong trace.')
# The distinct roots of X^2-2X-24 are 6 and -4; their multiplicities
# sum to six and satisfy 6*m_plus-4*m_minus=16, hence (4,2).
positive_multiplicity = (traceB[0] + 4*6)/10
negative_multiplicity = 6-positive_multiplicity
check((positive_multiplicity,negative_multiplicity)==(4,2), 'Wrong spectrum.')
A = [[scale(x,Q(1,6)) for x in row] for row in B]
check(all(A[i][i][1]==0 and A[i][i][0]>0 for i in range(6)),
      'A has a nonpositive diagonal entry.')
minors = {}
for i,j in combinations(range(6),2):
    determinant = add(mul(A[i][i],A[j][j]),neg(mul(A[i][j],A[j][i])))
    check(determinant[1]==0 and determinant[0]>=0,'Negative pair minor.')
    minors[str(i+1)+str(j+1)] = str(determinant[0])
check(sum(v=='0' for v in minors.values())==10,'Wrong number of zero minors.')
print(json.dumps({'status':'PASS','arithmetic':'Exact rationals in Q(sqrt(6))',
                  'spectrum':['1']*4+['-2/3']*2,
                  'diagonal':[str(A[i][i][0]) for i in range(6)],
                  'principal_pair_minors':minors,
                  'vanishing_pair_minors':10,
                  'nonvanishing_pair_minors':5},indent=2))
