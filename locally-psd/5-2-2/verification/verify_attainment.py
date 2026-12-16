"""Exact symbolic check of the matrix attaining tau=-2/5.

This optional construction checker requires SymPy. The global certificate
checker verify_certificate.py requires only the Python standard library.
"""
if not __debug__:
    raise SystemExit("Run this verifier without -O or -OO.")

from itertools import combinations
import sympy as s

V = s.Matrix([
    [s.sqrt(30), 0],
    [s.sqrt(8), s.sqrt(8)],
    [s.sqrt(5), s.sqrt(20)],
    [s.sqrt(5), -s.sqrt(20)],
    [s.sqrt(8), -s.sqrt(8)],
])
assert s.simplify(V.T*V) == 56*s.eye(2)
A = s.simplify(s.eye(5) - V*V.T/40)
z = s.symbols('z')
assert s.expand(A.charpoly(z).as_expr() - (z-1)**3*(z+s.Rational(2,5))**2) == 0
assert all(A[i,i] > 0 for i in range(5))
minors = {}
coordinates = []
for i, j in combinations(range(5), 2):
    minor = s.simplify(A.extract([i,j], [i,j]).det())
    assert minor >= 0
    minors[f'{i+1}{j+1}'] = str(minor)
    coordinates.append(s.simplify(V.extract([i,j], [0,1]).det()/56))
assert s.simplify(sum(x*x for x in coordinates)) == 1
print('PASS: spectrum (1,1,1,-2/5,-2/5); all diagonal entries positive.')
print('Two-by-two principal minors:', minors)
print('Normalized Plucker coordinates:', tuple(coordinates))
