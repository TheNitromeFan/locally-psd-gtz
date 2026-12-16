"""Independent exact reference for both all-triple PSD interval criteria."""
from itertools import combinations,permutations
from fractions import Fraction as F
PV=(2,3,4);XR=(0,1,5,6);TRIPLES=list(combinations(range(7),3))

def product(a,b):
    values=[x*y for x in a for y in b];return min(values),max(values)

def square(a):
    return (0 if a[0]<=0<=a[1] else min(a[0]**2,a[1]**2),max(a[0]**2,a[1]**2))

def intervals(lo,hi,triple,S):
    frame=[[(S,S) if row in PV and PV.index(row)==col else (0,0) if row in PV else (lo[3*XR.index(row)+col],hi[3*XR.index(row)+col]) for col in range(3)] for row in range(7)]
    lower=[[0]*3 for _ in range(3)];upper=[[0]*3 for _ in range(3)]
    for a in range(3):
        for b in range(a,3):
            for row in range(7):
                weight=6 if row in triple else -1
                l,u=square(frame[row][a]) if a==b else product(frame[row][a],frame[row][b])
                x,y=sorted((weight*l,weight*u));lower[a][b]+=x;upper[a][b]+=y
            lower[b][a]=lower[a][b];upper[b][a]=upper[a][b]
    return lower,upper

def absolute_comparison(lower,upper):
    return [[lower[i][i] if i==j else -max(abs(lower[i][j]),abs(upper[i][j])) for j in range(3)] for i in range(3)]

def midpoint_radius_twice(lower,upper):
    return [[2*lower[i][i]-sum(upper[i][k]-lower[i][k] for k in range(3) if k!=i) if i==j else lower[i][j]+upper[i][j] for j in range(3)] for i in range(3)]

def determinant(matrix):
    n=len(matrix)
    return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))*__import__('math').prod(matrix[i][p[i]] for i in range(n)) for p in permutations(range(n)))

def psd(matrix):
    return all(determinant([[matrix[i][j] for j in indices] for i in indices])>=0 for size in (1,2,3) for indices in combinations(range(3),size))

def point_matrix(z,triple,S):
    frame=[[S if row in PV and PV.index(row)==col else 0 if row in PV else z[3*XR.index(row)+col] for col in range(3)] for row in range(7)]
    return [[sum((6 if row in triple else -1)*frame[row][i]*frame[row][j] for row in range(7)) for j in range(3)] for i in range(3)]
