"""Independent exact verifier for the (n,d,k)=(6,2,2) degree-six certificate.

Uses only Python's standard library and exact integers. Exponents are packed
in base 16; no source program, numerical solution, symmetry orbit file,
precomputed report, or other checker is imported. The sole algebraic input
is the expanded certificate.json file.

Run: python verify_certificate_independent.py [certificate.json]
By default certificate.json is read beside this script. --report PATH saves
the report; otherwise a concise report is printed to standard output.
"""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import re
import sys

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)

EDGES = list(itertools.combinations(range(1, 7), 2))
EINDEX = {e:i for i,e in enumerate(EDGES)}
QUADS = list(itertools.combinations(range(1, 7), 4))
BITS = [1 << (4*i) for i in range(15)]
NORMALIZATION = 'Use y=T_integer*w; all H,F polynomials are evaluated on unscaled integer T.'


def require(ok, message):
    if not ok:
        raise ValueError(message)


def strict_json(raw):
    def object_pairs(pairs):
        out = {}
        for k,v in pairs:
            require(k not in out, 'Duplicate JSON key.')
            out[k] = v
        return out
    def bad_number(s):
        raise ValueError('Noninteger JSON number: '+s)
    return json.loads(raw, object_pairs_hook=object_pairs,
                      parse_float=bad_number, parse_constant=bad_number)


def multiply(A, B):
    out = {}
    for i,a in A.items():
        for j,b in B.items():
            out[i+j] = out.get(i+j, 0) + a*b
    return {k:v for k,v in out.items() if v}


def combine(*terms):
    out = {}
    for scalar, polynomial in terms:
        for k,v in polynomial.items():
            out[k] = out.get(k, 0) + scalar*v
    return {k:v for k,v in out.items() if v}


def encode(indices):
    return sum(BITS[i] for i in indices)


def exponents(code):
    return tuple((code >> (4*i)) & 15 for i in range(15))


def evaluate(polynomial, point):
    powers = [[x**j for j in range(7)] for x in point]
    result = 0
    for code,c in polynomial.items():
        value = c
        for i,e in enumerate(exponents(code)):
            if e:
                value *= powers[i][e]
                if value == 0:
                    break
        result += value
    return result


def generators():
    def matrix(equal, shared, disjoint):
        return [[equal if e==f else shared if set(e)&set(f) else disjoint
                 for f in EDGES] for e in EDGES]
    N = matrix(4,-6,9)
    T = matrix(37,-3,27)
    for L,R in [(N,T),(T,N)]:
        for i in range(15):
            for j in range(15):
                require(sum(L[i][k]*R[k][j] for k in range(15)) ==
                        (1750 if i==j else 0), 'Inverse identity failed.')
    Y = [{BITS[j]:T[i][j] for j in range(15)} for i in range(15)]
    H,F = [],[]
    for i,j,k,l in QUADS:
        def yp(a,b):
            return Y[EINDEX[a,b]]
        h = combine((1,multiply(yp(i,k),yp(j,l))),
                    (-1,multiply(yp(i,j),yp(k,l))),
                    (-1,multiply(yp(i,l),yp(j,k))))
        product = {0:1}
        for a,b in [(i,j),(k,l),(i,l),(j,k)]:
            product = multiply(product,yp(a,b))
        f = combine((1,multiply(h,h)),(-4,product))
        H.append(h)
        F.append(f)
    return N,T,H,F


def verify(path):
    raw = path.read_bytes()
    cert = strict_json(raw)
    expected = {'a_numerator','a_denominator','degree','T_integer_entries',
                'T_scale','normalization','edge_order','quadruple_order',
                'H_multiplier_degree','F_multiplier_degree','H','F'}
    require(type(cert) is dict and set(cert)==expected, 'Unexpected schema.')
    for key,value in {'a_numerator':2,'a_denominator':3,'degree':6,
                      'T_scale':1,'H_multiplier_degree':4,'F_multiplier_degree':2}.items():
        require(type(cert[key]) is int and cert[key]==value, 'Wrong '+key)
    require(cert['normalization']==NORMALIZATION, 'Wrong normalization.')
    for key,value in [('T_integer_entries',[37,-3,27]),
                      ('edge_order',[list(e) for e in EDGES]),
                      ('quadruple_order',[list(q) for q in QUADS])]:
        def integer_tree(x):
            return type(x) is int or (type(x) is list and all(integer_tree(y) for y in x))
        require(type(cert[key]) is list and integer_tree(cert[key]) and cert[key]==value,
                'Wrong or malformed '+key)
    N,T,H,F = generators()
    accumulated = {}
    multipliers = {'H':[{} for _ in QUADS], 'F':[{} for _ in QUADS]}
    counts = {}
    updates = 0
    for kind,degree,source in [('H',4,H),('F',2,F)]:
        records = cert[kind]
        require(type(records) is list, 'Multiplier family must be a list.')
        seen = set()
        pos = neg = 0
        for rec in records:
            require(type(rec) is dict and set(rec)=={'quadruple_index','monomial','coefficient'},
                    'Malformed multiplier record.')
            q,m,s = rec['quadruple_index'],rec['monomial'],rec['coefficient']
            require(type(q) is int and 0<=q<15, 'Bad quadruple index.')
            require(type(m) is list and len(m)==degree and
                    all(type(i) is int and 0<=i<15 for i in m) and m==sorted(m),
                    'Malformed monomial.')
            require(type(s) is str and re.fullmatch(r'-?[1-9][0-9]*',s) is not None,
                    'Coefficient is not a canonical nonzero integer string.')
            c = int(s)
            require(kind!='H' or c>0, 'An inequality multiplier coefficient is negative.')
            code = encode(m)
            require((q,code) not in seen, 'Duplicate multiplier monomial.')
            seen.add((q,code))
            multipliers[kind][q][code] = c
            pos += c>0
            neg += c<0
            for k,v in source[q].items():
                accumulated[code+k] = accumulated.get(code+k,0) + c*v
                updates += 1
        counts[kind] = {'terms':len(records),'degree':degree,'positive':pos,'negative':neg,
                        'terms_by_quadruple':[len(p) for p in multipliers[kind]]}
    require(all(sum(exponents(code))==6 for code in accumulated), 'Wrong output degree.')
    all_codes = [encode(m) for m in itertools.combinations_with_replacement(range(15),6)]
    require(len(all_codes)==38760, 'Wrong number of degree-six monomials.')
    coeff_hash = hashlib.sha256()
    negative = zero = 0
    example = None
    for code in sorted(all_codes,key=exponents):
        value = accumulated.get(code,0)
        require(value<=0,'A degree-six coefficient is positive: '+str(exponents(code)))
        negative += value<0
        zero += value==0
        if value<0 and example is None:
            example = {'exponents':list(exponents(code)),
                       'coefficient_digits':len(str(-value))}
        coeff_hash.update((','.join(map(str,exponents(code)))+':'+str(value)+'\n').encode('ascii'))
    require(negative>0,'The expanded polynomial is identically zero.')
    # Angularly ordered attainment: original V rows ordered 1,2,5,3,4,6,
    # with the last row's sign reversed. Its integer slack support has
    # weight 9 at 14,15,24,25 and weight 4 at 36.
    boundary = [0]*15
    for edge in [(1,4),(1,5),(2,4),(2,5)]:
        boundary[EINDEX[edge]] = 9
    boundary[EINDEX[3,6]] = 4
    scalar_checks = []
    for point in [[1]*15,list(range(1,16)),boundary]:
        y = [sum(row[j]*point[j] for j in range(15)) for row in T]
        hvals,fvals = [],[]
        for i,j,k,l in QUADS:
            def yy(a,b):
                return y[EINDEX[a,b]]
            hv = yy(i,k)*yy(j,l)-yy(i,j)*yy(k,l)-yy(i,l)*yy(j,k)
            fv = hv*hv-4*yy(i,j)*yy(k,l)*yy(i,l)*yy(j,k)
            hvals.append(hv)
            fvals.append(fv)
        lhs = sum(evaluate(multipliers['H'][i],point)*hvals[i] +
                  evaluate(multipliers['F'][i],point)*fvals[i] for i in range(15))
        rhs = evaluate(accumulated,point)
        require(lhs==rhs,'Independent scalar evaluation mismatch.')
        if point==boundary:
            require(all(h>=0 for h in hvals) and all(f==0 for f in fvals),
                    'Angularly ordered boundary point fails Plucker consequences.')
            require(rhs==0,'Attaining boundary point does not annihilate the certificate.')
        scalar_checks.append({'point':point,'equal':True,'value_sign':(rhs>0)-(rhs<0),
                              'value_sha256':hashlib.sha256(str(rhs).encode('ascii')).hexdigest()})
    return {'status':'PASS','arithmetic':'Exact Python integers; packed base-16 exponents',
            'certificate_sha256':hashlib.sha256(raw).hexdigest(),
            'certificate_bytes':len(raw),
            'inverse_identity':'NT=TN=1750I_15',
            'T_entries_equal_shared_disjoint':[37,-3,27],
            'T_is_entrywise_positive':False,
            'multipliers':counts,
            'degree':6,'variables':15,'all_possible_monomials':38760,
            'negative_coefficients':negative,'zero_coefficients':zero,'positive_coefficients':0,
            'touched_monomials':len(accumulated),
            'untouched_zero_monomials':38760-len(accumulated),
            'coefficient_updates_before_cancellation':updates,
            'coefficient_stream_sha256':coeff_hash.hexdigest(),
            'coefficient_stream_format':'Lexicographically increasing exponent vectors; each line e0,...,e14:coefficient plus LF; zeros included.',
            'negative_example':example,
            'independent_scalar_checks':scalar_checks,
            'logical_scope':'Excludes w>0 with H_Q(Tw)>=0 and F_Q(Tw)=0. The reduction from rank-two orthogonal projections is a separate mathematical argument; entrywise positivity of T is not assumed.'}


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate',nargs='?',type=Path,
                        default=Path(__file__).with_name('certificate.json'))
    parser.add_argument('--report',type=Path)
    args = parser.parse_args()
    report = verify(args.certificate)
    if args.report:
        args.report.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
