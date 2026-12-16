#!/usr/bin/env python3
"""Verify the degree-ten certificate for the determinant-only GTZ(6,3) branch.

Only the Python standard library and exact_branch0_degree10_certificate.json
are required. No numerical matrix, quotient basis, SDP solver, or previously
computed Plucker ideal is read.

Put R(F)=(1/720) sum_{pi in S6} pi.F, using the oriented action on 3x3 minors.
This checks the following exact polynomial identity in the *ordinary* Plucker
ideal, after explicitly applying Hodge star on the left:

  (1+star) R(c*N*D^2 + sum_a w_a h_a f_a^2)
       = R(sum_b z_b Q_b m_b).

Here c,w_a are positive integers, h_a is 1 or -L3(123), every Q_b is an
independently regenerated quadratic Plucker relation, and every m_b has degree
8. Both sides are compared as exact integer vectors in a signed S6 orbit
basis. Orbit signs and zero orbits are regenerated from permutations.

This identity gives N*D^2=0 whenever all twenty -L3(S) are nonnegative,
because Hodge takes -L3(S) to -L3(S^c). The strict determinant-only branch is
therefore impossible after an arbitrarily small generic perturbation with
D nonzero (or using the separately established theorem on D=0).
"""
from collections import defaultdict
from itertools import combinations, permutations
from pathlib import Path
import json
import math
import sys
import time

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def main(path=None):
    start = time.time()
    if path is None:
        path = Path(__file__).with_name('exact_branch0_degree10_certificate.json')
    data = json.loads(Path(path).read_text())
    J = list(combinations(range(6), 3))
    ji = {j: i for i, j in enumerate(J)}
    require(data['triples'] == [list(j) for j in J], 'Incorrect variable order')
    require(data['format'] == 'gtz633_branch0_degree10_v1', 'Unknown data format')
    parities = [sum(1 << v for v in j) for j in J]

    def parity(m):
        out = 0
        for v in m:
            out ^= parities[v]
        return out

    def valid_monomial(m, degree):
        return (len(m) == degree and tuple(sorted(m)) == m
                and all(type(v) is int and 0 <= v < 20 for v in m))

    # Generate all 720 oriented permutation actions from the six row labels.
    acts = []
    for pi in permutations(range(6)):
        images, signs = [], []
        for j in J:
            vals = [pi[v] for v in j]
            images.append(ji[tuple(sorted(vals))])
            signs.append((-1) ** sum(vals[a] > vals[b]
                                      for a in range(3) for b in range(a + 1, 3)))
        acts.append((tuple(images), tuple(signs)))
    require(len(set(acts)) == 720, 'Permutation action is not faithful')

    def orbit_of(m):
        one = {}
        bad = False
        # Only variables of odd multiplicity affect the sign.
        odd = tuple(v for v in set(m) if m.count(v) % 2)
        for images, signs in acts:
            mon = tuple(sorted(images[v] for v in m))
            sg = math.prod(signs[v] for v in odd)
            if mon in one and one[mon] != sg:
                bad = True
            one[mon] = sg
        return one, bad

    reps = [tuple(m) for m in data['nonzero_orbit_representatives']]
    require(len(reps) == 1092, 'Unexpected number of nonzero orbit representatives')
    orbit = {}
    for i, m in enumerate(reps, 1):
        require(valid_monomial(m, 10) and parity(m) == 0,
                'Invalid orbit representative')
        one, bad = orbit_of(m)
        require(not bad and m == min(one), 'Noncanonical or zero signed orbit')
        require(not any(mon in orbit for mon in one), 'Repeated signed orbit')
        for mon, sg in one.items():
            orbit[mon] = i * sg
    zero_orbits = 0

    def index(m):
        nonlocal zero_orbits
        if m not in orbit:
            require(valid_monomial(m, 10) and parity(m) == 0,
                    'Out-of-range monomial in polynomial expansion')
            one, bad = orbit_of(m)
            require(bad, 'Nonzero signed orbit omitted from the catalogue')
            require(not any(mon in orbit for mon in one), 'Inconsistent zero orbit')
            orbit.update((mon, 0) for mon in one)
            zero_orbits += 1
        return orbit[m]

    def add_term(vec, m, coefficient):
        if not coefficient:
            return
        oid = index(tuple(sorted(m)))
        if oid:
            vec[abs(oid) - 1] += coefficient if oid > 0 else -coefficient

    # The specified D is the conic quartic, not an arbitrary target polynomial.
    dterms = [((1, 5, 12, 19), 1), ((0, 7, 14, 18), -1)]
    require(data['D_terms'] == [[list(m), c] for m, c in dterms],
            'Incorrect conic quartic')
    localizer = [(-5) ** len(set(j) & {0, 1, 2}) for j in J]
    require(data['localizer_coefficients'] == localizer,
            'Incorrect determinant localizer')
    target = int(data['target_coefficient'])
    require(target > 0, 'Nonpositive target coefficient')
    left = [0] * len(reps)
    for m, a in dterms:
        for n, b in dterms:
            for v in range(20):
                add_term(left, m + n + (v, v), target * a * b)

    pure = localized = 0
    for atom in data['atoms']:
        weight = int(atom['weight'])
        require(weight > 0, 'Nonpositive SOS atom weight')
        name = atom['localizer']
        require(name in ('one', 'minus_L3_123'), 'Unrecognized localizer')
        is_pure = name == 'one'
        degree = 5 if is_pure else 4
        factor = [(tuple(m), int(v)) for m, v in atom['factor']]
        require(factor and len({m for m, v in factor}) == len(factor),
                'Empty factor or repeated monomial')
        require(all(valid_monomial(m, degree) and v for m, v in factor),
                'Invalid factor polynomial')
        require(len({parity(m) for m, v in factor}) == 1,
                'Factor does not have a fixed row-sign parity')
        vec = [0] * len(reps)
        if is_pure:
            pure += 1
            for i, (m, a) in enumerate(factor):
                for j in range(i, len(factor)):
                    n, b = factor[j]
                    add_term(vec, m + n, a * b * (1 if i == j else 2))
        else:
            localized += 1
            # Aggregate the square first, reducing the number of localizer products.
            square = defaultdict(int)
            for i, (m, a) in enumerate(factor):
                for j in range(i, len(factor)):
                    n, b = factor[j]
                    square[tuple(sorted(m + n))] += a * b * (1 if i == j else 2)
            for m, a in square.items():
                if a:
                    for v, h in enumerate(localizer):
                        add_term(vec, m + (v, v), a * h)
        for i, v in enumerate(vec):
            left[i] += weight * v
    require((pure, localized) == (24, 46), 'Unexpected SOS atom counts')

    # Explicit Hodge action: p_I -> sign(I,I^c) p_(I^c).
    hi, hs = [], []
    for j in J:
        complement = tuple(v for v in range(6) if v not in j)
        hi.append(ji[complement])
        hs.append((-1) ** sum(a > b for a in j for b in complement))
    require(all(hi[hi[i]] == i and hs[i] * hs[hi[i]] == -1
                for i in range(20)), 'Incorrect square of Hodge star')
    # Star anticommutes with each row transposition on degree-one minors.
    # It consequently commutes with the action on the even degree-ten polynomials.
    for k in range(5):
        pi = list(range(6)); pi[k], pi[k + 1] = pi[k + 1], pi[k]
        images, signs = [], []
        for j in J:
            vals = [pi[v] for v in j]
            images.append(ji[tuple(sorted(vals))])
            signs.append((-1) ** sum(vals[a] > vals[b]
                                      for a in range(3) for b in range(a + 1, 3)))
        require(all(hi[images[i]] == images[hi[i]] and
                    signs[i] * hs[images[i]] == -hs[i] * signs[hi[i]]
                    for i in range(20)), 'Hodge/permutation commutation failed')
    hleft = left.copy()
    for i, m in enumerate(reps):
        add_term(hleft, tuple(hi[v] for v in m), left[i] * math.prod(hs[v] for v in m))

    # Independently generate the ordinary Plucker quadrics directly from
    # sum_l (-1)^l p_(A,b_l) p_(B\b_l)=0, |A|=2, |B|=4.
    quadrics = set()
    for A in combinations(range(6), 2):
        for B in combinations(range(6), 4):
            row = defaultdict(int)
            for l, v in enumerate(B):
                if v in A:
                    continue
                m = tuple(sorted((ji[tuple(sorted(A + (v,)))],
                                  ji[B[:l] + B[l + 1:]])))
                row[m] += (-1) ** (l + sum(a > v for a in A))
            row = {m: v for m, v in row.items() if v}
            if row:
                sg = 1 if row[min(row)] > 0 else -1
                quadrics.add(tuple((m, sg * v) for m, v in sorted(row.items())))
    require(len(quadrics) == 45, 'Unexpected number of Plucker quadrics')
    entries = []
    denominator = 1
    for w in data['ideal_witness']:
        q = tuple((tuple(m), int(v)) for m, v in w['quadratic'])
        require(q in quadrics, 'Invalid ordinary Plucker relation')
        m = tuple(w['multiplier_monomial'])
        require(valid_monomial(m, 8), 'Invalid ideal multiplier')
        numerator, den = map(int, w['coefficient'])
        require(den > 0 and numerator != 0, 'Invalid ideal witness coefficient')
        entries.append((q, m, numerator, den))
        denominator = math.lcm(denominator, den)
    right = [0] * len(reps)
    for q, m, numerator, den in entries:
        scale = numerator * (denominator // den)
        for n, coefficient in q:
            add_term(right, m + n, scale * coefficient)
    residual = [denominator * a - b for a, b in zip(hleft, right)]
    require(not any(residual), 'The claimed polynomial identity is false')
    print('PASS: exact degree-ten branch-0 certificate.')
    print(f'Positive atoms: {pure} pure squares + {localized} determinant-localized squares.')
    print(f'Ordinary Plucker multiples: {len(entries)}; signed permutation orbits: {len(reps)}.')
    print(f'Hodge averaging was explicitly applied; {zero_orbits} zero orbits checked.')
    print(f'All {len(reps)} coefficient identities agree exactly. Runtime: {time.time()-start:.3f} s.')


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else None)
