#!/usr/bin/env python3
"""Exact S7 canonical-branch coverage and 568 rational linear exclusions.

Uses only Python's standard library and canonical_lp.json. Every inequality
is derived from its mathematical formula. No numerical-margin field and no
optimization-library output is trusted. This verifies a partial reduction,
not the unresolved unrestricted GTZ(7,3) conjecture.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations
from math import comb
from pathlib import Path
import json
import sys
import time


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def bits(mask):
    while mask:
        b = mask & -mask
        mask -= b
        yield b.bit_length() - 1


def derive_rows(marked, triples):
    """Every returned row is strictly NEGATIVE at a canonical counterexample."""
    sets = [set(I) for I in triples]
    rows = []

    def append_on_subset(S, function):
        S = set(S)
        rows.append([function(len(S & I)) for I in sets])

    # L3=343 det(P[S]-I/7). A marked triple has L3>0 and L2<0;
    # an unmarked one has L3<0. L2=49 e2(P[S]-I/7).
    for S in triples:
        sign = -1 if S in marked else 1
        append_on_subset(S, lambda r, sign=sign: sign * (-1)**(3-r) * 6**r)
        if S in marked:
            append_on_subset(S, lambda r: 49*comb(r, 2) - 14*r + 3)

    # Known six-row GTZ after deletion, and the weighted rank-two pivot:
    # 1/7 < d_i < 5/7.
    for i in range(7):
        rows.append([1 - 7*int(i in I) for I in sets])
        rows.append([7*int(i in I) - 5 for I in sets])

    # Four-row complement leverage averaging and strict smallest-eigenvalue
    # failure give 9/14 < tr(P[S]) < 15/7.
    for S in triples:
        append_on_subset(S, lambda r: 9 - 14*r)
        append_on_subset(S, lambda r: 7*r - 15)

    # Universal pair condition 35a - 98b > 8.
    for T in combinations(range(7), 2):
        append_on_subset(T, lambda r: 8 - 35*r + 98*comb(r, 2))

    for S in sorted(marked):
        # A marked triple has two eigenvalues <1/7 and the third <=1.
        append_on_subset(S, lambda r: 7*r - 9)
        for T in combinations(S, 2):
            # Interlacing and d_i>1/7: det(P[T]-I/7)<0.
            append_on_subset(T, lambda r: 49*comb(r, 2) - 7*r + 1)
            # Its smaller eigenvalue is <1/7 and its larger is <=1.
            append_on_subset(T, lambda r: 7*r - 8)
        complement = sorted(set(range(7)) - set(S))
        for T in combinations(complement, 3):
            # tr(P[T])=3-tr(P[S])-d_i >3-9/7-5/7=1.
            append_on_subset(T, lambda r: 1-r)
    return rows


def independent_family_counts(triples):
    """Count all intersecting families by independent-set recursion, not data."""
    adjacency = [sum(1 << j for j, T in enumerate(triples)
                     if set(S).isdisjoint(T)) for S in triples]

    @lru_cache(None)
    def count(available):
        if not available:
            return (1,)
        bit = available & -available
        vertex = bit.bit_length() - 1
        rest = available ^ bit
        without = count(rest)
        with_vertex = count(rest & ~adjacency[vertex])
        result = [0] * max(len(without), len(with_vertex)+1)
        for k, value in enumerate(without):
            result[k] += value
        for k, value in enumerate(with_vertex):
            result[k+1] += value
        return tuple(result)

    return count((1 << len(triples)) - 1)


def verify(path=None):
    start = time.time()
    path = Path(path) if path else Path(__file__).resolve().parent.parent / 'branches/canonical_lp.json'
    data = json.loads(path.read_text())
    triples = list(combinations(range(7), 3))
    index = {I: i for i, I in enumerate(triples)}
    require(data['triples'] == [list(I) for I in triples], 'Lexicographic zero-based triple indexing')
    require(data['spectral_facets'] is None, 'This verifier checks the version without spectral-facet extras')
    require(len(data['cases']) == 604, 'Exactly 604 listed S7 classes')

    independent_counts = independent_family_counts(triples)
    require(sum(independent_counts) == 1278686, 'Independent enumeration of all intersecting families')
    require(data['labeled_count'] == sum(independent_counts), 'Stored labeled count')
    images = [[1 << index[tuple(sorted(pi[i] for i in I))] for I in triples]
              for pi in permutations(range(7))]
    require(len(images) == 5040, 'All 5040 permutations enumerated')

    seen = set()
    covered_by_size = [0] * len(independent_counts)
    orbit_counts_by_size = [0] * len(independent_counts)
    excluded = 0
    remaining = []
    positive_multipliers = 0
    representatives = []

    for number, case in enumerate(data['cases']):
        rep = case['representative']
        require(type(rep) is int and 0 <= rep < 1 << 35, '35-bit family encoding')
        marked_indices = tuple(bits(rep))
        marked = {triples[i] for i in marked_indices}
        require(case['marked'] == [list(triples[i]) for i in marked_indices], 'Marked-family metadata')
        require(all(set(S) & set(T) for S, T in combinations(marked, 2)), 'Representative is intersecting')
        orbit = {sum(image[i] for i in marked_indices) for image in images}
        require(min(orbit) == rep and len(orbit) == case['size'], 'Canonical representative and orbit size')
        require(not (seen & orbit), 'Disjoint S7 orbits')
        seen.update(orbit)
        covered_by_size[len(marked)] += len(orbit)
        orbit_counts_by_size[len(marked)] += 1
        representatives.append(rep)

        rows = derive_rows(marked, triples)
        if case['kind'] == 'excluded':
            multipliers = {}
            for entry in case['multipliers']:
                require(len(entry) == 2, 'Sparse multiplier entry')
                j, coefficient = entry
                require(type(j) is int and 0 <= j < len(rows) and j not in multipliers,
                        'Unique valid multiplier index')
                value = Q(coefficient)
                require(value > 0, 'Every stored nonzero rational multiplier is positive')
                multipliers[j] = value
            require(multipliers, 'Nonzero Farkas combination')
            collected = [sum(value*rows[j][i] for j, value in multipliers.items()) for i in range(35)]
            require(all(value >= 0 for value in collected), 'All collected q coefficients are nonnegative')
            require(collected == list(map(Q, case['collected_coefficients'])), 'Exact rational identity')
            positive_multipliers += len(multipliers)
            excluded += 1
        elif case['kind'] == 'linear_relaxation_feasible':
            q = list(map(Q, case['squared_coordinate_witness']))
            require(len(q) == 35 and all(value >= 0 for value in q) and sum(q) == 1,
                    'Nonnegative normalized relaxed q witness')
            values = [sum(Q(a)*b for a, b in zip(row, q)) for row in rows]
            require(all(value < 0 for value in values), 'All derived linear inequalities are strictly satisfied')
            require(values == list(map(Q, case['strict_constraint_values'])), 'Exact stored constraint values')
            remaining.append(rep)
        else:
            raise ArithmeticError('Unknown case type')

    require(representatives == sorted(set(representatives)), 'Sorted distinct representatives')
    # Every orbit consists of intersecting families and the orbits are disjoint.
    # Equality with independently counted sizes proves exhaustive coverage.
    require(tuple(covered_by_size) == independent_counts, 'Full labeled-family coverage at every size')
    require(len(seen) == sum(independent_counts), 'Total full-family coverage')
    require(excluded == 568 and len(remaining) == 36, '568 excluded and 36 remaining classes')
    print('PASS independent count: 1,278,686 intersecting marked families')
    print('PASS 604 disjoint S7 orbits cover every family, separately at each cardinality')
    print('PASS every inequality row derived from its mathematical formula')
    print('PASS 568 exact rational Farkas certificates')
    print('PASS 36 exact strictly feasible witnesses for the linear relaxation')
    result = {'status': 'PASS', 'orbits': 604, 'excluded': excluded,
              'remaining': remaining, 'positive_multipliers': positive_multipliers,
              'labeled_counts_by_size': list(independent_counts),
              'orbit_counts_by_size': orbit_counts_by_size,
              'seconds': round(time.time()-start, 3)}
    print(result)
    return result


if __name__ == '__main__':
    verify(sys.argv[1] if len(sys.argv) > 1 else None)
