"""Independent check of the linear inequalities used in the initial GTZ(7,3) covers.

Run python -B -S verify_initial_rows.py PATH_TO_VERIFICATION_DIRECTORY.
The single argument is the extracted directory containing VERIFY_ALL.py.
Files are read only. No code from the verification directory is imported.

The coordinates are in lexicographic triple order on 0,...,6. Write q_I
for squared chart minors, N = sum q_I and B_T = U_T^T U_T for the original
orthonormal frame. Each row h means h.q >= 0. The scale N is positive.
The analytic hypotheses here concern a generic strict counterexample
in the indicated family. Their proofs are in the accompanying report,
the original research/checkpoint/gtz_extensions_7_3/proof/gtz_extensions_report.tex,
research/proof/gtz7_remaining_cases_update.tex and the singleton package's
proofs/marked_exchange_matrix_theorem.tex and proofs/marked_top_bound.tex.
This auxiliary check verifies the coefficient translations, signs on entire
spectral boxes, and exact positive-cone identities. Use VERIFY_ALL.py to
check the actual continuous interval covers and the other proof stages.
"""
import argparse
import hashlib
import json
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd
from pathlib import Path

if not __debug__:
    raise RuntimeError("Keep Python assertions enabled.")

ROWS = frozenset(range(7))
J = tuple(map(frozenset, combinations(range(7), 3)))
A = frozenset((0, 1, 2))  # marked only in chambers 1 and 2
C = ROWS - A
PIVOTS = (frozenset((3, 4, 5)), frozenset((2, 3, 4)), frozenset((3, 4, 5)))
STAGES = ("qback", "minor", "pivot", "tail")


def overlap(T, coefficients):
    return tuple(coefficients[len(I & T)] for I in J)


def structural(chamber):
    # Cauchy-Binet gives N e_j(B_T) = sum_I binom(|I intersect T|,j) q_I.
    # Use this identity even for one- and two-row compressions.
    pivot = PIVOTS[chamber]
    rows = set()

    def inequality(T, constant, trace, e2=0):
        T = frozenset(T)
        rows.add(overlap(T, [constant + trace*r + e2*comb(r, 2)
                             for r in range(len(T)+1)]))

    for i in ROWS:
        inequality([i], -1, 7)              # 1/7 <= P_ii <= 5/7
        inequality([i], 5, -7)
    for T in J:
        inequality(T, -9, 14)               # 9/14 <= tr(B_T) <= 15/7
        inequality(T, 15, -7)
    for T in combinations(ROWS, 2):
        inequality(T, -8, 35, -98)          # 35 tr(P[T]) - 98 det(P[T]) >= 8
    # In the pivot chart the one-row exchanges are the entries of X up
    # to sign. The bad pivot requires ||X||_F^2 >= lambda_max(X^T X) > 6.
    rows.add(overlap(pivot, (0, 0, 1, -6)))
    if chamber == 0:
        return rows  # here q_I <= q_pivot is enforced by interval clipping

    for T in J:
        if T != pivot:
            rows.add(tuple(int(I == pivot) - int(I == T) for I in J))
        if T <= C:
            inequality(T, -1, 1)           # tr(B_T) >= 3 - 9/7 - 5/7
    for pair in map(frozenset, combinations(A, 2)):
        inequality(pair, -1, 7, -49)       # det(P[pair] - I/7) <= 0
        inequality(pair, 8, -7)            # one low eigenvalue, the other <= 1
        # Use the invertible chart with pivot pair + c. Restrict the
        # marked shifted Gram to the two pair axes. Its negative direction
        # implies tr(sum w_l w_l^T) > 6 for the other outside rows l.
        # Cramer's rule gives the two possible exchange minors per l.
        for c in C:
            rows.add(tuple(int(c in I and len(I & C) == 2 and len(I & pair) == 1)
                           - 6*int(I == pair | {c}) for I in J))

    # For c outside A the same restriction has form 6(I+vv^T)-sum w_l w_l^T,
    # with v the third marked row restricted to the pair. Whiten by I+vv^T,
    # take the trace and clear 1+||v||^2. Each l contributes
    # ||w_l||^2+det(v,w_l)^2, giving all three choices of one marked index.
    # For c in A use A as pivot and restrict to the axes other than c.
    # The negative direction again requires a sum of squared norms > 6.
    for c in ROWS:
        rows.add(tuple(int(c in I and len((I-{c}) & A) == 1)
                       - 6*int(c in I and len((I-{c}) & A) == 2) for I in J))
    return rows


def probabilities(lambdas):
    # The coefficient at z^r of prod_i (1-lambda_i+lambda_i z) is
    # sum_{|I intersect T|=r} q_I / N by weighted Cauchy-Binet.
    a = [F(1)]
    for x in lambdas:
        a = [(1-x)*u + x*v for u, v in zip(a+[0], [0]+a)]
    assert sum(a) == 1
    return a


def values(c, box):
    # Separate affinity in all three eigenvalues makes corner tests exact.
    return [sum(a*b for a, b in zip(c, probabilities(v))) for v in product(*box)]


t = F(1, 7)
gap = F(13, 21)
# The four triples in C are unmarked. Sum det(I-7P[T]) over them and
# express its coefficients by overlap with A. The result is strictly
# positive, while the entire box with top eigenvalue <= 13/21 gives <= 0.
complement_sum = tuple(sum((-6)**len(T & I) for T in J if T <= C) for I in J)
assert complement_sum == overlap(A, (-108, 60, -17, 4))
assert max(values((-108, 60, -17, 4), ((0, t), (0, t), (0, gap)))) == 0


def box_for(T, chamber):
    if chamber and T == A:
        return ((0, t), (0, t), (gap, 1))
    # Every complement contains an unmarked triple, so interlacing
    # bounds the middle eigenvalue by 6/7. The top is at least 3/7
    # by whitening the four-row complement. If T is disjoint from A,
    # a low direction of B_A perpendicular to the remaining row
    # gives the stronger top bound 6/7.
    return ((0, t), (t, 6*t), (6*t if chamber and T <= C else 3*t, 1))


def audit_base(chamber, rows):
    named = structural(chamber)
    assert named <= set(rows), ("missing structural row", chamber)
    remaining = set(rows) - named
    assert (len(named), len(remaining)) == ((106, 175) if chamber == 0 else (169, 187))
    for T in J:
        representatives = [next(i for i, I in enumerate(J) if len(I & T) == r)
                           for r in range(4)]
        for h in tuple(remaining):
            c = tuple(h[i] for i in representatives)
            if h == overlap(T, c) and min(values(c, box_for(T, chamber))) >= 0:
                remaining.remove(h)
    assert not remaining, ("unproved spectral row", chamber, remaining)
    return dict(structural=len(named), spectral=len(rows)-len(named), total=len(rows))


def check_combinations(rows, extra, data):
    assert data["scale"] == 65536 and len(extra) == len(data["certificates"]) == 16
    for h, cert in zip(extra, data["certificates"]):
        lifted = [F(0)]*len(J)
        for i, (p, q) in cert["multipliers"]:
            assert all(type(x) is int for x in (i, p, q))
            assert 0 <= i < len(rows) and p >= 0 and q > 0
            lifted = [a+F(p*b, q) for a, b in zip(lifted, rows[i])]
        assert tuple(lifted) == h == tuple(cert["row"])


def main(root):
    manifest = json.loads((root/"manifest.json").read_bytes())["sha256"]

    def read(name):
        raw = (root/name).read_bytes()
        assert hashlib.sha256(raw).hexdigest() == manifest[name], name
        return raw

    def table(name, count):
        lines = read(name).splitlines()
        rows = [tuple(map(int, line.split())) for line in lines[1:]]
        assert int(lines[0]) == len(rows) == len(set(rows)) == count
        assert all(len(h) == len(J) and gcd(*h) == 1 for h in rows)
        return rows

    empty = table("empty_input_bundle_dec12/empty/interval_generators.tsv", 281)
    disjoint = table("singleton_overlap0_input/interval_generators.tsv", 356)
    shared = None
    for stage in STAGES:
        prefix = f"singleton_input_bundle_dec12/stages/{stage}/"
        base = table(prefix+"base_generators.tsv", 356)
        augmented = table(prefix+"interval_generators.tsv", 372)
        assert augmented[:356] == base and (shared is None or base == shared)
        shared = base
        check_combinations(base, augmented[356:], json.loads(read(prefix+"combined_row_certificates.json")))
    results = [audit_base(i, rows) for i, rows in enumerate((empty, shared, disjoint))]
    print(json.dumps(dict(status="PASS", scope="Initial linear inequalities only",
                          base_rows_by_chamber=results,
                          extra_rows_chamber_1={k: 16 for k in STAGES}), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("directory", type=Path)
    main(parser.parse_args().directory.resolve())
