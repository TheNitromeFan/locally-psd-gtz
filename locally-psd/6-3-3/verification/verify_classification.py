#!/usr/bin/env python3
"""Exact, standard-library audit of the finite sign-pattern reduction.

Input: plucker_sign_patterns.json in this directory.

This checks the reduction used in the (6,3,3) endpoint proof; by itself it
does not establish the inequalities needed to exclude the four cases.
No floating-point arithmetic, numerical linear algebra, or external package
is used.  The 30 relations are generated independently from the ordinary
three-term Plucker formula, and all 2^19 normalized sign choices are tested.

The cases are a covering set of NECESSARY sign patterns.  Realizability of
every surviving pattern is not assumed or needed.  In particular, the
proof does not assume that the 30 relations generate the full Plucker ideal.

Why zero coordinates need no separate case:
  At tau*=4sqrt(5)-9, put N[K,J]=tau*^|K intersect J|.  The exact check below
  proves N T = 11200 I, with T[K,J]=t_|K intersect J| and every t_l positive.
  If all triple determinants are strictly positive, then N y > 0 for
  y_J=p_J^2.  Consequently y=T(N y)/11200 > 0 entrywise.

Why strict triple determinants suffice for a sharp lower bound:
  If A(tau)=I-(1-tau)P is 3-locally PSD for tau<tau*, put
      c=(1-tau*)/(1-tau), so 0<c<1.
  Then A(tau*)=c A(tau)+(1-c)I is 3-locally positive definite.  Thus ruling
  out strict local positivity at tau* excludes every smaller tau.  This
  does not rule out the attained semidefinite matrix at tau*.
"""

if not __debug__:
    raise SystemExit("Run this verifier without -O or -OO.")

from collections import Counter, defaultdict
from itertools import combinations, permutations
from pathlib import Path
import json
import time


def require(condition, message):
    if not condition:
        raise ValueError(message)


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def mul(a, b):
    return a[0]*b[0]+5*a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def sign_q5(z):
    a, b = z
    if not b:
        return (a > 0)-(a < 0)
    if b > 0:
        if a >= 0:
            return 1
        delta = 5*b*b-a*a
    else:
        if a <= 0:
            return -1
        delta = a*a-5*b*b
    return (delta > 0)-(delta < 0)


def inversion_sign(a):
    return (-1) ** sum(a[i] > a[j] for i in range(len(a)) for j in range(i+1, len(a)))


def make_relations(triples):
    index = {j: i for i, j in enumerate(triples)}

    def oriented(j):
        return index[tuple(sorted(j))], inversion_sign(j)

    relations = []
    for common in range(6):
        for a, b, c, d in combinations([i for i in range(6) if i != common], 4):
            terms = []
            for left, right, coefficient in [
                ((common,a,b), (common,c,d), 1),
                ((common,a,c), (common,b,d), -1),
                ((common,a,d), (common,b,c), 1),
            ]:
                v, s = oriented(left)
                w, t = oriented(right)
                terms.append({"pair": sorted((v,w)), "sign": coefficient*s*t})
            relations.append({"common": common, "others": [a,b,c,d], "terms": terms})
    require(len(relations) == 30, "Wrong relation count")
    return relations


def signature(bits, relations):
    out = []
    for relation in relations:
        signs = [(((bits >> t["pair"][0]) ^ (bits >> t["pair"][1])) & 1)
                 ^ (t["sign"] < 0) for t in relation["terms"]]
        if signs[0] == signs[1] == signs[2]:
            return None
        # In a nonzero three-term sum equal to zero, the uniquely signed
        # product equals the sum of the absolute values of the other two.
        out.append(0 if signs[1] == signs[2] else 1 if signs[0] == signs[2] else 2)
    return tuple(out)


def make_actions(triples, relations):
    index = {j: i for i, j in enumerate(triples)}
    lookup = {tuple(sorted(tuple(t["pair"]) for t in r["terms"])): q
              for q, r in enumerate(relations)}
    require(len(lookup) == 30, "Relation supports are not distinct")
    actions = []
    for permutation in permutations(range(6)):
        images = [index[tuple(sorted(permutation[i] for i in j))] for j in triples]
        signs = [inversion_sign([permutation[i] for i in j]) for j in triples]
        relation_map, term_maps = [], []
        for relation in relations:
            transformed = [tuple(sorted(images[i] for i in t["pair"])) for t in relation["terms"]]
            target = lookup[tuple(sorted(transformed))]
            target_terms = [tuple(t["pair"]) for t in relations[target]["terms"]]
            term_map = [target_terms.index(t) for t in transformed]
            ratios = []
            for t, where in zip(relation["terms"], term_map):
                a, b = t["pair"]
                ratios.append(t["sign"]*signs[a]*signs[b]*relations[target]["terms"][where]["sign"])
            require(len(set(ratios)) == 1, "Permutation fails signed relation covariance")
            relation_map.append(target)
            term_maps.append(term_map)
        actions.append((permutation, relation_map, term_maps))
    require(len(actions) == 720, "Wrong permutation count")
    return actions


def transform(sig, action):
    _, relation_map, term_maps = action
    out = [None]*30
    for q, term in enumerate(sig):
        out[relation_map[q]] = term_maps[q][term]
    return tuple(out)


def row_flip(bits, flip_mask, triples):
    answer = bits
    for j, triple in enumerate(triples):
        if sum((flip_mask >> i) & 1 for i in triple) % 2:
            answer ^= 1 << j
    if answer & 1:
        answer ^= (1 << 20)-1
    return answer


def check_inverse(triples):
    tau = (-9, 4)
    powers = [(1, 0)]
    for _ in range(3):
        powers.append(mul(powers[-1], tau))
    require(add(add(powers[2], mul((18,0), tau)), (1,0)) == (0,0), "Wrong endpoint polynomial")
    require(sign_q5(tau) == -1, "Wrong real embedding of tau")
    coefficients = [(5816,2601), (436,195), (96,43), (36,17)]
    require(all(sign_q5(t) == 1 for t in coefficients), "Inverse has a nonpositive coefficient")
    intersections = [[len(set(j) & set(k)) for k in triples] for j in triples]
    for i in range(20):
        for j in range(20):
            value = (0,0)
            for k in range(20):
                value = add(value, mul(powers[intersections[i][k]], coefficients[intersections[k][j]]))
            require(value == (11200 if i == j else 0, 0), "Exact inverse identity failed")
    return coefficients


def icosahedral_signature(triples, relations):
    # Twice the usual 3-by-6 icosahedron coordinates, so every entry lies
    # in Z[sqrt(5)] and no rational denominator is needed.
    zero, two, minus_two, twice_phi = (0,0), (2,0), (-2,0), (1,1)
    matrix = [
        [zero, zero, two, minus_two, twice_phi, twice_phi],
        [two, minus_two, twice_phi, twice_phi, zero, zero],
        [twice_phi, twice_phi, zero, zero, two, minus_two],
    ]
    bits = 0
    for j, triple in enumerate(triples):
        determinant = (0,0)
        for p in permutations(range(3)):
            term = (inversion_sign(p), 0)
            for i in range(3):
                term = mul(term, matrix[i][triple[p[i]]])
            determinant = add(determinant, term)
        sign = sign_q5(determinant)
        require(sign != 0, "Icosahedral Plucker coordinate vanished")
        if sign < 0:
            bits |= 1 << j
    if bits & 1:
        bits ^= (1 << 20)-1
    return signature(bits, relations)


def verify(path):
    started = time.time()
    data = json.loads(path.read_text())
    triples = list(combinations(range(6), 3))
    require(data["triples"] == [list(j) for j in triples], "Triple order mismatch")
    relations = make_relations(triples)
    require(relations == data["relations"], "Stored Plucker relations differ from the independent formula")
    inverse = check_inverse(triples)
    print("Exact positive inverse checked: N T = 11200 I.", flush=True)

    fibers = defaultdict(set)
    for bits in range(0, 1 << 20, 2):
        sig = signature(bits, relations)
        if sig is not None:
            fibers[sig].add(bits)
    sign_count = sum(map(len, fibers.values()))
    require(sign_count == 11904 == data["valid_sign_vectors"], "Unexpected surviving sign count")
    require(len(fibers) == 372 == data["distinct_branch_patterns"], "Unexpected branch count")
    require(set(map(len, fibers.values())) == {32}, "Unequal row-flip fibers")
    for sig, fiber in fibers.items():
        flips = {row_flip(min(fiber), mask, triples) for mask in range(64)}
        require(flips == fiber, "A fiber is not exactly one normalized row-flip orbit")
    print("All 524288 normalized sign choices checked:", sign_count,
          "survive; 372 branches, each with 32 row-sign variants.", flush=True)

    actions = make_actions(triples, relations)
    covered = set()
    rows = []
    ico = icosahedral_signature(triples, relations)
    for number, case in enumerate(data["orbits"]):
        rep = tuple(case["signature"])
        require(signature(case["representative_sign_bits"], relations) == rep, "Representative signs do not match branch")
        orbit = {transform(rep, action) for action in actions}
        require(orbit <= set(fibers), "Permutation orbit leaves valid signs")
        require(not orbit & covered, "Listed branch orbits overlap")
        covered |= orbit
        stabilizers = {action[0] for action in actions if transform(rep, action) == rep}
        require(len(orbit) == case["branch_orbit_size"], "Wrong orbit size")
        require(len(orbit)*len(stabilizers) == 720, "Orbit-stabilizer identity failed")
        require(stabilizers == {tuple(p) for p in case["stabilizer_permutations"]}, "Stored stabilizer is incomplete or incorrect")
        require(len(orbit)*32 == case["signed_sign_orbit_size"], "Wrong normalized sign count")
        require((ico in orbit) == case["icosahedral_orbit"], "Incorrect icosahedral case label")
        if case["icosahedral_orbit"]:
            require(rep == ico, "Icosahedral representative differs from exact determinant signs")
        rows.append({"case": number, "branches": len(orbit), "stabilizer": len(stabilizers),
                     "normalized_sign_choices": len(orbit)*32,
                     "icosahedral": case["icosahedral_orbit"]})
    require(covered == set(fibers), "The four cases do not exhaust the necessary sign patterns")
    require([r["branches"] for r in rows] == [60,180,120,12], "Unexpected case ordering")
    print("Four cases cover all branches: orbit sizes 60, 180, 120, 12;",
          "stabilizers 12, 4, 6, 60.", flush=True)
    print("Icosahedral case independently identified using exact Q(sqrt(5)) minors.", flush=True)
    print("PASS: classification, signed covariance, no-zero reduction, and exact inverse.", flush=True)
    print("Seconds:", round(time.time()-started, 3), flush=True)
    return {
        "status": "PASS",
        "normalized_sign_choices_checked": 1 << 19,
        "necessary_sign_choices_surviving": sign_count,
        "dominant_product_branches": len(fibers),
        "row_sign_variants_per_branch": 32,
        "cases": rows,
        "positive_inverse_coefficients_a_plus_b_sqrt5": inverse,
        "inverse_scale": 11200,
        "scope": "Checks classification and strictness reduction; the four chamber inequalities are separate.",
    }


if __name__ == "__main__":
    folder = Path(__file__).resolve().parent
    report = verify(folder / "plucker_sign_patterns.json")
    print(json.dumps(report, indent=2))
