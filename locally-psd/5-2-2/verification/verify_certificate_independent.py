#!/usr/bin/env python3
"""Portable independent verification of the exact polynomial certificate.

Standard library only. This file does not import or execute another checker.
Monomials are exponent vectors packed into ten base-16 digits, not sorted
lists/multisets of variable indices. Degree never exceeds eight, so addition
of these encodings is exponent-vector addition without carries. Input
monomial lists are converted only at the strict schema boundary.

Run beside certificate.json:
    python verify_certificate_independent.py
    python verify_certificate_independent.py --report independent_verification_report.json

Or supply the input explicitly:
    python verify_certificate_independent.py --certificate /path/to/certificate.json

The certificate is read without modification. No archive, extracted-directory
comparison, original verifier, prior report, orbit data, or third-party package
is required. Only a requested --report file is written. This portable wrapper
preserves the original independent checker's exact arithmetic, schema checks,
and complete polynomial expansion unchanged.
"""

import argparse
from collections import Counter
import hashlib
import itertools
import json
import math
from pathlib import Path
import re


VARIABLES = 10
RADIX_BITS = 4
UNIT = tuple(1 << (RADIX_BITS * j) for j in range(VARIABLES))
EDGES = tuple(itertools.combinations(range(1, 6), 2))
QUADS = tuple(itertools.combinations(range(1, 6), 4))
EDGE_INDEX = {edge: i for i, edge in enumerate(EDGES)}
CERT_KEYS = {
    "a_numerator", "a_denominator", "degree", "T_integer_entries", "T_scale",
    "normalization", "edge_order", "quadruple_order", "H_multiplier_degree",
    "F_multiplier_degree", "H", "F",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def reject_float(token):
    raise ValueError("JSON floating-point token is forbidden: " + token)


def reject_constant(token):
    raise ValueError("Nonstandard JSON numeric token is forbidden: " + token)


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "Duplicate JSON object key: " + key)
        result[key] = value
    return result


def strict_json(data):
    return json.loads(
        data.decode("utf-8"), object_pairs_hook=unique_object,
        parse_float=reject_float, parse_constant=reject_constant,
    )


def integer_equal(value, expected, name):
    require(type(value) is int, name + " must be a JSON integer, excluding booleans")
    require(value == expected, name + " has an unexpected value")


def integer_list_equal(value, expected, name):
    require(type(value) is list, name + " must be a list")
    require(len(value) == len(expected), name + " has an unexpected length")
    for i, (actual, wanted) in enumerate(zip(value, expected)):
        if type(wanted) in (tuple, list):
            integer_list_equal(actual, wanted, name + "[" + str(i) + "]")
        else:
            integer_equal(actual, wanted, name + "[" + str(i) + "]")


def unpack(key):
    result = tuple((key >> (RADIX_BITS * j)) & 15 for j in range(VARIABLES))
    require(key >> (RADIX_BITS * VARIABLES) == 0, "Exponent outside ten variables")
    return result


def pack(exponents):
    require(len(exponents) == VARIABLES, "Wrong exponent-vector dimension")
    require(all(type(n) is int and 0 <= n <= 8 for n in exponents), "Invalid exponent")
    return sum(n * UNIT[i] for i, n in enumerate(exponents))


def compositions(total, width):
    """Every weak composition, in ascending lexicographic exponent-vector order."""
    if width == 1:
        yield (total,)
    else:
        for first in range(total + 1):
            for rest in compositions(total - first, width - 1):
                yield (first,) + rest


def multiply(left, right):
    """Ordinary monomial convolution; no orbit, factorial, or divided-power weights."""
    result = {}
    for a, ca in left.items():
        for b, cb in right.items():
            key = a + b
            result[key] = result.get(key, 0) + ca * cb
    return {key: value for key, value in result.items() if value != 0}


def add_scaled(target, source, scalar=1, shift=0):
    for key, value in source.items():
        encoded = key + shift
        target[encoded] = target.get(encoded, 0) + scalar * value


def evaluate(poly, point):
    powers = tuple(tuple(value ** k for k in range(9)) for value in point)
    answer = 0
    for key, coefficient in poly.items():
        product = coefficient
        for j, exponent in enumerate(unpack(key)):
            product *= powers[j][exponent]
        answer += product
    return answer


def validate_certificate(cert):
    require(type(cert) is dict and set(cert) == CERT_KEYS, "Unexpected top-level certificate schema")
    for name, expected in (
        ("a_numerator", 2), ("a_denominator", 5), ("degree", 8), ("T_scale", 1),
        ("H_multiplier_degree", 6), ("F_multiplier_degree", 4),
    ):
        integer_equal(cert[name], expected, name)
    integer_list_equal(cert["T_integer_entries"], (62, 5, 100), "T_integer_entries")
    integer_list_equal(cert["edge_order"], EDGES, "edge_order")
    integer_list_equal(cert["quadruple_order"], QUADS, "quadruple_order")
    require(cert["normalization"] ==
            "Use y=T_integer*w; all H,F polynomials are evaluated on unscaled integer T.",
            "Unexpected normalization declaration")

    parsed = {}
    statistics = {}
    for name, degree, claimed_count in (("H", 6, 160), ("F", 4, 2270)):
        records = cert[name]
        require(type(records) is list, name + " records must be a list")
        require(len(records) == claimed_count, name + " record count differs from the proof")
        terms, seen = [], set()
        per_quad, signs, digits = Counter(), Counter(), []
        for i, record in enumerate(records):
            label = name + "[" + str(i) + "]"
            require(type(record) is dict and set(record) == {
                "quadruple_index", "monomial", "coefficient"
            }, "Unexpected record schema at " + label)
            q, indices, raw = (record[k] for k in ("quadruple_index", "monomial", "coefficient"))
            require(type(q) is int and 0 <= q < 5, "Invalid quadruple index at " + label)
            require(type(indices) is list and len(indices) == degree,
                    "Incorrect monomial degree at " + label)
            require(all(type(j) is int and 0 <= j < VARIABLES for j in indices),
                    "Invalid variable index at " + label)
            require(indices == sorted(indices), "Noncanonical index-list order at " + label)
            require(type(raw) is str and re.fullmatch(r"-?[1-9][0-9]*", raw) is not None,
                    "Coefficient is not a canonical nonzero decimal integer string at " + label)
            coefficient = int(raw, 10)  # Called only after exact canonical-string validation.
            require(str(coefficient) == raw, "Noncanonical integer round-trip at " + label)
            if name == "H":
                require(coefficient > 0, "Inequality multiplier must be positive at " + label)
            exponents = [0] * VARIABLES
            for j in indices:
                exponents[j] += 1
            key = pack(exponents)
            require((q, key) not in seen, "Duplicate multiplier monomial at " + label)
            seen.add((q, key))
            terms.append((q, key, coefficient))
            per_quad[q] += 1
            signs["positive" if coefficient > 0 else "negative"] += 1
            digits.append(len(raw.lstrip("-")))
        parsed[name] = terms
        statistics[name] = {
            "record_count": len(records), "degree": degree,
            "records_by_quadruple": [per_quad[q] for q in range(5)],
            "positive_coefficients": signs["positive"], "negative_coefficients": signs["negative"],
            "zero_coefficients": 0, "duplicate_records": 0,
            "minimum_decimal_digits": min(digits), "maximum_decimal_digits": max(digits),
        }
    return parsed, statistics


def build_polynomials():
    N, T = [], []
    for e in EDGES:
        nrow, trow = [], []
        for f in EDGES:
            common = len(set(e).intersection(f))
            nrow.append({2: 4, 1: -10, 0: 25}[common])
            trow.append({2: 62, 1: 5, 0: 100}[common])
        N.append(nrow)
        T.append(trow)
    for left, right in ((N, T), (T, N)):
        for i in range(VARIABLES):
            for j in range(VARIABLES):
                entry = sum(left[i][k] * right[k][j] for k in range(VARIABLES))
                require(entry == (7448 if i == j else 0), "Inverse-matrix identity failed")
    require(all(entry > 0 for row in T for entry in row), "T has a nonpositive entry")
    y = [{UNIT[j]: value for j, value in enumerate(row)} for row in T]
    H, F, pairing_indices = [], [], []
    for i, j, k, ell in QUADS:
        ik, jl, ij, kl, il, jk = [EDGE_INDEX[p] for p in (
            (i, k), (j, ell), (i, j), (k, ell), (i, ell), (j, k)
        )]
        crossing = multiply(y[ik], y[jl])
        first = multiply(y[ij], y[kl])
        second = multiply(y[il], y[jk])
        h = dict(crossing)
        add_scaled(h, first, -1)
        add_scaled(h, second, -1)
        h = {key: value for key, value in h.items() if value != 0}
        f = multiply(h, h)
        add_scaled(f, multiply(first, second), -4)
        f = {key: value for key, value in f.items() if value != 0}
        require(all(sum(unpack(key)) == 2 for key in h), "H is not homogeneous quadratic")
        require(all(sum(unpack(key)) == 4 for key in f), "F is not homogeneous quartic")
        H.append(h)
        F.append(f)
        pairing_indices.append((ik, jl, ij, kl, il, jk))
    return N, T, H, F, pairing_indices


def direct_value(terms, T, pairings, point):
    """Scalar formula evaluation, independently of polynomial convolution."""
    y = [sum(row[j] * point[j] for j in range(VARIABLES)) for row in T]
    values = {"H": [], "F": []}
    for ik, jl, ij, kl, il, jk in pairings:
        h = y[ik] * y[jl] - y[ij] * y[kl] - y[il] * y[jk]
        f = h * h - 4 * y[ij] * y[kl] * y[il] * y[jk]
        values["H"].append(h)
        values["F"].append(f)
    answer = 0
    for family in ("H", "F"):
        for q, key, coefficient in terms[family]:
            product = coefficient
            for x, exponent in zip(point, unpack(key)):
                product *= x ** exponent
            answer += product * values[family][q]
    return answer


def run(certificate_path):
    certificate_bytes = certificate_path.read_bytes()
    terms, schema_report = validate_certificate(strict_json(certificate_bytes))
    N, T, H, F, pairings = build_polynomials()
    polynomial = {}
    update_count = 0
    for family, generators in (("H", H), ("F", F)):
        for q, key, coefficient in terms[family]:
            add_scaled(polynomial, generators[q], coefficient, key)
            update_count += len(generators[q])

    # This enumeration is independent of the supports produced by convolution.
    exponent_vectors = list(compositions(8, VARIABLES))
    require(len(exponent_vectors) == math.comb(17, 8) == 24310,
            "Full degree-eight monomial universe has the wrong size")
    universe = {pack(exponents) for exponents in exponent_vectors}
    require(len(universe) == len(exponent_vectors), "Packed exponent encodings collided")
    require(set(polynomial).issubset(universe), "Expansion contains a non-degree-eight monomial")
    signs = Counter()
    digest = hashlib.sha256()
    negative_example = None
    zero_digest = hashlib.sha256()
    for exponents in exponent_vectors:
        key = pack(exponents)
        coefficient = polynomial.get(key, 0)
        sign = "negative" if coefficient < 0 else "positive" if coefficient > 0 else "zero"
        signs[sign] += 1
        canonical_line = ",".join(map(str, exponents)) + ":" + str(coefficient) + "\n"
        digest.update(canonical_line.encode("ascii"))
        if coefficient < 0 and negative_example is None:
            negative_example = {"exponent_vector": list(exponents), "coefficient": str(coefficient)}
        if coefficient == 0:
            zero_digest.update((",".join(map(str, exponents)) + "\n").encode("ascii"))
    require(signs["positive"] == 0, "At least one degree-eight coefficient is positive")
    require(signs["negative"] > 0, "There is no strictly negative coefficient")
    require(signs["negative"] == 21910 and signs["zero"] == 2400,
            "The resulting sign counts disagree with the stated proof")

    # Independent scalar evaluations detect representation/normalization mistakes.
    scalar_checks = []
    points = [
        tuple([1] * 10), tuple(range(1, 11)),
        (2, 3, 5, 7, 11, 13, 17, 19, 23, 29),
        (-2, 0, 3, -1, 5, 0, 7, -3, 11, 13),
        (0, 0, 0, 0, 0, 5, 9, 0, 5, 0),
    ]
    points.extend(tuple(1 if j == i else 0 for j in range(10)) for i in range(10))
    for point in points:
        expanded = evaluate(polynomial, point)
        direct = direct_value(terms, T, pairings, point)
        require(expanded == direct, "Expanded and direct formula evaluations disagree")
        scalar_checks.append({"point": list(point), "exact_equality": True,
                              "value_sign": (direct > 0) - (direct < 0),
                              "decimal_value_sha256": sha256(str(direct).encode("ascii"))})

    boundary = (0, 0, 0, 0, 0, 5, 9, 0, 5, 0)
    boundary_phi = evaluate(polynomial, boundary)
    require(boundary_phi == 0, "The certificate is nonzero at the stated boundary point")
    multiplier_values = []
    for q in range(5):
        multiplier = {key: coefficient for quad, key, coefficient in terms["H"] if quad == q}
        multiplier_values.append(evaluate(multiplier, boundary))
    require(multiplier_values == [0] * 5, "The stated boundary support has a nonzero H multiplier")
    target_y = (30, 75, 75, 30, 5, 45, 32, 50, 45, 5)
    require(all(sum(row[j] * boundary[j] for j in range(10)) == 19 * target_y[i]
                for i, row in enumerate(T)), "Attaining-point normalization disagrees")

    return {
        "status": "PASS", "auditor": "independent packed-exponent standard-library checker",
        "arithmetic": "Exact Python integers only; no floating-point parsing or arithmetic",
        "independence": "No original verifier, old audit script, compressed orbit data, or existing report is imported, executed, or used as algebraic input.",
        "input_integrity": {
            "certificate_path": str(certificate_path),
            "certificate_byte_count": len(certificate_bytes),
            "certificate_sha256": sha256(certificate_bytes),
            "integrity_scope": "The digest identifies the certificate bytes checked; no archive or external provenance is assumed.",
        },
        "schema": {
            "strict_json_keys_and_types": True, "canonical_integer_strings": True,
            "duplicate_object_keys": 0, "duplicate_multiplier_records": 0,
            "edge_order": [list(e) for e in EDGES], "quadruple_order": [list(q) for q in QUADS],
            "zero_based_record_indices": True, "monomial_lists_canonical_sorted": True,
            "T_scale": 1, "multipliers": schema_report,
        },
        "inverse_and_generators": {
            "N_entries_equal_shared_disjoint": [4, -10, 25],
            "T_entries_equal_shared_disjoint": [62, 5, 100],
            "NT_equals_TN_equals": "7448 I_10", "T_all_entries_positive": True,
            "N_row_sums": [sum(row) for row in N], "T_row_sums": [sum(row) for row in T],
            "H_nonzero_support_sizes": [len(poly) for poly in H],
            "F_nonzero_support_sizes": [len(poly) for poly in F],
            "ordinary_monomial_convention": "No orbit multiplicities, combinatorial normalization, coefficient truncation, or factors of 125 are applied.",
            "row_column_convention": "y_i=sum_j T_ij w_j; T and N are symmetric and both inverse products are checked.",
        },
        "full_expansion": {
            "degree": 8, "variables": 10, "all_possible_monomials": len(universe),
            "coefficient_updates_before_cancellation": update_count,
            "touched_monomials": len(polynomial),
            "untouched_monomials_counted_as_zero": len(universe - set(polynomial)),
            "touched_monomials_cancelling_exactly_to_zero": sum(value == 0 for value in polynomial.values()),
            "negative_coefficients": signs["negative"], "zero_coefficients": signs["zero"],
            "positive_coefficients": signs["positive"], "out_of_degree_support": 0,
            "coefficient_stream_sha256": digest.hexdigest(),
            "coefficient_stream_format": "Ascending lexicographic exponent tuples, e0 through e9; one ASCII line e0,e1,...,e9:coefficient followed by LF, including all zeros.",
            "zero_support_stream_sha256": zero_digest.hexdigest(),
            "negative_example": negative_example,
        },
        "independent_scalar_checks": scalar_checks,
        "boundary_support_check": {
            "w_numerator": list(boundary), "denominator": 7448,
            "H_multiplier_values": [str(v) for v in multiplier_values],
            "T_w_numerator_equals_19_times": list(target_y),
            "Phi_at_integer_boundary_point": str(boundary_phi),
        },
        "logical_scope": {
            "established": [
                "The supplied expanded certificate has exactly the documented canonical schema and multipliers.",
                "The polynomial sum Lambda_Q(w) H_Q(Tw) + R_Q(w) F_Q(Tw) has every degree-eight coefficient nonpositive and 21910 coefficients strictly negative.",
                "For every w with ten strictly positive real coordinates, that polynomial is strictly negative.",
                "For any such w also satisfying H_Q(Tw)>=0 and F_Q(Tw)=0 for every Q, the same polynomial is nonnegative, a contradiction.",
            ],
            "not_established_by_algebraic_check_alone": [
                "The original spectral problem reduces to these ordered Plucker constraints; that mathematical reduction requires a separate logical audit.",
                "Every boundary w>=0 is excluded; strict positivity is essential to this certificate argument.",
                "All equality cases are classified or the optimum has an unassisted analytic proof.",
                "External provenance or cryptographic authenticity of the supplied certificate.",
            ],
        },
    }


def main():
    base = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificate", type=Path, default=base / "certificate.json")
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    report = run(args.certificate.resolve())
    report["checker_sha256"] = sha256(Path(__file__).read_bytes())
    encoded = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.report:
        args.report.write_text(encoded, encoding="utf-8")
        brief = {
            "status": report["status"],
            "certificate_sha256": report["input_integrity"]["certificate_sha256"],
            "negative_coefficients": report["full_expansion"]["negative_coefficients"],
            "zero_coefficients": report["full_expansion"]["zero_coefficients"],
            "positive_coefficients": report["full_expansion"]["positive_coefficients"],
            "coefficient_stream_sha256": report["full_expansion"]["coefficient_stream_sha256"],
            "report_path": str(args.report.resolve()),
        }
        print(json.dumps(brief, indent=2, sort_keys=True))
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
