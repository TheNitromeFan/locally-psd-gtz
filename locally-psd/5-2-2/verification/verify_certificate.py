"""Exact global certificate for the optimum tau=-2/5.

Run: python verify_certificate.py [certificate.json]
Only Python's standard library is required. No floating-point arithmetic,
optimization solver, network access, or symmetry assumption is used.

This program expands the complete degree-eight polynomial on ten variables,
checks that every inequality multiplier is nonnegative, and checks that all
24,310 coefficients are nonpositive, with at least one strictly negative.
Together with the strict-interpolation argument in ../proof.pdf, this proves
that no tau<-2/5 is feasible. The explicit matrix in ../proof.pdf attains -2/5.
"""
import argparse
import json
import re
from itertools import combinations, combinations_with_replacement
from pathlib import Path

EDGES = list(combinations(range(1, 6), 2))
INDEX = {edge: i for i, edge in enumerate(EDGES)}
QUADRUPLES = list(combinations(range(1, 6), 4))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def exact_json(text):
    """Reject duplicate keys, floating-point tokens, and nonstandard constants."""
    def unique_object(pairs):
        result = {}
        for key, value in pairs:
            require(key not in result, "Duplicate JSON object key.")
            result[key] = value
        return result

    def reject_number(token):
        raise ValueError("Expected exact JSON integers and decimal coefficient strings.")

    return json.loads(text, object_pairs_hook=unique_object,
                      parse_float=reject_number, parse_constant=reject_number)


def multiply(left, right):
    result = {}
    for p, a in left.items():
        for q, b in right.items():
            m = tuple(sorted(p + q))
            result[m] = result.get(m, 0) + a*b
    return result


def add(left, right, factor=1):
    result = left.copy()
    for m, a in right.items():
        result[m] = result.get(m, 0) + factor*a
    return result


def build_polynomials():
    # N is 25 times the local-minor map at a=-tau=2/5.
    T = [[62 if e == f else 5 if set(e) & set(f) else 100 for f in EDGES] for e in EDGES]
    N = [[4 if e == f else -10 if set(e) & set(f) else 25 for f in EDGES] for e in EDGES]
    for i in range(10):
        for j in range(10):
            value = sum(N[i][k]*T[k][j] for k in range(10))
            require(value == (7448 if i == j else 0), "Positive inverse identity failed.")
    ys = [{(j,): value for j, value in enumerate(row)} for row in T]
    Hs, Fs = [], []
    for i, j, k, ell in QUADRUPLES:
        H = multiply(ys[INDEX[i,k]], ys[INDEX[j,ell]])
        H = add(H, multiply(ys[INDEX[i,j]], ys[INDEX[k,ell]]), -1)
        H = add(H, multiply(ys[INDEX[i,ell]], ys[INDEX[j,k]]), -1)
        four = multiply(
            multiply(ys[INDEX[i,j]], ys[INDEX[k,ell]]),
            multiply(ys[INDEX[i,ell]], ys[INDEX[j,k]])
        )
        Hs.append(H)
        Fs.append(add(multiply(H, H), four, -4))
    return Hs, Fs


def verify(certificate):
    expected_keys = {
        "a_numerator", "a_denominator", "degree", "T_integer_entries", "T_scale",
        "normalization", "edge_order", "quadruple_order", "H_multiplier_degree",
        "F_multiplier_degree", "H", "F",
    }
    require(type(certificate) is dict and set(certificate) == expected_keys,
            "Unexpected certificate schema.")
    for name in ("a_numerator", "a_denominator", "degree", "T_scale",
                 "H_multiplier_degree", "F_multiplier_degree"):
        require(type(certificate[name]) is int, "Metadata must use exact JSON integers.")
    for name in ("T_integer_entries", "edge_order", "quadruple_order"):
        def integer_tree(value):
            return type(value) is int or (type(value) is list and all(map(integer_tree, value)))
        require(type(certificate[name]) is list and integer_tree(certificate[name]),
                "Indexing metadata must consist of exact integers.")
    require(certificate["a_numerator"] == 2 and certificate["a_denominator"] == 5, "Wrong parameter.")
    require(certificate["degree"] == 8, "Wrong degree.")
    require(certificate["T_integer_entries"] == [62, 5, 100] and certificate["T_scale"] == 1, "Wrong matrix normalization.")
    require(certificate["edge_order"] == [list(e) for e in EDGES], "Unexpected edge ordering.")
    require(certificate["quadruple_order"] == [list(Q) for Q in QUADRUPLES], "Unexpected quadruple ordering.")
    require(certificate["H_multiplier_degree"] == 6 and certificate["F_multiplier_degree"] == 4, "Wrong multiplier degrees.")
    require(certificate["normalization"] ==
            "Use y=T_integer*w; all H,F polynomials are evaluated on unscaled integer T.",
            "Wrong normalization declaration.")
    Hs, Fs = build_polynomials()
    polynomial = {}
    for kind, degree, sources in (("H", 6, Hs), ("F", 4, Fs)):
        require(type(certificate[kind]) is list, "Multiplier records must be a list.")
        seen = set()
        for record in certificate[kind]:
            require(type(record) is dict and set(record) ==
                    {"quadruple_index", "monomial", "coefficient"}, "Invalid record schema.")
            raw = record["coefficient"]
            require(type(raw) is str and re.fullmatch(r"-?[1-9][0-9]*", raw) is not None,
                    "Coefficient must be a canonical nonzero decimal integer string.")
            coefficient = int(raw, 10)
            quadruple = record["quadruple_index"]
            require(type(record["monomial"]) is list, "Monomial must be an index list.")
            monomial = tuple(record["monomial"])
            require(type(quadruple) is int and 0 <= quadruple < 5, "Invalid quadruple index.")
            require(kind != "H" or coefficient >= 0, "A multiplier of an inequality has a negative coefficient.")
            require(len(monomial) == degree, "Wrong monomial degree.")
            require(all(type(v) is int and 0 <= v < 10 for v in monomial), "Invalid variable index.")
            require(monomial == tuple(sorted(monomial)), "Monomial indices must be sorted.")
            require((quadruple, monomial) not in seen, "Duplicate multiplier monomial.")
            seen.add((quadruple, monomial))
            for power, value in sources[quadruple].items():
                target = tuple(sorted(power + monomial))
                polynomial[target] = polynomial.get(target, 0) + coefficient*value
    negative = zero = 0
    negative_example = None
    for monomial in combinations_with_replacement(range(10), 8):
        coefficient = polynomial.get(monomial, 0)
        require(coefficient <= 0, "Certificate failed: a coefficient is positive.")
        if coefficient < 0:
            negative += 1
            if negative_example is None:
                negative_example = {
                    "monomial_variable_indices": list(monomial),
                    "coefficient": str(coefficient),
                }
        else:
            zero += 1
    require(negative > 0, "The polynomial is zero; it cannot give a contradiction.")
    require(negative + zero == 24310, "Incorrect coefficient count.")
    return {
        "verified": True,
        "conclusion_with_strict_interpolation": "Every feasible tau is at least -2/5.",
        "attaining_construction": "See ../proof.pdf or run verify_attainment.py.",
        "inverse_identity_scalar": 7448,
        "degree": 8,
        "variables": 10,
        "H_multiplier_terms": len(certificate["H"]),
        "F_multiplier_terms": len(certificate["F"]),
        "negative_coefficients": negative,
        "zero_coefficients": zero,
        "positive_coefficients": 0,
        "negative_example": negative_example,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", nargs="?", type=Path, default=Path(__file__).with_name("certificate.json"))
    parser.add_argument("--report", type=Path, help="Optional destination for the full exact verification report.")
    args = parser.parse_args()
    report = verify(exact_json(args.certificate.read_text()))
    if args.report:
        args.report.write_text(json.dumps(report, indent=2) + "\n")
    display = {key: value for key, value in report.items() if key != "negative_example"}
    display["negative_example_monomial"] = report["negative_example"]["monomial_variable_indices"]
    display["negative_example_coefficient_digits"] = len(report["negative_example"]["coefficient"].lstrip("-"))
    print(json.dumps(display, indent=2))
