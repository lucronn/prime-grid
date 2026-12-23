"""Verify the sparse-root exclusion bounds with exact arithmetic on the LL archive."""

from collections import Counter
import csv
from fractions import Fraction
import json
from math import isqrt, prod
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent
WIDTHS = (1, 10, 32, 64, 128, 159, 256, 1024)
RADICAND = {7: -3, 17: -1, 23: 3}


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def archive():
    """Check p, f, the cofactor class and the size lower bound using small integers."""
    checked = []
    with (ARCHIVE / "ll-factored.csv").open() as report:
        count = int(next(report).split()[0])
        rows = list(csv.DictReader(report))
    require(len(rows) == count, "partial report")
    for row in rows:
        p = int(row["Exponent"])
        require(p > 3 and all(p % d for d in range(2, isqrt(p) + 1)), p)
        with (ARCHIVE / f"M{p}.csv").open() as stream:
            factors = list(csv.DictReader(stream))
        require(all(int(r["Exponent"]) == p for r in factors), p)
        f = prod({int(r["Factor"]) for r in factors})
        residue, remainder = divmod(pow(2, p, 24 * f) - 1, f)
        lower = p - 1 - f.bit_length()
        require(f > 1 and lower > 0 and remainder == 0, p)
        if residue != 1:
            checked.append(dict(p=p, f=str(f), D=RADICAND[residue], log2_C_lower_bound=lower))
    source = json.loads((ARCHIVE / "ll_radicals.json").read_bytes())["remaining_ll"]
    require(checked == [{k: r[k] for k in checked[0]} for r in source], "archive mismatch")
    require(Counter(r["D"] for r in checked) == {-3: 4, -1: 8, 3: 4}, "class counts")
    return checked


def bounds(p, lower, width, degree):
    """Largest certified sizes for one archive case. See README.md for the inequalities."""
    amplitude = (1 << width) - 1
    if degree == 2:
        amplitude *= 1 + isqrt(p) + 1  # 1 + ceil(sqrt(p)) for nonsquare p
    result = {}
    # n >= bit_length(p) already makes 4**(n-1) > 2*p for these exponents.
    for n in range(p.bit_length(), 1, -1):
        d = n - 1
        base = degree**n * (4 * p)**d
        target = lower**n
        # The bit length of k-1 is ceil(log2(k)).
        total_bits = ((1 + 3 * d**2) * amplitude**2 - 1).bit_length()
        shared_bits = (4 * n**2 * amplitude**2 - 1).bit_length()
        if base * total_bits < 2 * target:
            result.setdefault("total_terms", n)
        if base * shared_bits < target:
            result.setdefault("shared_shifts", n)
        if base * shared_bits * n**n >= target * d**d:
            continue
        result.setdefault("continuous_box", n)
        # The first term alone excludes b <= 4*degree. Stop when the second
        # alone fails. Search only n passing the continuous relaxation.
        candidates = []
        b = 4 * degree + 1
        while degree * shared_bits * b**d < lower:
            cost = degree * (Fraction(4 * p, b) + shared_bits * b**d)
            if cost < lower:
                candidates.append((cost, b))
            b += 1
        if candidates:
            result["integer_bins"] = n
            result["optimal_radix"] = min(candidates)[1]
            return result
    raise ValueError("No integer radix certified two shifts")


def controls():
    """Check the Gauss identity and both parities of the two-anchor lift."""
    tests = 0
    for p, c in [(11, 89), (11, 23), (37, 223)]:
        D = RADICAND[c % 24]
        squares = {i * i % p for i in range(1, p)}
        gauss = sum((1 if j in squares else -1) * (1 << j) for j in range(1, p))
        require((gauss**2 - (-1)**((p - 1) // 2) * p) % c == 0, "Gauss identity")
        # P = (1+G)2^4 - 3*2^8, Q = 2^2 + 5*2^9. Use anchors 4 and 2.
        P = (1 + gauss) * 2**4 - 3 * 2**8
        Q = 2**2 + 5 * 2**9
        for m in range(1, p):
            t = pow(2, pow(m, -1, p), c)
            s, r = (4 * m) % p - p, (7 * m) % p
            for h in (4 * m, 4 * m - p):
                a = min(h, h + 2 * s, 0, 2 * r)
                lifted = pow(t, h - a, c) * (1 + gauss - 3 * pow(t, s, c))**2
                lifted -= D * pow(t, -a, c) * (1 + 5 * pow(t, r, c))**2
                direct = pow(t, -a, c) * pow(2, -4, c) * (P**2 - D * Q**2)
                require((lifted - direct) % c == 0, "specialization")
                tests += 1
    return tests


def validate():
    cases = archive()
    table = []
    for degree in (1, 2):
        for width in WIDTHS:
            rows = [bounds(r["p"], r["log2_C_lower_bound"], width, degree) for r in cases]
            summary = {key: min(r[key] for r in rows) for key in rows[0] if key != "optimal_radix"}
            radices = sorted({r["optimal_radix"] for r in rows})
            table.append(dict(gauss=degree == 2, width=width, **summary, optimal_radices=radices))
    return dict(archive_cases=cases, specialization_controls=controls(), uniform_bounds=table)


if __name__ == "__main__":
    output = json.dumps(validate(), indent=2) + "\n"
    if sys.argv[1:] == ["--record"]:
        (HERE / "bounds.json").write_text(output)
    elif sys.argv[1:]:
        sys.exit("usage: python3 -B validate.py [--record]")
    else:
        require(output == (HERE / "bounds.json").read_text(), "saved numerical bounds differ")
    print("Validated 16 archive cases and both forms of the sparse-root bound.")
