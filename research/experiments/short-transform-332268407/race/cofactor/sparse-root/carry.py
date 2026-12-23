"""Small offline checks of the carry and determinant bounds in carry.md."""

from fractions import Fraction
from itertools import product
import json
from math import comb, gcd, lcm
from pathlib import Path
import sys

from validate import WIDTHS, archive, require


HERE = Path(__file__).resolve().parent


def limits(n, width, *, f=1, radical=None, s=None, offsets=1):
    """Strict upper thresholds for the gap and augmented-minor comparisons."""
    amplitude = n * ((1 << width) - 1)
    if s is None:
        d, scale = 2, offsets
        # Products of two fractional offsets may wrap once, giving a factor 2.
        wrap = 1 if offsets == 1 else 2
        height = wrap * (1 + abs(radical)) * (offsets * amplitude)**2
        h, initial = height.bit_length(), (f * height).bit_length()
    else:
        d, scale = 1 << (s - 3), 2
        h = initial = 1 + d * (1 + (amplitude - 1).bit_length())
    terms = scale * comb(n + d - 1, n - 1)
    return dict(shifts=n, h=h, initial=initial, gap=terms * (initial - 1),
                determinant=n * d**(n - 1) * (scale*h - 1))


def certified(p, width, **parameters):
    n = 1
    while True:
        row = limits(n, width, **parameters)
        if max(row["initial"], row["gap"], row["determinant"]) >= p:
            return n - 1
        n += 1


def direct(p, **parameters):
    """Exhaust all signed-unit two-shift ratios, normalized by one common shift."""
    require(certified(p, 1, **parameters) >= 2, "insufficient control size")
    modulus, remainder = divmod((1 << p) - 1, parameters.get("f", 1))
    require(not remainder, "control divisor")
    count = 0
    for j in range(1, p):
        forms = [a + (b << j) for a, b in product((-1, 0, 1), repeat=2)]
        for numerator, denominator in product(forms, repeat=2):
            if gcd(denominator, modulus) != 1:
                continue
            x = numerator * pow(denominator, -1, modulus) % modulus
            if "s" in parameters:
                for _ in range(parameters["s"] - 2):
                    x = (x*x - 2) % modulus
                require(x != 0, "reverse LL hit")
            else:
                require((x*x - parameters["radical"]) % modulus, "cofactor root")
            count += 1
    return dict(p=p, **parameters, ratios=count)


def offset_control():
    p, f, offsets = 113, 65993, 3
    modulus, remainder = divmod((1 << p) - 1, f)
    require(not remainder and certified(p, 1, f=f, radical=3, offsets=offsets) >= 1,
            "offset control parameters")
    root = pow(2, pow(offsets, -1, p), modulus)
    require(pow(root, offsets, modulus) == 2, "fractional shift")
    forms = [a + b*root + c*root**2 for a, b, c in product((-1, 0, 1), repeat=3)]
    count = 0
    for x, y in product(forms, repeat=2):
        if gcd(y, modulus) == 1:
            require((x*x - 3*y*y) % modulus, "offset hit")
            count += 1
    return dict(p=p, f=f, offsets=offsets, radical=3, ratios=count)


def solve(rows, original, p):
    """Solve over the rationals, keeping the original free coordinates."""
    matrix = [[Fraction(v) for v in row] for row in rows]
    pivots = []
    for column in range(len(original)):
        pivot = next((r for r in range(len(pivots), len(matrix)) if matrix[r][column]), None)
        if pivot is None:
            continue
        i = len(pivots)
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        basis = [v / matrix[i][column] for v in matrix[i]]
        matrix[i] = basis
        for r, row in enumerate(matrix):
            if r != i and row[column]:
                matrix[r] = [a - row[column]*b for a, b in zip(row, basis)]
        pivots.append(column)
    solution = list(map(Fraction, original))
    for i, column in enumerate(pivots):
        solution[column] = matrix[i][-1] - sum(
            a*x for j, (a, x) in enumerate(zip(matrix[i], solution)) if j != column)
    for row in rows:
        require(sum(a*x for a, x in zip(row, solution)) == row[-1], "inconsistent lift")
    for x, j in zip(solution, original):
        require((x.numerator - j*x.denominator) % p == 0, "changed exponent")
    return solution


def carry_control(reverse):
    """Force cancellations across the wrap. The synthetic denominator vanishes."""
    p = 1279
    rho_index = (p+1)//2
    r = p - rho_index//2
    positions = [p-1, 0, r, r+1]
    numerator, denominator = [2, -1, 0, 0], [0, 0, 2, -1]
    scale = 2 if reverse else 1
    bound = limits(4, 2, s=4) if reverse else limits(4, 2, radical=-3)
    require(max(bound["gap"], bound["determinant"]) < p, "carry control size")
    blocks = [(numerator, 1, 0), (denominator, -2 if reverse else 3, 0)]
    if reverse:
        blocks.append((denominator, -1, 1))
    terms = []
    for coeffs, factor, half in blocks:
        for i, j in product(range(4), repeat=2):
            weight = factor * coeffs[i] * coeffs[j]
            if weight:
                e = (positions[i] + positions[j] + half*rho_index) % p
                terms.append((e, i, j, half, weight))
    terms.sort()
    rows = []
    starts = []
    for k, current in enumerate(terms):
        previous = terms[k-1]
        delta = (current[0] - previous[0]) % p
        if delta >= bound["h"]:
            starts.append(k)
            continue
        row = [0]*4
        for i in current[1:3]:
            row[i] += 1
        for i in previous[1:3]:
            row[i] -= 1
        rows.append(row + [scale*delta - current[3] + previous[3]])
    require(starts and starts[0] != 0, "expected a cluster crossing position zero")
    solution = solve(rows, [scale*j for j in positions], p)
    exponents = [x / scale for x in solution]
    m = lcm(scale, *(x.denominator for x in exponents))
    require(m < p, "bad specialization denominator")
    for k, start in enumerate(starts):
        stop = starts[k+1] if k+1 < len(starts) else starts[0]+len(terms)
        cluster = (terms + terms)[start:stop]
        shifted = [exponents[i] + exponents[j] + Fraction(half, 2)
                   for _, i, j, half, _ in cluster]
        offsets = [x - shifted[0] for x in shifted]
        require(all(d == (term[0]-cluster[0][0]) % p for d, term in zip(offsets, cluster)),
                "changed cluster gaps")
        require(sum(term[-1] << int(d) for term, d in zip(cluster, offsets)) == 0,
                "nonzero cluster")
    return dict(p=p, reverse=reverse, clusters=len(starts), equations=len(rows),
                lifted_exponents=list(map(str, exponents)), denominator=m)


def analyze():
    records = archive()
    uniform = {}
    for width in WIDTHS:
        uniform[width] = min(certified(row["p"], width, f=int(row["f"]), radical=row["D"])
                             for row in records)
    details = []
    for row in records:
        terms = limits(uniform[64], 64, f=int(row["f"]), radical=row["D"])
        details.append(dict(p=row["p"], D=row["D"], **terms))
    require(uniform[64] == 18 and uniform[1] == 21, "cofactor result")
    translated = {}
    for offsets in (2, 4, 16, 64, 1024, 65536, 262144):
        translated[offsets] = min(
            certified(row["p"], 64, f=int(row["f"]), radical=row["D"], offsets=offsets)
            for row in records)
    earlier = json.loads((HERE.parent / "reuse/transfer/reverse.json").read_bytes())
    reverse = []
    for target in earlier["targets"]:
        p = target["p"]
        bounds = [[s, certified(p, 1, s=s), certified(p, 64, s=s)]
                  for s in (4, 5, 6, 7, 8, 12, 20, 23, 24, 25)]
        require(bounds[0] == [4, 20, 17], "reverse result")
        reverse.append(dict(p=p, s_unit_64=bounds))
    controls = [direct(p, f=f, radical=d) for p, f, d in
                ((43, 431, -1), (53, 6361, -3), (113, 65993, 3))]
    controls += [direct(p, s=s) for p, s in ((61, 4), (521, 5), (607, 6))]
    return dict(cofactor_by_width=uniform, cases_64=details, reverse=reverse,
                blocks_64=translated, block_control=offset_control(),
                direct=controls, total_ratios=sum(row["ratios"] for row in controls),
                carries=[carry_control(False), carry_control(True)])


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "use --record or no option")
    report = analyze()
    data = json.dumps(report, indent=2) + "\n"
    output = HERE / "carry.json"
    if sys.argv[1:]:
        with output.open("x") as stream:
            stream.write(data)
    require(output.read_text() == data, "saved result differs")
    print(report["cofactor_by_width"], report["total_ratios"], report["carries"])
