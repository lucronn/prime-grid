"""Check all incomplete modular square-root powers in the shifted-pair test."""

from collections import Counter
import json
from math import gcd, isqrt
import sys
from time import perf_counter

from shift_test import HERE, M, negative, shifted_count


def height(p):
    return ((p+1) & -(p+1)).bit_length()-1


def energy(p, degree, weights):
    # Count graph pairs by both coordinates. Check the bound at each fixed sum.
    powers = [pow(x, degree, p) for x in range(p)]
    total = 0
    for first_sum in range(p):
        unweighted = Counter()
        weighted = Counter()
        for x in range(p):
            y = (first_sum-x) % p
            second_sum = (powers[x]+powers[y]) % p
            unweighted[second_sum] += 1
            weighted[second_sum] += weights[x]*weights[y]
        assert max(unweighted.values()) <= degree
        total += sum(value**2 for value in weighted.values())
    assert total <= max(weights)**4*degree*p*p
    return total


def inspect_degree(p, skip, stats):
    d = 1 << skip
    exponent = (p+1)//(2*d)
    assert exponent >= 2 and exponent % 2 == 0 and exponent*d == (p+1)//2
    assert gcd(exponent, p-1) == gcd(d, p-1) == 2
    forward = Counter((t, pow(t, exponent, p)) for t in range(p))
    squares = Counter(t*t % p for t in range(p))
    inverse = Counter()
    for x, count in squares.items():
        a = pow(x, d, p)
        inverse[a, x] += count
        inverse[-a % p, x] += count
    assert forward+forward == inverse
    stats["inverse_graph_points"] += p

    degree = min(exponent, d)
    unweighted = exponent <= d
    weights = [1]*p if unweighted else [squares[i] for i in range(p)]
    value = energy(p, degree, weights)
    stats["graph_energies"] += 1
    if p > 47:
        return

    # Direct fourth moment in the cyclotomic ring. Coefficients of all nonconstant
    # monomials must agree after summing the fourth powers over both frequencies.
    phases = [0]*p
    powers = [pow(x, degree, p) for x in range(p)]
    for a in range(p):
        for b in range(p):
            hist = Counter()
            for x, weight in enumerate(weights):
                hist[(a*x+b*powers[x]) % p] += weight
            diffs = Counter()
            for u, count in hist.items():
                for v, other in hist.items():
                    diffs[(u-v) % p] += count*other
            for u, count in diffs.items():
                for v, other in diffs.items():
                    phases[(u+v) % p] += count*other
    assert len(set(phases[1:])) == 1
    assert phases[0]-phases[1] == p*p*value
    stats["exact_fourth_moments"] += 1


def readouts(p, sample):
    bits = [bytearray() for _ in range(height(p)-1)]
    odd = (p+1) >> height(p)
    for t in range(p):
        x = pow(t*t % p, odd, p)
        for level in reversed(range(len(bits))):
            bits[level].append(negative(x, p) ^ negative(2*x, p))
            x = x*x % p
    length = sample["shifts"]
    counts = [shifted_count(row, length) for row in bits]
    assert counts[:2] == [sample["passes"]["root"], sample["passes"]["one_less_squaring"]]
    return dict(p=p, pairs=sample["pairs"], hits_by_skipped_squarings=counts)


def bounds():
    width = M+31
    assert width == 332192839
    half = (width-1)//2
    # e <= 2^(half+1). Thus 32e/(p-1) <= 2^(6-half).
    loss = (half-6)//4
    queries = 1_300_000
    assert 2+width < 1 << 29
    fourier_loss = loss-30*queries
    # n/L < 2^20 and 1+ln(n) < 2^29, for the nonconstant kernel coefficients.
    margin = 2*fourier_loss-49
    assert margin > 5_000_000
    return dict(width=width, first_skip=1, last_skip=M-2,
                normalized_phase_log2_bound=-loss, queries=queries,
                nonzero_fourier_log2_bound=-fourier_loss,
                pass_excess_log2_bound=-margin)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record only for the initial run")
    start = perf_counter()
    stats = Counter()
    for p in range(7, 256, 8):
        if all(p % j for j in range(2, isqrt(p)+1)):
            for skip in range(1, height(p)-1):
                inspect_degree(p, skip, stats)
    samples = json.loads((HERE/"shift_test.json").read_bytes())["result"]["examples"]
    readings = [readouts(s["n"], s) for s in samples if s["prime"]]
    fractions = [hits/row["pairs"] for row in readings for hits in row["hits_by_skipped_squarings"][1:]]
    result = dict(controls=dict(stats), readings=readings, bounds=bounds())
    elapsed = perf_counter()-start
    file = HERE/"power_readout.json"
    if sys.argv[1:]:
        with file.open("x") as out:
            json.dump(dict(result=result, seconds=elapsed), out, indent=2)
            out.write("\n")
    assert json.loads(file.read_bytes())["result"] == result
    print(stats, result["bounds"], len(fractions), min(fractions), max(fractions), elapsed)


if __name__ == "__main__":
    main()
