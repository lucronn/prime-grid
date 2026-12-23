"""Exact bounds and small controls for reusing a table of long residues."""
from fractions import Fraction
from itertools import combinations, product
import json
from math import ceil, comb, floor, isqrt
from pathlib import Path
from random import Random
import sys
from time import perf_counter, process_time

from flint import fmpz_mat


def prime_population():
    # Dusart, Theorem 6.9, (6.7). Bound log 2 by the series for 2 atanh(1/3).
    partial = sum(Fraction(2, (2*j+1) * 3**(2*j+1)) for j in range(5))
    tail = Fraction(2, 11 * 3**11) * Fraction(9, 8)
    assert Fraction(693, 1000) < partial < partial + tail < Fraction(694, 1000)
    u = 128 * Fraction(694, 1000)
    v = 127 * Fraction(693, 1000)
    lower = 2**128 / u * (1 + 1/u + 2/u**2)
    upper = 2**127 / v * (1 + 1/v + Fraction(2334, 1000)/v**2)
    total = floor(lower - upper)
    assert total > Fraction(14436, 10000) * 2**120
    return total


def table_bounds():
    total = prime_population()
    assert 17**10 < 2**41
    cases = []
    for h, bits, log_h in ((16, 250, 4), (17, 83, Fraction(41, 10))):
        exponent = ceil(h * 2**h * (bits + 64 + Fraction(log_h, 2)))
        assert exponent < 332_192_838
        rows = []
        for length, width in ((256, 16), (512, 16), (1024, 16), (1024, 8)):
            support = (h-1) * comb(length, width) // comb(h, width)
            rate = Fraction(support, total)
            assert rate < Fraction(486, 1000)
            rows.append(dict(residues=length, joint_support=width,
                             possible_primes=support, fraction_ceiling_1e21=ceil(rate*10**21)))
        cases.append(dict(bank=h, coefficient_bits=bits, log2_norm_ceiling=exponent,
                          tables=rows))
    # All table ratios may be queried as shifts a=2r in the sign game.
    bits = comb(512, 16).bit_length() + 32*251
    queries = 20_400
    assert bits == 8132 and 16*queries < 2**19
    assert bits+3 < 332_192_838 - 200_001
    assert bits*queries+1+19 < 166_096_419 - 200_001
    correlation = Fraction(15*comb(512, 16), total) + Fraction(1, 2**60)
    assert correlation < Fraction(6575, 10**9)
    paired = (1 + correlation**2)/2
    assert paired < Fraction(500000000022, 10**12)
    probes = dict(address_bits=bits, maximum_calls=queries,
                  pair_pass_ceiling_per_trillion=ceil(paired*10**12))
    return dict(primes_lower=total, cases=cases, sign_probes=probes)


def signed_root(s, p):
    r = pow(s, (p+1)//4, p)
    d = s if r*r % p == s else -s
    assert (r*r-d) % p == 0
    return d, r


def small_control():
    # Verify the small control prime by Lucas-Lehmer, then enumerate all ratios.
    p = 2**521-1
    assert all(521 % q for q in range(2, isqrt(521)+1))
    state = 4
    for _ in range(519):
        state = (state*state-2) % p
    assert state == 0
    primes = [s for s in range(3, 128, 2) if all(s % q for q in range(2, isqrt(s)+1))]
    roots = [signed_root(s, p) for s in primes]
    # At h=4 the direct per-embedding determinant bound already suffices.
    assert (24 * (3 * 13)**4)**16 < p
    rng = Random(90871)
    minors = nonzero = 0
    for trial in range(16):
        selected = rng.sample(roots, 4)
        a = [[rng.randint(-2, 2) for _ in range(4)] for _ in range(4)]
        b = [[rng.randint(-2, 2) for _ in range(4)] for _ in range(4)]
        if trial % 2:
            # Include formal rank defects.
            a[3], b[3] = a[1], [0]*4
            b[1] = [0]*4
        placed = [[x-r*y for x, y in zip(ai, bi)]
                  for ai, bi, (_, r) in zip(a, b, selected)]
        for k in range(1, 5):
            for rows in combinations(range(4), k):
                for cols in combinations(range(4), k):
                    def det(matrix):
                        return int(fmpz_mat([[matrix[i][j] for j in cols] for i in rows]).det())

                    # The coefficients of a multilinear determinant are signed mixed minors.
                    formal = any(det(choice) != 0 for choice in product(*zip(a, b)))
                    actual = det(placed) % p != 0
                    assert formal == actual
                    minors += 1
                    nonzero += int(actual)
    assert 0 < nonzero < minors

    def forms(table):
        return [sum(t*x for t, x in zip(table, coeff)) % p
                for coeff in product(range(-2, 3), repeat=len(table))]

    examples = []
    for stored in ((0, 1), (2, 9), (10, 23)):
        values = forms([1] + [roots[i][1] for i in stored])
        squares = {v*v % p for v in values}
        assert len(values) == 125 and values.count(0) == 1
        hits = [s for s, (d, _) in zip(primes, roots)
                if any(d*y % p in squares for y in squares if y)]
        assert hits == [primes[i] for i in stored]
        examples.append(hits)
    return dict(prime_bits=p.bit_length(), formal_minors=minors,
                nonzero_minors=nonzero, twists=len(primes), saturated_banks=examples,
                vector_pairs_per_bank=len(values)*(len(values)-1))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record on first run only")
    start, cpu = perf_counter(), process_time()
    data = dict(bounds=table_bounds(), control=small_control())
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(data, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == data
    print(data["control"])
    print(f"Replay: {perf_counter()-start:.3f} s wall, {process_time()-cpu:.3f} s CPU")
