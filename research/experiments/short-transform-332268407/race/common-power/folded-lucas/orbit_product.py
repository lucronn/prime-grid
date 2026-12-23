"""Collapse the signed rotations, verify archived divisors and bound random yield."""

from collections import Counter
from csv import DictReader
from gzip import decompress
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
import re
import sys

from flint import arb, ctx, fmpz

from hybrid import median_trials


HERE = Path(__file__).resolve().parent
RACE = HERE.parents[1]
ARCHIVE = HERE.parents[3] / "prime-candidate-shortcut"


def trace(p, a, modulus):
    """Return L_p(a) for L_0=2, L_1=a, L_{j+2}=a L_{j+1}+L_j."""
    x, y, sign = a % modulus, (a*a + 2) % modulus, -1
    for bit in bin(p)[3:]:
        middle = (x*y - sign*a) % modulus
        if bit == "1":
            x, y, sign = middle, (y*y + 2*sign) % modulus, -1
        else:
            x, y, sign = (x*x - 2*sign) % modulus, middle, 1
    return x


def direct(p, a):
    n = 2**p - 1
    value = 1
    for j in range(p):
        z = 2**j
        value = value*(1 + a*z - z*z) % n
    return value


def archive():
    early = json.loads((ARCHIVE / "verified-factors.json").read_bytes())
    pairs = {(int(p), int(q)) for p, q in early.items()}
    dated = ARCHIVE / "20261215"
    reports = json.loads((dated / "deep-screen.json").read_bytes())["sources"]
    files = [dated / item["file"] for item in reports]
    files.append(RACE / "cofactor/p1-records/factors.csv.gz")
    for source in files:
        page = decompress(source.read_bytes()).decode()
        table = re.search(r"<pre [^>]+>(.*?)</pre>", page, re.S)[1]
        for item in DictReader(table.strip().splitlines()):
            pairs.add((int(item["Exponent"]), int(item["Factor"])))
    return sorted(pairs)


def compare_factors():
    pairs = archive()
    exponents = {p for p, q in pairs}
    assert min(exponents) >= 332192807 and all(fmpz(p).is_prime() for p in exponents)
    hits = Counter()
    above = Counter()
    first = {}
    found = set()
    coefficients = (1, 3, 5, 7, 11, 13, 17, 19)
    for p, q in pairs:
        assert fmpz(q).is_prime() and pow(2, p, q) == 1 and q.bit_length() < p
        for a in coefficients:
            value = trace(p, a, q)
            # Independent companion recurrence via the Fibonacci polynomial.
            # F_0=0, F_1=1. L_p=2F_{p+1}-a F_p.
            u, v = 0, 1
            for digit in bin(p)[2:]:
                even = u*(2*v - a*u) % q
                odd = (u*u + v*v) % q
                if digit == "1":
                    u, v = odd, (even + a*odd) % q
                else:
                    u, v = even, odd
            assert value == (2*v-a*u) % q
            if value == 0:
                assert pow(a*a+4, (q-1)//2, q) == 1
                found.add((p, q))
                hits[a] += 1
                if q > 2**84:
                    above[a] += 1
                first.setdefault(a, [p, q, (q-1)//(2*p)])
    return dict(exponents=len(exponents), pairs=len(pairs),
                sha256=sha256(json.dumps(pairs).encode()).hexdigest(),
                pairs_above_84=sum(q > 2**84 for p, q in pairs),
                largest_factor_bits=max(q.bit_length() for p, q in pairs),
                comparisons=len(pairs)*len(coefficients), distinct_hits=len(found),
                exponents_with_hits=len({p for p, q in found}),
                largest_hit=max(q for p, q in found),
                largest_hit_bits=max(q.bit_length() for p, q in found),
                largest_multiplier=max((q-1)//(2*p) for p, q in found),
                by_coefficient={str(a): dict(hits=hits[a], above_84=above[a],
                                             first=first.get(a)) for a in coefficients})


def small_examples():
    products = 0
    exact_sets = 0
    for p in range(3, 500, 2):
        if not fmpz(p).is_prime():
            continue
        n = 2**p-1
        for a in (-5, -1, 0, 1, 2, 3, 8, 29):
            assert direct(p, a) == trace(p, a, n)
            products += 1
        if p < 30:
            for q, _ in fmpz(n).factor():
                q = int(q)
                if q < 10000:
                    roots = {(pow(2, j, q)-pow(2, -j, q)) % q for j in range(p)}
                    assert len(roots) == p
                    assert roots == {a for a in range(q) if trace(p, a, q) == 0}
                    exact_sets += 1
    examples = []
    for p in (179, 239, 487):
        n = 2**p-1
        divisor = gcd(trace(p, 1, n), n)
        assert 1 < divisor < n and fmpz(divisor).is_prime()
        where = [j for j in range(p) if (1+2**j-4**j) % divisor == 0]
        assert len(where) == 1
        examples.append(dict(p=p, factor=divisor, rotation=where[0]))
    return dict(products=products, exact_sets=exact_sets, examples=examples)


def scale():
    ranking = json.loads((RACE / "broad-screen/ranking.json").read_bytes())["leaders"][0]
    p, bits = ranking["p"], ranking["bits"]
    assert p == 337223773 and bits == 84
    log_phi = ((1+arb(5).sqrt())/2).log() / arb(2).log()
    t = 24987
    assert 3*t*t > 8*p*log_phi
    # For 1 <= a < 2^128 the positive root is < a+1 <= 2^128.
    largest_t = 339273
    assert 3*largest_t**2 > 8*p*128
    free_bits = largest_t+2
    odds = arb(str(ranking["odds_denominator"]))
    free_density = arb(free_bits-1)/(bits-1)/odds
    timing = json.loads((RACE / "broad-screen/cuda/summary.json").read_bytes())
    trials = median_trials(free_density)
    projected_years = trials*arb(str(timing["days"]))/365
    assert trials == 379 and arb("27.11") < projected_years < arb("27.12")
    # 128-bit uniform a. Each prime q has p admissible classes modulo q.
    bound = (p//bits)*p*(arb(2)**(-bits)+arb(2)**-128)
    assert bound < arb("7e-11")
    median = int((arb("0.5").log()/(-bound).log1p()).ceil().unique_fmpz())
    assert 2*(p.bit_length()-1) == 56
    assert arb("234114877.48") < p*log_phi < arb("234114877.50")
    return dict(p=p, terms=p, binary_products_after_leading_bit=56,
                lucas_one_bits=int((p*log_phi).ceil().unique_fmpz()),
                factor_bits_ceiling_for_one=t+2, all_positive_128_bit_cutoff=free_bits,
                tests_if_entire_cutoff_free=trials, years_if_free_floor=27,
                uniform_128_bit_a_rejection_below="7e-11",
                independent_draws_for_half_at_least=median)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, use --record for initial calculation")
    ctx.prec = 160
    result = dict(controls=small_examples(), archive=compare_factors(), scale=scale())
    file = HERE / "orbit_product.json"
    if sys.argv[1:]:
        with file.open("w") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert result == json.loads(file.read_bytes())
    print(result)


if __name__ == "__main__":
    main()
