"""Independent midpoint reduction, binary Jacobi controls and large-shift probes."""

from collections import Counter
from fractions import Fraction as Q
from math import gcd, isqrt, log, log1p, ceil
from subprocess import run
from sys import argv

from binary_rank import timed
from character import jacobi
from conic_divisor import valuation
from conic_orbit_bounds import orbit_rows
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS, prove
from dyadic_check import replay
from eta import BOUND, SUPPLY
from overlap_check import factor
from probe import YEAR
from structure import primes_through


ROWS = list(orbit_rows(24))
FORMS = [pair for a, b in ROWS for pair in ((a, b), (3*b, a))]


def midpoint(n, k, a, b):
    """Positive coordinates on N = 7 mod 24, without materializing 2^n."""
    assert n >= 3 and n % 2 and k % 3 == 1
    common = gcd(a, b)
    assert common in (1, 3)
    a, b = a//common, b//common
    overall = 1 if common == 1 else -1
    if b == 0:
        return overall, 1
    d = k*b*b-2*a*a
    assert d
    shift = (n+1)//2
    modulus = 8*abs(d)
    twos = valuation(b)
    if twos < shift:
        odd = (a*pow(2, shift-twos, modulus)+(b >> twos)) % modulus
    else:
        # Here 2^shift is bounded by the small input coefficient b.
        value = (a << shift)+b
        odd = value >> valuation(value)
    sign = overall if odd % 4 == 1 else -overall
    return sign*jacobi(2*d, odd), gcd(odd, d)


def batch(executable, queries):
    data = "".join(f"{a} {b} {s} {k} -1 {n}\n" for n, k, s, a, b in queries)
    reply = run([executable], input=data, capture_output=True, text=True, check=True)
    lines = reply.stdout.splitlines()
    assert len(lines) == len(queries)
    return [tuple(map(int, line.split())) for line in lines]


def grid(executable):
    costs = Counter()
    with timed(costs, "common"):
        candidates = {}
        base = primes_through(64)
        for n in (7, 9, 11):
            for k in range(1, 65, 3):
                candidates.setdefault((k << n)-1, (n, k))
        pool = [v for v in candidates if all(v % p for p in base)]
    with timed(costs, "labels"):
        divisors = primes_through(isqrt(max(pool)))
        parts = {v: factor(v, divisors) for v in pool}
        positive = [v for v in pool if parts[v] == [(v, 1)]]
    print("grid, pool, primes", len(candidates), len(pool), len(positive))
    with timed(costs, "batch"):
        queries = [(n, k, (n+1)//2, a, b) for n, k in candidates.values() for a, b in FORMS]
        answers = batch(executable, queries)
    with timed(costs, "cross-check"):
        counts = Counter()
        for query, answer in zip(queries, answers):
            n, k, s, a, b = query
            sign, lead, constant, power = answer[:4]
            v, x = (k << n)-1, (a << s)+b
            direct = jacobi(x, v), gcd(x, v)
            assert direct == (sign, (lead << power)+constant) == midpoint(n, k, a, b)
            counts["forms"] += 1
            counts["full zeros"] += direct[1] == v
            counts["factors"] += 1 < direct[1] < v
    print("direct, midpoint and GMP", dict(counts))
    kept = {"uniform": pool}
    with timed(costs, "TF997"):
        extra = [p for p in primes_through(997) if p > 64]
        kept["TF997"] = [v for v in pool if all(v == p or v % p for p in extra)]
    for length in (8, 24):
        name = f"midpoint {length}"
        with timed(costs, name):
            failures = {}
            for v in pool:
                n, k = candidates[v]
                for j, (a, b) in enumerate(FORMS[:2*length]):
                    _, g = midpoint(n, k, a, b)
                    if 1 < g < v:
                        failures[v] = (j//2, g)
                        break
            kept[name] = [v for v in pool if v not in failures]
        print(name, "input: (step, divisor)", failures)
        assert set(kept["TF997"]) <= set(kept[name])
    for name, selected in kept.items():
        with timed(costs, name):
            hits = [v for v in selected if prove(*candidates[v])]
            assert all(replay(*candidates[v]) for v in hits)
        assert hits == positive
        print(name, "tests, hits, lift, seconds", len(selected), len(hits),
              len(pool)/len(selected), costs["common"]+costs[name])
    print("phase seconds", dict(costs))


def large(executable):
    n = N_BITS
    golden = (isqrt(5*n*n)-n)//2
    assert (2*golden+n)**2 < 5*n*n < (2*golden+2+n)**2
    cases = (64, BOUND-3)
    costs = Counter()
    for label, s in (("endpoint", n), ("midpoint", (n+1)//2), ("golden", golden)):
        forms = FORMS if label != "golden" else (FORMS[2], FORMS[-1])
        queries = [(n, k, s, a, b) for k in cases for a, b in forms]
        with timed(costs, label):
            answers = batch(executable, queries)
        assert all(row[1] == row[3] == 0 for row in answers)
        if label == "midpoint":
            with timed(costs, "resultant"):
                direct = [midpoint(n, k, a, b) for n, k, s, a, b in queries]
            assert direct == [(row[0], row[2]) for row in answers]
        for k in cases:
            sample = [row for query, row in zip(queries, answers) if query[1] == k]
            print(label, k, "forms, symbols, nonunits", len(sample),
                  dict(Counter(row[0] for row in sample)), [row[2] for row in sample if row[2] > 1])
            print("max steps, cutoff, coefficient bits, terminal bits",
                  *[max(row[j] for row in sample) for j in range(4, 8)])
    print("large seconds including process startup, resultant Python only", dict(costs))


def bounds():
    assert max(max(a, b) for a, b in FORMS) < 2**23
    reduced = [(a//gcd(a, b), b//gcd(a, b)) for a, b in FORMS]
    mid = max(abs(k*b*b-2*a*a) for a, b in reduced for k in (1, BOUND))
    end = max(abs(k*b+a) for a, b in reduced for k in (1, BOUND))
    print("midpoint and endpoint bit limits", mid.bit_length(), end.bit_length())
    # Lattice area (3W-H)T^2/W^2 > 4n for W=H+28.
    for height in (23, 96):
        width = height+28
        t = isqrt(4*N_BITS*width*width//(3*width-height))+1
        assert (3*width-height)*t*t > 4*N_BITS*width*width
        print("height, Minkowski T, gcd bits at most", height, t, t+1)
    first = (N_BITS-2+6*BOUND.bit_length()+4)*SQUARE_SECONDS
    replay_cost = (83_065_262-2)*SQUARE_SECONDS
    for depth in (28, mid.bit_length(), 163053):
        odds = Q(17_810_724*depth, 10**7*(N_BITS+28))
        tests = ceil(log(0.5)/log1p(-float(odds)))
        # Expected survivors under the log-sieve model. This includes no search cost credit.
        print("free sieve model depth, lift, expected remaining, median tests, T4 years",
              depth, depth/28, float(Q(SUPPLY*28, depth)), tests,
              float((first*tests+replay_cost)/(YEAR*86400)))
    for verification in (first, replay_cost):
        per = ((YEAR-76)*86400-first-verification)/SUPPLY
        print("budget s/position and s/form at 48", float(per), float(per/48))


if __name__ == "__main__":
    if len(argv) != 2:
        raise SystemExit("Supply the path to the compiled orbit_binomial binary")
    grid(argv[1])
    bounds()
    large(argv[1])

