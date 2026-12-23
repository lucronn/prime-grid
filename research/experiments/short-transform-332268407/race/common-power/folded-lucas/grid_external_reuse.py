"""Check reuse of lower-level generalized Fermat divisibility patterns."""

from hashlib import sha256
import json
from fractions import Fraction
from math import expm1, prod
from pathlib import Path
from time import process_time

from flint import ctx, fmpz

PATH = Path(__file__).resolve().parents[2] / "gfn24/products/summary.json"
L = 1 << 24
LIMIT = 1 << 56


def read_bases():
    data = PATH.read_bytes()
    assert sha256(data).hexdigest() == "53d74da297a30b871a1fda869457c289893e0dc25f1757be1361b251a363c304"
    table = json.loads(data)
    live = set(table["survivors"])
    factors = {int(b): q for b, q in table["first_factor"].items()}
    assert table["totals"]["upper"] == LIMIT
    assert (len(live), len(factors)) == (6592, 8010)
    assert live.isdisjoint(factors)
    assert all((q-1) % (2*L) == 0 and pow(b, L, q) == q-1 for b, q in factors.items())
    bases = sorted(live | factors.keys())
    assert 912992 <= min(bases) and max(bases) < 2**21
    return bases, live, factors


def sample_primes():
    primes = []
    k = 1
    while len(primes) < 32:
        q = 2*k*L+1
        if fmpz(q).is_prime():
            primes.append(q)
        k += 1
    return primes


def check_patterns():
    bases, live, factors = read_bases()
    primes = sample_primes()
    lower_hits, target_hits = set(), set()
    incidences = 0
    for q in primes:
        lower, target = set(), set()
        for b in bases:
            # The product of all levels 15 through 23 is
            # (b^L - 1)/(b^(2^15) - 1).
            x = pow(b, L, q)
            if x == 1 and pow(b, 1 << 15, q) != 1:
                lower.add(b)
                assert any(pow(b, 1 << i, q) == q-1 for i in range(15, 24))
            if x == q-1:
                target.add(b)
        assert lower.isdisjoint(target)
        incidences += len(lower)
        lower_hits.update(lower)
        target_hits.update(target)
    assert target_hits == {b for b, q in factors.items() if q <= primes[-1]}
    print("First/last prime, lower incidences, hit bases, target strikes",
          primes[0], primes[-1], incidences, len(lower_hits), len(target_hits))
    for group in (lower_hits, set(bases)-lower_hits):
        survivors = len(group & live)
        held = len(group - target_hits)
        print("Bases, after 32, through 56 bits, raw and conditional survival",
              len(group), held, survivors, survivors/len(group), survivors/held)


def small_control():
    # All residues for three distinct primes, with every lower flag observed.
    primes = (17, 41, 73)
    degree = 4
    modulus = prod(primes)
    counts = {}
    for b in range(modulus):
        flags = tuple((b+1) % q == 0 or (b*b+1) % q == 0 for q in primes)
        hits, total = counts.get(flags, (0, 0))
        survives = all((b**degree+1) % q for q in primes)
        counts[flags] = hits + survives, total + 1
    baseline = Fraction(prod(q-degree for q in primes), modulus)
    assert len(counts) == 8
    for flags, (hits, total) in counts.items():
        # A negative lower flag discards three residues for these primes.
        expected = prod(Fraction(q-3-degree, q-3)
                        for q, hit in zip(primes, flags) if not hit)
        ceiling = prod(Fraction(q, q-degree)
                       for q, hit in zip(primes, flags) if hit)
        assert Fraction(hits, total) == expected <= baseline*ceiling
    print("CRT controls, residues and patterns", modulus, len(counts))


def lift_bound():
    log_lift = (21*L/56)*L/(LIMIT-L)
    print("Log uplift, fractional uplift", log_lift, expm1(log_lift))
    assert expm1(log_lift) < 0.001466


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    small_control()
    check_patterns()
    lift_bound()
    print("CPU seconds", process_time()-start)
