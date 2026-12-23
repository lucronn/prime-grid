"""Check dyadic root screens, their modeled budget and a norm verifier."""

from collections import Counter
import json
from math import isqrt, prod
from pathlib import Path
from secrets import randbelow
from sys import argv
from time import perf_counter, process_time

from flint import arb, ctx, fmpz

from proth_rough import COUNT, leading
from proth_twist import factor

M = 332_192_752
HALF_BITS = 166_096_420
PHASE_SECONDS = (20_000_000, 3_000_000, 1_766_000)
# Initial population, then caps for exceptional composites plus all primes.
NEXT_LIMITS = (5_016, 52)
SCENARIOS = (
    (100_000, 4_450_000, (1, 1, 1)),
    (49_999, 6_350_000, (2, 12, 12)),
    (29_999, 7_300_000, (3, 24, 24)),
    (19_999, 7_500_000, (4, 32, 32)),
    (1_000, COUNT, (90, 512, 512)),
)


def check_small():
    """Enumerate roots and norm representations independently of factorization."""
    counts = Counter()
    for n in range(257, 1 << 16, 256):
        if n % 3 != 2:
            continue
        factors = factor(n)
        counts["moduli"] += 1
        if len(factors) == 1 and n in factors:
            counts["primes"] += 1
        has_norm = any(isqrt(n - a*a)**2 == n - a*a for a in range(isqrt(n) + 1))
        assert has_norm == all(q % 4 == 1 or e % 2 == 0 for q, e in factors.items())
        counts["norm"] += has_norm
        for h in (1, 3, 7):
            order = 2 << h
            roots = sum(pow(x, 1 << h, n) == n - 1 for x in range(1, n))
            expected = prod((1 << h) if q % order == 1 else 0 for q in factors)
            assert roots == expected
            counts[order] += roots > 0
            if h == 1:
                assert not roots or has_norm
                counts["norm_only"] += has_norm and not roots
            if n in factors:
                x = pow(3, (n - 1) // order, n)
                assert pow(x, 1 << h, n) == n - 1
    assert counts["norm_only"] > 0
    return dict(counts)


def budget():
    ctx.prec = 160
    expected, exceptions = leading()
    density = arb(160_846_800) / 10**15
    assert density < expected / COUNT and expected < 1.3
    assert all(exceptions[h-1] + .001 < limit
               for h, limit in ((1, 3600), (3, 9), (7, .18)))
    slot = json.loads(Path(__file__).with_name("shift_budget.json").read_bytes())
    slack = 365*86400 - 3*slot["result"]["seconds_per_proof_slot"] - 1000 - sum(PHASE_SECONDS)
    assert slack > 0

    # Central binomial estimate for the number of eligible verifier primes.
    choices = (2**63 - 64) // 63 - 2**55
    assert choices > 2**56
    factors = (2*HALF_BITS + 1) // 55
    assert factors * 2**33 < choices
    # Two composite finalists cost a proof only if both precede a retained prime.
    risk = arb(18)**2 / 60_000
    for bound, threshold in ((3600, 4993), (9, 37), (arb(13)/10, 17)):
        r = arb(bound) / threshold
        risk += (r * (1-r).exp())**threshold
    # Reserve eight slots for false norm passes. Also charge sampling failures.
    assert 2**18 < prod(range(1, 10))
    assert 2**30 * arb(-64).exp() < arb(1) / 2**60
    risk += arb(1) / 2**44
    print("remaining seconds", slack, "risk", risk)
    for successes, positions, trials in SCENARIOS:
        assert positions <= COUNT and positions * trials[0] < 2**30
        retention = prod(1 - (1 - arb(successes)/100_000)**t for t in trials)
        success = 1 - (-density * positions * retention).exp() - risk
        assert success > arb(1)/2
        caps = (positions, *NEXT_LIMITS)
        micros = [amount * 10**6 // (cap * t)
                  for amount, cap, t in zip(PHASE_SECONDS, caps, trials)]
        print(successes, positions, trials, micros, success)


def verifier_prime():
    for _ in range(8192):
        q = fmpz(2**55 + randbelow(2**63 - 2**55))
        if q.is_prime():
            return q
    raise RuntimeError("verifier sampling exhausted")


def check_norm(a, b, k, m):
    """The supplied integers are fixed before the random prime is drawn."""
    if max(a.bit_length(), b.bit_length()) > HALF_BITS:
        return False
    q = verifier_prime()
    lhs = (a % q)**2 + (b % q)**2
    rhs = 1 + k * pow(2, m, int(q))
    return (lhs - rhs) % q == 0


def full_width():
    # n = t^2 + 1 has known factor 13. Rotate (t,1) by (5+12i)/13.
    # No full-width squaring, factoring or primality testing is needed here.
    k = 41**2 * 5**24
    t = fmpz(41 * 5**12) << (M // 2)
    assert t % 13 == 5 and 5**2 + 12**2 == 13**2
    a, ra = divmod(5*t - 12, 13)
    b, rb = divmod(12*t + 5, 13)
    assert not ra and not rb
    del t
    print("component bit sizes", a.bit_length(), b.bit_length())
    start, cpu = perf_counter(), process_time()
    for _ in range(8):
        assert check_norm(a, b, k, M)
    print("ms per valid check, wall and CPU", (perf_counter()-start)*125,
          (process_time()-cpu)*125)
    # Raising k by the progression step changes the target by 6*5^24*2^M.
    # Every eligible verifier prime sees this difference.
    assert not check_norm(a, b, k + 6*5**24, M)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    print(check_small())
    budget()
    if "--full" in argv:
        full_width()
