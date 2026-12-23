"""Check the 189-term field bank, exact candidate intervals and local survival."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, log2, prod

from flint import fmpz

from gfn_discovery_odd_check import inventory, quadratic, sieve
from gfn_discovery_odd_price import CAPS
from gfn_discovery_odd_strip import strip
from gfn_discovery_odd_supply import WIDTH, counts, excluded, intervals, roots
from structure import progression_primes

R = 189
S = 13
K = 16
H = (2*R-1) << S
JOBS = 1_600_004
UNITS = tuple(u for u in range(1, R) if gcd(u, R) == 1)


def banks():
    step = 2 << S
    all_primes = list(inventory(sieve(), CAPS[0], S, 1))
    assert all_primes == [p for p in range(step+1, CAPS[0]+1, step) if fmpz(p).is_prime()][::-1]
    good = [p for p in all_primes if quadratic(p, R)]
    separate = [p for p in all_primes if all(
        p % r == r-1 or (p % r == 1 and pow(2, (p-1)//r, p) == 1)
        for r in (7, 27))]
    assert good == separate
    print("Prime count, quadratic stock, signs mod 27 and 7", len(all_primes), len(good),
          Counter((p % 27, p % 7) for p in good))
    return {"all": good, "minus27": [p for p in good if p % 27 == 26],
            "minus189": [p for p in good if p % R == R-1]}


def guard(v, u, margin, k=K):
    b = u << (k-S)
    t = 2*b % R
    radix = v**(1 << (k-S)) << (b//R)
    corrected = radix + 2*margin
    return (R+t-1)*corrected**2 << (S-1 + (2*b)//R - 2*(b//R))


def bands(q, nominal, k=K):
    """Solve the monotone guard by repeated integer roots, then check its neighbors."""
    margin = H+2 if nominal else 0
    limit = (99*q-1)//100 if nominal else q-1
    result = []
    for u, first, stop in strip(R, k):
        b = u << (k-S)
        assert first**(1 << (k-S)) << (b//R) >= 16*(H+2)
        scalar = guard(1, u, 0, k)
        power = b//R
        # scalar = guard at v=1, including the square of 2^power.
        row = scalar >> (2*power)
        cap = (isqrt(limit//row)-2*margin) >> power
        for _ in range(k-S):
            cap = isqrt(cap)
        assert guard(cap, u, margin, k) <= limit < guard(cap+1, u, margin, k)
        if not nominal:
            assert scalar*cap**(2 << (k-S)) <= limit < scalar*(cap+1)**(2 << (k-S))
        if cap >= first:
            result.append((u, first, min(stop, cap+1)))
    return result


def progression(k=K):
    step = 2 << k
    primes = progression_primes(step, (1 << 32)-1)
    assert primes == [q for q in range(1+step, 1 << 32, step) if fmpz(q).is_prime()]
    classes = Counter(gcd(q-1, R) for q in primes)
    compatible = Counter(gcd(q-1, R) for q in primes if roots(q, k, R))
    survival = prod(1-roots(q, k, R)/q for q in primes)
    print("32-bit primes, compatible, survival", len(primes), sum(compatible.values()), survival)
    print("g, primes, compatible", [(g, classes[g], compatible[g]) for g in sorted(classes)])
    gate = sum(Fraction(1, gcd(u-1, R)) for u in UNITS)/len(UNITS)
    print("Heuristic compatible fraction", gate, "projected raw need at 81.773",
          JOBS*81.773/(.90*32*survival))
    return primes


def main():
    assert len(UNITS) == 108
    high = {k: sum(stop-first for _, first, stop in strip(R, k)) for k in range(K+1, 29)}
    assert sum(high.values()) < JOBS and (1 << 29) > WIDTH
    print("Higher k counts, sum", high, sum(high.values()))
    for k in (K, K+1):
        assert intervals(k, R, WIDTH) == strip(R, k)
    domain = strip(R, K)
    print("Raw k=16", len(domain), sum(stop-first for _, first, stop in domain))
    bad = excluded(max(stop for _, first, stop in domain))
    for name, primes in banks().items():
        print(name, len(primes), "largest 16", primes[:16])
        for f in (15, 16):
            assert len(primes) >= f
            q = prod(primes[:f])
            relaxed, real = bands(q, False), bands(q, True)
            raw = sum(stop-first for _, first, stop in real)
            print(name, f, "bits, relaxed, guarded shifts, guarded raw, coprime, primitive",
                  log2(q), sum(stop-first for _, first, stop in relaxed), len(real), raw,
                  *counts(real, bad, 3))
            if real:
                print("Widest, u=130", max(real, key=lambda x: x[2]-x[1]),
                      next((x for x in real if x[0] == 130), None))
    progression()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable interval and field checks")
    main()
