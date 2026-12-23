"""Small integer checks and pricing for the short trace certificate."""

from collections import Counter
from math import comb, isqrt

from binary_rank import lucas_trace, timed
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS, parameter, prove
from dyadic_check import replay
from eta import BOUND, SUPPLY
from overlap_check import factor
from probe import YEAR
from structure import primes_through


def valuation(a):
    return (a & -a).bit_length()-1


def ceiling_ratio(a, b):
    return (a+b-1)//b


def sufficient(n, d, s):
    """n and d may be common upper bounds for the normalized exponent and bit count."""
    margin = 4*s-n
    if n < 5 or d < 1 or s < 3*d+4 or margin <= 0:
        return False
    rows = ceiling_ratio(s-1, margin)
    return (margin >= 2*rows*d+2
            and s >= 2*d+2*(rows.bit_length()-1)+2)


def exception(n, k):
    """For odd k, check for a square or cube on the plus-one side."""
    if n % 2 == 0 and isqrt(k)**2 == k:
        return "square"
    if n % 3 == 0:
        low, high = 0, 1 << ceiling_ratio(k.bit_length(), 3)
        while low+1 < high:
            mid = (low+high)//2
            if mid**3 <= k:
                low = mid
            else:
                high = mid
        if low**3 == k:
            return "cube"
    return None


def shifted_check(value, s, trace):
    """Independent scalar check with initial value V-2."""
    z = (trace-2) % value
    for _ in range(s-2):
        z = z*(z+4) % value
    return z == value-2


def verify(n, k, s, trace):
    """Check all hypotheses before accepting an arbitrary integer trace certificate."""
    if n < 5 or k < 1 or k % 2 == 0 or not 2 <= s <= n:
        return False
    if not sufficient(n, k.bit_length(), s) or exception(n, k):
        return False
    value = (k << n)-1
    return 0 <= trace < value and shifted_check(value, s, trace)


def thresholds():
    maximum = N_BITS+28
    full = N_BITS-2+6*BOUND.bit_length()+4
    for gap in (70_000, 68_210):
        s = ceiling_ratio(maximum+gap, 4)
        margin = 4*s-maximum
        rows = ceiling_ratio(s-1, margin)
        assert sufficient(maximum, 28, s)
        print("threshold, margin, rows, sufficient margin", s, margin, rows, 56*rows+2)
    assert not sufficient(maximum, 28, s-1)
    # sqrt(N) < 2^ceil(maximum/2). Allow one extra bit for residue -1.
    for name, count in (("full", full), ("half", ceiling_ratio(maximum, 2)+1-2),
                        ("quarter", s-2)):
        cost = count*SQUARE_SECONDS
        print(name, "products, T4-days, days saved", count, float(cost/86400),
              float((full-count)*SQUARE_SECONDS/86400))
        for ratio in (1, 2, 3):
            seconds = (YEAR-76)*86400-ratio*(full+count)*SQUARE_SECONDS
            print("ratio, seconds/input, spare at 2.5 s", ratio, float(seconds/SUPPLY),
                  float(seconds-5*SUPPLY/2))
    print("witness bytes at most, guessing exponent", ceiling_ratio(maximum, 8),
          N_BITS-1-(s-2))


def continuants():
    counts = Counter()
    for b in (1, 2, 3, 6, 13):
        e = 1 << b
        for h in range(1, 16, 2):
            for k in range(1, 16, 2):
                # Express z^(j+1) as constant + linear*z, z=E*y.
                constant, linear = 0, 1
                prev_p, p, prev_q, q = 1, 0, 0, 1
                for j in range(25):
                    scale = (-1)**j * e**(j//2)
                    assert (constant, linear) == (-scale*e*p, scale*q)
                    assert prev_p*q-prev_q*p == (-k)**j
                    if j % 2:
                        r = j//2
                        explicit = e*h*sum(comb(r+1+i, 2*i+1)*(e*h*h)**i*k**(r-i)
                                           for i in range(r+1))
                        assert q == explicit
                        if valuation(r+1) < b:
                            assert valuation(q) == b+valuation(r+1)
                            counts["odd valuations"] += 1
                        else:
                            counts["outside valuation guard"] += 1
                    else:
                        assert q % 2
                    counts["identities"] += 1
                    constant, linear = k*e*linear, constant-h*e*linear
                    digit = e*h if j % 2 == 0 else h
                    prev_p, p = p, digit*p+k*prev_p
                    prev_q, q = q, digit*q+k*prev_q
    print("continuants", dict(counts))


def small_divisors(value, s, counts):
    step = 1 << s
    stop = isqrt(value)
    hits = []
    for sign in (-1, 1):
        for q in range(step+sign, stop+1, step):
            counts["divisions"] += 1
            if value % q == 0:
                hits.append(q)
    return hits


def divisor_scan():
    counts = Counter()
    examples = {}
    times = Counter()
    for n in range(12, 49):
        for k in range(1, 16, 2):
            value = (k << n)-1
            s = next(j for j in range(2, n+10) if sufficient(n, k.bit_length(), j))
            kind = exception(n, k)
            if kind is None:
                counts["eligible"] += 1
            hits = small_divisors(value, s, counts)
            if hits:
                assert kind is not None
                counts[kind] += 1
                examples.setdefault(kind, (n, k, s, hits[0]))
            if kind is None:
                weak = n//4+1
                weak_hits = small_divisors(value, weak, counts)
                if weak_hits:
                    counts["weak threshold failures"] += 1
                    examples.setdefault("weak", (n, k, weak, weak_hits[0]))
            # Existing full V and U paths give independent labels on this grid.
            if kind or s > n or k % 3 != (1 if n % 2 else 2):
                continue
            with timed(times, "full V"):
                passed = prove(n, k)
            with timed(times, "full U"):
                assert replay(n, k) == passed
            with timed(times, "checkpoint"):
                x = lucas_trace(parameter(value), k, value)
                for _ in range(n-s):
                    x = (x*x-2) % value
            with timed(times, "verify"):
                assert verify(n, k, s, x) == passed
            counts["runs"] += 1
            counts["primes"] += passed
            if passed:
                assert verify(n, k, s, value-x)
                for i in range(value.bit_length()):
                    changed = x ^ (1 << i)
                    accepts = verify(n, k, s, changed)
                    counts["flips"] += 1
                    counts["valid flipped witnesses"] += accepts
                    assert accepts == (changed < value and lucas_trace(
                        changed, 1 << (s-2), value) == 0)
    print("progression", dict(counts), examples)
    print("phase seconds", dict(times))


def exhaustive():
    counts = Counter()
    example = None
    primes = primes_through(512)
    for value in range(5, 512, 2):
        parts = factor(value, primes)
        traces = list(range(value))
        for s in range(2, 9):
            accepted = [x for x, t in enumerate(traces) if t == 0]
            allowed = all(p % (1 << s) in (1, (1 << s)-1) for p, _ in parts)
            expected = 1 << ((s-2)*len(parts)) if allowed else 0
            assert len(accepted) == expected
            assert all(shifted_check(value, s, x) for x in accepted)
            if s >= 3 and accepted and value not in primes:
                counts["unsafe composite pairs"] += 1
                if example is None:
                    example = (value, s, accepted[0])
            counts["pairs"] += 1
            counts["traces"] += value
            counts["accepted"] += expected
            traces = [(x*x-2) % value for x in traces]
    print("exhaustive", dict(counts), "example", example)


if __name__ == "__main__":
    thresholds()
    continuants()
    divisor_scan()
    exhaustive()

