"""Check a family of possible F29 divisors containing two new P-1 primes."""
import json
from math import gcd, isqrt
import sys
from endpoints import FACTOR, HERE, check

OLD = 250_000_000
NEW = 460_000_000


def primes(start, count):
    """Segmented Eratosthenes sieve with exact division bounds."""
    stop = start + 10_000
    check(OLD < start < stop < NEW, "outside extension")
    flags = bytearray([1]) * (stop-start)
    for d in range(2, isqrt(stop-1)+1):
        offset = -start % d
        if offset < len(flags):
            flags[offset::d] = bytes(1+(len(flags)-1-offset)//d)
    values = [start+i for i, keep in enumerate(flags) if keep]
    check(len(values) >= count, "insufficient primes")
    return values[:count]


def divides(q):
    return pow(2, 1<<29, q) == q-1


def probe():
    check(FACTOR == (7*53*3019 << 31)+1 and divides(FACTOR), "positive control failed")
    left, right = primes(300_000_000, 256), primes(400_000_000, 256)
    hits = []
    certified = 0
    example = None
    for r in left:
        for s in right:
            # Both distinct primes exceed OLD, and q-1 divides 2^30*lcm(1..NEW).
            k = 15*r*s
            q = (k << 31)+1
            check(k > 10**18 and (r*s)**2 > q, "coverage conditions")
            if divides(q):
                hits.append(q)
            # Pocklington with the fully factored divisor r*s of q-1. Both
            # primes then divide ord_q(3), ruling out a single extra prime.
            if pow(3, q-1, q) != 1:
                continue
            if all(gcd(pow(3, (q-1)//p, q)-1, q) == 1 for p in (r, s)):
                certified += 1
                if example is None:
                    example = dict(r=r, s=s, k=k, q=q)
    check(certified > 0, "no certified examples")
    return dict(bound_old=OLD, bound_new=NEW, q_min=1+(15*left[0]*right[0] << 31),
                q_max=1+(15*left[-1]*right[-1] << 31), tested=len(left)*len(right),
                certified_two_prime_orders=certified, example=example, divisors=hits)


if __name__ == "__main__":
    check(sys.argv[1:] in ([], ["--record"]), "expected --record or no arguments")
    report = probe()
    print(report)
    output = HERE/"coverage.json"
    if sys.argv[1:]:
        with output.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    check(report == json.loads(output.read_bytes()), "coverage changed")
