"""Which order classes can the sparse difference reach after ordinary P-1?

For R=2^D-1, bound the sum of 1/t over t|R outside a basic two-stage
exponent. These are weights of odd orders, not probabilities for F29.
"""
from fractions import Fraction
import json
from math import gcd, isqrt, lcm, prod
import sys

from endpoints import HERE, check

T = 1 << 29
D = T-32
B1 = 250_000_000
B2 = 700_031_227_350
LOW = isqrt(B1)
SCALE = 1 << 96
BIG = {145295143558111: [2534364967], 9520972806333758431: [2598660833, 257]}


def trial_prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n)+1))


def pocklington(n, factors):
    f = prod(factors)
    check(n%2 and f%2 and (n-1)%f == 0 and (2*f)**2 > n, "insufficient factored part")
    if pow(3, n-1, n) != 1:
        return False
    # For every prime ell|n these checks force f|ord_ell(3). Since ell
    # and f are odd, 2f divides ell-1. Thus every ell exceeds sqrt(n).
    return all(gcd(pow(3, (n-1)//p, n)-1, n) == 1 for p in factors)


def positions():
    # For odd m|R and r|R, gcd(m,r)=1, k=m*r. Each prime q=2^31*k+1
    # has q-1 dividing 2^32*R. Pocklington also forces r|ord_q(3).
    rows = []
    ms = [m for m in range(1, 100_000, 2) if m == 1 or pow(2, D, m) == 1]
    for r, factors in BIG.items():
        check(all(trial_prime(p) for p in factors) and pocklington(r, factors), "bad r")
        check(r > B2 and pow(2, D, r) == 1, "outside order extension")
        certified = 0
        candidates = 0
        hits = []
        example = None
        for m in ms:
            k = r*m
            if k <= 10**18:
                continue
            check(gcd(m, r) == 1 and pow(2, D, k) == 1, "ineligible multiplier")
            q = (k << 31)+1
            candidates += 1
            if pow(2, T, q) == q-1:
                hits.append(q)
            if not pocklington(q, [r]):
                continue
            check(pow(3, (pow(2, T, q-1)-(1<<32))%(q-1), q) == 1, "order mismatch")
            certified += 1
            if example is None:
                example = dict(m=m, k=k, q=q)
        check(certified and example, "no prime controls for order")
        rows.append(dict(r=r, candidates=candidates, certified=certified,
                         example=example, divisors=hits))
    return rows


def divisors(n):
    return sorted({d for i in range(1, isqrt(n)+1) if n%i == 0 for d in (i, n//i)})


def phi(e, primes):
    value = e
    for p in primes:
        if e%p == 0:
            value -= value//p
    return value


def up(n):
    """Upper fixed-point bound for 1/n."""
    return (SCALE + n-1)//n


def tails(e, cutoff, probes, d, degree):
    """Bound sum 1/p for order e and sum 1/p^2 for those with p^2 dividing R."""
    # Primitive primes divide Phi_e(2) < 2^(phi(e)+2). A bound using
    # floor(log2(cutoff)) stays integral. All lie in 1 mod lcm(2,e).
    limit = (degree+2)//(cutoff.bit_length()-1)
    count = limit
    step = lcm(2, e)
    x = (cutoff+step-1)//step * step + 1
    total = squares = 0
    # Use the order test on a prefix. A composite match can only increase
    # the bound since it occupies an earlier (larger-weight) position.
    for _ in range(probes):
        if count == 0:
            break
        if pow(2, e, x) == 1:
            total += up(x)
            if pow(2, d, x*x) == 1:
                squares += up(x*x)
            count -= 1
        x += step
    # A hit above might be composite. Allow the full count again in
    # the square tail, since such a hit need not supply a square.
    left = limit
    width = 1
    while left:
        take = min(left, width)
        total += min(count, take)*up(x)
        squares += take*up(x*x)
        count = max(0, count-take)
        x += take*step
        left -= take
        width *= 2
    return total, squares


def bounds(d=D):
    ds = divisors(d)
    primes = [p for p in ds if trial_prime(p)]
    degrees = {e: phi(e, primes) for e in ds}
    check(sum(degrees.values()) == d, "bad orders")
    small = [p for p in range(3, LOW+1, 2) if trial_prime(p) and pow(2, d, p) == 1]
    exceptions = Fraction(0)
    for p in small:
        power = p
        while power <= B1:
            power *= p
        if pow(2, d, power) == 1:
            exceptions += Fraction(1, power)
    z = prod(Fraction(p, p-1) for p in small)
    limits = {}
    for c in (LOW, B1, B2):
        pairs = [tails(e, c, 512, d, degrees[e]) for e in ds if e > 1]
        limits[c] = [Fraction(sum(col), SCALE) for col in zip(*pairs)]
    # Product (1-1/p) over the tail is >= 1 - sum(1/p).
    check(limits[LOW][0] < 1, "tail bound too weak")
    z /= 1-limits[LOW][0]
    # To miss ordinary P-1, an odd order needs a prime >B2, two distinct
    # primes >B1 or a prime power >B1 with exponent at least two.
    weight = z * (limits[B2][0] + limits[B1][0]**2 / 2 + limits[LOW][1] + exceptions)
    def upper(x):
        return (x.numerator*10**12 + x.denominator-1)//x.denominator
    return dict(divisors=len(ds), small_primes=len(small), units="1e-12",
                all_orders=upper(z), missed_orders=upper(weight),
                sums={str(c): upper(values[0]) for c, values in limits.items()},
                repeated_large=upper(limits[LOW][1]))


if __name__ == "__main__":
    check(sys.argv[1:] in ([], ["--record"]), "use --record or no options")
    result = dict(d=D, examples=positions(), weights=bounds())
    print(result)
    output = HERE/"orders.json"
    if sys.argv[1:]:
        with output.open("x") as f:
            json.dump(result, f, indent=2)
            f.write("\n")
    check(json.loads(output.read_bytes()) == result, "different order results")
