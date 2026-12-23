"""Fixed-polynomial congruences on the walk and a cross-row comparison control."""
from fractions import Fraction
from math import factorial, gcd, isqrt, prod
from random import Random

from flint import arb, ctx

from grid_radial_lift_bound import (
    BATCHES, END, FIELD_BITS, LEVEL, PRIMORIAL_BITS, ROLL_BITS,
)
from grid_radial_walk_budget import DROP, HALF, MODULUS_BITS, N, SPAN, STEP_BITS
from grid_strip_holdout import small_primes
from proth_interval_budget import mertens


HEIGHT_BITS = 1_000_000
CUTOFF_BITS = HEIGHT_BITS+1024
THRESHOLD = 70_000_000
TEST_BITS = 80


def bound():
    """The comparison covers both the raw CRT and the extra valuation records."""
    two = arb(2)
    enriched = PRIMORIAL_BITS + HALF.bit_length() + 2*ROLL_BITS
    assert enriched <= MODULUS_BITS and BATCHES == 62
    lifts = SPAN-DROP-MODULUS_BITS
    assert lifts == 71_339_830
    assert N-STEP_BITS-36-MODULUS_BITS > THRESHOLD
    largest = THRESHOLD+CUTOFF_BITS
    assert largest < lifts and END > 2**26
    # Uniform upper bound on the conditional mass of one given class, for
    # any modulus through 2^largest, including nonsquarefree moduli.
    density = arb(-200).exp()
    assert density > two**-289
    inflation = (arb(2*BATCHES)*largest/(26*END)).exp()
    tail = arb(100)**LEVEL/factorial(LEVEL)
    endpoint = two**(1+(FIELD_BITS+6)*LEVEL+largest-lifts)
    relative = (tail+endpoint)/density
    assert relative < two**-1500
    assert inflation < 30 and (inflation+relative)/(1-relative) < 32
    assert density*(1-relative) > two**-290
    print("Hidden and divisor bits, inflation bound", lifts, largest, inflation)

    # A prime above the cutoff can divide the reduced progression in at most
    # one class. Below it use a fractional moment of the smooth divisors.
    huge = two**(HEIGHT_BITS+290)*(two**(-CUTOFF_BITS)+two**(-lifts))
    alpha = arb(5)/CUTOFF_BITS
    assert 0 < alpha < arb("0.25")
    assert 29 + 1953*512 < HEIGHT_BITS
    assert 1/(1-two**arb("-0.75")) < 3
    ratio = mertens(two**CUTOFF_BITS, 1)
    smooth = 32*two**(-alpha*THRESHOLD)*ratio*arb(65).exp()
    total = two**TEST_BITS*(huge+smooth)
    assert huge < two**-733 and smooth < two**-230 and total < two**-150
    print("Log2 large-prime loss, smooth loss, adaptive loss",
          huge.log()/two.log(), smooth.log()/two.log(), total.log()/two.log())


def pole_control():
    """Check the polynomial specialization and the fixed-content reduction."""
    rng = Random(859919)
    shifts = (0, 7, 11, -6)
    checked = zeros = identities = nonreduced = 0
    for m in (30, 42, 94, 2110):
        for degree in (1, 2, 5, 37):
            for _ in range(12):
                # Each entry is a coefficient and a pair of exponents on two rows.
                terms = []
                for j in range(4):
                    a = rng.randrange(degree+1)
                    b = rng.randrange(degree-a+1)
                    terms.append((rng.randrange(-10, 11), j, a, b))
                fixed = sum(c*(m*shifts[j]-1)**a*(m*shifts[-1]-1)**b*m**(degree-a-b)
                            for c, j, a, b in terms)
                for step, start in ((5, 14), (11, 20), (23, 31)):
                    content = gcd(1+m*start, m*step)
                    for t in range(25):
                        k = start+step*t
                        n = 1+m*k
                        value = sum(c*(k+shifts[j])**a*(k+shifts[-1])**b
                                    for c, j, a, b in terms)
                        assert (m**degree*value-fixed) % n == 0
                        assert gcd(value, n) == gcd(fixed, n)
                        assert gcd(n//content, m*step//content) == 1
                        assert gcd(n, fixed) <= content*gcd(n//content, fixed)
                        checked += 1
                        nonreduced += content > 1
                        zeros += bool(fixed) and value % n == 0
                        # A cross-row identity with zero specialization.
                        identity = (m*(k+shifts[1])-m*shifts[1]+1)*(k+shifts[2])**degree
                        assert identity % n == 0 and (m*shifts[1]-1)-m*shifts[1]+1 == 0
                        identities += 1
    assert zeros and nonreduced
    print("Specializations, identities, nonreduced, nontrivial zeros",
          checked, identities, nonreduced, zeros)


def valuation_control():
    """Exhaust full periods for classes that intersect the omitted primes."""
    primes = (5, 7, 11)
    forbidden = {p: {0, 2, 7 % p} for p in primes}
    wheel = prod(primes)
    density = prod(Fraction(p-len(forbidden[p]), p) for p in primes)
    checked = conflicts = 0
    for d in (1, 4, 5, 25, 35, 49, 77, 125, 245):
        counts = [0]*d
        length = d*wheel//gcd(d, wheel)
        for t in range(length):
            if all(t % p not in forbidden[p] for p in primes):
                counts[t % d] += 1
        for a, count in enumerate(counts):
            relevant = [p for p in primes if d % p == 0]
            blocked = any(a % p in forbidden[p] for p in relevant)
            factor = prod(Fraction(p, p-len(forbidden[p])) for p in relevant)
            assert count == (0 if blocked else length*density*factor/d)
            checked += 1
            conflicts += blocked
    print("Residue classes checked, conflicts", checked, conflicts)


def comparisons():
    """Compare actual field powers with both permitted and shifted equality tests."""
    limit_bits = 29
    cutoff = 1 << limit_bits
    # Central binomial divides the lcm, while repeated prime powers contribute
    # fewer than sqrt(cutoff) * log2(cutoff) bits.
    wheel_bits = cutoff-limit_bits-1-(isqrt(cutoff)+1)*limit_bits
    multiplier_bits = N+9-STEP_BITS
    assert wheel_bits > 2*multiplier_bits and 2*limit_bits == 58
    print("Primorial lower bits, row multiplier upper bits", wheel_bits, multiplier_bits)

    delta = 6
    # Each auxiliary field has a base of the indicated exact prime order.
    fields = [(5, 11, 3), (7, 29, 16), (11, 23, 2), (13, 53, 16)]
    assert all(b != 1 and pow(b, p, field) == 1 for p, field, b in fields)
    assert all(p in small_primes(53) and field in small_primes(53) for p, field, _ in fields)
    period = prod(p for p, _, _ in fields)
    checked = 0
    for k in (1, 17, 2167, period-1):
        recovered = 0
        for p, field, b in fields:
            hits = []
            for e in range(p):
                same = pow(b, e*k, field) == pow(b, e*(k+delta), field)
                assert same == (e*delta % p == 0)
                shifted = pow(b, (e+1)*k, field) == pow(b, e*(k+delta), field)
                assert shifted == ((k-e*delta) % p == 0)
                if shifted:
                    hits.append(e*delta % p)
                checked += 2
            assert hits == [k % p]
            part = period//p
            recovered += hits[0]*part*pow(part, -1, p)
        assert recovered % period == k
    print("Equal and shifted comparisons, toy CRT period", checked, period)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    bound()
    pole_control()
    valuation_control()
    comparisons()
