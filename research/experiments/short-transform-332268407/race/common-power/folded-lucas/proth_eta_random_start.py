"""Check a random Proth batch against fixed, possibly contaminated multiples."""

from fractions import Fraction
from math import factorial, gcd, isqrt, prod

from proth_eta_stages import N, TEST, YEAR, stage_cost


COUNTER_BITS = 27
DEPTHS = [31*3**j for j in range(1, 14)]
SEED_BITS = DEPTHS[-1]+65
EXPONENT = 332_192_805-SEED_BITS


def candidate(seed, index, high, bits, width, exponent):
    """Use one uniform seed for every index of the batch."""
    assert 0 <= seed < 1 << bits and 0 <= index < 1 << width
    j = (seed << width) + index if high else (index << bits) + seed
    h = 6*((1 << (bits+width-2))+j)+5
    return 1+(h << exponent)


def prime(n):
    return n > 1 and all(n % p for p in range(2, isqrt(n)+1))


def controls():
    # Enumerate two ways of partitioning the same toy universe.
    bits, width, exponent = 4, 4, 13
    model = [(s, t) for s in range(1 << bits) for t in range(1 << width)]
    values = {candidate(s, t, True, bits, width, exponent) for s, t in model}
    primes = sorted(n for n in values if prime(n))
    assert len(values) == len(model) and len(primes) >= 3
    small = [p for p in range(2, 18) if prime(p)]
    multiples = (factorial(13)*primes[0], prod(small)*primes[1]**2*primes[2])
    minimum = bits+width+exponent
    for high in (True, False):
        seen, lost, spoiled = set(), set(), set()
        for s, t in model:
            n = candidate(s, t, high, bits, width, exponent)
            seen.add(n)
            assert 1 << minimum < n < 1 << (minimum+3)
            assert n % 24 == 17 and n < 1 << (2*exponent)
            assert (pow(3, (n-1)//2, n) == n-1) == (n in primes)
            reject = any(gcd(n, value) > 1 for value in multiples)
            assert reject == (any(n % p == 0 for p in small) or n in primes[:3])
            if reject and n in primes:
                lost.add(n)
                spoiled.add(s)
        assert seen == values and lost == set(primes[:3])
        assert len(spoiled)*minimum < sum(v.bit_length() for v in multiples)
        print("High random bits, primes, losses, spoiled seeds",
              high, len(primes), len(lost), len(spoiled))

    # For the variance calculation use a whole CRT period independently.
    factors = (5, 7, 11, 13)
    period = prod(factors)
    rows = 1 << width
    mean = rows*prod(Fraction(p-1, p) for p in factors)
    for stride in (1, 1 << bits):
        counts = [sum(gcd(r+stride*t, period) == 1 for t in range(rows))
                  for r in range(period)]
        assert sum(counts) == period*mean
        assert sum(c*(c-1) for c in counts) <= period*mean**2
    print("CRT period, rows, mean", period, rows, mean)


def sieve_risk():
    # Bound V = product(1-1/p) for primes from 5 through 2^31.
    initial = [p for p in range(2, 257) if prime(p)]
    assert 3*prod(Fraction(p-1, p) for p in initial) > Fraction(3, 10)
    assert sum(Fraction((p**16).bit_length()-1, 16*p) for p in initial) > 6
    x = Fraction(1, 2)+Fraction(1, 256)
    # All Taylor ratios after the term of order 5 are at most x/6.
    upper = sum(x**j/factorial(j) for j in range(5)) + x**5/factorial(5)/(1-x/6)
    assert upper < Fraction(5, 3)
    v = Fraction(46, 1000)
    assert Fraction(3, 10)*Fraction(8, 31)/upper > v
    assert sum(Fraction(4**j, factorial(j)) for j in range(5))*v > 1

    # The sieve events for one or two indices differ from the CRT law
    # by less than 2^-100 via the Bonferroni brackets of degrees 63,64.
    assert Fraction(8**64, factorial(64)) < Fraction(1, 2**103)
    assert SEED_BITS > 7+32*64+103
    length = 1 << COUNTER_BITS
    mu = length*v
    assert mu > N
    assert 4*length**2 < 2**100
    risk = (mu+1)/(mu-N)**2
    assert risk < Fraction(8, 10**6)
    return risk


def prize():
    s = SEED_BITS
    minimum = EXPONENT+s+COUNTER_BITS
    width = minimum+3
    assert s % 2 == 0 and EXPONENT % 2 == 1 and s+30 <= EXPONENT
    assert minimum == 332_192_832 and width == 332_192_835
    assert 2**15_437 > 10**4_647
    assert minimum*4_647 > 100_000_000*15_437
    assert all(b+64 < s for b in DEPTHS) and len(set(DEPTHS)) == len(DEPTHS)
    contamination = Fraction(1, minimum)
    assert contamination < Fraction(302, 10**11)
    risk = sieve_risk()
    print("Seed bits, bytes, exponent, multiplier bits", s, (s+7)//8, EXPONENT, s+30)
    print("Contamination, short pool, combined", float(contamination),
          float(risk), float(contamination+risk))

    caps, average, budget = stage_cost(DEPTHS, [b-28 for b in DEPTHS])
    assert max(DEPTHS)+64 < 2**27
    assert int(budget) == 7_773_210_646 and sum(caps) == 7_906_142
    price = Fraction(TEST, 332_268_407)
    print("Gate count and seconds at old price", int(budget), float(int(budget)*price))
    print("Nominal gate count and seconds", float(average), float(average)*float(price))
    assert int(budget)*price > YEAR
    products = width-2 + ((s+30+5)//6-1) + 62
    table = 64*((width+7)//8)
    print("Six-bit table bytes, proof products, seconds at old price",
          table, products, float(products*price))
    print("Initial batch product bytes, lower and upper", N*minimum//8, (N*width+7)//8)


if __name__ == "__main__":
    controls()
    prize()
