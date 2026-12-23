"""Check the reciprocal grid's geometric binary reads and a cutoff obstruction."""
from collections import Counter
from math import comb, factorial, gcd, isqrt
from random import Random

from flint import arb, ctx, fmpz

from grid_reciprocal_density import (
    HEIGHT, J_EXCESS, K_BITS, N, UPPER, W_BITS, pair, single,
)
from grid_reciprocal_word import COUNT, ROWS, WIDTH

DEGREE = 23
ORDER = (1 << DEGREE) - 1
POLYNOMIAL = (1 << DEGREE) | (1 << 5) | 1


def advance(value):
    """Multiply a polynomial-basis field element by x."""
    value <<= 1
    return value ^ POLYNOMIAL if value > ORDER else value


def multiply(left, right):
    result = 0
    while right:
        if right & 1:
            result ^= left
        left = advance(left)
        right >>= 1
    return result


def power(value, exponent):
    result = 1
    while exponent:
        if exponent & 1:
            result = multiply(result, value)
        value = multiply(value, value)
        exponent >>= 1
    return result


def encode(ranks):
    first = third = 0
    for i in ranks:
        first ^= power(2, i)
        third ^= power(2, 3*i)
    return first, third


def roots(first, third):
    """Return nonzero field elements for the proposed positions, or reject."""
    if not first:
        return () if not third else None
    # a = xy/(x+y)^2. The half trace solves b^2+b=a when a has trace zero.
    a = 1 ^ multiply(third, power(first, ORDER-3))
    b, term = 0, a
    for _ in range((DEGREE+1)//2):
        b ^= term
        term = power(term, 4)
    if multiply(b, b) ^ b != a:
        return None
    value = multiply(first, b)
    return tuple(sorted(x for x in (value, first ^ value) if x))


def field_checks():
    # An element of order 2^23-1 generates all nonzero elements of the quotient.
    assert 47*178_481 == ORDER and all(fmpz(p).is_prime() for p in (47, 178_481))
    assert power(2, ORDER) == 1 and power(2, 47) != 1 and power(2, 178_481) != 1
    assert COUNT == 6_944_000 < ORDER
    rng = Random(151)
    cases = [(), (1,), (COUNT,), (1, COUNT), (COUNT-1, COUNT)]
    cases.extend(rng.sample(range(1, COUNT+1), 2) for _ in range(500))
    for indices in cases:
        expected = tuple(sorted(power(2, i) for i in indices))
        assert roots(*encode(indices)) == expected
    assert roots(0, 1) is None and roots(1, 0) is None
    assert encode((1, 2, 60)) == encode((975_059, 1_152_362))
    print("Empty, singleton and pair checks on full grid ranks", len(cases))


def series(limit, wheel):
    """Direct ordered coprime-pair expansion for a small coefficient interval."""
    values = [0]*(limit+1)
    for u in range(1, limit+1):
        if gcd(u, wheel) == 1:
            for v in range(1, limit//u+1):
                if gcd(u, v) == 1:
                    values[u*v] += 1
    return values


def row_read(values, center, shift, width, offset):
    """Apply the two geometric masks by Horner evaluation after exact halving."""
    first = third = 0
    for d in range(width, 0, -1):
        coefficient = values[center+shift*d]
        assert coefficient % 2 == 0
        bit = (coefficient//2) & 1
        first = advance(first ^ bit)
        third = advance(advance(advance(third ^ bit)))
    return multiply(first, power(2, offset)), multiply(third, power(2, 3*offset))


def toggles(center, shift, width, wheel):
    """Visit the smaller member of each unordered coprime pair in an active row."""
    assert gcd(center, shift) == 1
    marks = [False] + [True]*width
    for u in range(2, isqrt(center+shift)+1):
        if gcd(u, shift*wheel) != 1:
            continue
        assert u > width
        d = (-center*pow(shift, -1, u)) % u
        if 1 <= d <= width and d*(u*u-shift) < center:
            n = shift+center//d
            assert n % u == 0
            if gcd(u, n//u) == 1:
                marks[d] = not marks[d]
    return marks


def controls():
    q, wheel, width = 7, 360, 4
    rows = [(1+q*c, q*wheel*k) for c in range(wheel) if gcd(1+q*c, wheel) == 1
            for k in range(1, 17)]
    limit = max(center+shift*width for shift, center in rows)
    values = series(limit, wheel)
    powers = set()
    for p in range(2, isqrt(limit)+1):
        if fmpz(p).is_prime():
            value = p*p
            while value <= limit:
                powers.add(value)
                value *= p

    addresses = {}
    x = 1
    for i in range(1, len(rows)*width+1):
        x = advance(x)
        addresses[x] = i
    counts = Counter()
    primes = extras = skipped = 0
    for row, (shift, center) in enumerate(rows):
        offset = row*width
        active = gcd(shift, center) == 1
        if active:
            marks = toggles(center, shift, width, wheel)
            word = row_read(values, center, shift, width, offset)
        else:
            marks, word = [False]*(width+1), (0, 0)
            skipped += width
        expected = []
        for d in range(1, width+1):
            n = shift + center//d
            prime = bool(fmpz(n).is_prime())
            assert active or not prime
            assert gcd(n, wheel) == 1 and d*n == center+shift*d
            assert values[d*n] % 4 == (2 if prime or n in powers else 0)
            assert marks[d] == (active and (prime or n in powers))
            primes += prime
            extras += marks[d] and not prime
            if marks[d]:
                expected.append(offset+d)
        counts[len(expected)] += 1
        assert word == encode(expected)
        if len(expected) <= 2:
            assert sorted(addresses[x] for x in roots(*word)) == expected
    assert (len(rows), primes, extras, skipped) == (1536, 2939, 70, 60)
    assert [counts[j] for j in range(5)] == [88, 407, 603, 356, 82]
    print("Slots, primes, extra marks, skipped slots", len(rows)*width, primes, extras, skipped)
    print("Histogram of marks per row", sorted(counts.items()))


def bounds():
    """Use the wheel interval and sampling estimates from grid_reciprocal_density."""
    two = arb(2)
    ratio = arb("28.395064691366793266795 +/- 0.000000000000000000005")
    a, high = single(ratio)
    one = WIDTH*a - WIDTH*(WIDTH-1)*pair(ratio)
    empty = 1 - WIDTH*high
    assert (N, HEIGHT, UPPER) == (332_192_810, N+44, 110_948_864)
    assert HEIGHT % 2 == 0 and HEIGHT < 2**29 and 29+HEIGHT//3+1 < HEIGHT//2
    exponent = COUNT.bit_length()+1+HEIGHT//2+UPPER-N
    assert exponent == -55_147_495
    success = sum(comb(ROWS, j)*one**j*empty**(ROWS-j) for j in (1, 2))
    success -= two**-38 + two**-470 + two**exponent
    assert success > arb("0.50108058839")
    print("Upper exponent for power risk, success lower bound", exponent, success)

    # Product estimate over trial primes above the wheel. Dropping the prime
    # divisors of q increases the product by at most q/phi(q).
    bits, order = 1_000_000, 160
    log_y = bits*two.log()
    mean = arb.const_euler().exp()*log_y
    correction = arb("0.2")/log_y**2
    low = ratio/(mean*(1+correction))
    upper = ratio*(1+two**-492)/(mean*(1-correction))
    assert 2*(mean*(1+correction)/ratio).log() < 22
    # Orders 159 and 160 bracket both the independent product and the
    # finite interval. Charge all residue rounding for either partial sum.
    tail = arb(22)**order/factorial(order)
    rounding = (order+1)*two**((bits+1)*order-K_BITS)
    assert tail < two**-232 and rounding < two**-49_130_000
    error = tail + rounding
    common = arb(UPPER+W_BITS+1)/bits*(two**-bits + two**-K_BITS)
    assert common < two**-999_991
    good_row = WIDTH*(low-error) - comb(WIDTH, 2)*(upper**2*(1+J_EXCESS)+error) - common
    expected = ROWS*good_row
    assert good_row > arb("0.22442758") and expected > arb("139.1451")
    few_rows = (-(expected-70)**2/(2*expected)).exp()
    many_primes = comb(ROWS, 11)*(WIDTH*high)**11
    failure = few_rows + many_primes + two**-38
    assert few_rows < arb("3.46e-8") and many_primes < arb("4.17e-9")
    assert failure < arb("4e-8")
    print("Single-position survival bounds", low-error, upper+error)
    print("Active row lower, expected active rows lower", good_row, expected)
    print("Few surviving rows, many prime rows, combined upper", few_rows, many_primes, failure)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    ctx.threads = 1
    ctx.prec = 192
    field_checks()
    controls()
    bounds()
