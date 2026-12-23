"""Single-base order filter and an 82-bit decoder for a purpose-built family."""

from fractions import Fraction
from hashlib import sha256
from math import comb, exp, expm1, gcd, log, log10, log1p, prod
from random import Random

from flint import ctx, fmpz

from proth_divisor_count import divisors
from proth_divisor_odds import products

M = 332_192_816
Q = 134_217_773
WIDTH = 26
WHEEL = 2310


def family():
    """The first prime at least 2^124 in each of 26 CRT classes."""
    modulus = Q**3
    stride = WHEEL*modulus
    inverse = pow(WHEEL, -1, modulus)
    factors = []
    for i in range(WIDTH):
        label = pow(1+Q, 1 << i, modulus)
        start = 1 + WHEEL*((label-1)*inverse % modulus)
        steps = ((1 << 124)-start+stride-1)//stride
        p = start + steps*stride
        while not fmpz(p).is_prime():
            p += stride
        assert p.bit_length() == 125 and p % WHEEL == 1 and p % modulus == label
        factors.append(p)
    assert len(set(factors)) == WIDTH
    return tuple(factors)


def full_count(residue, tag=(1+pow(2, M, Q)) % Q):
    """Read the number of hits for the prize parameters using four short tables."""
    two_part = 2 if pow(tag, (Q-1)//2, Q) == 1 else 4
    orders = (two_part, 169, 367, 541)
    period = prod(orders)
    assert period > 1 << WIDTH and pow(tag, period, Q) == 1
    assert all(pow(tag, period//p, Q) != 1 for p in (2, 13, 367, 541))
    if pow(residue, period, Q) != 1:
        raise ValueError("residue outside the tag subgroup")
    count = 0
    for order in orders:
        step = period//order
        target = pow(residue, step, Q)
        root = pow(tag, step, Q)
        power = 1
        for digit in range(order):
            if power == target:
                break
            power = power*root % Q
        else:
            raise ValueError("invalid gcd residue")
        count += digit*step*pow(step, -1, order)
    count %= period
    if count > 1 << WIDTH:
        raise ValueError("count exceeds the family size")
    return count


def decode(residue, m, q, generator, width, scale=1):
    """Recover up to two distinct binary labels, or return None on invalid data."""
    modulus = q**3
    b = scale*pow(2, m, modulus) % modulus
    u = b+1
    c = (generator-1)//q
    assert generator == 1+q*c and c % q and 2*((1 << width)-1) < q
    tags = [pow(u, i, q) for i in range(3)]
    assert len(set(tags)) == 3 and u % q
    if residue % q not in tags:
        return None
    count = tags.index(residue % q)
    if count == 0:
        return [] if residue == 1 else None

    first_order = (residue-u**count)//q
    total = first_order*pow(c*b*u**(count-1), -1, q) % q
    if count == 1:
        labels = [total]
    else:
        baseline = u*u+q*c*b*u*total+q*q*c*c*b*u*comb(total, 2)
        difference = baseline-residue
        if difference % (q*q):
            return None
        pair = difference//(q*q)*pow(c*c*b, -1, q) % q
        discriminant = (total*total-4*pair) % q
        if pow(discriminant, (q-1)//2, q) != 1:
            return None
        root = int(fmpz(discriminant).sqrtmod(q))
        labels = sorted((total+sign*root)*pow(2, -1, q) % q for sign in (-1, 1))
    if labels[-1] >= 1 << width or sum(labels) != total:
        return None
    expected = prod(1+b*pow(generator, j, modulus) for j in labels)
    return labels if expected % modulus == residue else None


def order_gcd(m, factors, base):
    """Compute the order filter by exact quotients, only at toy size."""
    w = prod(factors)
    exponent = w << m
    assert 0 <= base and base % 2 == 0 and exponent <= 3_000_000
    if not base:
        return 1
    half_power = fmpz(base)**(exponent//2)
    a = half_power + 1
    assert a.gcd(w) == 1
    g = fmpz(1)
    for p in factors:
        denominator = fmpz(base)**(exponent//(2*p))+1
        series, remainder = divmod(a, denominator)
        assert not remainder
        if exponent < 25_000:
            direct = sum(fmpz(base)**(j*(exponent//p)) for j in range(p))
            assert (direct-series) % a == 0
        g *= p*p-(p-1)*series
    return int(a.gcd(w+(g << m)))


def reference(m, factors, base):
    """Check primality and each prime divisor of the required group order."""
    hits = []
    for label in range(1 << len(factors)):
        h = prod(p for i, p in enumerate(factors) if label >> i & 1)
        n = 1+(h << m)
        if not fmpz(n).is_prime() or base % n == 0:
            continue
        if all(pow(base, (n-1)//p, n) != 1 for p in (2, *factors) if (n-1) % p == 0):
            hits.append((label, n))
    return hits


def small_checks():
    trials = misses = squares = 0
    counts = set()
    for m, factors in [(4, (7,)), (6, (13,)), (6, (7, 13)), (8, (7, 13)), (10, (7,))]:
        primes = [1+(h << m) for h in divisors(factors) if fmpz(1+(h << m)).is_prime()]
        for x in range(24):
            base = 12*x*x
            hits = reference(m, factors, base)
            counts.add(len(hits))
            assert order_gcd(m, factors, base) == prod(n for _, n in hits)
            selected = {n for _, n in hits}
            misses += sum(base % n != 0 and n not in selected for n in primes)
            squares += sum(pow(base, prod(factors) << (m-1), n*n) == n*n-1 for _, n in hits)
            trials += 1
    assert counts == {0, 1, 2, 3} and misses and squares
    print("small gcds, omissions at nonzero bases, target squares in A", trials, misses, squares)

    # These controls use the same type of encoding with 1+6q instead of 1+q.
    m, q, factors = 4, 7, (43, 3907)
    assert factors[1] % q**3 == factors[0]**2 % q**3
    for x, expected in [(1, [0, 3]), (5, [0]), (17, [3])]:
        base = 12*x*x
        d = order_gcd(m, factors, base)
        truth = reference(m, factors, base)
        assert d == prod(n for _, n in truth)
        assert decode(d % q**3, m, q, factors[0], 2) == expected == [i for i, _ in truth]
        print("end to end, seed, gcd, residue, labels", x, d, d % q**3, expected)


def projected_checks(factors):
    rng = Random(391201)
    modulus = Q**3
    b = pow(2, M, modulus)
    assert fmpz(Q).is_prime() and modulus.bit_length() == 82
    top = (1 << WIDTH)-1
    sets = [[], [0], [top], [0, top], [top-1, top]] + [[1 << i] for i in range(WIDTH)]
    for _ in range(1000):
        sets.append(sorted(rng.sample(range(top+1), 2)))
    for labels in sets:
        h = [prod(p for i, p in enumerate(factors) if label >> i & 1) for label in labels]
        residue = prod(1+b*y for y in h) % modulus
        assert full_count(residue) == len(labels)
        assert decode(residue, M, Q, 1+Q, WIDTH) == labels
    assert decode(0, M, Q, 1+Q, WIDTH) is None
    assert decode((1+b)**2 % modulus, M, Q, 1+Q, WIDTH) is None
    print("planted checks, tags", len(sets), [pow(1+b, r, Q) for r in range(3)])
    counts = [0, 1, 2, 3, top, top+1] + [rng.randrange(top+2) for _ in range(256)]
    for count in counts:
        assert full_count(pow(1+b, count, Q)) == count
    print("synthetic count checks", len(counts))


def reduced_arguments(factors):
    """Evaluate the exact quotient formula mod Q^3 in two different ways."""
    k = Q**3
    period = Q*Q*(Q-1)
    w = prod(factors)
    shift = pow(2, M-1, period)
    for seed, wrong in ((1, 1), (3, 16)):
        base = 12*seed**2
        a = (1+pow(base, shift*w, k)) % k
        g = 1
        for p in factors:
            z = pow(base, shift*(w//p), k)
            assert (1+pow(z, p, k)) % k == a
            quotient = a*pow(z+1, -1, k) % k
            # The upper-right entry of [[-z,1],[0,1]]^p is the alternating sum.
            value, power = 0, 1
            for digit in bin(p)[2:]:
                value = value*(1+power) % k
                power = power*power % k
                if digit == "1":
                    value = (value+power) % k
                    power = -z*power % k
            assert value == quotient
            g = g*(p*p-(p-1)*quotient) % k
        second = (w+pow(2, M, k)*g) % k
        assert gcd(a, second) == wrong
        print("projected input seed, A, L, gcd of residues", seed, a, second, wrong)
    assert full_count(1) == 0 and decode(16, M, Q, 1+Q, WIDTH) is None
    assert 1 << WIDTH < 97_919_612 < Q-1
    assert pow(1+pow(2, M, Q), 97_919_612, Q) == 16


def screen_rows(left_factors, right_factors, primes):
    """Each row stores the surviving right products for one left product."""
    left = products(left_factors)
    right = products(right_factors)
    size = len(right)
    full = (1 << size)-1
    rows = [full]*len(left)
    counts = {}
    for p in primes:
        if p <= 11:
            continue
        buckets = [bytearray(size//8) for _ in range(p)]
        for i, h in enumerate(right):
            buckets[h % p][i//8] |= 1 << (i % 8)
        allowed = [full ^ int.from_bytes(b, "little") for b in buckets]
        target = -pow(2, -M, p)
        lookup = [full] + [allowed[target*pow(r, -1, p) % p] for r in range(1, p)]
        rows = [row & lookup[h % p] for row, h in zip(rows, left)]
        if p in (17, 97, 509, primes[-1]):
            counts[p] = sum(row.bit_count() for row in rows)
    return counts, rows


def screen(left_factors, right_factors, primes):
    counts, _ = screen_rows(left_factors, right_factors, primes)
    return counts


def screened_model(factors):
    primes = [p for p in range(2, 1620) if fmpz(p).is_prime()]
    counts = screen(factors[:13], factors[13:], primes)
    print("sieve", counts)
    assert counts == screen(factors[::2], factors[1::2], primes)
    assert counts == {17: 57_670_950, 97: 37_973_820, 509: 28_123_882, 1619: 23_816_454}
    survivors = counts[primes[-1]]
    local = prod(1-1/p for p in primes)
    rate = 1/((M+prod(factors).bit_length())*log(2)*local)
    mean = survivors*rate
    log_empty = survivors*log1p(-rate)
    odds = rate/(1-rate)
    one_two = exp(log_empty)*(survivors*odds+comb(survivors, 2)*odds**2)
    print("post-sieve rate, mean, nonempty, one or two", rate, mean, -expm1(log_empty), one_two)
    # The smallest possible product of distinct coincident primes bounds
    # the number of collisions and the greatest pair inflation at once.
    limit = prod(factors)//(WHEEL*Q)
    multiple = 1
    # Q divides every label difference and was removed in the limit above.
    inflation = Fraction(Q-1, Q-2)
    p = primes[-1]
    coincidences = 0
    while True:
        p += 2
        if not fmpz(p).is_prime():
            continue
        if multiple*p > limit:
            break
        multiple *= p
        assert p < Q
        inflation *= Fraction(p-1, p-2)
        coincidences += 1
    assert coincidences == 280 and inflation < Fraction(1115, 1000)
    conservative = Fraction(57_436, 10**12)
    assert conservative < rate
    pairs = inflation*survivors*(survivors-1)*conservative**2
    bound = (4*survivors*conservative-pairs)/6
    assert bound > Fraction(5642, 10_000)
    print("other coincidences, inflation, model lower bound", coincidences,
          float(inflation), float(bound))


def model(factors):
    w = prod(factors)
    upper = M+w.bit_length()
    assert w.bit_length() == 3225 and upper+128 == 332_196_169
    assert (1+pow(2, M, WHEEL)) % WHEEL == 1517 and gcd(1517, WHEEL) == 1
    assert gcd(*(p-1 for p in factors)) == WHEEL*Q
    # The bound with 45 slack bits also covers a prescribed seed mod Q^3.
    assert Q**3 < 1 << 82 and M > 124+WIDTH
    assert (1+(1 << 45))*(26*2**25+1) < 1 << (45+124-94)
    print("factor list SHA-256", sha256(b"".join(p.to_bytes(16, "big") for p in factors)).hexdigest())
    print("candidate log10 endpoints", M*log10(2), M*log10(2)+log10(w))
    survivors = 1 << WIDTH
    local = prod(1-1/p for p in (2, 3, 5, 7, 11))
    for bits in (M, M+w.bit_length()/2, upper):
        probability = 1/(bits*log(2)*local)
        log_empty = survivors*log1p(-probability)
        odds = probability/(1-probability)
        one_two = exp(log_empty)*(survivors*odds+comb(survivors, 2)*odds**2)
        print("iid bits, mean, probability nonempty, one or two",
              bits, survivors*probability, -expm1(log_empty), one_two)


def short_seed_bounds(factors):
    upper = M+prod(factors).bit_length()
    bits = (upper+3)//4 + 262_144
    pair_bits = (bits+1)//2
    assert bits == 83_311_155 and pair_bits == 41_655_578
    fourth_bits = pair_bits//2
    assert 4*fourth_bits == 2*pair_bits and upper+128-fourth_bits == 311_368_380
    # Short-interval character estimate with moment 2r = 1024.
    r = 512
    assert 2*bits <= 4*pair_bits < M and 1+10*pair_bits < 2**29
    assert 1024*(bits-162) > upper
    assert r**(2*r)+2*r < 1 << 9217
    exponent = (87+9217+162-2*bits)*1024+513*upper
    assert exponent < -185*1024**2
    assert Fraction(1, 2**159)+Fraction(1, 2**185) < Fraction(1, 2**158)
    error = (1 << 25)*sum(Fraction(1, p)+Fraction(1, 2**158) for p in factors)
    assert error < Fraction(1, 2**94)
    print("short seed bits, bound as fraction of 2^-94", bits, float(error*2**94))

    # A weighted count of pairs extends the estimate to an even shorter seed.
    epsilon = Fraction(1, 2**124)+Fraction(1, 2**158)
    root_bound = Fraction(1, 2**62)+Fraction(1, 2**96)
    assert root_bound**2 >= epsilon
    mean_divisors = 1+pair_bits*Fraction(693_148, 1_000_000)
    one_squared = 26*mean_divisors*root_bound
    assert one_squared < Fraction(1276, 10**8)**2
    assert 2**25*one_squared < Fraction(74, 1000)**2
    print("paired seed bits, squared failure bound per target", pair_bits, float(one_squared))
    assert (26*fourth_bits)**4*24*epsilon < Fraction(56, 100)**4
    assert (4*(fourth_bits+1)).bit_length() <= fourth_bits

    # Independent complete enumeration of short multiplicative subgroups.
    for n, p in ((113, 7), (449, 7), (3329, 13)):
        assert fmpz(n).is_prime() and (n-1) % p == 0
        for step in (1, 3, 11):
            count = sum(pow(12*(step*t)**2, (n-1)//p, n) == 1 for t in range(1, n))
            assert p*count == n-1
    # Check the distinct product estimate including ordered-pair collisions.
    limit = 128
    tau = [0]*(limit+1)
    for d in range(1, limit+1):
        for multiple in range(d, limit+1, d):
            tau[multiple] += 1
    n, p = 23_297, 7
    power = (n-1)//p
    for step in range(1, 10):
        scalar = 12*step**2
        bad = [t for t in range(1, limit+1) if pow(scalar*t*t, power, n) == 1]
        pair_products = {u*v for u in bad for v in bad}
        weight = sum(Fraction(1, tau[t]) for t in bad)
        assert weight**2 <= len(pair_products)
        assert all(pow(scalar*z, power, n) == 1 for z in pair_products)
        assert len(bad)**2 <= weight*sum(tau)
    assert 0 < len(pair_products) < len(bad)**2
    # Equal polynomial input residues mod 343, different exact signal.
    for x, expected in ((0, 1), (343, 17*113)):
        a = 12*x*x
        first = a**56+1
        selector = 49-6*(first//(a**8+1))
        second = 7+16*selector
        assert (first % 343, second % 343) == (1, 9)
        assert gcd(first, second) == order_gcd(4, (7,), a) == expected


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    ctx.threads = 1
    factors = family()
    model(factors)
    short_seed_bounds(factors)
    projected_checks(factors)
    reduced_arguments(factors)
    small_checks()
    screened_model(factors)
