"""Screen whole batches with one prime factor of a composite certified step."""
from fractions import Fraction
from math import gcd, isqrt, lcm, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_circle_certified import discriminant_allows_prime
from grid_radial_order_tree import BITS, HEIGHT, LEAVES, complements, power_budget, schedule
from grid_radial_step import FILE, SIZE, SIZES, check


def signed(labels, q, r, k, wheel, base):
    """Return both signed products and an intermediate for the final certificate."""
    modulus = prod(labels)
    v = pow(fmpz(base), k*wheel, modulus)
    x = pow(v, q//r, modulus)
    y = pow(x, r, modulus)
    positive = (y-1).gcd(modulus)//(x-1).gcd(modulus)
    negative = (y+1).gcd(modulus)//(x+1).gcd(modulus)
    return positive, negative, v


def unsigned(labels, q, r, k, wheel, base):
    modulus = prod(labels)
    x = pow(fmpz(base), 2*k*wheel*(q//r), modulus)
    return (pow(x, r, modulus)-1).gcd(modulus)//(x-1).gcd(modulus)


def separate(labels, q, r, k, wheel, base):
    exponent = 2*k*wheel*(q//r)
    hits = []
    for n in labels:
        x = pow(fmpz(base), exponent, n)
        if pow(x, r, n) == 1 and (x-1).gcd(n) == 1:
            hits.append(n)
    return hits


def trace(modulus, r):
    """Literal fixed points of z -> z + z^r - 1, on tiny moduli only."""
    target = 1 % modulus
    return sum(pow(z, r, modulus) == target for z in range(modulus))


def certify(n, factors, v):
    """The inputs are distinct pre-certified primes and a proposed residue."""
    q = prod(factors)
    k, remainder = divmod(n-1, q)
    if remainder or not 1 < n < q**3 or not discriminant_allows_prime(k, q):
        return False
    witness = pow(int(v % n), 2, n)
    values = complements(witness, factors, n, 4, 6)
    first = next(values)
    if pow(first, factors[0], n) != 1:
        return False
    differences = first-1
    for value in values:
        differences = differences*(value-1) % n
    return gcd(differences, n) == 1


def batches(factors, multipliers, scales):
    q = prod(factors)
    r = factors[0]
    wheel = lcm(*scales)
    assert len(set(scales)) == len(scales) and gcd(q, wheel) == 1
    for i, k in enumerate(multipliers):
        assert gcd(k, q) == 1
        base = multipliers[(i+1) % len(multipliers)]
        labels = [fmpz(1+2*q*k*a) for a in scales]
        assert base < min(labels) and max(labels) < q**3
        yield labels, q, r, k, wheel, base


def extract(row, method):
    labels = row[0]
    if method is separate:
        return separate(*row)
    if method is signed:
        positive, negative, _ = signed(*row)
        product = positive*negative
    else:
        product = unsigned(*row)
    return [n for n in labels if product % n == 0]


def compare(factors, multipliers, scales):
    rows = list(batches(factors, multipliers, scales))
    expected = []
    positive_hits = negative_hits = 0
    for row in rows:
        labels, q, r, k, wheel, base = row
        positive, negative, v = signed(*row)
        # Direct Fermat failures establish the other labels are composite.
        hits = [n for n in labels if pow(2, int(n-1), int(n)) == 1]
        assert positive*negative == prod(hits)
        assert all(certify(int(n), factors, v) for n in hits)
        for n in hits:
            assert v % n == pow(base, k*wheel, int(n))
            sign = pow(base, q*k*wheel, int(n))
            assert (positive % n == 0) == (sign == 1)
            assert (negative % n == 0) == (sign == n-1)
        positive_hits += sum(positive % n == 0 for n in hits)
        negative_hits += sum(negative % n == 0 for n in hits)
        expected.append(hits)

    print("Factors, batches, labels, largest product bits, positive and negative hits",
          len(factors), len(rows), len(rows)*len(scales),
          max(prod(row[0]).bit_length() for row in rows), positive_hits, negative_hits)
    for method in (signed, unsigned, separate):
        times = []
        for _ in range(5):
            start = process_time()
            actual = [extract(row, method) for row in rows]
            times.append(process_time()-start)
            assert actual == expected
        print(method.__name__, "median CPU ms", round(1000*median(times), 4))


def trace_controls():
    cases = 0
    for r, q, labels in ((5, 15, [31, 61, 121]), (7, 35, [71, 141])):
        for mask in range(1 << len(labels)):
            chosen = [n for i, n in enumerate(labels) if mask & (1 << i)]
            modulus = prod(chosen)
            count = trace(modulus, r)
            factors = [int(p) for p, e in fmpz(modulus).factor() if p % r == 1]
            assert count == r**len(factors)
            assert (count % r == 0) == bool(factors)
            assert all(n % q == 1 for n in chosen)
            cases += 1
    # Distinct labels may share factors. Both numbers below contain 11.
    assert trace(121*451, 5) == 5**2  # 451 = 11 * 41
    plus, minus, _ = signed([fmpz(121)], 15, 5, 1, 4, 2)
    assert plus*minus == 11 and trace(121, 5) == 5
    plus, minus, _ = signed([fmpz(31)], 15, 5, 1, 4, 5)
    assert plus*minus == 1 and trace(31, 5) == 5
    print("Literal trace subsets, plus shared-factor and two exception checks", cases)
    pair = ([fmpz(71), fmpz(141)], 35, 7, 1, 2, 2)
    start = process_time()
    for _ in range(10):
        assert trace(71*141, 7) == 7
    trace_ms = 100*(process_time()-start)
    start = process_time()
    for _ in range(1000):
        assert extract(pair, signed) == [71]
    print("Pair mean CPU ms, trace and signed", trace_ms, process_time()-start)


def progression_controls():
    # Complete residue progression modulo 35 conditioned on k = 0 mod 3.
    q, r, wheel = 35, 7, 12
    candidates = [3+3*j for j in range(q)]
    choices = [k for k in candidates if gcd(k, q) == 1]
    assert len(choices) == 24
    trials = exceptions = misses = 0
    for k in choices:
        labels = [fmpz(1+2*q*k*a) for a in (1, 2, 3, 4)]
        assert all(n < q**3 and n % 3 for n in labels)
        for base in choices:
            pos, neg, _ = signed(labels, q, r, k, wheel, base)
            assert pos*neg == unsigned(labels, q, r, k, wheel, base)
            for n in labels:
                part = gcd(int(n), int(pos*neg))
                if n.is_prime():
                    bad = pow(base, int((n-1)//r), int(n)) == 1
                    assert part == (1 if bad else n)
                    misses += bad
                elif part > 1:
                    assert any(n % t == 0 for t in range(1+r, isqrt(n)+1, r))
                    exceptions += 1
                trials += 1
    print("Progression label/base checks, composite contributions, prime misses",
          trials, exceptions, misses)


def bounds():
    positions = 62*920_562
    r_min = 2**(BITS-1)
    length_bits = HEIGHT-44-BITS*LEAVES+6-94_026
    assert length_bits > 221_149_900
    assert HEIGHT//2+29-length_bits < -55_000_000
    inflation = Fraction(r_min, r_min-LEAVES)
    # log(2) < 7/10. The two terms involving the progression length are tiny.
    composite = inflation*(2+Fraction(7*(HEIGHT//2), 10))/r_min
    one_miss = inflation*(1+Fraction(1, 2**32))/r_min
    assert positions*composite < Fraction(1, 2**458)
    assert positions*LEAVES*one_miss < Fraction(1, 2**467)
    assert positions*(composite+LEAVES*one_miss) < Fraction(1, 2**458)
    sq, mul, _, _ = schedule(4, 6)
    initial = power_budget([HEIGHT-(BITS-1)*LEAVES], 6)
    print("Completion length exceeds 2^", length_bits,
          "remaining certificate products including one square", sq+mul-sum(initial)+1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    bounds()
    trace_controls()
    progression_controls()
    compare((859, 919), range(18, 80), range(1, 13))
    with FILE.open("rb") as stream:
        records = [stream.read(SIZE) for _ in range(2)]
    # Verify the two initial primes directly, then replay their saved chains.
    seeds = {int.from_bytes(record[1:1+SIZES[0]], "big") for record in records}
    assert all(fmpz(n).is_prime() for n in seeds)
    primes = tuple(int(check(record, seeds)) for record in records)
    assert len(set(primes)) == 2
    compare(primes, (116, 117), range(1, 9))
