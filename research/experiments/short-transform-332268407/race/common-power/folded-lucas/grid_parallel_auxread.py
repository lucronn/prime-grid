"""Exact dyadic readout of the two aggregate divisor coefficients."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx
from grid_strip_holdout import small_primes

M = 160_044_210
BOUND = 856
ROOT_MOD = (1 << 67)+3


def chi(n):
    assert gcd(n, 6) == 1
    return 1 if n % 12 in (1, 11) else -1


def valuation(n):
    assert n
    return (n & -n).bit_length()-1


def parameters(h, jbits):
    # Enough spacing for all elementary symmetric functions and for rounding J.
    d = 2*jbits*h
    b = max((2*jbits+1)*h, d+2*jbits+3+(h-1).bit_length())
    b = 8*((b+7)//8)
    return b, d+(b+1)*h+4


def full_size():
    ell = 3_026_094
    s = 110_730_960
    assert 2*(M-s)+4*ell+74 < s-6
    assert M-s+2*ell+66 < s-6
    assert 694_031_743*332_192_871 < 1 << 58
    b, precision = parameters(BOUND, 33)
    assert b == 57_352 and precision < M-1-s-58
    assert fmpz(ROOT_MOD).is_prime()
    omitted = 34*(1 << 34)//332_192_810
    print("Tag exponent, output bits, locator capacity, divisor count log floor",
          b, precision, BOUND, 694_031_743-omitted)


def divisors(n):
    for d in range(1, isqrt(n)+1):
        if n % d == 0:
            yield d
            if d*d != n:
                yield n//d


def brute(n, delta):
    """Compute both numbers via ordinary positive integer loops, no factors."""
    base = sum(chi(d)*d for d in divisors(n))
    total = 0
    for c in divisors(n):
        unitary = sum(gcd(a, c//a) == 1 for a in divisors(c))
        assert unitary & (unitary-1) == 0
        total += delta**(unitary.bit_length()-1)*sum(chi(d)*d for d in divisors(n//c))
    return base, total


def local(factors, delta):
    """Independent implementation given the factorization, for validation."""
    base = value = 1
    for q, e in factors.items():
        z = chi(q)*q
        series, previous = 1, 0
        for _ in range(e):
            previous += series
            series = z*series+1
        base *= series
        value *= series+delta*previous
    return base, value


def read(base, total, bits):
    v, w = valuation(base), valuation(total)
    modulus = 1 << bits
    return v-w, ((total >> w)*pow(base >> v, -1, modulus)) % modulus


def small_aggregate():
    labels = [1+16*j*j for j in (1, 5, 7, 11, 13)]
    primes = [n for n in labels if fmpz(n).is_prime()]
    assert primes == [17, 401]
    delta = -8
    start = process_time()
    checked = 0
    for size in range(1, 5):
        for ns in combinations(labels, size):
            n = prod(ns)
            if n > 20_000_000_000:
                continue
            base, total = brute(n, delta)
            assert valuation(base)-valuation(total) == sum(p in primes for p in ns)
            checked += 1
    n = prod(labels[i] for i in (0, 1, 2, 4))
    assert n == 17*401*5**2*157*541
    aggregate = brute(n, delta)
    assert aggregate == local(Counter([17,401,5,5,157,541]), delta)
    print("Direct subsets, repeated-factor product, F, U, CPU",
          checked, n, *aggregate, round(process_time()-start, 4))


def singletons():
    # m=92, L=1 keep the shape and allow inspection of all residual factors.
    m = 92
    R = 1 << m
    C = R*(1+144*R)
    small = tuple(small_primes(1000))
    prime, composite = [], []
    for j in range(289, 2200):
        if gcd(j, 6) != 1:
            continue
        n = left = 1+C*j*j
        factors = Counter()
        for p in small:
            while left % p == 0:
                left //= p
                factors[p] += 1
        if left > 1 and not fmpz(left).is_prime():
            continue
        if left > 1:
            factors[left] += 1
        actual = bool(fmpz(n).is_prime())
        assert actual == (pow(3, n//2, n) == n-1)
        if actual:
            prime.append((j, factors))
        else:
            composite.append((j, factors))
    assert len(prime) >= 8 and len(composite) >= 20
    rng = Random(856)
    for h in range(9):
        for _ in range(12):
            selected = rng.sample(prime, h)
            mixed = selected+rng.sample(composite, 20)
            factors = sum((f for j, f in mixed), Counter())
            for q, e in factors.items():
                if q < R*R:
                    assert valuation(sum((q*chi(q))**i for i in range(e+1))) <= m-1-35
            base, total = local(factors, -(R//2))
            count, word = read(base, total, 35)
            assert count == h
            assert word == prod(2+pow(j*j, -1, 2**35)
                                for j, f in selected) % (2**35)
            if h == 1:
                square = pow(word-2, -1, 2**35)
                assert lift_root(square, 35) == selected[0][0]
    print("Reduced primes/composites, batches through eight hits",
          len(prime), len(composite), 9*12)


def lift_root(square, bits):
    roots = [1]
    for k in range(1, bits):
        roots = [a for x in roots for a in (x, x+(1 << k))
                 if (a*a-square) % (1 << (k+1)) == 0]
    return min(roots)


def recover(h, b, precision, jbits, word):
    if not h:
        return []
    # The top bits determine the reduced denominator of the rational value.
    upper = 2*jbits*h
    use = 2*upper+4
    top = int(word >> (precision-use))
    d = Fraction(top, 1 << use).limit_denominator(1 << upper).denominator
    mask = (fmpz(1) << precision)-1
    numerator = (word*d) & mask
    jproduct = ((fmpz(d) << (b*h))+(numerator >> 1))//numerator
    assert 0 < jproduct < 1 << upper
    packed = (jproduct*word) & mask
    assert packed.bit_length() <= (h+1)*b
    # Peel the base-2^b digits and solve a degree-h polynomial over a small field.
    stride = b//8
    raw = int(packed).to_bytes((h+1)*stride, "little")
    coeffs = [int.from_bytes(raw[i:i+stride], "little") % ROOT_MOD
              for i in range(0, len(raw), stride)]
    assert coeffs[-1] == 1
    roots = fmpz_mod_poly_ctx(ROOT_MOD)(coeffs).roots()
    assert len(roots) == h
    found = []
    for root, mult in roots:
        odd = ROOT_MOD-int(root)
        j = isqrt(odd//2)
        assert mult == 1 and 1+2*j*j == odd and j < 1 << jbits
        found.append(j)
    assert prod(j*j for j in found) == jproduct
    return sorted(found)


def decoder_tests():
    # Exact count and simultaneous read from bona fide small grid primes.
    m = 320
    b, precision = parameters(2, 11)
    R = 1 << m
    C = R*(1+144*R)
    hits = []
    for j in range(289, 1 << 11):
        if gcd(j, 6) == 1 and pow(3, (C*j*j)//2, 1+C*j*j) == C*j*j:
            hits.append(j)
            if len(hits) == 2:
                break
    assert len(hits) == 2 and (hits[0]**2 > 576)
    assert all(fmpz(1+C*j*j).is_prime() for j in hits)
    # Add a known composite from the very same reduced grid.
    for j in range(289, 1 << 11):
        if gcd(j, 6) != 1:
            continue
        n = 1+C*j*j
        for q in (5, 7, 11, 13, 17, 19, 23, 29, 31):
            if n % q == 0 and fmpz(n//q).is_probable_prime():
                # Only use the cofactor as a known product if rigorously proved.
                if not fmpz(n//q).is_prime():
                    continue
                factors = Counter([q, n//q]+[1+C*t*t for t in hits])
                base, total = local(factors, -(R//2)*(1+(1 << b)))
                count, word = read(base, total, precision)
                assert count == 2
                assert recover(count, b, precision, 11, fmpz(word)) == hits
                print("Two true simultaneous hits, composite, bits", hits, j, precision)
                return
    raise AssertionError("No composite control")


def planted_word(selected):
    b, precision = parameters(BOUND, 33)
    values = [(fmpz(1) << b)+(1+2*j*j) for j in selected]
    while len(values) > 1:
        pairs = [values[i]*values[i+1] for i in range(0, len(values)-1, 2)]
        values = pairs+([values[-1]] if len(values) % 2 else [])
    num = values[0]
    den = fmpz(prod(j*j for j in selected))
    modulus = fmpz(1) << precision
    high = ((-num % den)*pow(modulus, -1, den)) % den
    return (num+(high << precision))//den, den.gcd(num)


def planted():
    # Test reduced denominators at fixed precision, including the largest label.
    b, precision = parameters(BOUND, 33)
    edge = [289, 295, 301, 8_589_934_579]
    for h, common in enumerate((1, 59, 59**2, 59**2), 1):
        word, cancelled = planted_word(edge[:h])
        assert cancelled == common
        assert recover(h, b, precision, 33, word) == edge[:h]
    # This validates only the decoder at its output capacity, with planted hits.
    rng = Random(160_044_210)
    primes = [p for p in small_primes(65536) if p >= 17]
    selected = set()
    while len(selected) < BOUND:
        d = rng.choice((1, 5, 7, 11, 13))
        j = d*rng.choice(primes)*rng.choice(primes)
        if j < 1 << 33:
            selected.add(j)
    start = process_time()
    word, _ = planted_word(selected)
    print("Planted h, bits, elapsed to construct", BOUND, precision, round(process_time()-start, 3))
    start = process_time()
    assert recover(BOUND, b, precision, 33, word) == sorted(selected)
    print("All planted labels recovered. Decoder CPU", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    full_size()
    small_aggregate()
    singletons()
    decoder_tests()
    planted()
