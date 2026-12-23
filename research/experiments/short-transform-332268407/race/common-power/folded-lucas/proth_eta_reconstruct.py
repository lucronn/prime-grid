"""Read a sparse batch of harmonic detections from a canonical residue."""

from fractions import Fraction
from hashlib import sha256
from math import comb, factorial, gcd, prod
from struct import iter_unpack

from flint import fmpz

from proth_eta import EXPONENT
from proth_eta_band31 import DIGEST, FILE, LIVE, current_mask
from proth_eta_harmonic import BITS, RAW, refinement


def reconstruct(low, height, product_low=1):
    """Return the fraction or None for a trial height of 2^height - 1."""
    modulus = 1 << (2*height)
    x = (low-1)*pow(product_low, -2, modulus) % modulus
    if x == 0:
        return Fraction()
    midpoint = Fraction(2*x-1, 2*modulus)
    near = midpoint.limit_denominator((1 << height)-1)
    u = x*near.denominator - modulus*near.numerator
    if 0 < u < near.denominator and near.denominator % 2:
        return Fraction(u, near.denominator)
    return None


def verify(value, check, product, q):
    """Check using a separate reduction of the same canonical integer."""
    return ((check-1)*value.denominator - product**2*value.numerator) % q == 0


def hits(value, labels, m):
    """Return detected labels and their factors without factoring the denominator."""
    v = value.denominator
    if v == 1:
        return {}
    root = (-2-pow(2, -m, v))*pow(3, -1, v) % v
    found = {}
    for t in labels:
        part = gcd(v, root-t)
        if part > 1:
            found[t] = part
    assert prod(found.values()) == v
    return found


def fractions():
    tested = 0
    for height in range(1, 9):
        cap = 1 << height
        for v in range(1, cap, 2):
            for u in range(v):
                if gcd(u, v) == 1:
                    x = u*pow(v, -1, cap**2) % cap**2
                    assert reconstruct(1+x, height) == Fraction(u, v)
                    tested += 1
    for height in range(4, 129):
        cap = 1 << height
        first = Fraction(3*cap//4-1, cap-1)
        second = Fraction(cap//4-3, cap-3)
        determinant = first.numerator*second.denominator-second.numerator*first.denominator
        assert determinant == cap**2//2
    print("Bounded fractions and one-bit-short collisions", tested, 125)


def small():
    batches = repeated = detected = short = 0
    q = 2**192 - 2**64 - 1
    assert fmpz(q).is_prime()
    for a, b in ((3, 4), (4, 6), (5, 7)):
        y = 1 << b
        harmonic = sum((Fraction(1, i) for i in range(1, y+1)), Fraction())
        for m in (13, 19, 33, 79):
            for start in range(0, 512, 1 << a):
                labels = {}
                for t in range(start, start+(1 << a)):
                    n = 1+((2+3*t) << m)
                    if all(n % d for d in range(2, (1 << a)+1)):
                        labels[t] = n
                if not labels:
                    continue
                expected = {}
                for t, n in labels.items():
                    part = 1
                    for d in range((1 << a)+1, y+1):
                        if n % d == 0 and all(d % j for j in range(2, d)):
                            part *= d
                            repeated += n % (d*d) == 0
                    if part > 1:
                        expected[t] = part
                product = prod(labels.values())
                canonical = comb(product*product-1, y) % (product*product)
                value = Fraction(canonical-1, product*product)
                assert value.denominator == gcd(product, harmonic.denominator)
                height = value.denominator.bit_length()
                modulus = 1 << (2*height)
                data = canonical % modulus
                product_low = 1 if 2*height <= m else product % modulus
                answer = reconstruct(data, height, product_low)
                assert answer == value
                assert hits(answer, labels, m) == expected
                assert verify(answer, canonical % q, product % q, q)
                assert not verify(answer, (canonical+1) % q, product % q, q)
                detected += len(expected)
                batches += 1
                short += 2*height <= m
    assert repeated and detected and short
    print("Batches, product low word 1, hits, repeated prime occurrences",
          batches, short, detected, repeated)


def archived():
    raw = FILE.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    factors = {}
    for t, p in iter_unpack("<II", raw):
        factors.setdefault(t, []).append(p)
    layer = [fmpz(p) for values in factors.values() for p in values]
    assert len(layer) == 178_659
    while len(layer) > 1:
        pairs = [x*y for x, y in zip(layer[::2], layer[1::2])]
        layer = pairs + ([layer[-1]] if len(layer) % 2 else [])
    height = layer[0].bit_length()
    assert height == 5_448_732
    print("Entire archive denominator bits, packed bytes", height, (2*height+7)//8)

    trial = current_mask()
    clean = [t for t in range(4096) if trial[t//8] & (1 << (t % 8))][:64]
    assert len(clean) == 64 and not set(clean).intersection(factors)
    bad = sorted(factors, key=lambda t: (-len(factors[t]), t))[:64]
    labels = bad + clean
    # The archive supplies the missing prime list. Synthesize both oracle
    # replies from the local formula for this completed one-bit interval.
    residue = sum((Fraction(1, p) for t in bad for p in factors[t]), Fraction())
    assert 0 < residue < 1
    value = 1-residue
    height = value.denominator.bit_length()
    modulus = 1 << (2*height)
    assert 2*height < EXPONENT
    low = (1+value.numerator*pow(value.denominator, -1, modulus)) % modulus
    answer = reconstruct(low, height)
    assert answer == value
    assert hits(answer, labels, EXPONENT) == {t: prod(factors[t]) for t in bad}
    q = 2**192-2**64-1
    power = pow(2, EXPONENT, q)
    product = prod((1+(2+3*t)*power) % q for t in labels) % q
    check = (1+product**2*value.numerator*pow(value.denominator, -1, q)) % q
    assert verify(answer, check, product, q)
    assert not verify(Fraction(), check, product, q)
    print("Archive sample labels, primes, height, packed bytes", len(labels),
          sum(len(factors[t]) for t in bad), height, (2*height+7)//8)


def sizing():
    assert next(refinement()) == (31, 34)
    assert 288_000_000 < 332_192_805-BITS
    assert BITS > 7+32*64+103+68
    assert Fraction(8**64, factorial(64)) < Fraction(1, 2**103)
    assert RAW**2 * 6**2 * 4 < 2**100
    assert sum(Fraction(1, k*2**k) for k in range(1, 10)) > Fraction(69, 100)
    mu = RAW*Fraction(300, 31*69)
    risk = (240*mu+1)/(144_000_000-6*mu)**2
    assert 6*mu < 144_000_000 and risk < Fraction(4685, 10**9)
    print("Fresh first-stage packed bytes and overflow bound", 36_000_000, float(risk))
    excess = 32_000_000-6*LIVE
    exponent = Fraction(excess**2, 68*(6*LIVE+Fraction(excess, 3)))
    assert excess > 0 and exponent > 83
    print("Independent-prime model packed bytes and tail exponent", 8_000_000, float(exponent))
    assert ((2**192-193)//192) - 2**182 > 2**184
    assert 2*RAW*332_192_835+332_192_835 < 2**57
    assert (1 << 57)//182 < 1 << 50


if __name__ == "__main__":
    fractions()
    small()
    archived()
    sizing()
