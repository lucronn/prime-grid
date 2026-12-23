"""Count all selected prime labels from roots of one polynomial modulo P squared."""
from fractions import Fraction
from math import comb, prod
from random import Random

from flint import fmpz

from proth_divisor_order import M, Q, WIDTH, decode, family, full_count
from suffix import schedule

EXACT = schedule(M, 3225).order_bits


def literal_count(p, s):
    """Exhaust all residues at small moduli only."""
    modulus = p*p
    degree = 1 << (s-1)
    return sum(x*(pow(x, degree, modulus)+1)**2 % modulus == 0
               for x in range(modulus))


def local_count(p, s):
    count = 1
    for prime, e in fmpz(p).factor():
        r = int(prime)
        if r % (1 << s) == 1:
            count *= 1+(r**e << (s-1))
    return count


def decode_count(residue, s):
    """Read the prime count and, for zero to two hits, their positions."""
    modulus = Q**3
    k = pow(2, s-1, modulus)
    unit = (1+k*(1+pow(2, M, Q))) % Q
    size = full_count(residue, unit)
    if size > 2:
        return size, None
    factor = pow(1+k, -1, modulus)
    normalized = residue*pow(factor, size, modulus) % modulus
    labels = decode(normalized, M, Q, 1+Q, WIDTH, scale=k*factor)
    if labels is None or len(labels) != size:
        raise ValueError("invalid root count residue")
    return size, labels


def small_checks():
    tests = 0
    for p in range(3, 112, 2):
        for s in range(1, 7):
            assert literal_count(p, s) == local_count(p, s)
            tests += 1
    print("Complete root enumerations:", tests)
    tests = hits = 0
    for m in range(4, 20, 2):
        for h in range(1, min(1 << m, 500), 6):
            n = 1+(h << m)
            prime = pow(3, (n-1)//2, n) == n-1
            assert local_count(n, m) == 1 + (n << (m-1))*prime
            tests += 1
            hits += prime
    print("Proth controls, hits:", tests, hits)
    # At 65 both factors qualify at s=2 and neither does at s=3.
    assert literal_count(65, 2) == (1+2*5)*(1+2*13)
    assert literal_count(65, 3) == 1


def planted_checks():
    factors = family()
    rng = Random(8337)
    modulus = Q**3
    top = (1 << WIDTH)-1
    sets = [[], [0], [top], [0, top], [top-1, top]]
    for size in (1, 2):
        sets.extend(sorted(rng.sample(range(1 << WIDTH), size)) for _ in range(256))
    cases = [0, 1, 2, 3, top, top+1]
    cases.extend(rng.randrange(top+2) for _ in range(100))
    for s in (64, 96, EXACT):
        k = pow(2, s-1, modulus)
        b = pow(2, M, modulus)
        unit = (1+k*(1+b)) % Q
        for labels in sets:
            residue = 1
            for label in labels:
                h = prod(p for i, p in enumerate(factors) if label & (1 << i))
                residue = residue*(1+k*(1+b*h)) % modulus
            assert decode_count(residue, s) == (len(labels), labels)
        for size in cases:
            assert full_count(pow(unit, size, Q), unit) == size
        print("Depth, tag, positions and counts:", s, unit, len(sets), len(cases))


def risk():
    assert EXACT == 83_232_337 and M % 3 == 2
    # T < 2^(166098021-s) for the wheel sum. ln(2) < 0.694,
    # ln(1155) < 7.1, exp(1/12) < 1.087.
    for s in (64, 96):
        log_t = (166_098_021-s)*Fraction(694, 1000)
        wheel = Fraction(81, 10)+Fraction(480, 1155)*(1+log_t)
        bound = (Fraction(1087, 1000)*wheel+432)/(1 << (s-WIDTH))
        print("Full-family conditional bound:", s, float(bound))
    assert 7**16 < 13*6**16


def product_residue(size):
    """Initial segment of the actual label product modulo Q cubed."""
    modulus = Q**3
    b = pow(2, M, modulus)
    y = b*pow(1+b, -1, modulus) % modulus
    total = comb(size, 2)
    squares = (size-1)*size*(2*size-1)//6
    cross = (total**2-squares)//2
    second = y*comb(size, 3) + y*y*cross
    return pow(1+b, size, modulus)*(1+Q*y*total+Q*Q*second) % modulus


def residue_checks():
    """Make short inputs with the same available residues and different outputs."""
    modulus = Q**3
    wheel = 1155
    count = 1 << WIDTH
    b = pow(2, M, modulus)
    prefix = 1
    for j in range(512):
        prefix = prefix*(1+b*pow(1+Q, j, modulus)) % modulus
        assert product_residue(j+1) == prefix
    residue = product_residue(count)
    reduced_square = residue*residue % modulus
    assert reduced_square % 2 and reduced_square < 1 << 96
    print("Product and square modulo Q cubed:", residue, reduced_square)

    span = 4*wheel*modulus
    wheel_residue = pow(1517, count, wheel)
    adjustment = span+1
    assert adjustment < 1 << 96 and adjustment % 8 == 5
    for labels in ([], [0], [1], [1, count-1], [count-2, count-1]):
        roots = 1
        primes = []
        for j in labels:
            target = (1+b*pow(1+Q, j, modulus)) % modulus
            step = 1 << 96
            p = 1+step*((target-1)*pow(step, -1, modulus) % modulus)
            while not fmpz(p).is_prime():
                p += step*modulus
            assert p % Q and p > step and p not in primes
            primes.append(p)
            roots = roots*(1+(p << 95)) % modulus
        large = prod(primes)
        small = 1+4*((wheel_residue*pow(large, -1, wheel)-1)*pow(4, -1, wheel) % wheel)
        small += 4*wheel*((residue*pow(large, -1, modulus)-small)
                        *pow(4*wheel, -1, modulus) % modulus)
        assert small < 1 << 96 and small % 4 == 1
        assert (small*large-residue) % modulus == 0
        assert (small*large-wheel_residue) % wheel == 0
        assert local_count(small, 96) == 1
        assert decode_count(roots, 96) == (len(labels), labels)
        print("Same residues, decoded labels:", labels, roots)


if __name__ == "__main__":
    small_checks()
    planted_checks()
    risk()
    residue_checks()
