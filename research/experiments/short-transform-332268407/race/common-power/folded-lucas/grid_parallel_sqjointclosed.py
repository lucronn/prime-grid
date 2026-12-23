"""A swap-closed substrip with a direct order certificate and a parity counterexample."""
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_circle_certified import verify
from grid_parallel_sqtheta import product

EXPONENT = 136_279_841
SCREEN = 4_000_000
PIVOTS = (4_000_037, 4_000_081)
D = prod(PIVOTS)**2
COEFFICIENTS = (135, 183, 189, 237, 357, 531, 999, 1095, 1281)


def norm_positions(generators):
    """All (j,v) with v positive and v^2 + 2j^2 = L^2."""
    length = 1
    states = [(1, 0)]
    for a, b in generators:
        p = a*a + 2*b*b
        assert p > 3 and fmpz(p).is_prime() and length % p
        length *= p
        real, imag = a*a - 2*b*b, 2*a*b
        choices = ((real, imag), (p, 0), (real, -imag))
        states = [(x*u - 2*y*w, x*w + y*u)
                  for x, y in states for u, w in choices]
    positions = sorted((y, x) if x > 0 else (-y, -x) for x, y in states)
    assert len(set(j for j, v in positions)) == 3**len(generators)
    assert all(v > 0 and v*v + 2*j*j == length*length for j, v in positions)
    assert [(j, v) for j, v in positions if j == 0] == [(0, length)]
    assert positions == [(-j, v) for j, v in reversed(positions)]
    return length, positions


def restricted_by_search(length, scale):
    """Independent direct scan of both signed coordinates on small strips."""
    total = 2 + (length*scale)**2
    out = []
    for j in range(-length, length + 1):
        n = total - (1 + scale*j)**2
        for k in range(-length, length + 1):
            y2 = n - (1 + scale*k)**2
            if y2 <= 0 or isqrt(y2)**2 != y2:
                continue
            y = isqrt(y2)
            assert k == -j and y % scale == 0
            out.append((j, y//scale))
    return out


def reduced():
    generators = ((3, 1), (3, 2), (1, 3))
    labels = primes = raw = closed = false = 0
    for size in range(1, len(generators) + 1):
        for subset in combinations(generators, size):
            length, positions = norm_positions(subset)
            direct = [(j, isqrt(length**2 - 2*j**2))
                      for j in range(-length, length + 1)
                      if length**2 > 2*j**2 and isqrt(length**2 - 2*j**2)**2 == length**2 - 2*j**2]
            assert direct == positions
            for u in (4, 8, 16, 32):
                p = 2**31 - 1
                if (u*length)**2 + 2*u*length + 1 >= p:
                    continue
                scale = p*u
                if size <= 2 and u == 4:
                    assert restricted_by_search(length, scale) == positions
                raw_group = 0
                for j, v in positions:
                    n = 2 + (scale*length)**2 - (1 + scale*j)**2
                    assert n == (1 - scale*j)**2 + (scale*v)**2
                    assert n % 24 == 17 and 1 < n < p**3
                    prime = bool(fmpz(n).is_prime())
                    assert verify(n, (p,), 3) == prime
                    marked = prod(e + 1 for _, e in fmpz(n).factor()) % 4 == 2
                    assert not prime or marked
                    raw_group ^= marked
                    raw += marked
                    primes += prime
                    labels += 1
                closed += 1
                false += raw_group == 0
    print("Reduced positions, raw marks, certified primes, odd restricted groups, even full groups",
          labels, raw, primes, closed, false)
    assert (labels, raw, primes, closed, false) == (198, 9, 7, 26, 17)


def count_pairs(width, base, positions):
    """Disjoint intervals for matching both million-digit ends simultaneously."""
    free = width - base.bit_length() - (3*D).bit_length()
    assert free == 8_418_140
    assert 1_000_000*arb(10).log() < 3_321_929*arb(2).log()
    assert gcd(10, 3*D) == 1
    assert 4*len(positions) < 1 << 17
    # One clear scale and one obstructed scale in each period. At most
    # four prefix ranges per j, and each boundary spoils only one pair.
    periods = free - 3_321_929
    boundaries = 3_321_929 + 17
    assert boundaries < periods - 1
    print("Free bits, matching pair exponent", free, periods - 1)


def make_scale(base, length, width, obstruct):
    """Select U in its size interval with the two prescribed modular conditions."""
    residue, period = 1, 3
    for q in PIVOTS:
        q2 = q*q
        value = 0
        if obstruct:
            root = int(fmpz(q - 1).sqrtmod(q))
            lift = (-(root*root + 1)//q)*pow(2*root, -1, q) % q
            root += q*lift
            assert (root*root + 1) % q2 == 0
            factor = (pow(2, EXPONENT, q2) - 1)*(length % q2) % q2
            value = (root*pow(factor, -1, q2) + q) % q2
        residue += period*((value - residue)*pow(period, -1, q2) % q2)
        period *= q2
    assert period == 3*D
    first = ((fmpz(1) << width) + base - 1)//base
    target = residue*pow(int(base % period), -1, period) % period
    k = first + (target - int(first % period)) % period
    u = k*base
    assert u.bit_length() == width + 1 and u % period == residue
    return u


def target():
    assert all(fmpz(q).is_prime() and q % 4 == 1 for q in PIVOTS)
    assert tuple(q for q in range(SCREEN + 1, PIVOTS[-1] + 1, 4)
                 if fmpz(q).is_prime()) == PIVOTS
    length, positions = norm_positions([(a, D) for a in COEFFICIENTS])
    assert length.bit_length() == 1589 and len(positions) == 19_683
    assert all(j % (3*D) == 0 and gcd(v, 3*D) == 1 for j, v in positions)
    length_bits = length.bit_length()
    width = 166_096_409 - EXPONENT - length_bits
    assert 2*(width + 1 + length_bits) + 2 < EXPONENT - 1
    lower = 2*(width + EXPONENT - 1 + length_bits - 1) - 2
    upper = 2*(width + 1 + EXPONENT + length_bits)
    assert 100_000_000*arb(10).log() < lower*arb(2).log()
    assert upper*arb(2).log() < 100_000_004*arb(10).log()

    v_product = product([fmpz(v) for j, v in positions if j >= 0])
    base = 4*(fmpz.primorial_ui(SCREEN)//3)*v_product
    assert base*3*D < fmpz(1) << width and gcd(int(base % (3*D)), 3*D) == 1
    print("Positions, L bits, U bits, base bits, binary bounds",
          len(positions), length_bits, width + 1, base.bit_length(), lower, upper)
    count_pairs(width, base, positions)
    for obstruct in (True, False):
        u = make_scale(base, length, width, obstruct)
        digest = sha256(int(u).to_bytes((u.bit_length() + 7)//8, "big")).hexdigest()
        expected = ("9917d3255ce06440b78fd9b4a4b13071a93941f63c3ee16a73d6eeb7061a5cff"
                    if obstruct else
                    "a530d8bdb1b5dcf53da7bac132ebccc8c0b4b6058350112b3c4413d8f960eda7")
        assert digest == expected
        for q in PIVOTS:
            q2 = q*q
            scale = (pow(2, EXPONENT, q2) - 1)*int(u % q2) % q2
            direct = [(pow(1 - scale*(j % q2), 2, q2)
                       + pow(scale*(v % q2), 2, q2)) % q2 for j, v in positions]
            assert len(set(direct)) == 1
            if obstruct:
                assert direct[0] and direct[0] % q == 0
            else:
                assert direct[0] == 1
            print("Obstructed, prime, common residue mod prime squared", obstruct, q, direct[0])
        print("U SHA256", digest)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    reduced()
    target()
    print("CPU seconds", process_time() - start)
