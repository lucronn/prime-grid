"""Hasse rank after the full cyclic multiplication, including mixed-bit witnesses."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, isqrt

import numpy as np
from flint import fmpz

from prime_norm_cyclic_guards import H, K, N
from prime_norm_cyclic_order import fold, pascal, support
from prime_norm_half_jump import rank
from primitive import divide, multiply, rotate


TURNS = 348_160
GUARD_BITS = 2*6_577_169+100
F8 = 0x139


def physical():
    delta = TURNS+1
    assert 172096+delta == 3*37*43*109
    assert (11+delta) % 5 and (172096+TURNS) % 11 == 0
    assert 2*TURNS+delta < 2**20
    assert 2**19 > TURNS and 3*TURNS+1-2**19 < 2**19
    assert N+2 < 8_931_617 and 749_831-(8_931_617-2**23)//6-1 >= 2
    # Normalized ratio g/R differs from turns/n by less than 2^-63 / 96.
    gap = F(TURNS, N)
    slack = F(1, 96*2**63)
    assert gap-slack > F(3, 2**15)
    assert (N+1)*(gap+slack) < TURNS+1
    assert F(1, 192)+(N-1)*(gap+slack) < TURNS
    assert F(1, 192)+(2*N+1)*(gap+slack)+F(2, 2**15) < 2*TURNS+1
    for b, exponent, bound, moving in ((127_000_000, 25_000_000, 63_500_000, False),
                                        (124_965_000, 27_950_000, 69_060_000, True)):
        low_bits = bound+2*(exponent+1)+(0 if moving else GUARD_BITS)
        offset_saving = bound-GUARD_BITS-2*(exponent+1)
        assert low_bits < b and offset_saving+25 > 42
        assert exponent-32 > (exponent+2)//2+26
        assert (H-25-bound)//exponent <= 10
        assert H*F(".69315") < 2**28
        modulus = b+GUARD_BITS+7
        # Interval in t of length X/2^40, numerator factor 96 > 64.
        main = H-40+6-2*(exponent+1)-modulus-28
        error = K-exponent+29
        assert modulus < H-40-2*(exponent+1) and main > error
        print("rank exponent, low bits, offset saving, AP bits, main, error, margin",
              exponent, low_bits, offset_saving, modulus, main, error, main-error)


def matrix_rank(bits, size, low):
    mask = (1 << low)-1
    return rank([(bits >> j) & mask for j in range(0, size, low)])


def small_cycles():
    selector, rem = divide((1 << 17)+1, F8)
    assert not rem
    stats = Counter()
    for size in (32, 64, 128, 256):
        width = 1 << ((size.bit_length()-1)//2)
        for step, clip in ((1, size-1), (3, size//2), (4, size//3)):
            u = support((i*(3*i-1)//2 for i in range(-20, 21) if i*(3*i-1)//2 <= clip), size)
            v = support((i*(8*i+3) for i in range(-10, 11) if i*(8*i+3) <= clip), size)
            base = fold(multiply(u, v), size)
            weights = support((i*step for i in range(10) if selector >> i & 1), size)
            word = fold(multiply(base, weights), size)
            double = base ^ rotate(base, 17*step, size)
            for a in range(1, size, 2):
                for shift in (0, 7, size-1):
                    def transform(tape):
                        return support((i*a+shift for i in range(size) if tape >> i & 1), size)
                    masked = transform(word)
                    direct = transform(double)
                    r = matrix_rank(masked, size, width)
                    transformed = pascal(masked, size)
                    assert matrix_rank(transformed, size, width) == r <= transformed.bit_count()
                    recombined = 0
                    for j in (0, 3, 4, 5, 8):
                        term = rotate(masked, j*step*a, size)
                        child = matrix_rank(term, size, width)
                        assert child <= 2*r
                        stats["strict increase"] += child > r
                        recombined ^= term
                    assert recombined == direct
                    assert matrix_rank(direct, size, width) <= 9*r
                    stats["transforms"] += 1
        for a in range(1, size, 2):
            for guard in (1, 5, 121):
                inverse = pow(a*guard, -1, size)
                shortest = min(min(h*inverse % size, -h*inverse % size)
                               for h in range(1, width+1))
                assert 0 < shortest <= size//width
                stats["approximations"] += 1
    assert stats["strict increase"]
    print("small cycles", dict(stats))


def reduced_basis(size, multiplier, p):
    """Gauss reduction in the toy with equal horizontal and vertical scales."""
    u, v = (size, 0), (multiplier*p % size, p)
    while True:
        if v[0]**2+v[1]**2 < u[0]**2+u[1]**2:
            u, v = v, u
        norm = u[0]**2+u[1]**2
        shift = (2*(u[0]*v[0]+u[1]*v[1])+norm)//(2*norm)
        if not shift:
            return u, v
        v = (v[0]-shift*u[0], v[1]-shift*u[1])


def lattice():
    stats = Counter()
    size, guard, side, threshold = 2048, 3, 1024, 4
    volume = side*side//size
    bound = side//(2*threshold)
    radius = side*8*threshold**2//volume
    for a in range(1, size, 2):
        multiplier = a*guard
        def coordinate(z):
            return (multiplier*z+size//2) % size-size//2
        primitive = [z for z in range(1, radius+1) if abs(coordinate(z)) <= radius
                     and gcd(z, coordinate(z), (coordinate(z)-multiplier*z)//size) == 1]
        stats["largest positive list"] = max(stats["largest positive list"], len(primitive))
        for p in (5, 7):
            u, v = reduced_basis(size, multiplier, p)
            assert abs(u[0]*v[1]-u[1]*v[0]) == p*size
            assert all(z % p == 0 and (x-multiplier*z) % size == 0 for x, z in (u, v))
            good = any(z % (p*p) and abs(coordinate(z)) <= bound for z in range(p, bound+1, p))
            candidates = [(u[0]*i+v[0]*j, u[1]*i+v[1]*j)
                          for i, j in product(range(-2, 3), repeat=2) if i or j]
            shortest = min(max(abs(x), abs(z)) for x, z in candidates)
            direct = min(max(abs(coordinate(z)), z) for z in range(p, bound+1, p))
            assert shortest == direct <= bound
            if not good:
                assert any(z % (p*p) == 0 for z in primitive)
                assert shortest < radius
                stats["exceptional"] += 1
            stats["panels"] += 1
    assert stats["exceptional"] == 146
    print("lattice", dict(stats))
    exponent, cut = 34_000_000, 116_000_000
    log_volume = cut-GUARD_BITS-24
    assert log_volume > 3*exponent+3
    # At most 2+4pi V rho² primitive vectors, each excludes at most four primes.
    assert (H-25)//(2*exponent) == 4
    bad_log = 4*exponent+6-log_volume+7
    main = H-40+6-2*(exponent+1)-(cut+GUARD_BITS+7)-28
    error = K-exponent+29
    assert bad_log < exponent-32 and main > error
    print("volume, bad prime log, main, error, margin", log_volume, bad_log, main, error, main-error)


def witnesses(size, cut, shift, step, c, low, high, guard, moved=False, spacing=1):
    """Find one certified scaled prime per prescribed low word."""
    p = 5
    unit = step*pow(c*(guard if moved else 1), -1, size) % size
    increment = spacing*step*p*(1 if moved else guard)
    digits = 2**cut
    assert (p-1)*increment < digits
    mod = digits*guard*p*p
    result = []
    for i in range(p):
        x = ((i*increment-shift)*pow(unit, -1, digits)) % digits
        # N(x+R) = 11 mod 121 and N(x) = 0 mod 25.
        x += digits*((11-31-96*(x+size))*pow(96*digits, -1, guard) % guard)
        x += digits*guard*((-31-96*x)*pow(96*digits*guard, -1, p*p) % (p*p))
        x += ((low-x+mod-1)//mod)*mod
        while x < high and not fmpz((96*x+31)//(p*p)).is_prime():
            x += mod
        assert x < high and (96*x+31) % (p*p) == 0
        result.append(x)
    return unit, increment, result


@lru_cache(maxsize=4)
def clipped_count(target, clip):
    """Enumerate only feasible pentagonal indices and test the other quadratic exactly."""
    if target < 0 or target > 2*clip:
        return 0
    lower, upper = max(0, target-clip), min(target, clip)
    start = max(0, isqrt(24*lower+1)//6-1)
    end = isqrt(24*upper+1)//6+2
    total = 0
    for left in range(start, end, 32_768):
        block = np.arange(left, min(left+32_768, end), dtype=np.int64)
        for j in (block, -block[block != 0]):
            values = j*(3*j-1)//2
            rem = target-values[(values >= lower) & (values <= upper)]
            # (16v+3)^2 = 32 rem + 9; choose the unique admissible sign.
            squares = 32*rem+9
            roots = np.sqrt(squares).astype(np.int64)
            valid = (roots*roots == squares) & ((roots % 16 == 3) | (roots % 16 == 13))
            total += int(np.count_nonzero(valid))
    return total


def check_minor(size, cut, stride, clip, unit, shift, increment, c, diagonal, early):
    stats = Counter()
    ages = range(5) if early else (0, 17)
    p, guard = 5, 121
    for i, j in product(range(p), repeat=2):
        t = diagonal[j]
        q, rem = divmod(96*t+31, p*p)
        assert not rem and q != p and fmpz(q).is_prime()
        assert (unit*t+shift) % (1 << cut) == j*increment
        delta = c*guard*p*(i-j)
        z = t+delta
        assert (unit*z+shift) % size == (unit*t+shift) % size+(i-j)*increment
        assert (96*(z+size)+31) % guard == 11
        assert 0 < z <= clip and (z < stride if early else z < 17*stride)
        counts = []
        for age in ages:
            degree = z-age*stride
            count = sum(clipped_count(y, clip) for y in range(degree % size, 2*clip+1, size))
            assert count == (age == 0 and i == j)
            counts.append(count)
            stats["entries"] += 1
        # Independent tau(N)/2 parity at the unwrapped central degree.
        factors = fmpz(96*z+31).factor()
        divisors = 1
        for _, power in factors:
            divisors *= power+1
        assert divisors//2 % 2 == (i == j)
        if i != j:
            assert (96*z+31) % p == 0 and (96*z+31) % (p*p) != 0
            unprotected = t+c*guard*(i-j)
            stats["lost p"] += clipped_count(unprotected, clip) % 2
        if early:
            # Shift a mask with first live age two back by exactly that amount.
            original_shift = (shift-2*unit*stride) % size
            mixed = (unit*t+shift) % size+(i-j)*increment
            moved = (pow(unit, -1, size)*(mixed-original_shift)) % size
            degrees = [(moved-jj*stride) % size for jj in (2, 3, 4)]
            assert sum(clipped_count(d, clip) for d in degrees) % 2 == (i == j)
            assert sum(counts[:3]) % 2 == (i == j)
    print("early" if early else "terminal", diagonal, dict(stats))
    return stats


def panels():
    shift = 1_234_567
    size, cut, stride, clip = 2**39, 17, 21_144_454_276, 306_594_587_098
    assert stride % 121 == 0 and (96*(clip+size)+31) % 121 == 11
    original = [238620988339, 238065934114, 240682822289, 238938289664, 241555177839]
    unit, inc, other = witnesses(size, cut, shift, 17, 59,
                                 200_000_000_000, 290_000_000_000, 121)
    assert unit == 531120023587 and inc == 10285
    stats = check_minor(size, cut, stride, clip, unit, shift, inc, 59, original, False)
    stats.update(check_minor(size, cut, stride, clip, unit, shift, inc, 59, other, False))
    size, cut = 2**35, 13
    stride = 121*(size//(6*121))
    clip = 5*stride//2
    for moved in (False, True):
        unit, inc, diagonal = witnesses(size, cut, shift, 3, 7,
                                        stride//4, stride//2, 121, moved)
        stats.update(check_minor(size, cut, stride, clip, unit, shift, inc, 7, diagonal, True))
    assert stats["lost p"] > 0
    print("all panels", dict(stats))


if __name__ == "__main__":
    physical()
    lattice()
    small_cycles()
    panels()
