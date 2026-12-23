"""Small exact checks for critical windows of the Gaussian product."""

from collections import Counter
from fractions import Fraction
from math import comb, gcd, isqrt, lcm


PERIODS = (1, 2, 3, 4, 5, 7, 8, 15, 16, 31, 32, 63)


def quadratic(c, v):
    return 8*v*v+c*v


def window(c, bound):
    return range(-((bound+c)//16), (bound-c)//16+1)


def fold(c, indices, period):
    bits = bytearray(period)
    for v in indices:
        bits[quadratic(c, v) % period] ^= 1
    return bits


def product(left, right):
    out = bytearray(len(left))
    for i, bit in enumerate(left):
        if bit:
            for j, other in enumerate(right):
                out[(i+j) % len(left)] ^= other
    return out


def complete_periods():
    for d in range(1, 65):
        first = fold(3, range(-d//2, -d//2+d), d)
        second = fold(5, range(41, 41+d), d)
        full = product(first, second)
        expected = bytearray(d)
        if d % 2:
            expected[(-17*pow(16, -1, d)) % d] = 1
        assert full == expected
        if d > 1:
            assert not full[((641-17)//16) % d]
    assert 127**2-128*11**2 == 641
    assert all(641 % p for p in range(2, isqrt(641)+1))
    assert positive_bit(641) == 1


def positive_bit(label):
    bit = 0
    for y in range(1, isqrt(label)//4+1, 2):
        rem = label-16*y*y
        x = isqrt(rem)
        if x % 2 and x*x == rem:
            bit ^= 1
    return bit


def labels(a, u):
    x = 2**a
    last = isqrt(x-2)//u
    return [(x-1)**2-x*(u*t)**2 for t in range(1, last+1, 2)]


def actual_windows():
    stats, errors = Counter(), Counter()
    for a in range(7, 14, 2):
        for u in (1, 3, 5, 7, 9, 11, 21, 35):
            batch = labels(a, u)
            if not batch:
                continue
            bound = isqrt(2*batch[0])
            target = (batch[0]-17)//16
            indices = [(value-17)//16 for value in batch]
            for c in (3, 5):
                span = window(c, bound)
                assert all(quadratic(c, v) <= target for v in span)
                assert quadratic(c, span.start-1) > target
                assert quadratic(c, span.stop) > target
            left = [quadratic(3, v) for v in window(3, bound)]
            right = {quadratic(5, v) for v in window(5, bound)}
            direct = [positive_bit(value) for value in batch]
            assert direct == [sum(j-v in right for v in left) % 2 for j in indices]
            stats["labels"] += len(batch)
            stats["batches"] += 1
            stats["odd roots"] += sum(direct) % 2
            for d in PERIODS:
                factors = []
                for c in (3, 5):
                    full = fold(c, window(c, bound), d)
                    assert full == fold(c, window(c, bound % (16*d)), d)
                    factors.append(full)
                tape = product(*factors)
                reduced = labels_at_residue(a, u % d, len(batch), d)
                assert reduced == [j % d for j in indices]
                seen = [tape[j] for j in reduced]
                errors[d] += (sum(seen)+sum(direct)) % 2
                for child in (0, 1):
                    address = [i for i in range(len(batch)) if i*(i+1)//2 % 2 == child]
                    if address:
                        stats["children"] += 1
                        stats["wrong children"] += sum(seen[i] ^ direct[i] for i in address) % 2
    assert all(errors[d] for d in PERIODS)
    print("Critical windows", dict(stats))
    print("Wrong roots by period", dict(errors))


def labels_at_residue(a, residue, count, period):
    x = 2**a
    start = ((x-1)**2-17)//16
    return [(start-(x//16)*(residue*t)**2) % period for t in range(1, 2*count, 2)]


def collisions():
    cells, examples = {}, {}
    for u in range(1, isqrt(2**15-2)+1, 2):
        batch = labels(15, u)
        if len(batch) not in (1, 2, 4) or gcd(2**15-1, u) != 1:
            continue
        bound = isqrt(2*batch[0])
        bit = sum(map(positive_bit, batch)) % 2
        for d in (2, 3, 5, 7):
            key = d, len(batch), u % d, bound % (16*d)
            other, old_bit = cells.setdefault(key, (u, bit))
            if bit != old_bit:
                examples.setdefault(d, (len(batch), other, u, old_bit, bit))
    assert examples
    print("Period to width, primitive draws and bits", examples)


def constants():
    a, wheel, seed = 166_096_417, 755_450, 82_292_722
    assert 4*(wheel-1)+82_292_744-a > -81_000_000
    assert 4*wheel+82_292_746-a+10+56+38 < -80_000_000
    for period, sieve, goal, ceiling in (
        (1_000_000, 2_000_000, 44_000, ".19"),
        (4_000_000, 1_000_000, 22_000, ".38"),
    ):
        step = period+2*sieve
        assert seed-step-1 > 76_000_000
        assert 80_000_000-3*step-14_000_000 >= 48_000_000
        assert 81_000_000+period+4 < 86_000_000
        assert (48_000_000-16_000_000)//2 == 16_000_000
        assert 6_900_000-period-4-2*sieve > 800_000
        log_loss = Fraction(2*period, 25*(2**25-1))
        assert 1/(1-log_loss) < Fraction("1.01")
        mass = Fraction(".3115")*(sieve-20)*Fraction(".6931")
        assert mass/(Fraction("9.638")*Fraction("1.01")) > goal
        assert Fraction(8192, goal) < Fraction(ceiling)
    false = Fraction(".0004")/1024
    single = Fraction(".87")/1024-8192*8191*Fraction("1.5e-12")
    assert single-3*false-Fraction(".00003715") > Fraction(".00071")


def combined_period():
    periods = [1]
    for n in range(1, 513):
        periods.append(lcm(periods[-1], n))
        assert (comb(n, n//2)*periods[(n+1)//2]) % periods[n] == 0
        assert periods[n] < 2**(2*n+20)
    assert 20*2**17+2**20+20 < 4_000_000


if __name__ == "__main__":
    constants()
    combined_period()
    complete_periods()
    actual_windows()
    collisions()
