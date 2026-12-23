"""Finite binary sections of the full high-word coefficient, after summation."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import isqrt

from flint import arb, ctx

from quadratic_line_radius_bilateral import address
from quadratic_line_radius_euler_sources import indices, mult
from quadratic_line_radius_moments import LEVEL
from quadratic_line_radius_rotation import reference
from smooth import row_rank


def production():
    m, h, b, seed = 2_000_000, 800_000, 58_100_000, 82_292_722
    with ctx.workprec(160):
        log_two = arb(2).log()
        left, right = arb(2**24), arb(2**28)
        available = ((right-left)/4-arb("2.072")*(left.sqrt()+right.sqrt()))/right.log()
        assert available > 3_200_000 > m
        single = arb("7.696031554")/(arb(".31161166")*(LEVEL-20)*log_two)+arb(2)**-600
        assert single < arb("8.67e-7")
        for mean in (arb(".5"), arb(".87")):
            density = (mean/1024-512*single)/7680
            assert density > arb(2)**-28
            print("Mean, late slope minimum density", mean.str(5), density.str(12))
        assert seed-2*LEVEL-50 > 600
        row_slack = b-28*m
        seed_slack = seed-b-1-28*h
        assert row_slack-m >= 100_000 and seed_slack > 1_000_000
        frac = arb(h)/m
        entropy = -(frac*frac.log()+(1-frac)*(1-frac).log())/log_two
        total = entropy*m-arb(m+1).log()/log_two
        base = arb(2).exp()*h*(m-h)/1000**2
        volume = (arb(1000).log()+1000*base.log())/log_two
        assert base < arb(2)**23 and volume < 23_010 and total > 1_941_880
        assert 1_941_880-23_010-29-26 > 1_918_000
        print("Single ceiling, available primes, lift slacks",
              single.str(12), available.str(12), row_slack, seed_slack)
        print("Code raw lower and deletion upper in bits", total.str(15), volume.str(12))
    assert Fraction(1025, 1023) > 1+Fraction(1, 2**21)
    assert 1025**2-1023**2*(1+Fraction(1, 2**21))**2 > 2**11


def rank(bits, step):
    mask = (1 << step)-1
    return row_rank((bits >> i) & mask for i in range(0, bits.bit_length(), step))


def invert(mask, limit):
    assert mask & 1
    result = 1
    shifts = list(indices(mask ^ 1))
    for i in range(1, limit+1):
        bit = 0
        for j in shifts:
            if j > i:
                break
            bit ^= (result >> (i-j)) & 1
        result |= bit << i
    assert mult(mask, result, limit) == 1
    return result


def shift_checks(bits, shift, total, step, stats):
    high, low = divmod(shift, step)
    width_mask = (1 << step)-1
    no_carry = carry = 0
    for i in range(0, bits.bit_length(), step):
        block = ((bits >> i) & width_mask) << low
        no_carry |= (block & width_mask) << (i+high*step)
        carry |= (block >> step) << (i+(high+1)*step)
    assert no_carry ^ carry == bits << shift
    stats["lost carry"] += bool(carry & total)
    assert rank(bits << shift, step) <= 2*rank(bits, step)
    stats["shift tests"] += 1


def windows():
    stats = Counter()
    for a in range(7, 16, 2):
        x = 1 << a
        for form in (8, 16):
            values = reference(x, form)
            whole = sum(v << i for i, v in enumerate(values))
            for p in (7, 23):
                for i, bit in enumerate(values):
                    value = 1+x*(5+8*i)
                    if value % p == 0 and value % (p*p):
                        assert not bit
                        stats["simple zeros"] += 1
                    if value % (p*p) == 0 and bit:
                        stats["occupied square lifts"] += 1
            for u in (1, 3, 7):
                slopes = range(1, isqrt(x-2)//u+1, 2)
                groups = [slopes, slopes[1::2], [t for t in slopes if address(t) % 4 == 3]]
                for group in groups:
                    if not group:
                        continue
                    end = (x-7-(u*group[0])**2)//8
                    mask = (1 << (end+1))-1
                    first = address(group[0])
                    shifts = sum(1 << (u*u*(address(t)-first)) for t in group)
                    before = whole & mask
                    shifted = mult(before, shifts, end)
                    inverse = invert(shifts, end)
                    assert mult(shifted, inverse, end) == before
                    assert shifted >> end == sum(values[(x-7-(u*t)**2)//8] for t in group) % 2
                    stats["windows"] += 1
                    for b in range(1, a-2):
                        side = 2**b
                        columns = (end+1)//side
                        cutoff = (1 << (columns*side))-1
                        prefix = before & cutoff
                        assert rank(prefix, side) <= 2*inverse.bit_count()*rank(shifted, side)
                        stats["cuts"] += 1
                        if inverse > 1:
                            first_shift = next(indices(inverse ^ 1))
                            shift_checks(shifted, first_shift, cutoff, side, stats)
    assert stats["occupied square lifts"] and stats["lost carry"]
    print("Ranks of bounded products", dict(stats))


def toy_assignments():
    x, side, count = 2**43, 256, 2**16
    t = 3
    first = (isqrt(x//256)+1) | 1
    primes = (7, 23)
    modulus = 7*23
    stats = Counter()
    # For each choice of the zero bit, group by the seed and row requirements.
    for zero in primes:
        other = modulus//zero
        cells = defaultdict(Counter)
        for j in range(count):
            u = first+2*j
            i = (x-7-(t*u)**2)//8
            low, high = i % side, i//side
            assert low+side*high == i
            assert 1+x*(5+8*i) == (x-1)**2-x*(t*u)**2 > 0
            cells[low % modulus, u % zero][low] += 1
        assert len(cells) == modulus*zero
        lift_count = count//(2*side)
        small, large = lift_count//zero, (lift_count+zero-1)//zero
        for (residue, seed), counts in cells.items():
            assert set(counts) == set(range(residue, side, modulus))
            assert all(2*small <= runs <= 2*large for runs in counts.values())
            # At 'other' the opposite column is determined modulo the prime.
            column = (-(1+5*x)*pow(8*x, -1, other)-residue)*pow(side, -1, other) % other
            for digit in range(other):
                lifted = column+digit*other
                hits = 0
                for row, runs in counts.items():
                    n = 1+x*(5+8*(row+side*lifted))
                    assert n % other == 0
                    hits += runs*(n % (other*other) == 0)
                assert hits*(side//modulus)*small <= sum(counts.values())*large*((side+modulus*other-1)//(modulus*other))
                stats["lift bounds"] += 1
                stats["square hits"] += hits
            stats["cells"] += 1
    assert stats["square hits"]
    print("Orientation cells", dict(stats))


if __name__ == "__main__":
    ctx.threads = 1
    production()
    windows()
    toy_assignments()
