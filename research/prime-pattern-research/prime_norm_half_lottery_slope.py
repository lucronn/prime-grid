"""A fixed TF25 stride, translated starts and protected register guards."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, floor, gcd, lcm, prod

from flint import fmpz

from prime_norm_half_fiber import euler7
from prime_norm_half_jump import positive
from prime_norm_half_lottery import K_BITS, L, PAIR, V
from prime_norm_half_lottery_window import (
    EPSILON, WIDTH, advance, projected_floor, quotient, read, tape_bit, window,
)
from prime_norm_prefix import H


WIDTHS = (2, 4, 10, 16, 32, 64, 79, 100, 125)
MODULUS = 0x20820CD24A0C145433
SEED = 0x15A8326CA3182974DB


def witnesses():
    safe = []
    for ell in range(2**20+1, 2**21, 2):
        p = 2*ell+1
        if fmpz(ell).is_prime() and fmpz(p).is_prime():
            assert pow(2, 2, p) != 1 and pow(2, 2*ell, p) == 1
            safe.append(ell)
            if len(safe) == 16:
                break
    assert len(safe) == 16 and prod(safe) > 2**320
    inert = []
    for p in range(2**24+1, 2**25, 6):
        if fmpz(p).is_prime():
            assert p % 3 == 2
            inert.append(p)
            if len(inert) == 126:
                break
    assert len(inert) == 126
    print("last safe factor, product bits, last guard prime", safe[-1], prod(safe).bit_length(),
          inert[-1])
    return inert


def geometry(width, rows, inert):
    primes = [p for p in range(5, width+1) if fmpz(p).is_prime()]
    if width == 4:
        primes.append(5)
    odd = prod(primes)
    period = lcm(*(next(j for j in range(1, p) if pow(2, j, p) == 1) for p in primes))
    assert pow(2, period, odd) == 1 % odd
    cut = 14 if width <= 4 else (24*odd*(width+63)).bit_length()
    depth = H-cut
    stride = F(24*odd, 2**cut)
    # Every translated start lies within this band in units of X.
    low = F(1, 2**27)
    high = low+F(1, 2**54)
    assert 2*rows < 2**32 and high < stride
    assert high+(width+62)*stride < F(511, 512)
    assert H//2+22 < depth
    nu = (floor(low*2**cut/24), floor(high*2**cut/24))
    assert nu[1] < odd
    for p, first in ((5, 2), (7, 3)):
        step = 24*odd*pow(2, depth, p)
        residues = {(first+j*step) % p for j in range(width)}
        assert 0 not in residues
        if p == 5:
            assert residues <= {2, 3}
    for t, p in enumerate(inert):
        j = width+t//2
        assert j < p and gcd(24*odd, p) == 1
        assert all((i-j) % p for i in range(width))
    return odd, period, depth, nu


def calendar(n, rows):
    """Pay an extra per-slot state advance and one mask/offset record per row."""
    base = (365-75)*86400-10_800-2*546_863_877*F(".0066899224")
    masks = n+rows+69
    visits = (n, n+63*rows, 64*n+comb(64, 2)*rows)
    for count in visits:
        net = base-F(count+masks, 1000)
        print("visits, mask actions, reader seconds", count, masks,
              floor(net-80-2*761_534_917*F(".001")), floor(net-16))


def physical():
    inert = witnesses()
    assert K_BITS == H//2+400
    assert all(len({(a+j*s) % 5 for j in range(3)}) == 3
               for a in range(5) for s in range(1, 5))
    eta = 2*31**2*(1+F(1, 2**820))/(83_048_000*F(".69314"))**2
    assert eta < F("5.81e-13")
    net, _, triple, _, _ = projected_floor(WIDTH, 64, guard=False)
    gamma = F(1, 2)-triple/3
    penalty = WIDTH*gamma*(eta-PAIR/L**2)
    assert penalty > 0 and net-(WIDTH-1)*penalty < 0
    print("packed bytes, fixed-gap sieve, per extra neighbor",
          (2*K_BITS-32+69+64+7)//8, float(eta), float(penalty))
    for width in WIDTHS:
        n = 7_900_032 if width == 64 else WIDTH
        rows, remainder = divmod(n, width)
        assert not remainder
        odd, period, depth, nu = geometry(width, rows, inert)
        packed, _, credit, _, _ = projected_floor(n, 64, guard=False)
        core = packed-n*(width-1)*(F(1, 2)-credit/3)*(eta-PAIR/L**2)
        # Round 1/K up without ever constructing a physical-size integer.
        guards = 63*rows*(F(1, 2**48)+F(1, 2**400))
        guarded = core-guards
        assert (guarded > F(".5")) == (width <= 100)
        plain = core-63*rows*(V+EPSILON)/L
        assert plain < F(".5")
        print("width, rows, odd, period, depth, carry range, packed, protected, plain",
              width, rows, odd, period, depth, nu, float(core), float(guarded), float(plain))
        if width in (2, 4, 10, 16, 100):
            calendar(n, rows)


def frozen(gap, width):
    """Reindex every two-row prime pair by its frozen first anchor index."""
    stats = Counter()

    def prime(z, j):
        return int(fmpz(127+480*z+24*gap*j).is_prime())

    for i, other in combinations(range(3), 2):
        for j, k in product(range(width), repeat=2):
            direct = sum(prime(a+i*(2*b+1), j)*prime(a+other*(2*b+1), k)
                         for a, b in product(range(4), range(3)))
            clipped = uncut = 0
            for z in range(4+i*5):
                if not prime(z, j):
                    continue
                allowed = [b for b in range(3) if 0 <= z-i*(2*b+1) < 4]
                if allowed:
                    assert allowed == list(range(min(allowed), max(allowed)+1))
                for b in range(3):
                    got = prime(z+(other-i)*(2*b+1), k)
                    uncut += got
                    if b in allowed:
                        clipped += got
            assert direct == clipped
            stats["pair sums"] += 1
            stats["uncut errors"] += direct != uncut
    return stats


def toy(gap, width):
    stats = frozen(gap, width)
    limit = 265+(width+62)*gap
    tape = sum(bit << i for i, bit in enumerate(euler7(limit)))
    counts = positive(24*limit+7)
    seed = SEED
    masks = []
    for _ in range(3):
        numerator, denominator = quotient(seed, MODULUS)
        masks.insert(0, (seed, numerator))
        for _ in range(width):
            expected = (numerator ^ (denominator if numerator & 1 else 0)) >> 1
            seed = advance(seed, MODULUS)
            numerator, _ = quotient(seed, MODULUS)
            assert numerator == expected
    filtered = read(tape, gap, 1, denominator, limit)
    for a, b in product(range(4), range(3)):
        starts = [5+20*(a+i*(2*b+1)) for i in range(3)]
        assert len(set(x % gap for x in starts)) == 3
        flags = [[counts[24*(e+j*gap)+7] % 2 for j in range(width+63)] for e in starts]
        state = 0
        for row in flags:
            for mark in row[:width]:
                state = advance(state, MODULUS) ^ (SEED if mark else 0)
        packed = window(state, MODULUS, 64)
        for k in range(64):
            end = starts[-1]+(width-1+k)*gap
            got = guard = previous = reversed_rows = 0
            for i, e in enumerate(starts):
                seed, mask = masks[i]
                shifted = end-(starts[-1]-e)
                for t in range(min(69, shifted//gap+1)):
                    if mask >> t & 1:
                        got ^= filtered[shifted-t*gap]
                    if masks[2-i][1] >> t & 1:
                        reversed_rows ^= filtered[shifted-t*gap]
                for j in range(k):
                    guard ^= flags[i][width+j]*tape_bit(seed, MODULUS, k-1-j)
                if e >= gap:
                    previous ^= counts[24*(e-gap)+7] % 2*tape_bit(seed, MODULUS, width+k)
            assert got ^ guard ^ previous == (packed >> k) & 1
            stats["bits"] += 1
            stats["guard errors"] += guard
            stats["prior errors"] += previous
            stats["reversal errors"] += reversed_rows != got
    assert stats["guard errors"] and stats["reversal errors"] and stats["uncut errors"]
    print("toy gap", gap, dict(stats))


def guard_control():
    step = 96*55
    first = (79*55**2) % step
    labels = [first+step*j for j in range(55)]
    counts = positive(labels[-1])
    marked = [n for n in labels if counts[n] % 2]
    assert marked == [79*55**2]
    assert all(n % 55 == 0 and n % 96 == 31 for n in labels)
    assert sum(n % 55**2 == 0 for n in labels) == 1
    print("guards, marked", len(labels), marked)


if __name__ == "__main__":
    physical()
    toy(256, 2)
    toy(640, 4)
    guard_control()
