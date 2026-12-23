"""Single-prefix parity selection, with independent or common strides."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt, prod

from flint import fmpz


H = 332_192_840
K_BITS = H//2+400
L = 2**21
LOSS = F(".002002")+F(1, 2**60)


def rates(bits=25):
    delta = 1/(2*(bits*F(".69314"))**2)
    lo = F("1.781")*bits*L*(1-delta)/H
    hi = F("1.782")*bits*L*(1+delta)/(H-27)
    eps = F(1, 2**180)
    extra = hi*(H-27)/(H-283)/2**bits+F(L, 2**127)
    return lo*(1-eps), hi*(1+eps), hi**2*(1+eps), extra


def schedule(widths, bits=25, shared=False, reverse=False, protect=True):
    u, v, c, extra = rates(bits)
    bounds = []
    for j, n in enumerate(widths):
        remaining = 23-min(j+1, len(widths)-1)
        assert 0 < n <= 2**remaining
        bad = comb(n, 2)
        if j == len(widths)-1 and protect:
            assert n & (n-1) == 0
            bad = (n-1)*(n-2)//6
        floor = u*n/L - c*(comb(n, 2)+bad)/L**2
        bounds.append((floor, v*n/L))
    if reverse:
        bounds.reverse()
    total = 0
    failure = 1
    for lower, upper in bounds:
        assert 0 < lower <= upper < 1
        total += failure*lower
        failure *= 1-(upper if shared else lower)
    return total-LOSS-extra*sum(widths)/L


def calendar():
    u, v, c, extra = rates()
    assert u > F(".28062") and v < F(".281715") and extra < F("8.4e-9")
    assert 4*u > 1  # K*u/L > 2^(k+377)
    print("u, v, c, extra", *(float(x) for x in (u, v, c, extra)))
    print("22-bit upper on equal independent rows", float(1-(1-v)**2))
    for n in (L, 7*L//4, 2*L):
        sizes = [n, L, L]
        net = schedule(sizes)
        print("independent first width, coarse, protected", n,
              float(schedule(sizes, protect=False)), float(net))
        assert net > F(".502")
    for bits in (24, 25):
        for widths in ([2*L, L, L], [2*L, L, L//2, L//2]):
            worst = schedule(widths, bits, shared=True)
            best = schedule(widths, bits, shared=True, reverse=True)
            assert worst <= best
            print("shared wheel, rows, forward, reverse", bits, len(widths),
                  float(worst), float(best))
            assert (best > F(".502")) == (len(widths) == 4)
    k = H//2
    ell = 48_574_163+458
    d = k-ell
    assert d % 2 == 1 and 3*d-H-24 > 20_000_000
    squares, linear = 3*k+ell-4, 4*k+2*ell-5
    print("d minimum, squares, linear", d, squares, linear)
    for rows, slopes in ((3, 3), (4, 1)):
        print("rows, slopes, packed bytes", rows, slopes,
              (rows*K_BITS+slopes*(K_BITS-32)+7)//8)
    for price, seconds in ((F(".001"), 60), (0, 12)):
        budget = (365-75)*86400-10800-seconds
        budget -= 2*(squares*F(".0066899224")+linear*price)
        print("seconds, hours per prefix", int(budget), float(budget/(23*3600)))


def descend(hits, width, prefix, flip=False):
    """Use parity on the left half, or on the prefix through its endpoint."""
    lo = calls = 0
    hi = 1 << (width-1).bit_length()
    while hi-lo > 1:
        mid = (lo+hi)//2
        start = 0 if prefix else lo
        odd = sum(start <= i < mid for i in hits) % 2
        if odd ^ flip:
            hi = mid
        else:
            lo = mid
        calls += 1
    return lo, calls


def decoder():
    stats = Counter()
    for depth in range(5):
        n = 2**depth
        missed = 0
        for mask in range(1 << n):
            hits = {i for i in range(n) if mask >> i & 1}
            index, cost = descend(hits, n, True)
            assert (index, cost) == descend(hits, n, False) and cost == depth
            z = len(hits)
            won = index in hits
            assert won or z % 2 == 0
            if z == 2:
                same_block = len({(n-1-i).bit_length() for i in hits}) == 1
                assert same_block == (not won)
                missed += not won
            reflected = {n-1-i for i in hits}
            other, steps = descend(reflected, n, True)
            assert steps == depth and (other in reflected or z % 2 == 0)
            if z == 2:
                assert (other in reflected) == (len({i.bit_length() for i in hits}) == 2)
            if z == 1 and depth:
                assert descend(hits, n, True, flip=True)[0] not in hits
                stats["wrong direction"] += 1
            stats["words"] += 1
        assert missed == (n-1)*(n-2)//6
        stats["missed pairs"] += missed

    for n in (L//2, L, 7*L//4, 2*L):
        depth = (n-1).bit_length()
        pad = 2**depth
        starts = {0, n-1}
        for j in range(depth):
            starts.update(i for i in (2**j-1, 2**j, pad-2**j-1, pad-2**j) if i < n)
        for i in starts:
            assert descend({i}, n, True) == (i, depth)
            stats["physical singles"] += 1
            if i < n-1:
                j = i+1
                index, cost = descend({i, j}, n, True)
                assert cost == depth
                assert (index in (i, j)) == ((pad-1-i).bit_length() != (pad-1-j).bit_length())
                stats["physical pairs"] += 1
    print("decoder", dict(stats))


def check_stopping():
    widths = (8, 4, 2, 2)
    for masks in product(*(range(1 << n) for n in widths)):
        calls = 0
        for row, (mask, n) in enumerate(zip(masks, widths)):
            if row != 3:
                calls += 1
                if mask.bit_count() % 2 == 0:
                    continue
            hits = {i for i in range(n) if mask >> i & 1}
            chosen, cost = descend(hits, n, True)
            assert calls+cost == 4
            assert chosen in hits or (row == 3 and not hits)
            break
    checks = 0
    for numerators in product(range(9), range(5), range(3), range(3)):
        chances = [F(i, 10) for i in numerators]
        success = 1-prod(1-p for p in chances)
        for order in (range(4), reversed(range(4))):
            lower, remaining = 0, 1
            for j in order:
                lower += remaining*chances[j]
                remaining *= 1-F(widths[j], 10)
            assert lower <= success
            checks += 1
    print("stopping, telescoping checks", 2**sum(widths), checks)


def coefficient_checks():
    stats = Counter()
    max_n = 127+480*(7+15*12)
    high = (max_n-7)//24
    # Jacobi's triangular and Euler's bilateral pentagonal expansions.
    theta = 0
    for t in range(isqrt(2*high)+1):
        theta |= 1 << (t*(t+1)//2)
    euler7 = 0
    for j in range(-isqrt(high), isqrt(high)+1):
        power = 2*j*(3*j-1)
        if power <= high:
            euler7 ^= theta << power
    norms = Counter()
    for x in range(1, isqrt(max_n//4)+1):
        for y in range(1, isqrt((max_n-4*x*x)//3)+1):
            norms[4*x*x+3*y*y] += 1
    prime = [int(fmpz(127+480*z).is_prime()) for z in range(7+15*12+1)]
    for z, is_prime in enumerate(prime):
        n = 127+480*z
        assert (euler7 >> ((n-7)//24)) & 1 == norms[n] % 2
        assert not is_prime or norms[n] == 1
        stats["false"] += (not is_prime and norms[n] % 2)
        stats["even occupied"] += (norms[n] > 0 and norms[n] % 2 == 0)
    for delta in range(9, 13):
        period = 20*delta
        word = wrong = 0
        for j in range(16):
            word ^= euler7 << (period*j)
            wrong ^= euler7 << ((period+1)*j)
        for a, width in product(range(8), (4, 8, 14, 16)):
            parity = 0
            for i in range(width):
                n = 127+480*(a+i*delta)
                index = (n-7)//24
                parity ^= norms[n] & 1
                assert parity == (word >> index) & 1
                stats["prefix"] += 1
                stats["wrong period"] += parity != (wrong >> index) & 1
    for i in range(16):
        for j in range(i+1, 16):
            direct = sum(prime[a+i*d]*prime[a+j*d] for a in range(8) for d in range(9, 13))
            frozen = 0
            for z in range(i*9, 8+i*12):
                lo = max(9, (z-7+i-1)//i) if i else 9
                hi = min(12, z//i) if i else 12
                frozen += prime[z]*sum(prime[z+(j-i)*d] for d in range(lo, hi+1))
            assert direct == frozen
            stats["pair checks"] += 1
            stats["joint primes"] += direct
    assert stats["false"] and stats["even occupied"] and stats["wrong period"]
    print("distinct, primes, coefficient checks", len(prime), sum(prime), dict(stats))


if __name__ == "__main__":
    calendar()
    decoder()
    check_stopping()
    coefficient_checks()
