"""Whole inverse-multiple slope families for the four strict counts."""

from collections import Counter
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareydual import HEIGHTS, least, solutions
from proth_diffusion_fareyshort import power_hits, short_mask
from proth_diffusion_strictsquare import H


def blocks(h):
    """Intervals of constant floor((h-3+j)/(2j))."""
    start = 1
    while start <= h//2:
        q = (h-3+start)//(2*start)
        stop = min(h//2, (h-3)//(2*q-1))
        yield q, start, stop
        start = stop+1


def norm32(u, j):
    return (u*u+pow(4, j, 32)) % 32


def baseline(u, j):
    return norm32(u, j) in (9, 13, 21)


def moving(h, u):
    """Return the exceptional exponents where the square interval flips the bit."""
    assert h >= 7 and h % 2 and u > 0 and u % 2 and u.bit_length() <= h//2-1
    b = (u-1).bit_length()
    odd = fmpz(u)
    count = Counter()
    flips = set()
    for q, start, stop in blocks(h):
        step = 2*q+1
        end = min(stop, (h-3+b*(2*q-1)+4)//step)
        count["skip"] += stop-max(start-1, end)
        power = None
        for j in range(start, end+1):
            t = step*j-(h-3)
            assert 1 <= t <= 2*j
            e = least(pow(norm32(u, j), -1, 32), 32)
            if 64*j*j <= h:
                # For small j, reduce the odd power before shifting it.
                d = u*u+(fmpz(1) << (2*j))
                v = pow(odd, 2*q-1, d)
                value = int(((v << (2*j-t+5))//d) % 32)
                count["modular"] += 1
            else:
                if power is None:
                    power = odd**(2*q-1)
                if 2*j >= 5+2*b+power.bit_length():
                    # The true ratio is strictly below the dyadic endpoint.
                    value = int((((power << 5)-1) >> t) % 32)
                    count["dyadic"] += 1
                else:
                    d = u*u+(fmpz(1) << (2*j))
                    value = int(((power << (2*j-t+5))//d) % 32)
                    count["exact"] += 1
            if e <= value < 32-e:
                flips.add(j)
    assert sum(count.values()) == h//2
    return flips, count


def odd_count(h, u, flips):
    """At j>=3 the non-interval contribution is constant. At j>h//2 the sum is zero."""
    early = sum(baseline(u, j) ^ (j in flips) for j in (1, 2))
    late = sum(j >= 3 for j in flips)
    if baseline(u, 3):
        late = h//2-2-late
    return early+late


def direct_checks():
    """Enumerate original strict solutions and compare the complete exponent range."""
    checked = 0
    for h in (7, 9, 11):
        modulus = 1 << (h+1)
        strict = Counter()
        for p in HEIGHTS:
            for i, v, m in solutions(p, h):
                if v > 4*m and (v-4*m) % 32 in (1, 31):
                    strict[least(2*i*pow(v, -1, modulus), modulus)] ^= 1
        for u in range(1, 1 << (h//2-1), 2):
            flips, _ = moving(h, u)
            values = []
            for j in range(1, h+1):
                slope = least((1 << j)*pow(u, -1, modulus), modulus)
                actual = strict[slope]
                assert actual == (j <= h//2 and baseline(u, j) ^ (j in flips))
                values.append(actual)
                checked += 1
            assert sum(values) == odd_count(h, u, flips)
    print("Full exponent comparisons against strict divisors", checked)


def interval_checks():
    """Compare the original short mask against both the skip and endpoint decisions."""
    checked = 0
    for h in (17, 31, 63, 127, 255, 511, 1023):
        for u in (1, 3, 5, 7, 11, 13, 17):
            flips, _ = moving(h, u)
            for j in range(1, h//2+1):
                actual = sum(short_mask(p, h, u, 1 << j) for p in HEIGHTS) % 2
                assert actual == baseline(u, j) ^ (j in flips)
                checked += 1
    print("Short-mask comparisons", checked)


def target_checks(u, flips):
    """Evaluate selected exponents at full h without reducing h-3+j by 2j."""
    samples = list(range(1, 65))
    samples += [1000, 1200, 2047, 4096, 8192, 10000, 12000, 16384]
    for j in samples:
        d = (fmpz(1) << (2*j))+u*u
        r = (pow(fmpz(2), H-3+j, d)*pow(fmpz(u), -1, d)) % d
        e = least(pow(norm32(u, j), -1, 32), 32)
        assert (e*d < 32*r < (32-e)*d) == (j in flips)
    return len(samples)


def target():
    known, _ = power_hits(H)
    samples = 0
    for u, expected in ((1, 69), (3, 41_514_972), (5, 8708), (7, 1346)):
        flips, count = moving(H, u)
        if u == 1:
            assert flips == known
        samples += target_checks(u, flips)
        active = odd_count(H, u, flips)
        assert active == expected
        print("u, methods, flips, odd slopes, parity", u, dict(count), len(flips),
              active, active % 2)
    print("Quotient blocks, independent target samples", len(list(blocks(H))), samples)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    direct_checks()
    interval_checks()
    target()
    print("CPU seconds", round(process_time()-start, 4))
