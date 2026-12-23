"""Finite binary rank of the primitive Stern–Brocot norm series."""
from math import gcd, isqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_companion_powers import viewer_sieve
from grid_strip_holdout import small_primes
from mersenne_grid_selection import LAST, WIDTH


E = 332_192_841
LOW = 110_730_946
HIGH = E - 4 - LOW
SUBSET = 182_000


def odd_totient_bound():
    """Bound h_odd/phi(h_odd) for 0<h<2^LOW using the first odd primes."""
    limit = 5 << 24
    trial = list(small_primes(isqrt(limit)))[1:]
    scale = 1 << 44
    prime_count = bits = rounded_sum = 0
    product = arb(1)
    for bits_below_top in range(1, limit.bit_length()):
        start = (1 << bits_below_top) + 1
        stop = min(2 << bits_below_top, limit)
        for low in range(start, stop, 1 << 21):
            high = min(low + (1 << 21), stop)
            flags = np.ones((high - low + 1) // 2, dtype=bool)
            for p in trial:
                if p*p >= high:
                    break
                first = max(p*p, ((low + p - 1)//p)*p)
                if first % 2 == 0:
                    first += p
                flags[(first - low)//2::p] = False
            values = low + 2*np.flatnonzero(flags)
            prime_count += len(values)
            bits += len(values)*bits_below_top
            for p in values[values < 100].tolist():
                product *= arb(p)/(p-1)
            # log(p/(p-1)) < 1/(p-1). Even 2^20 summands fit in int64.
            denominators = values[values >= 100] - 1
            rounded_sum += int(((scale - 1)//denominators + 1).sum())
    upper = product * (arb(rounded_sum)/scale).exp()
    assert bits > LOW and upper < 16.5
    print("Odd primes, floor log2 sum, rounded log numerator, ratio upper",
          prime_count, bits, rounded_sum, upper)


def rank_bound():
    """Check the full-scale inequalities in log space with Arb."""
    ln2 = arb(2).log()
    H = E*ln2
    L = HIGH*ln2
    assert E % 3 == 0  # The missing right endpoint 2^E-1 is composite.
    assert (E-1)*ln2 > 100_000_009*arb(10).log()
    assert H < 100_000_010*arb(10).log()
    assert H - ln2 > arb(8_000_000_000).log()
    # theta(2^E;8,7) - theta(2^(E-1);8,7), in units BK.
    average = 2 - 16/(840*H) - 8/(840*(H-ln2))
    assert average - arb(195)/100 > H/(1 << 33)
    print("Average lower, good-row fraction lower times 2^33",
          average, (average - arb(195)/100)/H * (1 << 33))

    log_z = 499*L/1000
    coefficient = 8*arb("16.5")*(L/log_z)**2
    assert coefficient < 531
    # Each error below is < K/L^2. Count small primes and all proper
    # odd prime powers on either of the two progressions, allowing repeats.
    log_errors = [2*log_z + 2*(1+log_z).log(), ln2+log_z,
                  (2*arb(E)).log() + H/3]
    margins = [L - 2*L.log() - error for error in log_errors]
    assert min(margins) > 300_000
    print("Leading pair coefficient, error margins in log units",
          coefficient, [float(m) for m in margins])
    assert 531 + len(margins) < 540
    overlap = 2*SUBSET*540*H/L**2
    assert overlap < arb(195)/100
    rank = SUBSET*(LOW - 33 - 18)
    assert SUBSET < 2**18 and rank > 20_000_000_000_000
    print("Overlap upper in K/H units, rank lower", overlap, rank)


def norm_parity(e):
    """Traverse all primitive 2y²-x² on the open reduced arc through 2^e."""
    ceiling = 1 << e
    flags = bytearray((ceiling >> 3) + 1)
    stack = [(2, 1, 2)]
    while stack:
        left, right, cross = stack.pop()
        while True:
            w = left + cross
            v = right + cross
            n = w + v
            if n >= ceiling:
                break
            if n % 8 == 7:
                flags[(n+1)//8] ^= 1
            if left < right:
                if n + right + 2*v < ceiling:
                    stack.append((n, right, v))
                right, cross = n, w
            else:
                if n + left + 2*w < ceiling:
                    stack.append((left, n, w))
                left, cross = n, v
    return np.frombuffer(flags, np.uint8)


def binary_rank(matrix):
    pivots = {}
    for row in np.packbits(matrix, axis=1):
        x = int.from_bytes(row, "big")
        while x:
            bit = x.bit_length()
            if bit not in pivots:
                pivots[bit] = x
                break
            x ^= pivots[bit]
    return len(pivots)


def grid_check(e):
    """Independently obtain all primes from the visualizer and add proper powers."""
    parity = norm_parity(e)
    count = 1 << (e-3)
    ceiling = (1 << e) - 1
    assert ceiling < LAST
    raw = viewer_sieve(LAST, f"""
    process.stdout.write(primeProgression({ceiling},{count},8).reverse());
    """)
    expected = np.frombuffer(raw, np.uint8).copy()
    primes = int(expected.sum())
    for p in small_primes(1 << ((e+2)//3)):
        if p % 8 != 7:
            continue
        power = p**3
        while power <= ceiling:
            expected[(power+1)//8 - 1] = 1
            power *= p*p
    assert np.array_equal(expected, parity[1:])
    print("Indices, viewer primes, extra odd prime powers",
          count, primes, int(expected.sum()) - primes)

    offset = count//2
    rows = (WIDTH + 1)//8
    matrix = parity[offset:count].reshape(-1, rows).T
    rank = binary_rank(matrix)
    assert rank == matrix.shape[1]
    print("Upper half of index range, shape and binary rank", matrix.shape, rank)
    return parity


def mask_check(parity):
    """Compare the scattered binary coefficient, Lucas test and FLINT."""
    e, m, period = 23, 12, 4
    spacing = (2**period-1) << (m-3)
    for mask in (23, 45, 55, 58):
        hits = []
        # Expand (1+q^spacing)^mask directly over the binary field.
        product = parity.copy()
        for _ in range(mask):
            product[spacing:] ^= product[:-spacing].copy()
        for j in range(mask+1):
            if j & ~mask:
                continue
            index = (1 << (e-3)) - j*spacing
            n = 8*index - 1
            assert n % 24 == 7 and n > (1 << (e-1))
            u, v = 2, 10
            for bit in bin((n+1)//4)[2:]:
                adjacent = (u*v - 10) % n
                if bit == "0":
                    u, v = (u*u-2) % n, adjacent
                else:
                    u, v = adjacent, (v*v-2) % n
            assert (u == 0) == bool(fmpz(n).is_prime()) == bool(parity[index])
            if u == 0:
                hits.append(j)
        assert product[-1] == len(hits) % 2
        print("Mask, coefficient, prime offsets", mask, int(product[-1]), hits)
    first = (1 << e) - 1 - 8*spacing*7
    assert first == 7_958_527
    for step in (0, 1):
        p = first - step*(WIDTH+1)
        assert divmod(LAST-p, WIDTH) == (16_140+step, 20_238+step)
        assert parity[(p+1)//8] and fmpz(p).is_prime()
    period = 32*5*7*11*13*17*19
    m = (E+1)//2
    assert gcd(period, E) == 1 and E % 2 == 1 and period % 2 == 0
    assert period + 26*4_000_000 + 1 < E-m-1
    assert 2*m == E+1
    print("Prize parameters E, m, period, positions", E, m, period, 2**27)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for independent verification")
    start = process_time()
    ctx.threads = 1
    ctx.prec = 160
    odd_totient_bound()
    rank_bound()
    mask_check(grid_check(23))
    print("CPU seconds", round(process_time()-start, 3))
