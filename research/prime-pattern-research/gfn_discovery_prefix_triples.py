"""Exact checks for three mixed-power checkpoints on generalized Fermat primes."""

from collections import Counter
from math import gcd, isqrt


def check_constants():
    low = 482742300438604755457103995239914241366712910426
    high = 594974170972042513183806299452084350341764612634
    # Round C^128, then scale by 2^14 to bound the full bit length.
    lower = (pow(low, 128).bit_length() - 1) << 14
    upper = pow(high, 128).bit_length() << 14
    assert lower > 332_000_000 and upper < 333_000_000
    assert high < 2048 * 810_024_961**5
    assert 24 + 2 * 5 * 31 + 2 * (37 + 11) < 500
    assert 11 * 2**21 + 7 * 7_000_000 < 75_000_000
    exceptions = 2 * 7 * (1 + 333_000_000 // 7_000_000)
    assert exceptions == 672

    # Binary logarithms of the upper and lower bounds used in the proof.
    image_bits = 150_000_000
    kernel_bits = 75_000_000
    loss = 80_000
    assert lower // 2 - 500 - 1 > image_bits
    assert 2 * kernel_bits <= image_bits
    assert 2 * (501 + 1) < 132_000
    assert lower // 2 - image_bits > 100_000
    assert 1 + 2 * upper - 3 * (lower - 500 - kernel_bits) < -4 * loss
    spectrum_bits = 1506
    assert 2 + 3 * 501 <= spectrum_bits
    rho_bits = 2 * loss + 1
    assert rho_bits + 5 < image_bits
    k_bits = 16 + 4 * spectrum_bits + 22 * rho_bits
    dilation = 24 + 41 * k_bits + 8 * rho_bits
    growth = image_bits - rho_bits - 6
    assert dilation < growth
    assert 3 + 333_000_000 * 7 // 10 < 2**28
    margins = [loss - bits - 3 - 28 * (3 + windows)
               for bits, windows in ((75_000, 6), (2500, 2500))]
    assert min(margins) >= 4745
    print("Height logs", lower, upper, "exception cap", exceptions)
    print("Growth logs", k_bits, dilation, growth, "bit margins", margins)


def trial_prime(p):
    assert p >= 2 and all(p % j for j in range(2, isqrt(p) + 1))


def check_energy(p, points, kernel, projection):
    n = len(points)
    assert len(set(points)) == n
    assert all(y == x * x % p for x, y, z in points)
    assert len({x for x, y, z in points}) * kernel == n
    assert len({z for x, y, z in points}) == projection
    sums = Counter(((x + a) % p, (y + b) % p, (z + c) % p)
                   for x, y, z in points for a, b, c in points)
    energy = sum(count * count for count in sums.values())
    assert energy * projection <= 2 * n**2 * (projection + (kernel - 1)**2)
    if (kernel - 1)**2 <= projection:
        assert energy <= 4 * n**2
    return energy


def check_small_groups():
    panels = large = 0
    for p in (7, 13, 17, 29, 41):
        trial_prime(p)
        for m in range(1, p):
            if (p - 1) % m:
                continue
            group = {pow(w, m, p) for w in range(1, p)}
            n = (p - 1) // m
            assert len(group) == n
            for a in range(1, n + 1):
                for e, f in ((a, 4 * a + 1), (2 * a + 1, a)):
                    points = [(pow(w, e, p), pow(w, 2 * e, p), pow(w, f, p))
                              for w in group]
                    energy = check_energy(p, points, gcd(e, n), n // gcd(f, n))
                    panels += 1
                    large += energy > 4 * n**2
    assert (panels, large) == (434, 20)
    print("Energy panels", panels, "above the unconditional 4n² target", large)


def check_gfn(p, odd, q):
    trial_prime(p)
    trial_prime(q)
    assert p == (2 * odd)**2 + 1
    m = 2 * q
    n = (p - 1) // m
    h = odd**2 // q
    assert n == 2 * h and pow(3, n * q, p) == p - 1
    endpoint = pow(3, n, p)
    assert endpoint != p - 1
    # Both examples have n = 2 times a power of the odd prime q.
    generator = next(pow(g, m, p) for g in range(2, p)
                     if pow(g, m * (n // 2), p) != 1
                     and pow(g, m * (n // q), p) != 1)
    witnesses = [3]
    for _ in range(n - 1):
        witnesses.append(witnesses[-1] * generator % p)
    assert len(set(witnesses)) == n
    assert all(pow(w, n, p) == endpoint for w in witnesses)
    cells = []
    for j in range(h.bit_length() - 3, 0, -1):
        last = h >> j
        if last % 4 not in (1, 2):
            continue
        a = last // 4
        e, f = (a, last) if last % 4 == 1 else (last // 2, a)
        points = [(pow(w, e, p), pow(w, 2 * e, p), pow(w, f, p))
                  for w in witnesses]
        assert all(x * x % p == y for x, y, z in points)
        if p == 21_317:
            assert check_energy(p, points, gcd(e, n), n // gcd(f, n)) == 42_486
        cells.append([len({(x % k, y % k, z % k) for x, y, z in points})
                      for k in (2, 4, 8)])
    print("Prime", p, "witnesses", n, "occupied low-bit cells", cells)
    return cells


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable prefix, energy and finite-field checks")
    check_constants()
    check_small_groups()
    assert check_gfn(21_317, 73, 73) == [[8, 58, 122], [8, 58, 124]]
    assert check_gfn(470_597, 343, 7) == [[8, 64, 512]] * 5
