"""Finite discrepancy bounds and local survivors for Mersenne norm lines."""

from itertools import product
from math import gcd, prod
from time import process_time

from grid_inspector_mersenne_lines import lines, odd_root

GAP = 2_550_000
SIGMA = 1_260_000
FREQUENCY = 1_300_000
ERROR_BITS = SIGMA - 32
LOCAL_LIMIT = 1_250_000
FIRST = 332_237_683
MEDIAN = 435_043_069
LENGTHS = (0, 1, 9, 150, 6164)


def valuation(x):
    assert x
    return (x & -x).bit_length() - 1


def difference(j, u, v, d, shifts, bits, offset):
    """Divide the fourfold difference by its shifts, with the lost bits restored."""
    denominator = prod(shifts)
    lost = valuation(denominator)
    total = 0
    for choices in product((0, 1), repeat=4):
        index = j + sum(t * h for t, h in zip(choices, shifts))
        y = v + 2 * d * index
        root = odd_root(offset - u * u - 6 * y * y, bits + lost + 1)
        assert root % 4 == 1
        total += (-1) ** sum(choices) * root
    assert total % (1 << lost) == 0
    modulus = 1 << bits
    return (total >> lost) * pow(denominator >> lost, -1, modulus) % modulus


def phase_checks():
    cases = 0
    for shifts in ((512, 512, 512, 512), (1536, 5120, 2048, 3584)):
        for u, v, d in ((1, 1, 1), (13, 7, 15), (17, 11, 35)):
            for offset in (0, 5 << 41):
                for bits in range(18, 25):
                    sign_shift = 1 << (bits - 9)
                    for j in (-5, 0, 1, 35):
                        first, second = (
                            difference(index, u, v, d, shifts, bits, offset)
                            for index in (j, j + sign_shift)
                        )
                        assert first ^ second == 1 << (bits - 1)
                        cases += 1
    print("Exact opposite-phase pairs", cases)


def local_density():
    """Count triples by enumeration, independently of the conic formula."""
    checked = 0
    for r in (5, 7, 11, 13, 17, 19, 23):
        sign = 1 if pow(-6, (r - 1) // 2, r) == 1 else -1
        squares = {6 * w * w % r for w in range(1, r)}
        counts = [sum((n - c * c) % r in squares for c in range(r)) for n in range(r)]
        norms = [(u * u + 6 * v * v) % r for u, v in product(range(r), repeat=2)]
        for target in range(1, r):
            triples = sum(counts[n * target % r] for n in norms if n)
            assert 2 * triples == (r - 1) * (r - sign) * (r - 1 - sign)
            assert 2 * triples >= r * (r - 2) ** 2
            checked += 1
    print("Local density checks", checked)


def joint_check(u, v, c, m, p, target):
    """Assemble one W at all local moduli and verify both coordinates."""
    norm = u * u + 6 * v * v
    e = 4 * m
    unit = (c * c + norm) >> (e + 1)
    assert unit % 8 == 5 and p >= e + 5
    radicand = ((norm << (p - e - 1)) - unit) * pow(3, -1, 256)
    dyadic = odd_root(radicand, 8) << (e // 2)
    for q in (1, 5, 7, 11, 25, 35):
        if gcd(q, target * norm) != 1:
            continue
        residue = next(
            (
                w
                for w in range(q)
                if gcd(w, q) == 1 and (c * c + 6 * w * w - norm * target) % q == 0
            ),
            None,
        )
        if residue is None:
            continue
        three = next(
            w for w in range(27) if (c * c + 6 * w * w - norm * target) % 27 == 0
        )
        assert three % 3
        w = -v * c * pow(u, -1, norm) % norm
        modulus = norm
        for n, value in ((q, residue), (27, three), (1 << (e // 2 + 8), dyadic)):
            w += modulus * ((value - w) * pow(modulus, -1, n) % n)
            modulus *= n
        assert (u * c - 6 * v * w) % norm == (v * c + u * w) % norm == 0
        assert (c * c + 6 * w * w - norm * target) % (norm * q * 27 << (e + 9)) == 0
        yield q


def reduced():
    """Compare the selected box to the previous full line loop."""
    matches = 0
    candidates = 0
    totals = {}
    for m in range(6, 13):
        p = 6 * m - 1
        target = (1 << p) - 1
        bound = 1 << m
        limit = 1 << (m + p // 2 - 1)
        selected = set()
        found = set()
        for u in range(bound // 2 + 1, 3 * bound // 4, 2):
            if u % 6 != 1:
                continue
            for v in range(1, bound // 4, 6):
                if gcd(u, v) > 1:
                    continue
                norm = u * u + 6 * v * v
                c = odd_root((5 << (4 * m + 1)) - norm, 4 * m + 4)
                if c >= limit:
                    continue
                selected.add((u, v, c))
                if (norm * target - c * c) % 9 != 6:
                    continue
                assert c % 4 == 1 and c * c < norm << p
                found.add((u, v, c))
                for q in joint_check(u, v, c, m, p, target):
                    totals[q] = totals.get(q, 0) + 1
        if m <= 9:
            reference = {
                (u, v, c)
                for u, v, norm, c, level in lines(m, p)
                if level == 2 * m
                and u % 6 == v % 6 == 1
                and bound // 2 < u < 3 * bound // 4
                and v < bound // 4
                and c < limit
                and c % 4 == 1
                and (c * c + norm) % (1 << (4 * m + 4)) == 5 << (4 * m + 1)
            }
            assert reference == selected
            candidates += len(selected)
            assert found == {
                (u, v, c)
                for u, v, c in reference
                if ((u * u + 6 * v * v) * target - c * c) % 9 == 6
            }
            matches += len(found)
    assert matches > 0 and len(totals) == 6
    print(
        "Full sweeps before and after mod 9, joint checks by modulus",
        candidates,
        matches,
        totals,
    )


def prime_count_cap(a):
    """The i-th allowed prime is at least 2i+3. Round each log down."""
    count = 0
    remaining = a
    while True:
        charge = (2 * count + 5).bit_length() - 1
        if remaining < charge:
            return count
        remaining -= charge
        count += 1


def finite_strides():
    """Certify the three stride inequalities using only integer exponents."""
    denominator = 5 * LENGTHS[4] + 3
    grid = -(-((MEDIAN + 4) * denominator) // (6 * denominator - 2))
    t = (grid - 16) // denominator
    assert 6 * grid - MEDIAN >= 2 * t + 4
    assert 5 * (grid - t - LENGTHS[4] * t) - 2 * (2 * grid - t) >= 16
    for degree in range(2, 5):
        k_bits = (LENGTHS[degree] - LENGTHS[degree - 1]) * t
        r_bits = (degree * LENGTHS[degree - 1] + 1) * t
        x_bits = (degree - 1) * k_bits + r_bits
        # Use 6 < 8 and 1 + ln X <= 1 + log2 X <= 2^bit_length(log2 X).
        charge = (degree**5 - 1) * x_bits.bit_length() + 100
        charge += 5 * (1 << (degree - 1)) * (r_bits + 3)
        assert 4 * k_bits > charge
        print(
            "Degree, log2 K, log2 R, positive margin",
            degree,
            k_bits,
            r_bits,
            4 * k_bits - charge,
        )
    print("Finite grid, t, count exponent", grid, t, 2 * grid - t)
    return grid


def bounds(m, p):
    gap = 3 * m - p // 2
    a = LOCAL_LIMIT - gap
    assert 1 <= gap <= 1_050_000 and 4 * m + 5 <= FIRST
    length = m - GAP
    shifts = [length - (SIGMA << i) for i in range(1, 5)]
    assert min(shifts) >= 9 and m - gap - 1 >= length
    b_min = 4 * m - 2 * gap - FREQUENCY - 4 * (length - 1)
    b_max = 4 * m + 3 - sum(shifts)
    assert b_min >= 18 and length - b_max >= 16 * SIGMA
    assert 7 * (1 + 4 * m + 3) < 1 << (SIGMA - ERROR_BITS)
    cutoff = gap + a + 64
    assert a + cutoff + 6 < GAP and ERROR_BITS - gap - a - 8 > 9000
    assert m - 3 * a - gap > 60_000_000 and m < 1 << 27
    k = prime_count_cap(a)
    main = 2 * m - gap
    lower = main - 19
    screened = lower - k - 2 * k.bit_length()
    print("m,p,T,a,k,lower,upper,screened", m, p, gap, a, k, lower, main + 6, screened)
    if p == MEDIAN and m == (p + 5) // 6:
        largest_m = (FIRST - 1) // 4
        level = p // 2 - 2 * largest_m - a - 9
        assert level - 3 * a > 40_000_000
        uniform = 2 * level + a - 11 - k - 2 * k.bit_length()
        print("Largest m, smallest level, uniform lower", largest_m, level, uniform)


def main():
    start = process_time()
    phase_checks()
    local_density()
    reduced()
    finite_grid = finite_strides()
    for m, p in (
        (74_999_992, 447_902_731),
        (74_999_992, 447_902_569),
        (72_507_179, MEDIAN),
        (72_507_896, MEDIAN),
        (finite_grid, MEDIAN),
    ):
        bounds(m, p)
    print("CPU seconds", process_time() - start)


if __name__ == "__main__":
    main()
