"""Signed paths, their two divisor regions, and a grid-wide square-test bound."""

from collections import defaultdict
from math import isqrt, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz

from proth_diffusion_alternating import euler
from proth_diffusion_cm import STOP, cm_mask
from proth_diffusion_pascal import index, shift
from proth_diffusion_pascalaligned import PERIOD, K, aligned
from proth_diffusion_pascalstrips import probes
from proth_diffusion_scalar import monomials, multiply, power
from proth_diffusion_slope import direct
from proth_eta import COUNT, DEPTH, EXPONENT
from proth_eta_inverse import small_primes
from proth_eta_paths import substitute
from sieve import prime_stats


def paths(size):
    """Group by signed entry state, retaining a bit for every degree below size."""
    values = {0: 1}
    mask = (1 << size) - 1
    for j in reversed(range(size.bit_length())):
        cost = (1 << j) * ((2 << j) + (-1) ** j) // 3
        following = defaultdict(int)
        for child, row in values.items():
            low = (row & -row).bit_length() - 1
            for digit in range((size - 1 - low) // cost + 1):
                v = digit - 2 * child
                if digit & ~(2 * v + 1) == 0:
                    following[v] ^= (row << (digit * cost)) & mask
        values = {v: row for v, row in following.items() if row}
    return values


def spectral_check(size):
    """Recover each signed coefficient as CT_z P(q,z) y(q,z)^v."""
    values = paths(size)
    # y = X(q^2,qz)/Delta(q). Strip the leading q in both series.
    delta = sum(1 << (i * i - 1) for i in range(1, isqrt(size) + 1, 2))
    reciprocal = power(delta, -1, size)
    factors = []
    for odd in range(1, size + 1, 2):
        for h in range(1, size // odd + 1, 2):
            frequency = odd if h % 4 == 1 else -odd
            factors.append((odd * h - 1, frequency))

    for sign in (1, -1):
        # Inversion of y is reflection in z.
        series = defaultdict(int)
        for b in range(-size, size + 1):
            cost = (2 * b * b - b) // 3
            if b % 3 != 1 and cost < size:
                series[b] ^= 1 << cost
        for m in range(size):
            v = sign * m
            assert series.get(0, 0) == substitute(values.get(v, 0), size), v
            if m + 1 == size:
                break
            following = defaultdict(int)
            mask = (1 << size) - 1
            for b, row in series.items():
                for cost, frequency in factors:
                    following[b + sign * frequency] ^= (row << cost) & mask
            series = {
                b: multiply(row, reciprocal, size)
                for b, row in following.items()
                if row
            }
    return size * (2 * size - 1)


def regions(size):
    """Parity by sign and exact low bit, from ordinary integer divisor pairs."""
    out = defaultdict(lambda: bytearray((size + 7) // 8))
    out[0, 0][0] = 1
    for b in range(1, isqrt(3 * size) + 1):
        positive = out[1, b & -b]
        negative = out[-1, b & -b]
        for c in range(2 * b - 1, 3 * (size - 1) // b + 1, 2):
            n, rem = divmod(b * c, 3)
            if rem or (b + c) % 3 == 0:
                continue
            bit = 1 << (n % 8)
            if c > 2 * b:
                positive[n // 8] ^= bit
            if c != 2 * b + 1:
                negative[n // 8] ^= bit
    return {k: int.from_bytes(v, "little") for k, v in out.items() if any(v)}


def signed_check(size):
    start = process_time()
    values = paths(size)
    collected = defaultdict(int)
    for v, row in values.items():
        assert abs(v) < size
        collected[(v > 0) - (v < 0), v & -v] ^= row
    generated = process_time() - start
    transformed = {key: substitute(row, size) for key, row in collected.items()}
    path_time = process_time() - start
    start = process_time()
    expected = regions(size)
    region_time = process_time() - start
    for v, row in values.items():
        assert all((n & -n) == (v & -v) for n in monomials(row))
    total = 0
    assert {k: v for k, v in transformed.items() if v} == expected
    for part in expected.values():
        total ^= part
    start = process_time()
    pentagonal = euler(size)
    euler_time = process_time() - start
    assert total == pentagonal
    print(
        "Precision, states, sign/level rows, paths, with substitution, regions, Euler CPU",
        size,
        len(values),
        len(expected),
        round(generated, 5),
        round(path_time, 5),
        round(region_time, 5),
        round(euler_time, 6),
    )
    return expected


def grid_check(regions_by_sign, size):
    theta = sum(
        1 << (2 * (u * u - 1) // 3) for u in range(1, isqrt(3 * size // 2) + 1) if u % 3
    )
    products = {key: multiply(theta, row, size) for key, row in regions_by_sign.items()}
    checked = common = hits = 0
    for r in range(1, 6):
        for label in range(64):
            n = index(r, label)
            if n >= size:
                break
            h = 2 + 3 * label
            target = h << (2 * r - 1)
            parts = defaultdict(int)
            for u in range(1, isqrt(target) + 1):
                if not u % 3:
                    continue
                residual = target - u * u
                if not residual:
                    parts[0, 0] ^= 1
                    continue
                for a in range(1, isqrt(residual) + 1):
                    c, rem = divmod(residual, a)
                    if rem or c % 2 == 0 or (a + c) % 3 == 0:
                        continue
                    low = 2 * (a & -a)
                    parts[1, low] ^= c > 4 * a
                    parts[-1, low] ^= c == 4 * a - 1 or c > 4 * a + 1
            for key in parts.keys() | products.keys():
                assert parts[key] == (products.get(key, 0) >> n & 1)
            plus = sum(bit for (s, _), bit in parts.items() if s >= 0) % 2
            minus = sum(bit for (s, _), bit in parts.items() if s < 0) % 2
            assert plus ^ minus == len(direct(1 + 16 * target)) % 2
            checked += 1
            common += plus & minus
            hits += plus ^ minus
    print("Grid checks, both odd, raw hits", checked, common, hits)


LIMIT = 210_000_000
LEVELS = 600_001


def local_check():
    """Independently test the complete local counts and nonzero Fourier bounds."""
    cases = frequencies = 0
    for p in small_primes(257):
        if p == 2:
            continue
        squares = {v * v % p for v in range(1, p)}
        chi_minus = 1 if p - 1 in squares else -1
        for residue in range(1, p):
            permitted = [(residue - x * x) % p in squares for x in range(p)]
            chi = 1 if residue in squares else -1
            count = (p - chi_minus - 1 - chi) // 2
            assert sum(permitted) == count
            spectrum = np.fft.rfft(permitted)
            assert max(abs(spectrum[1:])) <= p**0.5 + 1.000001
            cases += 1
            frequencies += p - 1
    print("Local conics and nonconstant frequencies", cases, frequencies)


def prime_bound():
    assert EXPONENT == 2 * DEPTH + 3 and LIMIT < STOP
    first = aligned(PERIOD, 10000)
    second = aligned(K - 3, 400)
    extra = sorted(q for q in set(first + second) if q > LIMIT)
    assert extra == [232534961, 249144601, 43185064001]
    assert all(q < 2**36 and fmpz(q).is_prime() for q in extra)
    labels = [(-pow(2, -EXPONENT, p) - 2) * pow(3, -1, p) % p for p in extra]
    assert labels == [204073650, 26601376, 21704993104]

    count, total = prime_stats(LIMIT)
    half, subtotal = prime_stats(LIMIT // 2)
    assert (count, total) == (11601626, 1182357709860117)
    assert (half, subtotal) == (6032696, 307011790722811)
    # AM-GM in two intervals. Certify the fractional powers by integers.
    assert subtotal**32 < (half**32 << 820)
    assert (total - subtotal) ** 32 < ((count - half) ** 32 << 872)
    bits = (820 * half + 872 * (count - half) + 31) // 32 + 36 * len(extra)
    nprimes = count - 1 + len(extra)
    assert (bits, nprimes) == (306341286, 11601628)
    assert LIMIT**3 < 24 << 80 and min(extra) > 6
    # e^(4 sqrt(LIMIT)+6) < 2^84000 since ln(2)>0.693.
    assert 4 * (isqrt(LIMIT) + 1) + 6 < 84000 * 693 // 1000
    assert 1 + bits < 2**30
    error = bits // 2 + 84000 + 30
    main = DEPTH - 5 - (nprimes + 83)
    assert main == 154494686 and main - 2 * (LEVELS - 1) >= error + 2
    # At most two signed divisor choices per absolute divisor for each
    # pair of labels and levels, including levels beyond our lower bound.
    max_level_bits = DEPTH + 14
    assert max_level_bits < 2**28 and COUNT == 2**26
    length = EXPONENT + 28 + 2 * max_level_bits
    collisions = (length + 5) // 6 + 3 * 63 + 2 * (26 + 28) + 1
    assert length == 664385667 and collisions < 111000000 < error
    print(
        "Prime count, product bits upper bound, discrepancy exponent, collision exponent",
        nprimes,
        bits,
        error,
        collisions,
    )
    return labels, main - 1


def archive_check(labels, exponent):
    raw = cm_mask()
    for t in labels:
        if t < COUNT:
            assert not raw[t // 8] & (1 << (t % 8))
    offset = shift(COUNT)
    counts = probes(COUNT, [])
    packed = np.frombuffer(raw, dtype=np.uint8)
    block = 1 << 16
    total = 0
    for start in range(0, len(packed), block):
        bits = np.unpackbits(packed[start : start + block], bitorder="little")
        selected = np.flatnonzero(bits).astype(np.int32)
        selected = (selected + 8 * start + offset) % COUNT
        total += len(selected)
        lower = selected < offset
        for t in counts:
            x = (t + offset) % COUNT
            counts[t] += int(
                np.count_nonzero((lower == (x < offset)) & ((selected & x) == selected))
            )
    assert total == 4798585
    opening = [counts[t] for t in (36350633, 61516457)]
    assert len(counts) == 191 and min(counts.values()) == 37155
    assert opening == [1399564, 1198658]
    assert min(counts.values()).bit_length() + exponent == 154494701
    assert min(opening).bit_length() + exponent == 154494706
    print(
        "Probes, minimum and maximum eligible counts, openings",
        len(counts),
        min(counts.values()),
        max(counts.values()),
        opening,
    )


def interval_check():
    """Count a full CRT period directly on reduced heights in both regions."""
    primes = (3, 5, 7, 11, 13)
    period = prod(primes)
    checked = 0
    for r in (18, 21):
        for h in range(2, 60, 3):
            norm = 1 + (h << (2 * r + 3))
            if any(norm % p == 0 for p in primes):
                continue
            for level in (0, 1, 2):
                for sign in (-1, 1):
                    b0 = (-sign - (4 << (2 * level))) % 8
                    b = b0 + 8 * np.arange(period, dtype=np.int64)
                    radicand = (h << (2 * r - 1 - 2 * level)) - b * (
                        (b << (2 * level + 2)) + sign
                    )
                    assert np.all(radicand % 8 == 1)
                    # Test a full period of local conditions, including the
                    # modular extension beyond the real interval.
                    actual = np.ones(period, dtype=bool)
                    expected = 1
                    for p in primes:
                        squares = {x * x % p for x in range(1, p)}
                        actual &= np.isin(radicand % p, list(squares))
                        chi = 1 if norm % p in squares else -1
                        expected *= (p - (-1) ** (p // 2) - 1 - chi) // 2
                    assert int(actual.sum()) == expected
                    checked += 1
    print("Full reduced CRT periods and positions", checked, period * checked)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    print("Individual signed state checks", spectral_check(80))
    for size in (2048, 4096, 8192):
        signed = signed_check(size)
    grid_check(signed, size)
    local_check()
    interval_check()
    archive_check(*prime_bound())
    print("Internal CPU", round(process_time() - start, 5))
