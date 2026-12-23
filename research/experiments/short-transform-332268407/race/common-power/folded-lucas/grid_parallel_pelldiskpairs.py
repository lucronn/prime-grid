"""Check the two reflected disk projections and the relative trace of each far band."""

from collections import Counter, defaultdict
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from grid_parallel_pelldisk import SHIFT, H, M, build_z
from grid_parallel_pelldiskdual import theta_unit
from grid_parallel_pelldisketa import multiply
from grid_parallel_pelldisklead import strikes
from grid_parallel_pelldisklowrank import gray
from grid_parallel_pelldiskmix import coefficients
from grid_parallel_pelldiskstride import evaluate, pieces


def parity(n):
    """Direct positive x²+8y² count modulo two."""
    bit = 0
    for y in range(1, isqrt((n - 1) // 8) + 1):
        square = n - 8 * y * y
        bit ^= isqrt(square) ** 2 == square
    return bit


def split(table, size, origin, width):
    """Keep the two nearby row families and each distant band separate."""
    groups = defaultdict(dict)
    for i, start, low, family, mask in pieces(size, origin, width):
        row = table[gray(i)]
        window = (row >> start if start >= 0 else row << (-start)) % (1 << width)
        band = family if family < 2 else (origin - i - 1).bit_length()
        assert (family, mask) not in groups[band]
        groups[band][family, mask] = window
        if 2 * origin == size and family == 0 and size >= 32 * width**2:
            assert low == mask - mask.bit_count() // 2
    return {band: evaluate(group, width) for band, group in groups.items()}


def trace_support(size, origin, width, v, counts):
    """Check the shift and theta units of every retained relative conjugate."""
    period = 1 << v
    i = origin - period
    quotient = origin**2 // (2 * size)
    mask = gray(i)
    minimum = (mask.bit_count() - i) // 2
    for base in range(0, size, period):
        for k in (base, base + period - 1):
            # The extra B at bit v-2 cancels its power of t in the relative dual.
            order = 0
            for bit in range(size.bit_length() - 1):
                step = 1 << bit
                if mask & step:
                    root = min(k % (4 * step), (-1 - k) % (4 * step))
                    order += step - root
            uk = k * (k + 1) // (2 * size)
            shift = quotient - uk + order - minimum + k - i
            odd_band = (origin - k) // period % 2
            selected = k <= i and odd_band and quotient - uk < width
            assert (shift < width) == bool(selected)
            counts["conjugates"] += 1
            if not selected:
                continue
            assert 1 <= shift == quotient - uk
            precision = width - shift
            numerator = 1
            denominator = theta_unit(4 * size, 2 * size - 2 * k - 1, precision)
            for bit in range(size.bit_length() - 1):
                if bit != v - 2 and not mask & (1 << bit):
                    continue
                modulus = 8 << bit
                root = min((2 * k + 1) % modulus, (-2 * k - 1) % modulus)
                sibling = theta_unit(modulus, modulus // 2 - root, precision)
                numerator = multiply(numerator, sibling, precision)
                denominator = multiply(
                    denominator, theta_unit(modulus, root, precision), precision
                )
            assert numerator == denominator
            counts["units"] += 1


def band_parity(size, origin, label, period, counts):
    """Use odd multiples of period until both projected exponents are exhausted."""
    bit = 0
    for offset in range(period, origin, 2 * period):
        for sign in (1, -1):
            n = (2 * (origin - offset) + sign) ** 2 - 4 * origin**2 + 8 * size * label
            if n <= 0:
                return bit
            bit ^= parity(n)
            counts["band slots"] += 1
    return bit


def reduced(height, origin, width, table, counts):
    size = 1 << height
    s = (origin & -origin).bit_length() - 1
    if 2 * s < height + 1 or (4 * (origin - origin**2 // size)) % width:
        return
    if origin + 2 * size * (width - 1) >= min(size - origin, origin) * (1 << (s - 1)):
        return
    values = split(table, size, origin, width)
    levels = range(width.bit_length() - 1, s)
    counts["grids"] += 1
    for v in levels:
        trace_support(size, origin, width, v, counts)
    previous = 0
    for label in range(width):
        target = parity(1 + 4 * origin + 8 * size * label)
        mirror = parity(1 - 4 * origin + 8 * size * label) if label else 0
        primary = int(values[0][label])
        assert primary ^ previous == target ^ mirror
        previous = primary
        near = int(values[1][label]) if 1 in values else 0
        far = 0
        for v in levels:
            observed = int(values[v][label]) if v in values else 0
            assert observed == band_parity(size, origin, label, 1 << v, counts)
            counts["bands"] += 1
            counts["band ones"] += observed
            far ^= observed
        assert near ^ far == primary ^ target
        counts["pairs"] += 1
        if 2 * origin == size:
            counts["midpoint pairs"] += 1
            if size >= 32 * width**2:
                entry = 1 + 4 * width**2 + 8 * size * (label - width // 2)
                simple = 0
                if label >= width // 2:
                    simple ^= parity(entry + 4 * (origin - width))
                if label > width // 2:
                    simple ^= parity(entry - 4 * (origin - width))
                assert far == simple
                counts["midpoint far"] += 1


def residues(z, p):
    square = p * p
    return p, int(z % square) * pow(2, SHIFT, square) % square, pow(2, M, square)


def first_screen(z):
    """Certify zero marks among the first survivor's auxiliary projections."""
    tests = [residues(z, 3), residues(z, 5), *strikes(z)]
    tests.extend(residues(z, p) for p in (115399, 120907))
    witnesses = [item for item in tests if item[0] <= 317]
    assert all(
        fmpz(q).is_prime() and (q, a, b) == residues(z, q) for q, a, b in witnesses
    )
    unresolved = []
    certified = 0
    for sign in (1, -1):
        for label in range(int(sign < 0), 61 + int(sign < 0)):
            for p, shift, step in tests:
                n = 1 + sign * shift + label * step
                if n % p or n % (p * p) == 0:
                    continue
                if p % 8 == 1 and not any(
                    pow(p * (1 + sign * offset + label * hop), (q - 1) // 2, q) == q - 1
                    for q, offset, hop in witnesses
                ):
                    continue
                assert fmpz(p).is_prime()
                assert (p, shift, step) == residues(z, p)
                certified += 1
                break
            else:
                unresolved.append((sign, label))
    assert certified == 115
    assert unresolved == [
        (1, 10),
        (1, 22),
        (1, 36),
        (1, 60),
        (-1, 5),
        (-1, 13),
        (-1, 15),
    ]
    _, shift, step = residues(z, 7)
    assert (1 - shift + 61 * step) % 7 == 0 and (1 - shift + 61 * step) % 49
    print("Zero certificates and unresolved signed labels", certified, unresolved)


def prize():
    z = build_z()
    gap = M - SHIFT
    assert gap - z.bit_length() == 617735
    assert 2 * (SHIFT - 2) >= M - 2 and z % 4 == 1 and H == 1 << 30
    for label in (1, 61, 1 + 15 * 71_582_780):
        threshold = (label << gap) // z
        slots = (threshold + 1) // (2 * H) + (threshold - 1) // (2 * H)
        print("Label, far parity slot count bit length", label, slots.bit_length())
        if label == 61:
            assert slots.bit_length() == 617712
    first_screen(z)
    # For the first survivor, the reflected mark is zero by the exact divisor 7.
    rows = windows = bits = 0
    for r in range(62):
        mask = gray(r)
        first = mask + (r - mask.bit_count()) // 2
        if first > 61:
            continue
        rows += 1
        for w in range(first, 62):
            column = evaluate({(0, mask): 1 << w}, 64)
            windows += 1
            bits += int(column[60]) ^ int(column[61])
    assert (rows, windows, bits) == (32, 1280, 591)
    print(
        "First survivor primary rows, window positions, active coefficient bits",
        rows,
        windows,
        bits,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    counts = Counter()
    for h in range(7, 14):
        rows = coefficients(h, (h + 1) // 2)
        for lead, gap_bits in ((1, 1), (1, 2), (5, 3), (9, 4), (1, 3), (1, 4)):
            j = lead << (h - gap_bits)
            for exponent in range(3, h - 3):
                reduced(h, j, 1 << exponent, rows, counts)
    print(dict(counts))
    prize()
    print("CPU seconds", process_time() - start)
