"""Replay unsigned parity-word sieving against independent modular checks."""
import argparse
import json
from pathlib import Path


START = 332_192_807
RECORD = Path(__file__).with_name("control.json")


def transition_mask(pair, width, h):
    """Select a bit preceded by h opposite bits, oldest at the low end."""
    mask = (1 << width) - 1
    if h == 0:
        return mask
    changes = pair ^ (pair << 1)
    # Require a transition here and none at the previous h-1 positions.
    if h == 1:
        return (changes >> width) & mask
    blocked = changes << 1
    covered = 1
    while covered < h - 1:
        step = min(covered, h - 1 - covered)
        blocked |= blocked << step
        covered += step
    return ((changes & ~blocked) >> width) & mask


def check_masks(width):
    """Test each bit against its literal h+1 bit pattern, including j=0."""
    bits = 0
    for h in range(width):
        high = 1 << h
        patterns = (high, high - 1)
        if width == 4:
            pairs = range(1 << (2 * width))
        else:
            # Force both signs at either edge and corrupt the oldest required bit.
            pairs = set()
            for j in (0, 1, width // 2, width - 1):
                shift = width + j - h
                for pattern in patterns:
                    pairs.add(pattern << shift)
                    pairs.add((pattern ^ 1) << shift)
        for pair in pairs:
            selected = transition_mask(pair, width, h)
            for j in range(width):
                window = (pair >> (width + j - h)) & (2 * high - 1)
                assert bool(selected & (1 << j)) == (window in patterns)
                bits += 1
    return bits


def parity_hits(width, q, limit, start, rows):
    """Yield (n,u) with odd |u| < limit and q dividing u*2^n + 1."""
    radix = 1 << width
    mask = radix - 1
    assert 2 <= limit < q < radix and q % 2 and limit % 2 == 0
    inverse = -pow(q, -1, radix) & mask
    residue = -pow(2, width - start, q) % q
    previous = 0
    for offset in range(-width, rows, width):
        current = residue * inverse & mask
        # q*current has low word radix-residue. Adding residue carries once.
        assert (q * current & mask) == radix - residue
        residue = 1 + ((q * current) >> width)
        assert residue == -pow(2, -(start + offset + width), q) % q
        if offset >= 0:
            pair = (current << width) | previous
            # The stronger threshold uses the largest allowed |u|, limit-1.
            # It reaches h=width-1 for limit=2 and q >= radix/2.
            h = (q // (limit - 1)).bit_length() - 1
            selected = transition_mask(pair, width, h)
            conservative = transition_mask(pair, width, (q // limit).bit_length() - 1)
            assert selected & ~conservative == 0
            selected &= (1 << min(rows - offset, width)) - 1
            while selected:
                j = (selected & -selected).bit_length() - 1
                selected &= selected - 1
                positive = current & (1 << j)
                # Bits j through width+j-1 precede the sign bit. At j=0
                # the entire window is previous, avoiding a native shift by width.
                window = (pair >> j) & mask
                if not positive:
                    window ^= mask
                magnitude = 1 + ((q * window) >> width)
                assert magnitude % 2 == 1 and 0 < magnitude < q
                if magnitude < limit:
                    yield start + offset + j, magnitude if positive else -magnitude
        previous = current


def reference(q, limit, start, rows):
    for n in range(start, start + rows):
        power = pow(2, n, q)
        if limit <= 64:
            for u in range(1 - limit, limit, 2):
                if (u * power + 1) % q == 0:
                    yield n, u
        else:
            # Each sign has at most one solution in 0 < k < limit < q.
            inverse = pow(power, -1, q)
            for u in (-inverse, q - inverse):
                if u % 2 and abs(u) < limit:
                    assert (u * power + 1) % q == 0
                    yield n, u


def check_cases(width, cases):
    result = dict(cases=0, rows=0, direct_divisions=0, inverse_rows=0, hits=0)
    for q, limit, start, rows in cases:
        actual = list(parity_hits(width, q, limit, start, rows))
        expected = list(reference(q, limit, start, rows))
        assert actual == expected, (width, q, limit, start, rows, actual, expected)
        result["cases"] += 1
        result["rows"] += rows
        result["hits"] += len(actual)
        if limit <= 64:
            result["direct_divisions"] += rows * limit
        else:
            result["inverse_rows"] += rows
    return result


def boundaries(width):
    # Odd composites are intentional. The arithmetic uses only coprimality to 2.
    for limit in (2, 4, 64, 1 << 24, 1 << (width - 1)):
        for q in sorted({limit + 1, 2 * limit - 1, 2 * limit + 1,
                         (1 << (width - 1)) + 1, (1 << width) - 1}):
            if q < (1 << width):
                for rows in (1, width - 1, width, width + 1, 2 * width + 3):
                    yield q, limit, 2 * width, rows


def run():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    report = {"exhaustive_4bit_mask_positions": check_masks(4)}
    for width in (32, 64):
        moduli = [131, 191, 257, 383, 1009, 65537, 67108859, 2147483647, 4294967291]
        if width == 64:
            moduli.extend([(1 << 61) - 1, (1 << 64) - 59])
        cases = [(q, 64, START, 4 * width) for q in moduli]
        report[str(width)] = dict(mask_positions=check_masks(width),
                                  threshold=check_cases(width, cases),
                                  boundaries=check_cases(width, boundaries(width)))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="save the first verified result")
    args = parser.parse_args()
    output = json.dumps(run(), indent=2) + "\n"
    if args.record and not RECORD.exists():
        with RECORD.open("x") as stream:
            stream.write(output)
    if RECORD.exists() and RECORD.read_text() != output:
        raise ValueError("result differs from control.json")
    print(output, end="")
