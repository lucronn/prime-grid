"""Verify the multiword GFN scheduler against the entire production bit stream."""

from argparse import ArgumentParser
from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from io import BytesIO
from math import prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_stream as stream
from gfn_checks import SPAN, lengths
from gfn_coded_rows import accumulate_rows
from gfn_discovery_host import MIXED_BLOCK, PLAIN_BLOCK
from gfn_joint_rows import MIXED, TOTAL, maximum_correction, rhs_cost
from mersenne_direct_checks import plan


# Independent extraction, latest chunk first, with 36 little-endian limbs per row.
@dataclass(frozen=True)
class Reference:
    d: int
    mixed: int
    total: int
    transitions: int
    rows: int
    endpoint: tuple[int, int]
    digest: str


ORIGINAL = Reference(stream.D, MIXED, TOTAL, 214_802, 636, stream.BOUNDARIES[318][1],
                     "dd8a80b7fc2aa6d6dc1cb21298f1951d31d435f64f8c0f88212028f0bfb4ade1")
CLIPPED = (
    Reference(2_911_999_663, 131_866_246, 333_192_837, 214_382, 636, (665733071, 978638765),
              "d9dde39adda3240cb7c94ed93874946af1a272a8e423c09bd6eca949107f5831"),
    Reference(2_468_413_481, 130_866_214, 332_192_805, 213_752, 634, (140319333, 405013312),
              "27d71123ba75d0753ce4afc17dc80c247de7dfcd8e47180659e603ba0ef0ecc2"),
)
PACKED = (
    Reference(3_536_515_844, 249_306_678, 333_192_757, 212_030, 636, (56115230, 114474181),
              "ad85e9467bc9f11176698571f2125cb87808e40b077f801e75dc49ea6d7c8179"),
    Reference(3_256_033_660, 248_306_646, 332_192_725, 211_400, 634, (810445683, 530356615),
              "7bcfd0628e70fa85c9bc568736cff416689d3d89c011ebf04e8d90a798839495"),
)


def build(folder):
    binary = folder/"long_rows"
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib", Path(__file__).with_suffix(".cpp"),
         "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=30)
    return binary


def encode(span, chunks):
    assert len(chunks) == span.interiors+1
    runs = [plan(span.block, k, span.first+k*span.interiors)[0] for k in (0, 1)]
    header = f"{span.first} {span.block} {len(chunks)} {runs[0]} {runs[1]} "
    return (header+" ".join(format(x, "x") for x in chunks)+"\n").encode()


def evaluate(binary, data):
    report = run([binary], input=data, capture_output=True, check=True, timeout=30)
    for line in report.stdout.splitlines():
        squares, products, scaled, acc, seed, witness = line.split()
        yield (int(squares), int(products), int(scaled)), (int(acc, 16), int(seed, 16), int(witness, 16))


def verify(span, k, row, correction):
    counts, powers = row
    shift = span.first+k*span.interiors
    assert powers == ((1 << span.block)-(1 << k), 1 << shift, correction)
    squares, products = rhs_cost(span.block, k, shift, correction, True)
    run_width = plan(span.block, k, shift)[0]
    leading = correction.bit_length() > max(shift, span.block-run_width)
    assert counts == (squares, products, correction.bit_count()-leading)


def terminal(d, shift, length, end, components=()):
    """Compare H, the Euler power and each side power to a fresh exponent."""
    w = prod(components)
    for divisor in dict.fromkeys((w, 1, *components)):
        for h, p in zip(end, stream.MODULI, strict=True):
            reduced = pow(d << shift, length, 2*divisor*(p-1))
            exponent, remainder = divmod(reduced, 2*divisor)
            assert not remainder and pow(h, w//divisor, p) == pow(3, exponent, p)


def replay(binary, step, odd, zeros=stream.SHIFT*stream.L-1, ref=ORIGINAL):
    mixed = odd.bit_length()-1
    total = mixed+zeros
    assert (mixed, total) == (ref.mixed, ref.total)
    data = odd.to_bytes((mixed+8)//8, "big")
    offset = 8*len(data)-mixed
    seed = (3, 3)
    batch = BytesIO()
    expected = []
    transitions = 0
    start = 0
    for size in lengths(total, PLAIN_BLOCK):
        block = MIXED_BLOCK if start < mixed else PLAIN_BLOCK
        span = stream.Interval(start, size, block, 2)
        samples = tuple(stream.records(step, data, offset, seed, span))
        end, states, corrections = accumulate_rows(samples, span, odd, (0, 1))
        assert end == stream.independent(seed, odd, start, span.size)
        batch.write(encode(span, [sample[3] for sample in samples]))
        transitions += len(samples)
        for k, correction in enumerate(corrections):
            expected.append((span, k, correction, seed, states, end))
        seed = end
        start += size
    assert start == total and seed == ref.endpoint and transitions == ref.transitions
    endpoint = seed

    digest = sha256()
    widths = Counter()
    totals = [0, 0, 0]
    for row, (span, k, correction, seed, states, end) in zip(
            evaluate(binary, batch.getvalue()), expected, strict=True):
        verify(span, k, row, correction)
        counts, (a, b, c) = row
        digest.update(c.to_bytes(288, "little"))
        widths[k, c.bit_length()] += 1
        totals = [x+y for x, y in zip(totals, counts, strict=True)]
        for j, p in enumerate(stream.MODULI):
            value = pow(states[j][k], a, p)*pow(seed[j], b, p)*pow(3, c, p)
            assert value % p == end[j]
    assert len(expected) == ref.rows and digest.hexdigest() == ref.digest
    print("D, steps, transitions, rows, modular checks", ref.d, total, transitions, len(expected), 2*len(expected))
    print("Row and correction lengths", sorted(widths.items()))
    print("RHS squares, products, scaled squares", *totals)
    print("Correction digest", digest.hexdigest())
    return endpoint


def controls(binary):
    # Saturation, carry across a limb, leading ties, low seed shifts and very short examples.
    spans = [stream.Interval(0, size, block, 2) for size, block in
             ((6, 2), (100, 20), (194, 65), (SPAN, MIXED_BLOCK),
              (SPAN, PLAIN_BLOCK), (TOTAL % SPAN, PLAIN_BLOCK))]
    for span in spans:
        first, block, n = span.first, span.block, span.interiors
        full = [(1 << first)-1]+[(1 << block)-1]*n
        cases = [full, [0]*(n+1), [1 << (first-1)]+[0]*n, [0]*n+[1 << (block-1)]]
        results = iter(evaluate(binary, b"".join(encode(span, words) for words in cases)))
        for words in cases:
            for k in (0, 1):
                correction = sum(w << (k*i) for i, w in enumerate(reversed(words)))
                if words == full:
                    assert correction == maximum_correction(block, k, first, n)
                verify(span, k, next(results), correction)
        assert next(results, None) is None
    damaged_inputs(binary, spans[-1])
    print("Synthetic rows, malformed inputs, changed corrections", len(spans)*8, 2, 4)


def damaged_inputs(binary, span):
    first, block, n = span.first, span.block, span.interiors
    full = [(1 << first)-1]+[(1 << block)-1]*n
    # A short input and a chunk with one excess bit must fail before any row is returned.
    valid = encode(span, full)
    for damaged in (valid.rsplit(b" ", 1)[0], encode(span, [1 << first]+full[1:])):
        result = run([binary], input=damaged, capture_output=True, timeout=5)
        assert result.returncode == 1 and not result.stdout
    # A shift or silent 64-bit truncation still fits. Require exact agreement with the trusted words.
    for changed in (full[-1] >> 1, full[-1] & ((1 << 64)-1)):
        rows = evaluate(binary, encode(span, full[:-1]+[changed]))
        for k, (_, powers) in zip((0, 1), rows, strict=True):
            assert powers[2] != maximum_correction(block, k, first, n)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--clipped", action="store_true", help="test both shift-48 products")
    parser.add_argument("--packed", action="store_true", help="test both doubled grids including order checks")
    args = parser.parse_args()
    with TemporaryDirectory() as name:
        folder = Path(name)
        binary = build(folder)
        controls(binary)
        step = stream.build(folder)
        if not (args.clipped or args.packed):
            end = replay(binary, step, stream.verified_odd(stream.D, stream.L))
            terminal(stream.D, stream.SHIFT, stream.L, end)
        if args.clipped:
            for ref in CLIPPED:
                end = replay(binary, step, stream.verified_odd(ref.d, stream.L), 48*stream.L-1, ref)
                terminal(ref.d, 48, stream.L, end)
        if args.packed:
            import gfn_packed_schedule as packed

            for ref in PACKED:
                end = replay(binary, step, *packed.exponent(ref.d), ref)
                terminal(ref.d, packed.grid.SHIFT, packed.grid.L, end, packed.components(ref.d))
