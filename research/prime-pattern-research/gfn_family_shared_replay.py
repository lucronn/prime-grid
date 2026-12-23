"""Run the actual shared carry with reduced rings and full-width corrections."""

from collections import Counter
from itertools import islice
from pathlib import Path
from random import Random
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from gmpy2 import mpz, powmod

import gfn_family_shared_backend as backend
from gfn_discovery_parity_grid import PRIMES, VARIABLE, axis, select
from gfn_family_shared_check import CHECK, FIRST, INSIDE, SHIFT, WIDTH, prior, walk
from gfn_family_shared_rows import SPAN, inputs


def plans():
    """Pick the extreme public radices and fill missing shifts, before screening."""
    columns = axis()
    rows = select(columns)
    edges = []
    for row in rows:
        for j in ((row.unique & -row.unique).bit_length()-1, row.unique.bit_length()-1):
            value, triple = columns[j]
            edges.append((row.key*value, row.d, row.pair+triple))
    chosen = {}
    shifts = set()

    def add(p):
        chosen[p.radix] = p
        shifts.add(p.d & -p.d)

    add(backend.plan())
    add(backend.ordinary.plan())
    for radix, d, indices in [min(edges), max(edges), *edges]:
        if d & -d in shifts and len(chosen) >= 4:
            continue
        p = backend.ordinary.Plan([VARIABLE[i] for i in indices], list(PRIMES[:6]), d, Counter())
        assert p.radix == radix and len(set(indices)) == 5
        add(p)
    assert shifts == {2, 4, 8, 16, 32, 512}
    assert min(chosen) == min(edges)[0] and max(chosen) == max(edges)[0]
    return list(chosen.values())


def fixture(p, cases, public):
    ring = mpz(p.radix)**8+1
    rng = Random(2026122343102+p.radix)
    stream = bytearray()
    for label, blocks in cases:
        ends, records, corrections = [mpz(3)], [], []
        for bits in blocks:
            stream.extend(bits.to_bytes(SPAN//8, "big"))
            widths, words = prior.chunks(mpz(bits), CHECK)
            assert widths == [FIRST]+[WIDTH]*INSIDE
            c = sum(word << i for i, word in enumerate(reversed(words)))
            if public and label == "public":
                row = walk(ends[-1], words, ring, False)
                record = row.acc
                assert c == row.correction
            else:
                record = rng.randrange(1, int(ring))
            expected = (powmod(record, (1 << WIDTH)-2, ring)
                        * powmod(ends[-1], 1 << SHIFT, ring)
                        * powmod(3, c, ring)) % ring
            if public and label == "public":
                assert expected == row.end
            ends.append(expected)
            corrections.append(c)
            records.append(record)
        if public and label == "public":
            # One independent power of the entire 4,194,305-bit prefix.
            head = mpz(1)
            for bits in blocks:
                head = (head << SPAN)+bits
            assert powmod(3, head, ring) == ends[-1] != 0
        for value in (*corrections, *ends, *records):
            stream.extend(f"{value:x}\n".encode())
    return stream


def main():
    cases = list(islice(inputs(), 3))
    assert [name for name, _ in cases] == ["public", "maximum", "zero"]
    total = 0
    tested = plans()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for i, p in enumerate(tested):
            backend.stage(folder, p)
            binary = backend.compile_cpp(folder, "gfn_family_shared_replay")
            data = fixture(p, cases, i == 0)
            result = run([binary], input=data, stdout=PIPE, check=True, timeout=30)
            d, c, checks = map(int, result.stdout.split())
            assert (d, c) == (p.d, p.radix)
            total += checks
            print("Multiplier, radix, checked coefficients", d, c, checks)
    print("Plans, clean schedules, rejected endpoints, interrupted, coefficients",
          len(tested), 3*len(tested), len(tested), len(tested), total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
