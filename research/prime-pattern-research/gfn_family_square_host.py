"""Matched host screens. Pass the authenticated square family's 40-bit mask."""

from argparse import ArgumentParser
from array import array
from collections import Counter
from dataclasses import dataclass
from functools import cache
from itertools import chain, permutations
from math import lcm, prod
from pathlib import Path
from struct import pack, unpack_from
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import fmpz
from gmpy2 import powmod

from gfn_discovery_fingerprint_host import PRIMARY, HEADER, configuration, manifest, serial_source, windows
from gfn_discovery_grid_reference import RADIX, WIDTH, fold, keys
from gfn_family_square_census import VARIABLE, plan
from gfn_family_square_census_check import direct
from gfn_family_square_prune_stock import subset
from gfn_family_square_supply import HIGH, N
from gfn_strided_mask import PRIMES

WORD = (1 << 64)-1
SOURCE = Path(__file__).with_suffix(".cpp")
ORDERS = list(permutations(range(3)))
RAW_MS = 70.374079


def graph(rows, columns, recipe, keep):
    seeds, products, scale, left, right = recipe
    # Transform the 58 field complements and the distinct small column brackets.
    terms = left + [right[j][::-1] for j in keep]
    raw = sorted({a for a, _ in terms})
    transformed = sorted({b for _, b in terms})
    needed = set(raw+transformed)
    for i in reversed(range(len(products))):
        if len(seeds)+i in needed:
            needed.update(products[i])
    if len(keep)==len(columns):
        needed.update(range(len(seeds)+len(products)))
    renumber = {v: i for i, v in enumerate(sorted(needed))}
    retained = [p for i, p in enumerate(seeds) if i in needed]
    assert len(retained) in (258, 363) and retained[:2]==[2, 5]
    assert retained[-58:]==list(VARIABLE)
    ops = [(renumber[a], renumber[b]) for i, (a, b) in enumerate(products)
           if len(seeds)+i in needed]
    base = [p*p if 5 < p <= 2017 else p for p in retained]
    one = {v: i for i, v in enumerate(raw)}
    two = {v: i for i, v in enumerate(transformed)}
    encoded = [(one[a], two[b]) for a, b in terms]
    sizes = len(base), len(ops), renumber[scale], len(keep), len(raw), len(transformed)
    print("Seeds, products, scale, columns, raw, transformed", sizes,
          "calls before tags (synthetic)", 21*len(base)+58+len(ops)+2)
    assert all(0 < row.key < 1<<128 for row in rows)
    assert min(row.key for row in rows)*min(columns)*5 > HIGH
    return b"".join((
        pack("<6I", *sizes),
        array("Q", base).tobytes(),
        array("I", chain.from_iterable(ops)).tobytes(),
        array("I", (renumber[i] for i in raw+transformed)).tobytes(),
        array("I", chain.from_iterable(encoded)).tobytes(),
        array("I", keep).tobytes(),
        b"".join(r.key.to_bytes(16, "little") for r in rows),
        array("Q", (columns[j] for j in keep)).tobytes(),
        b"".join(r.unique.to_bytes(375, "little") for r in rows),
    ))


def prepare(folder, path):
    start = process_time()
    incumbent = configuration(0).payload()
    assert manifest(incumbent)==PRIMARY
    for name, text in incumbent.items():
        (folder/name).write_text(text)
    (folder/HEADER).write_text("#define FINGERPRINT_SERIAL\n"+incumbent[HEADER])
    source = serial_source(folder, incumbent)
    (folder/"incumbent.hpp").write_text(source[:source.index("struct Screen {")]+"}\n")
    before = process_time()
    rows, columns, live = subset(path)
    keep_mask = 0
    for row in live:
        keep_mask |= row
    indices = [j for j in range(len(columns)) if keep_mask>>j & 1]
    assert len(indices)==2654
    recipe = plan(rows, columns)
    first = graph(rows, columns, recipe, range(len(columns)))
    second = graph(rows, columns, recipe, indices)
    print("One-off CPU seconds, incumbent archive then geometry, selection and both graphs",
          round(before-start, 5), round(process_time()-before, 5))
    return first+second, rows, columns, indices


@cache
def passing(start, shift):
    live = bytearray([1])*WIDTH
    for p in PRIMES:
        first = (pow(-(1<<shift), -1, p)-start) % p
        live[first::p] = bytes(len(range(first, WIDTH, p)))
    passed = [t for t in range(start, start+WIDTH) if live[t-start]
              and powmod(2, t << (shift-1), 1+(t<<shift)) == 1]
    return sum(live), passed


@dataclass(frozen=True)
class Panel:
    bits: int  # incumbent bits except the 40-bit public control
    start: int
    order: tuple

    def fixture(self, y, audit):
        sample = root = 0
        if audit:
            _, passed = passing(self.start, 23)
            sample = next(t for t in passed if fmpz(1+(t<<23)).is_prime())
            q = 1+(sample<<23)
            if self.bits!=40:
                g = next(g for g in range(2, 256) if pow(g, (q-1)//2, q)==q-1)
                root = pow(g, 2*sample, q)*pow(5*y, -1, q) % q
                assert pow(5*y*root, N, q)==q-1
        return (pack("<5Q", self.start, sample, root & WORD, root>>64, self.bits)
                + array("I", self.order).tobytes())


def schedule(audit, replication):
    cases = [Panel(40, 1<<16, (1, 2))] if audit else [Panel(81, 3<<57, (0, 1, 2))]
    for rep in ((2, 3) if replication else (0, 1)):
        for i, (bits, start, _) in enumerate(windows(rep)):
            assert ((start<<22)+1).bit_length()==bits
            assert ((start<<23)+1).bit_length()==bits+1
            first = ORDERS[((rep%2)*16+i)%6]
            if replication:
                first = first[::-1]
            cases.append(Panel(bits, start, (0, 1, 2) if audit else first+first[::-1]))
    all_starts = sorted(t for run in range(4) for _, t, _ in windows(run))
    assert len(all_starts)==64 and all(b-a>=WIDTH for a, b in zip(all_starts, all_starts[1:]))
    assert len({p.start for p in cases})==len(cases)==33
    return cases


def key_hash(values):
    return fold((v>>offset)&0xffffffff for v in values for offset in (0, 32, 64))


def shallow_reference(rows, columns):
    """Reconstruct every shallow strike with direct powers and a batch inverse."""
    start = 1<<16
    primes = [1+(t<<23) for t in range(start, start+WIDTH) if fmpz(1+(t<<23)).is_prime()]
    assert primes==[1+(t<<23) for t in passing(start, 23)[1]]
    stream = direct([r.key for r in rows], columns, [r.unique for r in rows], primes)
    offset = 0
    found = set()
    for q in primes:
        _, _, length = unpack_from("<III", stream, offset)
        offset += 12
        for code in unpack_from(f"<{length}I", stream, offset):
            found.add((q>>23, *divmod(code, len(columns))))
        offset += length*4
    assert len(stream)-offset==336*len(columns)
    return found


def exact(panel, rows, columns, keep):
    # Ordinary powers of the actual axes, independent of the pair recipe.
    _, passed = passing(panel.start, 23)
    t = next(t for t in passed if fmpz(1+(t<<23)).is_prime())
    q = 1+(t<<23)
    multiplier = 1 if panel.bits==40 else 5
    scale = prod(VARIABLE)**4*lcm(*{r.m for r in rows})
    left = [int(RADIX*powmod(scale//r.key, N, q)%q) for r in rows]
    right = [int(-RADIX*powmod((scale%q)*multiplier*y, N, q)%q) for y in columns]
    result = {1: key_hash(left+right), 2: key_hash(left+[right[j] for j in keep])}
    if panel.bits!=40:
        result[0] = key_hash(keys(passing(panel.start, 22)[1][0], 5))
    return result


def invoke(binary, data, y, audit, replication):
    panels = schedule(audit, replication)
    fixtures = b"".join(p.fixture(y, audit) for p in panels)
    body = data+pack("<I", len(panels))+fixtures
    command = [binary] if audit else [binary, "--time"]
    result = run(command, cwd=binary.parent, input=body, stdout=PIPE, check=True, timeout=120)
    lines = iter(result.stdout.splitlines())
    for i, panel in enumerate(panels):
        for order, arm in enumerate(panel.order):
            line = next(lines).split()
            assert len(line)==11 and list(map(int, line[:2]))==[i, arm]
            mask, count, digest, key, checks, hits, hit_digest = map(int, line[2:9])
            expected, passed = passing(panel.start, 23 if arm else 22)
            assert (mask, count, digest)==(expected, len(passed), fold(passed))
            records = []
            if audit:
                for _ in range(hits):
                    tag, t, x, j = next(lines).split()
                    assert tag==b"H"
                    records.append((int(t), int(x), int(j)))
                assert records==sorted(set(records))
                assert fold(chain.from_iterable(records))==hit_digest
            if panel.bits!=40:
                assert hits==hit_digest==0
            yield i, panel, order, arm, count, key, checks, records, tuple(map(float, line[-2:]))
    assert next(lines, None) is None


def audit(binary, data, rows, columns, keep, replication):
    checked = Counter()
    shallow = {}
    counts = {}
    replay = invoke(binary, data, columns[0], True, replication)
    for i, panel, order, arm, n, digest, checks, records, _ in replay:
        if order==0:
            expected = exact(panel, rows, columns, keep)
        assert digest==expected[arm], (i, arm, digest, expected[arm])
        if i:
            counts[i, arm] = checks
        else:
            shallow[arm] = set(records)
            for t, x, j in records:
                q = 1+(t<<23)
                assert (rows[x].unique>>j)&1
                assert pow(rows[x].key*columns[j], N, q)==q-1
        checked[arm] += n
    eligible = set(keep)
    assert shallow[1]==shallow_reference(rows, columns)
    assert shallow[2]=={r for r in shallow[1] if r[2] in eligible}
    assert (len(shallow[1]),len(shallow[2]))==(24_583,21_721)
    print("Full joins by arm, 40-bit matches B/C", dict(checked), *(len(s) for s in shallow.values()))
    print("32 high panels, gate totals, direct sample keys, both planted signs and false tags passed")
    return counts


def timing(binary, data, y, counts, replication):
    times = np.zeros((32, 2, 3, 2))
    labels = np.zeros(32, dtype=int)
    passes, checks = Counter(), Counter()
    replay = invoke(binary, data, y, False, replication)
    for i, panel, order, arm, n, digest, checked, _, seconds in replay:
        if i==0:
            continue
        assert not digest and counts[i, arm]==checked
        labels[i-1] = panel.bits
        times[i-1, order//3, arm] = seconds
        if order < 3:
            passes[arm] += n
            checks[arm] += checked
    assert (times>0).all()
    print("High passes, exact confirmations A/B/C per sweep",
          [passes[i] for i in range(3)], [checks[i] for i in range(3)])
    for clock, label in enumerate(("CPU", "Wall")):
        runs = times[:,:,:,clock]
        total = runs.sum(axis=(0, 1))
        windows = runs.sum(axis=1)
        panels = windows.reshape(2, 16, 3).sum(axis=1)

        def ratios(v):
            return v[...,1:]/v[...,0,None]

        print(label, "seconds, ratios to A, C/B", total, ratios(total), total[2]/total[1])
        print("Panel ratios to A", ratios(panels))
        print("Forward/reverse ratios", ratios(runs.sum(axis=0)))
        print("Worst omit-one ratio", ratios(total-windows).max(axis=0))
        print("High (A >=81) ratios", ratios(windows[labels>=81].sum(axis=0)))
        for bits in sorted(set(labels)):
            print(label, "width", int(bits), ratios(windows[labels==bits].sum(axis=0)))
        print("C wins over B", int(np.sum(windows[:,2]<windows[:,1])))
        if clock==0:
            worst = ratios(panels).max(axis=0)
            print("Worst panel projected ms, passes timing gate", RAW_MS*worst,
                  RAW_MS*worst < 128.46266)
            print("C faster in both", bool((panels[:,2]<panels[:,1]).all()))


def main(folder, mask, check_only, replication):
    data, rows, columns, keep = prepare(folder, mask)
    assert keep[0]==0  # Both arms use the same y for the two planted signs.
    compiler = ["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                "-isystem", folder, SOURCE]
    checker = folder/"audit"
    run([*compiler, "-fsanitize=undefined", "-fno-sanitize-recover=all", "-o", checker],
        check=True, timeout=45)
    counts = audit(checker, data, rows, columns, keep, replication)
    if not check_only:
        timer = folder/"timer"
        run([*compiler, "-o", timer], check=True, timeout=45)
        timing(timer, data, columns[0], counts, replication)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mask", type=Path)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--replication", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        main(Path(tmp), args.mask, args.check_only, args.replication)
