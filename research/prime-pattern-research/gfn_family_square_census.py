"""Shared powers and chronological square/twice-square survival at 36 and 40 bits."""

from collections import Counter
from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import chain
from math import isqrt, lcm, prod
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import monotonic

from flint import fmpz

from gfn_family_square_screen import LIVE, STEP, geometry, parts, screen
from gfn_family_square_supply import VARIABLE, decomposition
from structure import progression_primes

START = 1 << 32
CUTS = (36, 40)
GROUPS = ("square", "twice", "combined")
MASKS = {
    36: "3320bc9924f1eedf433b577606966e0fd5f732264f4e920951e128c86b4a4448",
    40: "f2288d5cdcef42ce67fd417bab2c6c4366c8c3e717a31a633204c0380d32cf3e",
}
WORD = (1 << 64)-1


def split_column(y):
    kind, d = decomposition(y)
    a = next(i for i in range(isqrt(d), 0, -1) if d % i == 0)
    return kind, a, d//a


def plan(rows, columns):
    """Make the exact integer operands for both sides of the complement identity."""
    triples = [split_column(y) for y in columns]
    components = {x for _, a, b in triples for x in (a, b)}
    primes = sorted({int(p) for c in components for p, _ in fmpz(c).factor()})
    assert len(primes) == 305 and primes[0] == 2 and len(VARIABLE) == 58
    seeds = primes + list(VARIABLE)
    values = [p*p if p != 2 else 2 for p in seeds]
    products = []

    def multiply(i, j):
        products.append((i, j))
        values.append(values[i]*values[j])
        return len(values)-1

    def combine(group):
        index = group[0]
        for j in group[1:]:
            index = multiply(index, j)
        return index

    squared = {p: i for i, p in enumerate(seeds)}
    squared[2] = multiply(0, 0)
    depths = dict.fromkeys(primes, 0)
    for c in sorted(components | {4, 8, 16}):
        if c in depths:
            continue
        depth, a, b = min((1+max(depths[a], depths[c//a]), a, c//a)
                          for a in range(2, isqrt(c)+1)
                          if c % a == 0 and a in depths and c//a in depths)
        depths[c] = depth
        squared[c] = multiply(squared[a], squared[b])
        assert values[squared[c]] == c*c
    assert Counter(depths.values()) == {0: 305, 1: 142, 2: 66, 3: 18}

    # Pairwise products upwards and all-but-one complements downwards.
    levels = [[squared[p] for p in VARIABLE]]
    while len(levels[-1]) > 1:
        group = levels[-1]
        levels.append([multiply(group[i], group[i+1]) if i+1 < len(group) else group[i]
                       for i in range(0, len(group), 2)])
    complements = [None]
    for group in reversed(levels[:-1]):
        current = []
        for i in range(len(group)):
            parent = complements[i//2]
            if (i^1) >= len(group):
                current.append(parent)
            elif parent is None:
                current.append(group[i^1])
            else:
                current.append(multiply(parent, group[i^1]))
        complements = current
    fields = dict(zip(VARIABLE, complements, strict=True))
    assert len(products) == 1+226+169

    multipliers = sorted({row.m for row in rows})
    common = lcm(*multipliers)
    cofactor = {}
    for m in [1, *multipliers]:
        shift, odd = parts(common//m)
        factors = fmpz(odd).factor()
        assert all(e == 1 for _, e in factors)
        group = [squared[int(p)] for p, _ in factors]
        if shift >= 2:
            group.append(squared[1 << (shift//2)])
        if shift % 2:
            group.append(0)
        cofactor[m] = combine(group)
        assert values[cofactor[m]]*m == common

    left = {(m, p): multiply(cofactor[m], fields[p])
            for m, p in sorted({(row.m, row.p) for row in rows})}
    x_terms = [(left[row.m, row.p], fields[row.q]) for row in rows]
    assert len(left) == 178 and len(values) == 983
    root = levels[-1][0]
    scale = multiply(multiply(root, root), cofactor[1])
    scales = {1: scale, 2: multiply(scale, 0)}
    marks = {(k, a): multiply(scales[k], squared[a]) for k, a in sorted({t[:2] for t in triples})}
    y_terms = [(marks[k, a], squared[b]) for k, a, b in triples]
    assert len(marks) == 260 and len(values) == 1246
    assert values[scale] == prod(VARIABLE)**4*common
    for row, (i, j) in zip(rows, x_terms, strict=True):
        assert values[i]*values[j]*row.key == values[scale]
    for y, (i, j) in zip(columns, y_terms, strict=True):
        assert values[i]*values[j] == values[scale]*y
    print("Seeds, internal products, mark pairs, modular calls before axis join",
          len(seeds), len(products), len(marks), 305*21+58*22+len(products))
    return seeds, products, scale, x_terms, y_terms


def payload(rows, columns, live, primes):
    seeds, products, scale, x_terms, y_terms = plan(rows, columns)
    yield from (len(seeds), len(products), scale, *seeds)
    yield from chain.from_iterable(products)
    for row, mask, indices in zip(rows, live, x_terms, strict=True):
        assert row.key < 1 << 128
        yield from (*indices, row.key >> 64, row.key & WORD, parts(row.key)[0] % 2)
        for shift in range(0, len(columns), 64):
            yield (mask >> shift) & WORD
    for y, indices in zip(columns, y_terms, strict=True):
        yield from (*indices, y, parts(y)[0] % 2)
    yield from primes


def raw(rows, columns, live, primes):
    args = " ".join(map(str, payload(rows, columns, live, primes))).encode()
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"census"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
             Path(__file__).with_suffix(".cpp"), "-lgmpxx", "-lgmp", "-o", binary],
            check=True, timeout=30)
        start = monotonic()
        result = run([binary], input=args, stdout=PIPE, check=True, timeout=90)
        print("Host check elapsed and stream bytes", round(monotonic()-start, 4), len(result.stdout))
    return iter(result.stdout.splitlines())


def counts(square, twice):
    return square, twice, square+twice


def count_live(rows, columns, live):
    odd = sum(1 << j for j, y in enumerate(columns) if parts(y)[0] % 2)
    twice = sum((mask & (~odd if parts(row.m)[0] % 2 else odd)).bit_count()
                for row, mask in zip(rows, live, strict=True))
    return counts(sum(map(int.bit_count, live))-twice, twice)


def census(rows, columns, initial):
    primes = [r for r in progression_primes(STEP, (1 << CUTS[-1])-1) if r > START]
    assert primes == [r for r in range(START+1, 1 << CUTS[-1], STEP) if fmpz(r).is_prime()]
    assert sha256(b"".join(m.to_bytes(375, "little") for m in initial)).hexdigest() == LIVE
    stream = raw(rows, columns, initial, primes)
    base = count_live(rows, columns, initial)
    remaining = list(base)
    expected = [D(0)]*3
    flags = []
    local, mass = D(1), D(0)
    raw_hits = live_hits = index = 0
    previous = initial
    for bits in CUTS:
        while index < len(primes) and primes[index] < (1 << bits):
            r, total, hits, a, b, removed_a, removed_b = map(int, next(stream).split())
            assert r == primes[index]
            t = (r-1)//STEP
            mass += D(1)/t
            local *= 1-D(1)/(2*t)
            raw_hits += total
            live_hits += hits
            assert 0 <= removed_a+removed_b <= hits <= total
            for j, (eligible, lost) in enumerate(zip(counts(a, b), counts(removed_a, removed_b))):
                assert 0 <= lost <= eligible <= remaining[j]
                expected[j] += D(eligible)/t
                remaining[j] -= lost
            index += 1
        live = [int.from_bytes(bytes.fromhex(next(stream).decode()), "little") for _ in rows]
        assert all(not m & ~old for m, old in zip(live, previous, strict=True))
        assert count_live(rows, columns, live) == tuple(remaining)
        previous = live
        digest = sha256(b"".join(m.to_bytes(375, "little") for m in live)).hexdigest()
        assert digest == MASKS[bits]
        print("Bits, primes, raw hits, on 32-bit live, repeats, SHA256",
              bits, index, raw_hits, live_hits, live_hits-(base[-1]-remaining[-1]), digest)
        print("Local product, reciprocal sum", local, mass)
        for j, label in enumerate(GROUPS):
            naive = D(base[j]*32)/bits
            by_prime = base[j]*local
            conditional = base[j]-expected[j]
            scale = (base[j]*(mass+D(".037"))).sqrt()
            gap = conditional-remaining[j]
            rel = remaining[j]/by_prime-1
            print(label, "live, depth, local, relative %, sign history, residual, scale, ratio",
                  remaining[j], *(round(x, 7) for x in
                  (naive, by_prime, 100*rel, conditional, gap, scale, gap/scale)))
            if abs(rel) > D(".01") or abs(gap) > 3*scale:
                flags.append((bits, label))
    assert next(stream, None) is None and index == len(primes) == 9704
    assert raw_hits == 1_698_575 and live_hits == 1_093_492
    print("Flags", flags)
    return previous, flags


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable inventory assertions")
    with localcontext() as ctx:
        ctx.prec = 60
        rows, columns = geometry()
        census(rows, columns, screen(rows, columns))
