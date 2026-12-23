"""Use direct residue arrays and five-set bit signatures to find all densest base columns."""

from collections import Counter, defaultdict
from hashlib import sha256
from math import gcd, prod

from flint import ctx, fmpz
from gmpy2 import is_strong_prp, powmod
import numpy as np

from gfn_discovery_parity_grid import SIZE, VARIABLE, axis, select
from prime_thirteen_directions import STEP
from structure import primes_through, progression_primes


OFFSETS = [r*STEP for r in range(-6, 7) if r]
WIDTH = (SIZE+7)//8


def coordinates(rows, columns, *, half):
    """Union presentations, then remove repeated S via the 58-bit membership vector."""
    masks = defaultdict(int)
    for row in rows:
        if not half or gcd(row.d//2, STEP) == 1:
            masks[(row.pair, row.d//2 if half else 1)] |= row.unique
    left = [scale*prod(VARIABLE[i] for i in pair) for pair, scale in masks]
    bits = b"".join(data.to_bytes(WIDTH, "little") for data in masks.values())
    flags = np.frombuffer(bits, np.uint8).reshape(-1, WIDTH)
    i, j = np.nonzero(np.unpackbits(flags, axis=1, count=SIZE, bitorder="little"))
    if not half:
        pairs = np.array([sum(1 << t for t in pair) for pair, _ in masks], dtype=np.uint64)
        triples = np.array([sum(1 << t for t in triple) for _, triple in columns], dtype=np.uint64)
        ids = pairs[i] | triples[j]
        assert np.all(np.bitwise_count(ids) == 5)
        _, first = np.unique(ids, return_index=True)
        i, j = i[first], j[first]
    assert len(i) == (1_644_729 if half else 868_875)
    return left, i.astype(np.int32), j.astype(np.int32)


def search(left, right, i, j, *, half):
    # Positions that might still tie or improve the certified score of six.
    smallest = min(left)*min(right)-6*STEP-6
    largest = max(left)*max(right)+6*STEP+6
    assert 1 << 80 < smallest < largest < 1 << 160
    print("Candidate sites, outer bounds", len(i), smallest, largest)
    valid = np.full(len(i), 4095, dtype=np.uint16)
    for prime in primes_through(1201):
        if prime <= 13:
            continue
        clear = np.full(prime, 4095, dtype=np.uint16)
        for bit, delta in enumerate(OFFSETS):
            clear[-delta % prime] ^= 1 << bit
        a = np.array([u % prime for u in left], dtype=np.int32)
        b = np.array([v % prime for v in right], dtype=np.int32)
        valid &= clear[(a[i]*b[j]) % prime]
        if prime in (43, 137, 461, 1201):
            keep = np.bitwise_count(valid) >= 6
            i, j, valid = i[keep], j[keep], valid[keep]
    counts = np.bitwise_count(valid)
    print("Admissible after 1201 for six, seven and twelve", len(counts),
          np.sum(counts >= 7), np.sum(counts == 12), flush=True)
    assert np.sum(counts >= 7) == (252_512 if half else 126_738)
    leaders = {}
    tests = 0
    for a, b, mask in zip(i.tolist(), j.tolist(), valid.tolist(), strict=True):
        center = left[a]*right[b]
        candidates = mask
        while mask and candidates.bit_count() >= 6:
            bit = 1 << (mask.bit_length()-1)
            mask ^= bit
            tests += 1
            if not is_strong_prp(center+OFFSETS[bit.bit_length()-1], 3):
                candidates ^= bit
        if candidates.bit_count() >= 6:
            exact = tuple(d//STEP for d in OFFSETS if fmpz(center+d).is_prime())
            if len(exact) >= 6:
                assert len(exact) == 6 and center not in leaders
                leaders[center] = exact
    assert leaders
    patterns = Counter(leaders.values())
    digest = sha256()
    for x, rows in sorted(leaders.items()):
        digest.update(f"{x},{','.join(map(str, rows))}\n".encode("ascii"))
    print("Strong tests, leaders, patterns, digest", tests, len(leaders), len(patterns), digest.hexdigest())
    print("Smallest leader and offsets", min(leaders), leaders[min(leaders)])
    return leaders


def bases(leaders, rows, right, *, half):
    """Map each leader back to every distinct inventory cell it represents."""
    columns = {value: j for j, value in enumerate(right)}
    result = set()
    for x in leaders:
        mates = set()
        for row in rows:
            base = 2*x if half else row.d*x
            value, remainder = divmod(base, row.key)
            if remainder == 0 and value in columns and row.unique >> columns[value] & 1:
                assert base not in result
                mates.add(base)
                result.add(base)
        assert mates and (not half or len(mates) == 1)
        print("Center, offsets, candidates", x, leaders[x], len(mates))
    return result


def public_screen(core, half):
    power = 1 << 21
    primes = progression_primes(2*power, 1 << 42)
    assert primes == [q for q in range(1+2*power, 1 << 42, 2*power) if fmpz(q).is_prime()]
    first = {}
    for base in sorted(core | half):
        for q in primes:
            if powmod(base, power, q) == q-1:
                assert pow(base, power, q) == q-1
                first[base] = q
                break
    rows = "".join(f"{base},{first.get(base, 0)}\n" for base in sorted(core | half))
    print("Public progression count, result digest", len(primes), sha256(rows.encode("ascii")).hexdigest())
    for label, cohort in (("S", core), ("C/2", half), ("both", core & half), ("union", core | half)):
        counts = [sum(base not in first or first[base] > 1 << bits for base in cohort)
                  for bits in (32, 40, 41, 42)]
        print(label, "total, 32, 40, 41, 42", len(cohort), *counts)
    if first:
        x = min(first)
        print("Example base and first divisor", x, first[x])
    return first


def main():
    ctx.threads = 1
    columns = axis()
    rows = select(columns)
    right = [n for n, _ in columns]
    selected = []
    for half in (False, True):
        left, i, j = coordinates(rows, columns, half=half)
        print("C/2" if half else "S")
        leaders = search(left, right, i, j, half=half)
        if half:
            assert leaders[250530593715410447935059222298633020936686665967] == (-4, -3, -1, 2, 5, 6)
        else:
            assert leaders[929897393722312316621249734781808643778019329] == (-4, -2, 3, 4, 5, 6)
        selected.append(bases(leaders, rows, right, half=half))
    public_screen(*selected)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the geometry checks")
    main()
