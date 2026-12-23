"""Decode one prime-grid parity sum and bound success on the archived bitmap."""

from collections import Counter
from itertools import combinations
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx

from proth_diffusion_cm import STOP, cm_mask
from proth_diffusion_filter import (
    ELIGIBLE,
    OUTSIDE,
    PROOF,
    SETUP,
    SPECIAL,
    YEAR,
    moment_error,
    square_tail,
)
from proth_diffusion_pascalrank import packed
from proth_eta import COUNT, LIMIT, mask_check, replay_sieve

# Exponents below the middle term, excluding the constant term.
SPARSE = {4: (3,), 20: (19,), 22: (11, 16), 24: (14, 19), 26: (21,)}
CAPS = {20: 8, 22: 4, 24: 2, 26: 1}


def alphabet(k):
    support = {0, k, 2 * k, *SPARSE[k], *(2 * k - i for i in SPARSE[k])}
    poly = fmpz_mod_poly_ctx(2)([int(i in support) for i in range(2 * k + 1)])
    assert poly.is_irreducible()
    field = fq_default_ctx(modulus=poly, var="a")
    alpha = field.gen()
    period = (1 << k) + 1
    assert alpha**period == 1 and period % 3
    assert all(alpha ** (period // int(p)) != 1 for p, _ in fmpz(period).factor())
    return field


def tags(field, k, word):
    """Return the unique set of at most two odd bucket tags, when it exists."""
    if word == 0:
        return ()
    conjugate = word.frobenius(k)
    if word * conjugate == 1:
        return (word,)
    polynomial = fq_default_poly_ctx(field)([word / conjugate, word, 1])
    roots = [x for x, _ in polynomial.roots()]
    if len(roots) != 2 or any(x * x.frobenius(k) != 1 for x in roots):
        return ()
    assert roots[0] + roots[1] == word
    return tuple(roots)


def archive_buckets(field, k, words):
    """Match returned tags against the forward label code, streaming in blocks."""
    period = (1 << k) + 1
    size = 4096
    blocks = (period + size - 1) // size
    stride = field.gen() ** size
    first = field.one()
    codes = np.empty(blocks, dtype=np.uint64)
    for j in range(blocks):
        codes[j] = packed(first.to_list())
        first *= stride
    mask = (1 << (2 * k)) - 1
    reduction = packed(map(int, field.modulus())) & mask
    wanted = {packed(tag.to_list()) for word in words for tag in tags(field, k, word)}
    found = {}
    for offset in range(size):
        for target in wanted - found.keys():
            for block in np.flatnonzero(codes == target):
                address = size * int(block) + offset
                if address < period:
                    assert packed((field.gen() ** address).to_list()) == target
                    found[target] = address
        if len(found) == len(wanted):
            break
        carry = codes >> (2 * k - 1)
        codes = ((codes << 1) & mask) ^ (carry * reduction)
    assert len(found) == len(wanted)
    return [
        tuple(sorted(found[packed(x.to_list())] for x in tags(field, k, word)))
        for word in words
    ]


def prioritize(left, right, cap):
    """For a two-bucket answer keep a whole bucket when possible."""
    i, x = left
    j, y = right
    if max(i, j) <= cap or i == j:
        return x <= y
    return i < j


def shortlist(groups, cap, rng):
    """Each entry holds eligible labels and the number of potential outside hits."""
    if len(groups) == 2:
        types = [(len(g), x) for g, x in groups]
        if not prioritize(*types, cap):
            groups = groups[::-1]
    result = []
    for group, _ in groups:
        result.extend(rng.sample(group, min(len(group), cap - len(result))))
    return result


def members(mask, residue, period):
    return [t for t in range(residue, COUNT, period) if mask[t // 8] >> (t % 8) & 1]


def occupancy(mask, period):
    assert COUNT <= 64 * period
    sizes = np.zeros(period, dtype=np.uint8)
    step = 1 << 16
    for offset in range(0, len(mask), step):
        chunk = np.frombuffer(mask[offset : offset + step], dtype=np.uint8)
        labels = 8 * offset + np.flatnonzero(np.unpackbits(chunk, bitorder="little"))
        np.add.at(sizes, labels % period, 1)
    return sizes


def census(mask, outside, period):
    if period > COUNT:
        return {(0, 0): period - ELIGIBLE - OUTSIDE, (1, 0): ELIGIBLE, (0, 1): OUTSIDE}
    eligible = occupancy(mask, period)
    extras = occupancy(outside, period)
    # Bucket populations together cannot exceed 64. Encode as 65*x+i.
    hist = np.zeros(65 * 65, dtype=np.int64)
    step = 1 << 16
    for offset in range(0, period, step):
        rows = slice(offset, offset + step)
        keys = eligible[rows] + 65 * extras[rows].astype(np.int16)
        hist += np.bincount(keys, minlength=len(hist))
    return {(a % 65, a // 65): int(n) for a, n in enumerate(hist) if n}


def counts(hist, cap):
    """Count successful singleton, two-eligible and mixed cases by bucket type."""
    singles = sum(n * min(i, cap) for (i, _), n in hist.items())
    pairs2 = mixed2 = 0
    for first, m in hist.items():
        for second, n in hist.items():
            times = m * (n - int(first == second))
            (i, x), (j, y) = (
                (first, second) if prioritize(first, second, cap) else (second, first)
            )
            left = min(i, cap)
            right = min(j, cap - left)
            pairs2 += times * (i * j - (i - left) * (j - right))
            mixed2 += times * (left * y + right * x)
    assert pairs2 % 2 == mixed2 % 2 == 0
    return singles, pairs2 // 2, mixed2 // 2


def success(hist, k):
    cap = CAPS[k]
    lower = arb(182) / 10**9
    upper = arb(183) / 10**9
    external = arb(151) / 10**9
    a = lower / (1 - lower)
    b = external / (1 - external)
    z = (1 - upper) ** SPECIAL * (1 - external) ** OUTSIDE
    mean = (ELIGIBLE + SPECIAL) * upper + OUTSIDE * external
    loss = (
        moment_error(mean)
        + (ELIGIBLE + SPECIAL) * square_tail(STOP, 34)
        + OUTSIDE * square_tail(LIMIT, 28)
    )
    singles, pairs, mixed = counts(hist, cap)

    # Compare the success weights with one eligible hit forced and absent.
    odds = (ELIGIBLE - 1) * upper / (1 - upper)
    absent = odds + odds**2 / 2 + odds * OUTSIDE * b
    largest = max(i for i, _ in hist)
    forced = arb(min(cap, largest)) / largest + (singles - cap) * a
    assert forced > absent
    base = (1 - lower) ** ELIGIBLE * z
    floor = base * (singles * a + pairs * a * a + mixed * a * b) - loss
    assert floor > arb("0.5")
    seconds = YEAR - SETUP - (cap + 1) * PROOF
    assert seconds > 0
    print(
        "A1, A2, mixed, forced, absent",
        singles,
        pairs,
        mixed,
        float(forced),
        float(absent),
    )
    print("Bits, trials, floor, seconds", 2 * k, cap, floor.str(17), seconds)
    if k == 20:
        assert (singles, pairs, mixed) == (
            4_732_467,
            11_502_563_393_323,
            2_402_473_816_456,
        )
        smaller = counts(hist, cap - 1)[0]
        # Grant success on all two-hit cases with at least one eligible hit.
        generous = base * (
            smaller * a
            + ELIGIBLE * (ELIGIBLE - 1) // 2 * a * a
            + ELIGIBLE * a * (OUTSIDE * b + SPECIAL * upper / (1 - upper))
        )
        assert generous < arb("0.5")
        print(
            "At most seven, two-hit ceiling at model endpoint",
            smaller,
            generous.str(17),
        )


def small_checks():
    field = alphabet(4)
    labels = [field.gen() ** j for j in range(17)]
    table = {packed(x.to_list()): i for i, x in enumerate(labels)}
    # Every possible 8-bit word, independently tabulated from the forward encoding.
    expected = {0: ()}
    for size in (1, 2):
        for group in combinations(range(17), size):
            word = sum((labels[t] for t in group), field.zero())
            key = packed(word.to_list())
            assert key not in expected
            expected[key] = group
    for key in range(256):
        word = field([(key >> i) & 1 for i in range(8)])
        result = tags(field, 4, word)
        assert tuple(
            sorted(table[packed(v.to_list())] for v in result)
        ) == expected.get(key, ())
    aliases = Counter()
    for group in combinations(range(17), 3):
        word = sum((labels[t] for t in group), field.zero())
        result = tags(field, 4, word)
        aliases[len(result)] += 1
        assert not any(x in result for x in (labels[t] for t in group))
    print(
        "Small words, valid, triple responses by size",
        256,
        len(expected),
        dict(aliases),
    )

    # Enumerate actual labels in uneven buckets, including repeated types.
    sizes = [(0, 2), (1, 0), (1, 0), (2, 2), (2, 1), (3, 0), (4, 1)]
    groups = [([(b, t) for t in range(n)], x) for b, (n, x) in enumerate(sizes)]
    rng = Random(885)
    for cap in range(1, 8):
        singles = sum(len(shortlist([g], cap, rng)) for g in groups)
        pairs = mixed = 0
        for g, h in combinations(groups, 2):
            keep = shortlist([g, h], cap, rng)
            pairs += sum(x in keep or y in keep for x in g[0] for y in h[0])
            mixed += sum(x in keep for x in g[0]) * h[1]
            mixed += sum(y in keep for y in h[0]) * g[1]
        assert (singles, pairs, mixed) == counts(Counter(sizes), cap)
    print("Exhaustive retention tables", 7)


def run():
    start = process_time()
    ctx.prec = 160
    small_checks()
    known = mask_check()
    outside = (replay_sieve(known) ^ known).to_bytes(COUNT // 8, "little")
    mask = cm_mask()
    assert int.from_bytes(mask, "little") & ~known == 0
    rng = Random(347)
    for k, cap in CAPS.items():
        period = (1 << k) + 1
        hist = census(mask, outside, period)
        assert sum(hist.values()) == period
        assert sum(i * n for (i, x), n in hist.items()) == ELIGIBLE
        assert sum(x * n for (i, x), n in hist.items()) == OUTSIDE
        print(
            "k, bucket types, max eligible, max outside",
            k,
            len(hist),
            max(i for i, x in hist),
            max(x for i, x in hist),
        )
        success(hist, k)
        field = alphabet(k)
        alpha = field.gen()
        samples = [(), (0,), (COUNT - 1,), (1, COUNT - 1), (0, min(COUNT, period) - 1)]
        if period < COUNT:
            samples += [(1, period + 1), (1, period + 1, COUNT - 1)]
        words = [sum((alpha**t for t in row), field.zero()) for row in samples]
        before = process_time()
        decoded = archive_buckets(field, k, words)
        for row, buckets in zip(samples, decoded, strict=True):
            parity = Counter(t % period for t in row)
            assert buckets == tuple(sorted(t for t, n in parity.items() if n % 2))
            groups = [
                (members(mask, b, period), len(members(outside, b, period)))
                for b in buckets
            ]
            result = shortlist(groups, cap, rng)
            assert len(result) == min(cap, sum(len(g) for g, x in groups))
            assert all(
                t % period in buckets and (mask[t // 8] >> (t % 8)) & 1 for t in result
            )
        print(
            "Supplied cases, lookup CPU",
            len(samples),
            round(process_time() - before, 5),
        )
    print("Code CPU seconds", round(process_time() - start, 5))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    run()
