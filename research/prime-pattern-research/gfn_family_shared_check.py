"""Replay merged positive-power comparisons on the public control and small rings."""

from collections import defaultdict
from dataclasses import replace
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
from time import process_time_ns

import gmpy2 as mp

import gfn_family_shared as design
import gfn_family_spacing_check as prior
from gfn_discovery_group_check import gate, histories, votes
from gfn_discovery_pair_check import Witness
from gfn_discovery_triple_recovery import Seen, resolve_group
from gfn_discovery_triple_scan import cache
from gfn_family_spacing import SPAN, tune
from gfn_family_spacing_launch import record, recorder
from gfn_joint_rows import maximum_correction
from gfn_rectangular_checks import Arithmetic


WIDTH = 3102
SIZE = 4
FIRST, INSIDE, SHIFT = design.shape(WIDTH)
LIMIT = maximum_correction(WIDTH, 1, FIRST, INSIDE)
CHECK = tune(WIDTH)
RETRY = tune(prior.MIXED)


def insert(ops, factors, base, block, offset):
    if not block.run:
        return
    saved, s, m = cache(base, block.run, ops.modulus)
    ops.squares += s
    ops.products += m
    end = offset+block.length
    while end-offset >= block.run:
        end -= block.run
        factors[end].append(saved)
    for bit in range(offset, end):
        factors[bit].append(base)


def shared(rows, modulus, layout, *, truncate=False):
    """Combine adjacent weighted records. The truncate switch is a negative control."""
    if len(rows) != SIZE or any(a.end != b.seed for a, b in zip(rows, rows[1:])):
        raise ValueError("incomplete or detached group")
    if any(not 0 <= row.correction <= LIMIT for row in rows):
        raise ValueError("invalid correction")
    ops = Arithmetic(modulus)
    joint = bridge = None
    correction = 0
    for i, row in enumerate(rows):
        joint = ops.multiply(joint, row.acc)
        if i:
            bridge = ops.multiply(bridge, row.seed)
        correction += row.correction
    factors = defaultdict(list)
    factors[SHIFT].append(rows[0].seed)
    first, second = layout.masks
    if layout.overlap:
        factors[0].append(bridge)
        insert(ops, factors, ops.multiply(joint, bridge), first, 1)
        upper = joint if WIDTH > SHIFT else bridge
        insert(ops, factors, upper, second, min(WIDTH, SHIFT))
    else:
        insert(ops, factors, joint, first, 1)
        insert(ops, factors, bridge, second, 0)
    top = max(SHIFT if truncate else max(factors), correction.bit_length()-1)
    result = None
    for bit in range(top, -1, -1):
        triple = (correction >> bit) & 1
        if bit < top:
            result = ops.square(result, triple=triple)
        elif triple:
            result = 3 % modulus
        for factor in factors.get(bit, ()):
            result = ops.multiply(result, factor)
    assert ops.squares <= layout.squares and ops.products <= layout.products
    return result, ops.squares, ops.products


def independent(rows, modulus):
    """Direct individual powers with separate exponents, including nonunits."""
    value = 1
    for i, row in enumerate(rows):
        value *= mp.powmod(row.acc, (1 << WIDTH)-2, modulus)
        value *= mp.powmod(row.seed, (1 << SHIFT)-int(i > 0), modulus)
        value *= mp.powmod(3, row.correction, modulus)
        value %= modulus
    return value


def separate(row, modulus, check=CHECK):
    _, _, shift = design.shape(check.width)
    ops = Arithmetic(modulus)
    factors = defaultdict(list)
    factors[shift].append(row.seed)
    value = ops.finish(row.acc, check.width, 1, check.runs[1], factors, row.correction)
    assert ops.squares*design.SQUARE+ops.products*design.PRODUCT <= design.individual(check.width)
    return value == row.end


def controls():
    probe = Random(202612233102)
    tested = misses = 0
    for modulus in (8, 25, 35, 1009, 10007, 1009*1013, 1_000_000_007):
        for _ in range(8):
            steps = [probe.randrange(modulus) for _ in range(SIZE+1)]
            for bound in (0, 1, 1 << SHIFT, LIMIT, None):
                rows = [Witness(steps[i], steps[i+1], probe.randrange(modulus),
                                probe.randrange(LIMIT) if bound is None else bound)
                        for i in range(SIZE)]
                expected = independent(rows, modulus)
                for overlap in (False, True):
                    layout = design.combined(WIDTH, SIZE, overlap)
                    y, s, m = shared(rows, modulus, layout)
                    assert y == expected
                    if bound == LIMIT:
                        assert (s, m) == (layout.squares, layout.products)
                    if bound == 0 and shared(rows, modulus, layout, truncate=True)[0] != expected:
                        misses += 1
                    tested += 1
    assert misses > 0
    for bad in (replace(rows[1], seed=rows[1].seed+1),
                replace(rows[1], correction=LIMIT+1), replace(rows[1], correction=-1)):
        try:
            shared([rows[0], bad, *rows[2:]], modulus, layout)
        except ValueError:
            continue
        raise AssertionError("accepted a damaged record")
    print("Joint checks, zero-correction misses with short scan, invalid inputs", tested, misses, 3)
    for limit in (maximum_correction(WIDTH, 0, FIRST, INSIDE), LIMIT, SIZE*LIMIT):
        count = (limit.bit_length()+31)//32
        assert int.from_bytes(limit.to_bytes(count*4, "little"), "little") == limit
        assert limit >= 1 << (32*(count-1))
        print("Maximum bits and 32-bit words", limit.bit_length(), count)


def walk(seed, words, modulus, corrupt, check=CHECK):
    first, inside, _ = design.shape(check.width)
    assert len(words) == inside+1
    x = seed
    left = weighted = None
    c0 = c1 = 0
    ops = Arithmetic(modulus)
    for i, word in enumerate(words):
        width = check.width if i else first
        x = mp.powmod(x, 1 << width, modulus)*mp.powmod(3, word, modulus) % modulus
        if corrupt and i == inside-1:
            x = 2*x % modulus
        c0 += word
        c1 = (c1 << 1)+word
        if i < inside:
            left = ops.multiply(left, x)
            if weighted is not None:
                weighted = ops.square(weighted)
            weighted = ops.multiply(weighted, x)
    terms = defaultdict(list)
    terms[first].append(seed)
    local = ops.finish(left, check.width, 0, check.runs[0], terms, c0)
    assert (x != local) == corrupt
    return Witness(seed, local, weighted, c1)


def resolve(clean, observed, retries, modulus):
    diagnosis = []
    attempts = []

    def original(i, start):
        row = observed[i]
        assert row.seed == start
        return Seen(start, row.end, True, False)

    def merged(*rows):
        assert [row.end for row in rows] == [row.end for row in observed]
        value, _, _ = shared(observed, modulus, design.cheapest(WIDTH, SIZE))
        return value == rows[-1].end

    def diagnose(rows):
        diagnosis.append(len(rows))
        return [separate(row, modulus) for row in observed]

    def fresh(i, start):
        row = retries[i]
        assert start == row.seed
        attempts.append(i)
        return Seen(start, row.end, True, separate(row, modulus, RETRY))

    def conflict(u, v):
        return gate(u, v, modulus)

    end = resolve_group(SIZE, 3, original, merged, fresh, modulus=modulus,
                        diagnose=diagnose, conflict=conflict)
    assert end == clean[-1].end
    assert diagnosis == ([SIZE] if attempts else [])
    return attempts


def physical(head):
    groups = []
    old_groups = []
    with TemporaryDirectory() as folder:
        binary = prior.build(Path(folder))
        for i in range(SIZE):
            start = (SIZE-i-1)*SPAN
            widths, words = prior.chunks(head[start:start+SPAN], CHECK)
            if not i:
                prior.symbolic(binary, widths, words, CHECK)
            assert len(words) == INSIDE+1
            groups.append(words)
            old_groups.append(prior.chunks(head[start:start+SPAN], RETRY)[1])
    for modulus in (1009, 10007, 1009*1013, 1_000_000_007):
        clean = []
        retries = []
        seed = 3
        for i, words in enumerate(groups):
            row = walk(seed, words, modulus, False)
            assert separate(row, modulus)
            prefix = head >> ((SIZE-i-1)*SPAN)
            assert row.end == mp.powmod(3, prefix, modulus) != 0
            clean.append(row)
            retry = walk(seed, old_groups[i], modulus, False, RETRY)
            assert retry.end == row.end and separate(retry, modulus, RETRY)
            retries.append(retry)
            seed = row.end
        assert independent(clean, modulus) == seed
        assert not resolve(clean, clean, retries, modulus)
        repairs = []
        for bad in range(SIZE):
            observed = clean[:bad]
            for i in range(bad, SIZE):
                start = observed[-1].end if observed else 3
                row = walk(start, groups[i], modulus, i == bad)
                assert separate(row, modulus) == (i != bad)
                observed.append(row)
            assert independent(observed, modulus) != observed[-1].end
            used = resolve(clean, observed, retries, modulus)
            assert used == [bad]+[i for i in range(bad+1, SIZE) if observed[i].seed != clean[i].seed]
            repairs.append(used)
        print("Modulus, endpoint, paid indices for each injection", modulus, seed, repairs)


def benchmark(size, rng):
    """Time only the final scans on the same fresh four records, with one warm-up."""
    modulus = mp.mpz(12)**size+1
    layout = design.cheapest(WIDTH, SIZE)
    totals = [[], []]
    for trial in range(-1, 8):
        seed = mp.mpz(rng.randrange(1, modulus))
        rows = []
        for _ in range(SIZE):
            acc = mp.mpz(rng.randrange(1, modulus))
            correction = rng.randrange(LIMIT+1)
            end = mp.powmod(acc, (1 << WIDTH)-2, modulus)*mp.powmod(seed, 1 << SHIFT, modulus)
            end = end*mp.powmod(3, correction, modulus) % modulus
            rows.append(Witness(seed, end, acc, correction))
            seed = end
        assert independent(rows, modulus) == seed
        times = [0, 0]
        for arm in (trial % 2, 1-trial % 2):
            start = process_time_ns()
            if arm:
                accepted = shared(rows, modulus, layout)[0] == seed
            else:
                accepted = all(separate(row, modulus) for row in rows)
            times[arm] = process_time_ns()-start
            assert accepted
        if trial >= 0:
            for arm in (0, 1):
                totals[arm].append(times[arm])
    print("Ring bits", modulus.bit_length())
    for label, times in zip(("Separate", "Grouped"), totals, strict=True):
        print(label, "CPU ms", *(round(t/1e6, 4) for t in times))
    for first in (0, 1):
        old, new = (sum(times[first::2]) for times in totals)
        assert old > new > 0
        print("First, ratio", first, round(old/new, 6))
    old, new = map(sum, totals)
    print("Combined CPU ms, ratio, saving percent", round(old/1e6, 4), round(new/1e6, 4),
          round(old/new, 6), round(100*(1-new/old), 6))


def main():
    controls()
    votes()
    histories()
    p = prior.plan()
    head = prior.exponent(p.radix, SIZE)
    physical(head)
    prior.guard_check()
    prior.signed_call(p, head >> ((SIZE-1)*SPAN), WIDTH)
    record(recorder((WIDTH,), SIZE), head.digits(2)[1:])
    rng = Random(2026122343102)
    for size in (2048, 4096):
        benchmark(size, rng)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable scan checks")
    main()
