"""Replay two direct discovery checks on the full GFN bit schedule and tiny rings."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, islice, product
from math import gcd, prod
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_stream as stream
from gfn_checks import SPAN
from gfn_coded_rows import accumulate_rows
from gfn_joint_rows import MIXED, TOTAL, joint


MIXED_BLOCK = 1584
PLAIN_BLOCK = 1537
MAX_ATTEMPTS = 8


def decisions(faults):
    """Enumerate each row as intact, falsely passing, or falsely failing."""
    for changed in range(4):
        if faults + changed.bit_count() <= 2:
            for replacement in range(4):
                if replacement & ~changed == 0:
                    yield changed, replacement


def passes(end, mask, changed, replacement):
    return end != 0 and ((mask & ~changed) | replacement) == 0


def cyclic(spacings):
    stats = Counter()
    for m in range(2, 18):
        for count in (1, 2):
            for distances in combinations((0, 1, 2, 5, 11), count):
                for errors in product(range(1, m), repeat=count):
                    def discrepancy(k):
                        return sum(x*pow(2, k*d, m) for x, d in zip(errors, distances)) % m

                    mask = int(bool(discrepancy(0))) + 2*int(bool(discrepancy(1)))
                    stats["patterns"] += 1
                    for block in spacings:
                        if discrepancy(block):
                            stats["wrong endpoints"] += 1
                            for changed, replacement in decisions(count):
                                assert not passes(1, mask, changed, replacement)
                                stats["rejected"] += 1
    print("Cyclic groups", dict(stats))


def tiny():
    """Include zero, nonunits, partial support and both repeated and distinct factors."""
    stats = Counter()
    outcomes = [tuple(decisions(f)) for f in range(3)]
    for factors in ((5,), (7,), (8,), (2, 5), (16,), (4, 5), (25,), (4, 7), (8, 5)):
        m = prod(factors)
        seeds = {3}
        if len(factors) == 2:
            seeds.update(factors)
        for seed, (first, block, chunks) in product(
                sorted(seeds), ((1, 3, (0, 0, 0)), (2, 4, (1, 5, 2)), (2, 5, (3, 19, 7)))):
            assert all(seed % d == 0 or gcd(seed, d) == 1 for d in factors)
            assert max(d.bit_length()-1 for d in factors) <= (1 << block)-2
            widths = first, block, block
            tables = [[pow(x, 1 << w, m)*pow(3, c, m) % m for x in range(m)]
                      for w, c in zip(widths, chunks, strict=True)]
            a, b, c = tables
            expected = c[b[a[seed]]]
            for x, y, end in product(range(m), repeat=3):
                f = (x != a[seed]) + (y != b[x]) + (end != c[y])
                if f > 2:
                    continue
                mask = 0
                for k in (0, 1):
                    acc = pow(x, 1 << k, m)*y % m
                    correction = (chunks[0] << (2*k)) + (chunks[1] << k) + chunks[2]
                    rhs = joint(acc, seed, k, first+2*k, block, correction, m, True)
                    mask |= (rhs != end) << k
                if f == 0:
                    assert mask == 0 and end == expected
                stats["traces"] += 1
                for changed, replacement in outcomes[f]:
                    stats["decisions"] += 1
                    if not passes(end, mask, changed, replacement):
                        continue
                    stats["accepted"] += 1
                    stats["wrong nonzero"] += end != expected
                    for d in factors:
                        if end % d:
                            assert gcd(end, d) == 1 and end % d == expected % d
                    # A clean extension preserves every surviving unit component.
                    assert c[b[a[end]]] != 0
                    if gcd(end, m) == 1:
                        assert end == expected
    assert stats["wrong nonzero"] > 0
    # One faulty transition from 3 to 4 loses the mod-2 component.
    # Two intact direct rows accept 6 modulo 10 instead of 1.
    for k in (0, 1):
        acc = pow(4, 1 << k, 10)*6 % 10
        assert joint(acc, 3, k, 1+2*k, 2, 0, 10, True) == 6
    assert pow(3, 1 << 5, 10) == 1 and pow(6, 1 << 5, 10) == 6
    print("Tiny rings", dict(stats))


def tainted():
    """Start with arbitrary residues, including partially divisible checkpoints."""
    stats = Counter()
    outcomes = [tuple(decisions(f)) for f in range(3)]
    # One interior, widths 1 and 4, chunks 1 and 7. The smallest exponent
    # on an interior is 14, exceeding every prime-power multiplicity here.
    for factors in ((32,), (4, 5), (2, 25), (125,), (32, 5)):
        m = prod(factors)
        first = [pow(x, 2, m)*3 % m for x in range(m)]
        last = [pow(x, 16, m)*pow(3, 7, m) % m for x in range(m)]
        for seed, interior in product(range(m), repeat=2):
            stats["prefixes"] += 1
            partial = any(1 < gcd(seed, d) < d for d in factors)
            expected = last[first[seed]]
            rows = [joint(interior, seed, k, 1+k, 4, (1 << k)+7, m, True) for k in (0, 1)]
            # A faulty accepted trace must match at least one intact row.
            # With both rows damaged it must be the clean transition.
            for end in {last[interior], *rows}:
                f = (interior != first[seed]) + (end != last[interior])
                mask = (rows[0] != end) + 2*(rows[1] != end)
                for changed, replacement in outcomes[f]:
                    stats["decisions"] += 1
                    if not passes(end, mask, changed, replacement):
                        continue
                    stats["accepted"] += 1
                    stats["from partial seeds"] += partial
                    for d in factors:
                        if end % d:
                            assert gcd(end, d) == 1 and end % d == expected % d
                    assert last[first[end]] != 0
    assert stats["from partial seeds"] > 0
    # A corrupted first transition moves 5 to a unit. A faulty last
    # transition cannot satisfy both different unsaturated valuations.
    m = 5**5
    rows = [joint(1, 5, k, 1+k, 4, 0, m, True) for k in (0, 1)]
    assert rows == [25, 625]
    assert not passes(25, 2, 0, 0) and not passes(625, 1, 0, 0)
    print("Arbitrary checkpoints", dict(stats))


def checked(samples, seed, span, odd):
    """Evaluate A0 and A1 sequentially over one immutable interval snapshot."""
    if not isinstance(samples, tuple) or len(samples) != span.interiors+1:
        raise ValueError("missing immutable interval")
    if not all(0 < x < p for x, p in zip(samples[-1][-1], stream.MODULI, strict=True)):
        raise ValueError("invalid or zero endpoint")
    masks = [0, 0]
    for k in (0, 1):
        end, states, (correction,) = accumulate_rows(samples, span, odd, (k,))
        shift = span.first+k*span.interiors
        for i, p in enumerate(stream.MODULI):
            acc, = states[i]
            rhs = joint(acc, seed[i], k, shift, span.block, correction, p, True)
            direct = pow(acc, (1 << span.block)-(1 << k), p)*pow(seed[i], 1 << shift, p)
            assert rhs == direct*pow(3, correction, p) % p
            masks[i] |= (rhs != end[i]) << k
    return end, tuple(masks)


def retry(attempts, seed, span, odd):
    """Publish only a passing attempt from the same trusted seed and schedule."""
    for count, (samples, changed, replacement) in enumerate(islice(attempts, MAX_ATTEMPTS), 1):
        try:
            end, masks = checked(samples, seed, span, odd)
        except ValueError:
            continue
        if all(passes(x, m, changed, replacement) for x, m in zip(end, masks, strict=True)):
            return end, count
    raise ArithmeticError("quarantined interval")


def retry_controls(clean, seed, span, odd, expected):
    # One mistaken transition to zero propagates through the whole interval.
    # Both direct rows then pass. Only the independent zero test stops it.
    zeros = tuple((*sample[:-1], (0, 0)) for sample in clean)
    for k in (0, 1):
        correction = 0
        for _, _, _, chunk, _ in zeros:
            correction = (correction << k)+chunk
        for x, p in zip(seed, stream.MODULI, strict=True):
            assert joint(0, x, k, span.first+k*span.interiors, span.block, correction, p, True) == 0
    assert all(expected) and not passes(0, 0, 0, 0)
    assert retry([(zeros, 0, 0), (clean, 0, 0)], seed, span, odd) == (expected, 2)

    consumed = 0

    def attempts(last_passes):
        nonlocal consumed
        for number in range(1, 9):
            consumed = number
            yield clean, 2, 0 if last_passes and number == 8 else 2
        raise AssertionError("read a ninth attempt")

    assert retry(attempts(True), seed, span, odd) == (expected, 8)
    consumed = 0
    try:
        retry(attempts(False), seed, span, odd)
    except ArithmeticError:
        assert consumed == 8
    else:
        raise AssertionError("published a quarantined interval")


def controls(records, seed, span, odd, expected):
    # Move a single fault to the crossing transition, or the final transition.
    start = span.start+span.first
    edge = 1+(MIXED-start)//span.block if start <= MIXED < span.start+span.size else span.interiors
    single = (1,)+(0,)*(span.interiors-edge)
    for errors, wanted in ((single, 3), ((1,-1), 2), ((1,-2), 1), ((1,-3,2), 0)):
        samples = records(errors)
        end, masks = checked(samples, seed, span, odd)
        assert masks == (wanted, wanted)
        assert all(x != y for x, y in zip(end, expected, strict=True))
        f = sum(x != 0 for x in errors)
        if f == 3:
            # The error polynomial (z-1)(z-2) vanishes at both direct rows.
            assert retry([(samples, 0, 0)], seed, span, odd) == (end, 1)
            print("Three-transition escape", span.start, errors, "correct", expected, "accepted", end)
            continue
        for changed, replacement in decisions(f):
            assert all(not passes(x, m, changed, replacement) for x, m in zip(end, masks))
        attempts = [(samples, int(f == 1), 0), (records(), 0, 0)]
        assert retry(attempts, seed, span, odd) == (expected, 2)
    clean = records()
    zero = tuple(stream.damaged_record(clean, span.interiors, "zero"))
    attempts = [(zero, 3, 0), (clean, 2, 2), (records(), 0, 0)]
    assert retry(attempts, seed, span, odd) == (expected, 3)
    retry_controls(clean, seed, span, odd, expected)
    print("Retry controls", span.start, "transition", edge+1, "of", span.interiors+1)


def replay(step, odd, mixed, plain):
    assert stream.D == 90_999_989 and SPAN == 1 << 20
    assert odd.bit_length()-1 == MIXED and TOTAL == MIXED+stream.SHIFT*stream.L-1
    assert all(stream.fmpz(p).is_prime() for p in stream.MODULI)
    data = odd.to_bytes((MIXED+8)//8, "big")
    offset = 8*len(data)-MIXED
    state = (3, 3)
    transitions = 0
    for index, start in enumerate(range(0, TOTAL, SPAN), 1):
        seed = state
        span = stream.Interval(start, min(SPAN, TOTAL-start), mixed if start < MIXED else plain, 2)
        assert span.block >= 2 and span.interiors >= 2

        def records(errors=()):
            return tuple(stream.records(step, data, offset, seed, span, errors))

        state, attempts = retry([(records(), 0, 0)], seed, span, odd)
        assert attempts == 1 and state == stream.independent(seed, odd, start, span.size)
        transitions += span.interiors+1
        if index in stream.BOUNDARIES:
            assert (seed, state) == stream.BOUNDARIES[index]
            controls(records, seed, span, odd, state)
    assert index == 318 and start+span.size == TOTAL
    for x, p in zip(state, stream.MODULI, strict=True):
        exponent = pow(stream.D, stream.L, p-1)*pow(2, stream.SHIFT*stream.L-1, p-1) % (p-1)
        assert x == pow(3, exponent, p)
    print("Spacings", mixed, plain, "steps", TOTAL, "intervals", index,
          "transitions", transitions, "terminal", state)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = ArgumentParser()
    parser.add_argument("--mixed", type=int, default=MIXED_BLOCK)
    parser.add_argument("--plain", type=int, default=PLAIN_BLOCK)
    args = parser.parse_args()
    cyclic((2, 3, args.mixed, args.plain))
    tiny()
    tainted()
    with TemporaryDirectory() as folder:
        replay(stream.build(Path(folder)), stream.verified_odd(stream.D, stream.L), args.mixed, args.plain)
