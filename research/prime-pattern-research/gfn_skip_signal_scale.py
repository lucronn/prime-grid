"""Replay scaled midpoint verification on arbitrary observations and price its arithmetic."""

from collections import Counter
from decimal import Decimal as D, localcontext
from itertools import product
from math import gcd
from random import Random

import gfn_wave_bisect_price as tariff
from gfn_joint_rows import joint, plan
from gfn_skip_scale_checkpoint import S, direct, powers, scaled
from gfn_wave_bisect import sizes


def weighted(images, chunks, first, width, split, modulus, table):
    """Freeze the correction through the midpoint but include its image only in the global row."""
    assert 2 <= split <= len(chunks)-2
    acc = images[1]*table[2] % modulus
    correction = chunks[0]
    for i in range(2, len(chunks)+1):
        correction = 2*correction+chunks[i-1]
        if i == split:
            prefix = acc, correction
        if i < len(chunks):
            acc = acc*acc*images[i] % modulus

    def finish(state, value, interiors):
        seed = images[0]*table[1] % modulus
        rhs = joint(S*state % modulus, seed, 1, first+interiors, width, value, modulus, True)
        return S*rhs % modulus

    return finish(acc, correction, len(chunks)-1), finish(*prefix, split-1), prefix


def replay(samples, chunks, lengths, split, modulus, table):
    assert len(samples) == len(chunks)+1 == len(lengths)+1
    width = lengths[-1]
    images = tuple(x*S % modulus for x in samples)
    assert all((x == 0) == (y == 0) for x, y in zip(samples, images, strict=True))
    whole, prefix, saved = weighted(images, chunks, lengths[0], width, split, modulus, table)
    # A correct endpoint can hide an incorrect prefix when the final exponent
    # annihilates the discrepancy. Inspect the frozen state before that power.
    ordinary = 1
    for i in range(1, split):
        ordinary = ordinary*pow(samples[i], 1 << (split-1-i), modulus) % modulus
    correction = sum(word << i for i, word in enumerate(reversed(chunks[:split])))
    assert saved[0]*S % modulus == ordinary and saved[1] == correction
    reference = direct(samples, chunks, lengths[0], width, 1, modulus)
    assert whole == reference*S % modulus
    mask = int(whole != images[-1])
    for start, stop in ((0, split), (split, len(chunks))):
        part = chunks[start:stop]
        for row in (0, 1):
            expected = direct(samples[start:stop+1], part, lengths[start], width, row, modulus)
            observed = scaled(images[start:stop+1], part, lengths[start], width, row, modulus, table)
            assert observed == S*expected % modulus
            assert (observed == images[stop]) == (expected == samples[stop])
            if start == 0 and row == 1:
                assert prefix == observed
            mask = 2*mask+int(observed != images[stop])
    return mask, saved


def small():
    counts = Counter()
    for modulus in (5, 6):
        table = powers(modulus, 1)
        for chunks in ((0, 0, 0, 0), (1, 1, 2, 5)):
            for samples in product(range(modulus), repeat=5):
                mask, _ = replay(samples, chunks, (1, 3, 3, 3), 2, modulus, table)
                counts["streams"] += 1
                counts["all five agree"] += mask == 0
                counts["zero midpoint or endpoint"] += not samples[2] or not samples[4]
                counts["nonunit"] += any(gcd(x, modulus) != 1 for x in samples)
    assert 0 < counts["all five agree"] < counts["streams"]
    print("Exhaustive", dict(counts))


def physical():
    rng = Random(2026122121)
    counts = Counter()
    for width, mixed in ((1584, True), (1584, False), (1537, False)):
        lengths, split = sizes(width)
        for modulus, seed in ((1009, 3), (35, 7), (1_000_000_007, 3)):
            table = powers(modulus, split-1)
            table.update(powers(modulus, len(lengths)-split-1))
            chunks = [rng.getrandbits(b) if mixed else 0 for b in lengths]
            states = [seed]
            for b, c in zip(lengths, chunks, strict=True):
                states.append(pow(states[-1], 1 << b, modulus)*pow(3, c, modulus) % modulus)
            mask, snapshot = replay(states, chunks, lengths, split, modulus, table)
            assert mask == 0 and states[split] and states[-1]
            counts["clean"] += 1
            for i in (0, split-1, split, split+1, len(chunks)):
                changed = states.copy()
                changed[i] = 0
                mask, saved = replay(changed, chunks, lengths, split, modulus, table)
                assert mask
                if i >= split:
                    assert saved == snapshot
                counts["damaged"] += 1

            if seed == 3:
                acc, correction = snapshot
                mid = S*states[split] % modulus
                shift = lengths[0]+split-1

                def check(value, word):
                    return joint(S*value % modulus, seed, 1, shift, width, word, modulus, True)

                wrong = table.copy()
                wrong[2] = table[1]
                images = [x*S % modulus for x in states]
                _, bad_prefix, bad_snapshot = weighted(images, chunks, lengths[0], width,
                                                       split, modulus, wrong)
                assert bad_snapshot != snapshot and acc*acc*mid % modulus != acc
                mutations = {
                    "missing scale": check(acc, correction),
                    "included midpoint": S*check(acc*acc*mid, correction) % modulus,
                    "wrong initial power": bad_prefix,
                }
                if mixed:
                    missing = correction-chunks[split-1]
                    mutations["missing last chunk"] = S*check(acc, missing) % modulus
                aliases = [name for name, result in mutations.items() if result == mid]
                expected = ["included midpoint", "wrong initial power"] if (
                    modulus == 1009 and width == 1537) else []
                assert aliases == expected
                if aliases:
                    print("Unchanged decisions", modulus, width, mixed, aliases)
                counts["caught mutations"] += len(mutations)-len(aliases)
    print("Physical widths", dict(counts))


def setup():
    half_counts = set()
    for width, mixed, billed in ((1584, True, (48, 48, 56, 56, 56)),
                                 (1537, False, (512, 48, 512, 512, 48))):
        lengths, split = sizes(width)
        left, right = lengths[:split], lengths[split:]
        half_counts.update((len(left)-1, len(right)-1))
        rows = ((left, 0), (right, 0), (lengths, 1), (left, 1), (right, 1))
        excess = []
        for (part, row), cache in zip(rows, billed, strict=True):
            n = len(part)-1
            actual = plan(width, row, part[0]+row*n)[0]
            paid = tariff.rhs(width, part[0], n, row, cache, mixed)
            used = tariff.rhs(width, part[0], n, row, actual, mixed)
            assert paid >= used
            excess.append(paid-used)
        print("Width, per-row cache headroom ns", width, excess)
    assert half_counts == {330, 340, 341}
    # Reuse U^340 for U^341. Price both arbitrary tails at worst-case binary lengths.
    keys = (330, 340)
    limit = (tariff.SPAN-1)//1537
    assert limit == 682
    squares = 1+sum(n.bit_length()-1 for n in keys)+2*(limit.bit_length()-1)
    products = 1+sum(n.bit_count()-1 for n in keys)+2*max(n.bit_count()-1 for n in range(1, limit+1))
    pairs = 2+len(half_counts)+2
    assert (squares, products+pairs, pairs) == (35, 30, 7)
    return (squares*tariff.SQUARE+(products+pairs)*tariff.PRODUCT
            +(pairs+1)*tariff.CONVERT+pairs*tariff.COMPARE)


def prices():
    start = setup()
    assert start == 584_570_043
    original = tariff.original(4595, 1403, 663), tariff.original(3753, 1388, 684)
    checks = D("91.165")-original[0], D("85.357")-original[1]
    controls = ("112578.506777751", "113700.730344538", "112521.576692088", "113638.870347869")
    receipts = ("112579.973834", "113702.212213", "112523.037206", "113640.345608")
    for case, expected, receipt in zip(tariff.PLANS, controls, receipts, strict=True):
        full = 316*case.jobs
        mixed = 310*case.jobs-8*case.blocks
        bill = mixed*checks[0]+(full-mixed)*checks[1]+160*case.retries
        short = case.retries-tariff.TAILS-tariff.EXCEPTIONS
        credit = short*(tariff.SPAN-524801)*tariff.FAST
        serial = D(case.years)+(bill-credit)/tariff.YEAR
        assert round(serial, 9) == D(expected)
        initial = case.jobs*(start+(316*10+2*7+3)*tariff.PRODUCT)
        repeats = case.retries*(start+17*tariff.PRODUCT)+12_000*3*tariff.PRODUCT
        fee = (initial+tariff.PREMIUM*repeats)/tariff.SECOND/tariff.YEAR
        total = serial+fee
        net = D(case.years)-total
        slack = net*tariff.YEAR/full
        assert net > 0
        print(case.case, "serial, fee, total, saved, %, factor, break-even s, 100y margin ms",
              *(round(v, 9) for v in (serial, fee, total, net, 100*net/D(case.years),
                                      D(case.years)/total, slack, (net-100)*tariff.YEAR*1000/full)))
        # Repeat the adverse two-copy charge on the same grants as the scale work.
        attempts = 318*case.jobs+case.retries
        record = 2*((333_192_839+7)//8)+4096
        traffic = 10*record*case.retries+8*4096*attempts
        storage = (D(traffic)/100_000_000+D(".040")*attempts)/tariff.YEAR
        assert round(serial+storage, 6) == D(receipt)
        loaded = total+storage
        saved = D(case.years)-loaded
        print(case.case, "receipt fee, loaded, saved, %, factor, break-even s",
              *(round(v, 9) for v in (storage, loaded, saved, 100*saved/D(case.years),
                                      D(case.years)/loaded, saved*tariff.YEAR/full)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable replay assertions")
    with localcontext() as context:
        context.prec = 60
        small()
        physical()
        prices()
