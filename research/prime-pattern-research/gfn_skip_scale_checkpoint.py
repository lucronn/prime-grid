"""Check direct GFN rows on scaled samples and count the additional verifier work."""

from decimal import Decimal as D, localcontext
from itertools import product
from math import gcd, prod
from random import Random

import gfn_skip_slope_price as price
import gfn_warp_checks as checks
from gfn_checks import lengths
from gfn_joint_rows import joint
from gfn_skip_scale_split import FIRST, N, RADICES, S
from gfn_symmetric_carry import side_tree


def inverse(modulus):
    """Only the short remainder of the modulus is needed to choose the numerator."""
    offset = -pow(modulus, -1, S) % S
    result, rem = divmod(1 + offset*modulus, S)
    assert rem == 0 and 0 < result < modulus and result*S % modulus == 1
    return result


def direct(samples, chunks, first, width, row, modulus):
    """Ordinary equation evaluated by explicit powers of all observed samples."""
    n = len(samples)-2
    weighted = 1
    for i, sample in enumerate(samples[1:-1], 1):
        weighted *= pow(sample, 1 << (row*(n-i)), modulus)
        weighted %= modulus
    correction = sum(c << (row*(n-i)) for i, c in enumerate(chunks))
    rhs = pow(weighted, (1 << width)-(1 << row), modulus)
    rhs *= pow(samples[0], 1 << (first+row*n), modulus)
    return rhs*pow(3, correction, modulus) % modulus


def scaled(images, chunks, first, width, row, modulus, table):
    """Run one isolated accumulator and the inherited ordinary joint scan."""
    n = len(images)-2
    assert len(chunks) == n+1 and n >= 1 and row in (0, 1)
    acc = images[1]
    if row == 1:
        acc = acc*table[2] % modulus
    for image in images[2:-1]:
        if row == 1:
            acc = acc*acc % modulus
        acc = acc*image % modulus
    acc = acc*(S if row == 1 else table[n]) % modulus
    seed = images[0]*table[1] % modulus
    correction = 0
    for word in chunks:
        correction = (correction << row)+word
    rhs = joint(acc, seed, row, first+row*n, width, correction, modulus, True)
    return rhs*S % modulus


def powers(modulus, n):
    u = inverse(modulus)
    table = {j: pow(u, j, modulus) for j in {1, 2, n}}
    for j, value in table.items():
        positive = pow(S, j, modulus)
        assert positive*value % modulus == 1
        assert positive*(value+1) % modulus != 1
    return table


def audit(samples, chunks, first, width, modulus, table):
    images = [x*S % modulus for x in samples]
    assert (images[-1] == 0) == (samples[-1] == 0)
    mask = 0
    for row in (0, 1):
        ref = direct(samples, chunks, first, width, row, modulus)
        got = scaled(images, chunks, first, width, row, modulus, table)
        assert got == ref*S % modulus
        assert (images[-1] == got) == (samples[-1] == ref)
        mask |= (images[-1] != got) << row
    return mask


def small():
    masks = [0]*4
    zeros = nonunit = 0
    for modulus in (5, 8, 9, 10):
        table = powers(modulus, 2)
        for chunks in ((0, 0, 0), (1, 2, 3)):
            for samples in product(range(modulus), repeat=4):
                masks[audit(samples, chunks, 1, 2, modulus, table)] += 1
                nonunit += any(gcd(x, modulus) != 1 for x in samples)
                zeros += samples[-1] == 0
    assert min(masks) > 0
    print("Arbitrary transcripts, masks, nonunit, zero endpoint", sum(masks), masks, nonunit, zeros)


def geometries():
    span = checks.SPAN
    mixed, plain = price.MIXED.width, price.PLAIN.width
    assert (span, mixed, plain) == (1 << 20, 1584, 1537)
    cases = {(span, mixed, True), (span, mixed, False), (span, plain, False)}
    for gap in (-1, 0, 1, 2, plain, plain+1, span-1):
        for size in tuple(lengths(317*span+gap, plain))[-2:]:
            cases.add((size, plain, False))
    for n in (1, 2, 341, 511, 661, 682):
        cases.add((n*plain+1, plain, False))
    return sorted(cases)


def physical_widths():
    rng = Random(202612217)
    runs = errors = stale = 0
    for length, width, mixed in geometries():
        n, rem = divmod(length-1, width)
        first = rem+1
        assert 1 <= n <= 682
        for modulus in (1_000_000_007, 1009*1013):
            table = powers(modulus, n)
            chunks = [rng.getrandbits(first)] + [rng.getrandbits(width) for _ in range(n)]
            if not mixed:
                chunks = [0]*(n+1)
            samples = [3]
            for i, chunk in enumerate(chunks):
                steps = width if i else first
                x = pow(samples[-1], 1 << steps, modulus)
                samples.append(x*pow(3, chunk, modulus) % modulus)
            assert audit(samples, chunks, first, width, modulus, table) == 0
            runs += 1
            for damaged in sorted({0, 1, n, n+1}):
                changed = samples.copy()
                changed[damaged] = 0
                assert audit(changed, chunks, first, width, modulus, table) == 3
                errors += 1
            images = [x*S % modulus for x in samples]
            for row, key in ((0, n), (1, 2)):
                bad = dict(table)
                bad[key] = 0
                assert scaled(images, chunks, first, width, row, modulus, bad) != images[-1]
                stale += 1
    print("Target width transcripts, damaged positions, stale powers", runs, errors, stale)


def terminals():
    copies = bad_sign = 0
    for modulus in (13, 77, 125):
        u = inverse(modulus)
        for start in range(modulus):
            image = S*start % modulus
            for size in range(1, 10):
                parts = (5, 7, 11, 13, 17, 19, 23, 29, 31)[:size]
                exponent = prod(parts)
                sides = [pow(start, exponent//p, modulus) for p in reversed(parts)]
                full = pow(start, exponent, modulus)
                for _ in range(3):
                    got, leaves, counts = side_tree(u*image % modulus, modulus, parts)
                    assert got == full and leaves == sides
                    assert all(x <= y for x, y in zip(counts, checks.carry.TERMINAL_COUNTS, strict=True))
                    copies += 1
                bad_sign += (pow(image, exponent, modulus) == -S % modulus) != (full == modulus-1)
    assert bad_sign > 0
    print("Terminal copies and incorrect literal scaled-sign decisions", copies, bad_sign)


def prices():
    assert S == prod(FIRST) and N == 1 << 21
    assert all((p-1) % (2*N) for p in FIRST)
    assert all(gcd(S, pow(radix, N, S)+1) == 1 for radix in RADICES.values())
    full = [(checks.SPAN-1)//x.width for x in (price.MIXED, price.PLAIN)]
    assert full == [661, 682]
    assert all(n.bit_length()-1 == 9 and n.bit_count()-1 == 4 for n in full)
    assert max(n.bit_count()-1 for n in range(1, 683)) == 8
    assert S**682 < 1 << 124000
    # U^2, two full counts and two arbitrary tails. Check all six powers including U.
    setup = 37*checks.SQUARE + 30*checks.PRODUCT + 7*checks.CONVERT + 6*checks.COMPARE
    extra = 7*checks.PRODUCT
    terminal = 3*checks.PRODUCT
    print("Additional verifier ns per start, attempted span and terminal", setup, extra, terminal)
    assert checks.RECOVERY.TERMINAL == 12000
    assert checks.FULL == 316 and price.dispatch.PREMIUM == D("1.05")
    with localcontext() as context:
        context.prec = 60
        fees = []
        for plan in price.cost._plans()[1]:
            starts = plan.jobs+plan.retries
            initial = plan.jobs*(setup+318*extra+terminal)
            repeats = plan.retries*(setup+extra)+checks.RECOVERY.TERMINAL*terminal
            fee = (initial+D("1.05")*repeats)/checks.SECOND/checks.YEAR
            fees.append(fee)
            extra_second = (plan.jobs+D("1.05")*plan.retries)/checks.YEAR
            print("Density, starts, attempts, added years, years per extra start-second",
                  plan.density, starts, 318*plan.jobs+plan.retries,
                  round(fee, 9), round(extra_second, 9))
        return tuple(fees)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic controls")
    small()
    physical_widths()
    terminals()
    prices()
