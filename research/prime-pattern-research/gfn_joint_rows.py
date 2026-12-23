"""Check mixed GFN rows with one binary scan of the three RHS powers."""

from collections import Counter
from itertools import product
from math import gcd
from random import Random

from gfn_checks import lengths, span_cost
from mersenne_direct_checks import plan


BLOCK = 3276
ROWS = 9
DIRECT = 5
SPAN = 320*BLOCK
TOTAL = 333_192_837
MIXED = 110_894_726


def rhs_cost(block, k, shift, correction, direct):
    """Squares and products, with the leading factor loaded by copy."""
    if direct:
        width, squares, products = plan(block, k, shift)
    else:
        width, squares, products = 0, max(block, shift), 1
    top = max(shift, block-width)
    # A leading 3 takes the copy slot even when it ties the leading factor.
    bits = correction.bit_length()
    return squares+max(0, bits-1-top), products+int(bits > top)


def joint(acc, seed, k, shift, block, correction, modulus, direct):
    """Compute J^E seed^(2^shift) 3^correction without dividing by any sample."""
    if correction < 0 or not 0 <= k < block or shift <= k or modulus < 2:
        raise ValueError("invalid check row")
    squares = products = 0
    factors = {shift: [seed]}
    if direct:
        width = plan(block, k, shift)[0]
        # Keep the cached run J^(2^width-1) free of seed and correction bits.
        cached, size = acc, 1
        for bit in bin(width)[3:]:
            cached = pow(cached, 1 << size, modulus)*cached % modulus
            squares += size
            products += 1
            size *= 2
            if bit == "1":
                cached = cached*cached*acc % modulus
                squares += 1
                products += 1
                size += 1
        assert size == width
        copies, tail = divmod(block-k, width)
        for j in range(1, copies+1):
            factors.setdefault(block-j*width, []).append(cached)
        for bit in range(k, k+tail):
            factors.setdefault(bit, []).append(acc)
    else:
        factors.setdefault(block, []).append(acc)

    top = max(max(factors), correction.bit_length()-1)
    value = None
    for bit in range(top, -1, -1):
        triple = (correction >> bit) & 1
        if bit == top:
            if triple:
                value = 3 % modulus
        else:
            value = value*value*(3 if triple else 1) % modulus
            squares += 1
        for factor in factors.get(bit, ()):
            if value is None:
                value = factor % modulus
            else:
                value = value*factor % modulus
                products += 1
    assert (squares, products) == rhs_cost(block, k, shift, correction, direct)
    return value


def maximum_correction(block, k, first, n):
    """All T=n+1 chunks saturated, including an optionally short first one."""
    geometric = ((1 << (k*n))-1)//((1 << k)-1) if k else n
    return (((1 << first)-1) << (k*n)) + ((1 << block)-1)*geometric


def check(acc, seed, k, shift, block, correction, modulus, direct):
    value = joint(acc, seed, k, shift, block, correction, modulus, direct)
    exponent = (1 << block)-(1 << k) if direct else 1 << block
    expected = pow(acc, exponent, modulus)*pow(seed, 1 << shift, modulus)
    expected = expected*pow(3, correction, modulus) % modulus
    assert value == expected, (block, k, shift, correction.bit_length(), modulus, direct)


def controls():
    small = nonunits = 0
    for block, k, shift in ((2, 0, 1), (3, 1, 3), (7, 2, 4), (12, 3, 6), (16, 4, 35)):
        for direct in (True, False):
            leading = block-plan(block, k, shift)[0] if direct else block
            top = max(shift, leading)
            corrections = {0, 1, 1 << leading, 1 << shift, (2 << top)-1, (4 << top)+1}
            for p in (4, 6, 9, 11):
                for acc, seed, c in product(range(p), range(p), sorted(corrections)):
                    check(acc, seed, k, shift, block, c, p, direct)
                    small += 1
                    nonunits += gcd(acc*seed, p) > 1
    print("Small rows, including nonunit inputs", small, nonunits)

    rng = Random(202612213276)
    tested = 0
    for size in (SPAN, TOTAL % SPAN):
        n, rem = divmod(size-1, BLOCK)
        first = rem+1
        chunks = [rng.getrandbits(first)] + [rng.getrandbits(BLOCK) for _ in range(n)]
        for k in range(ROWS):
            shift = first+k*n
            limit = maximum_correction(BLOCK, k, first, n)
            packed = sum(word << (k*(n-i)) for i, word in enumerate(chunks))
            assert packed <= limit
            direct = k < DIRECT
            leading = BLOCK-plan(BLOCK, k, shift)[0] if direct else BLOCK
            top = max(leading, shift)
            for correction in (0, packed, limit, 1 << top, (1 << (top+9))+1):
                for p, acc, seed in ((1_000_000_007, 4727, 877), (1009*1013, 1009, 1009*3)):
                    check(acc, seed, k, shift, BLOCK, correction, p, direct)
                    tested += 1
    print("Target-width rows", tested)


def joint_cost(size, mixed, block=BLOCK):
    n, rem = divmod(size-1, block)
    first = rem+1
    squares, products = 0, 1  # one spare product per interval
    separate = 0
    for k in range(ROWS):
        direct = k < DIRECT
        correction = maximum_correction(block, k, first, n) if mixed else 0
        s, p = rhs_cost(block, k, first+k*n, correction, direct)
        # Merge the n interior samples. Ordinary rows also form J^(2^k) X_T.
        squares += (n-1)*k+s
        products += n-1+p
        if not direct:
            squares += k
            products += 1
        separate += max(0, correction.bit_length()-1)
    return squares, products, separate


def price(sizes):
    """Compare the original charge, an all-ones separate power and the joint scan."""
    tally = Counter()
    for size in sizes:
        mixed = tally["steps"] < MIXED
        tally["steps"] += size
        tally["spans"] += 1
        tally["mixed"] += mixed
        tally["widen"] += (size-1)//BLOCK+2
        tally["compare"] += ROWS+1
        old_s, old_p, bits = span_cost(size, mixed, BLOCK, ROWS, DIRECT)
        new_s, new_p, separate = joint_cost(size, mixed)
        assert joint_cost(size, False)[:2] == (old_s-bits, old_p-ROWS*mixed)
        tally["old_s"] += old_s
        tally["old_p"] += old_p
        tally["tight_s"] += old_s-bits+separate
        tally["new_s"] += new_s
        tally["new_p"] += new_p
    assert tally["steps"] == TOTAL

    # Maximum T4 batch means in nanoseconds from gfn_product.md.
    def seconds(squares, products):
        ns = squares*6_885_231 + products*11_020_750
        ns += tally["widen"]*917_122 + tally["compare"]*803_926
        return ns/1e9 + 10*tally["spans"]

    old = seconds(tally["old_s"], tally["old_p"])
    tight = seconds(tally["tight_s"], tally["old_p"])
    new = seconds(tally["new_s"], tally["new_p"])
    print(dict(tally))
    print("Separate, tightened separate, joint seconds", old, tight, new)
    print("Checking saved vs tightened separate, %, speedup", 100*(1-new/tight), tight/new)
    return old, new


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    controls()
    print("Original interval sizes")
    baseline, _ = price(lengths(TOTAL, BLOCK))
    assert round(baseline, 2) == 133372.05
    print("Aligned 320-transition intervals")
    old, new = price(min(SPAN, TOTAL-start) for start in range(0, TOTAL, SPAN))
    print("Checking saved vs aligned and original separate schedules, %",
          100*(1-new/old), 100*(1-new/baseline))
