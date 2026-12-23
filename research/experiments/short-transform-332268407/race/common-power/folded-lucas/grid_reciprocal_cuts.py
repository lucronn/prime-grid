"""Verify a cut through the prime order tree using shared digit masks."""
from functools import cache
from math import gcd, prod
from random import Random
from typing import NamedTuple

from flint import ctx, fmpz

from grid_circle_certified import discriminant_allows_prime, verify
from grid_radial_order_tree import BITS, HEIGHT, LEAVES, child_sizes
from grid_radial_seed import LAST, LOW, SEED, progressions
from grid_radial_step import FILE, SIZE, check
from grid_strip_holdout import small_primes


class Products:
    """Count multiplications modulo n, including squares."""

    def __init__(self, n):
        self.n = n
        self.count = 0

    def multiply(self, a, b):
        self.count += 1
        return a*b % self.n


def chunks(items, size):
    for i in range(0, len(items), size):
        yield items[i:i+size]


def sliding_bound(width, window):
    windows = (width+window-1)//window
    return (1 << (window-1)) + width-1 + windows-1


def sliding(x, exponent, window, ops):
    """Left-to-right sliding windows with precomputed odd powers."""
    squared = ops.multiply(x, x)
    odd = [x]
    for _ in range(1, 1 << (window-1)):
        odd.append(ops.multiply(odd[-1], squared))
    result = None
    end = exponent.bit_length()
    while end:
        if not (exponent >> (end-1)) & 1:
            result = ops.multiply(result, result)
            end -= 1
            continue
        start = max(0, end-window)
        while not (exponent >> start) & 1:
            start += 1
        digit = (exponent >> start) & ((1 << (end-start))-1)
        if result is None:
            result = odd[digit//2]
        else:
            for _ in range(end-start):
                result = ops.multiply(result, result)
            result = ops.multiply(result, odd[digit//2])
        end = start
    return result


def mask_bound(widths, bits, span):
    """The same stream of squares serves every group of exponent digits."""
    radix = 1 << bits
    columns = [(w+bits-1)//bits for w in widths]
    cost = bits*(max(columns)-1)
    for group in chunks(columns, span):
        a = len(group)
        incidences = a*(radix-1)*radix**(a-1)
        cost += max(group) + incidences - (radix**a-1) + a*(radix-3)
    return cost


def masked_powers(x, exponents, bits, span, ops):
    """One bucket per distinct tuple of radix digits, ignoring the zero tuple."""
    radix = 1 << bits
    groups = list(chunks(exponents, span))
    tables = [{} for _ in groups]
    for shift in range(0, max(exponents).bit_length(), bits):
        if shift:
            for _ in range(bits):
                x = ops.multiply(x, x)
        for group, table in zip(groups, tables, strict=True):
            key = tuple((e >> shift) & (radix-1) for e in group)
            if any(key):
                table[key] = ops.multiply(table[key], x) if key in table else x
    outputs = []
    for group, table in zip(groups, tables, strict=True):
        for i in range(len(group)):
            running = result = None
            for digit in range(radix-1, 0, -1):
                for key, value in table.items():
                    if key[i] == digit:
                        running = value if running is None else ops.multiply(running, value)
                if running is not None:
                    result = running if result is None else ops.multiply(result, running)
            outputs.append(result)
    return outputs


class Plan(NamedTuple):
    cost: int
    fanout: int
    bits: int
    span: int


@cache
def plan(size, width):
    """Minimize the product bound over balanced splits and at most 64 mask values."""
    if size == 1:
        return Plan(0, 0, 0, 0)
    choices = []
    for fanout in range(2, min(4, size)+1):
        sizes = child_sizes(size, fanout)
        rest = sum(plan(s, width).cost for s in sizes)
        widths = [(size-s)*width for s in sizes]
        for span in range(1, fanout+1):
            for bits in range(1, 6//span+1):
                cost = mask_bound(widths, bits, span)
                choices.append(Plan(cost+rest, fanout, bits, span))
    return min(choices)


def complements(root, factors, width, ops):
    """For a block of product P yield root^(P/p) for each factor p."""
    if len(factors) == 1:
        yield root
        return
    node = plan(len(factors), width)
    groups = []
    start = 0
    for size in child_sizes(len(factors), node.fanout):
        groups.append(factors[start:start+size])
        start += size
    common = prod(factors)
    exponents = [common//prod(group) for group in groups]
    outputs = masked_powers(root, exponents, node.bits, node.span, ops)
    for value, group in zip(outputs, groups, strict=True):
        yield from complements(value, group, width, ops)


def issue(n, factors, block, base):
    """Generate a cut from the usual single witness, for the scaled checks."""
    ops = Products(n)
    width = max(factors).bit_length()
    root = sliding(base, (n-1)//prod(factors), 9, ops)
    orders = [prod(group) for group in chunks(factors, block)]
    return list(complements(root, orders, width*block, ops))


def verify_cut(n, factors, block, roots):
    """Accept independent block roots if their orders imply the cubic certificate."""
    if n < 2 or not factors or len(factors) != len(set(factors)):
        return False
    if block < 1 or len(roots) != (len(factors)+block-1)//block:
        return False
    if not all(p >= 2 and fmpz(p).is_prime() for p in factors):
        return False
    q = prod(factors)
    k, rem = divmod(n-1, q)
    if rem or n >= q**3 or not discriminant_allows_prime(k, q):
        return False
    ops = Products(n)
    width = max(factors).bit_length()
    differences = None
    for group, root in zip(chunks(factors, block), roots, strict=True):
        if not 1 <= root < n:
            return False
        leaves = complements(root, group, width, ops)
        for i, value in enumerate(leaves):
            if i == 0 and sliding(value, group[0], 5, ops) != 1:
                return False
            differences = value-1 if differences is None else ops.multiply(differences, value-1)
    return gcd(n, differences) == 1


def budget(block):
    full, remainder = divmod(LEAVES, block)
    count = full + int(remainder > 0)
    make = sliding_bound(HEIGHT-(BITS-1)*LEAVES, 9) + plan(count, block*BITS).cost
    local = full*plan(block, BITS).cost
    if remainder:
        local += plan(remainder, BITS).cost
    replay = local + count*sliding_bound(BITS, 5) + LEAVES-1
    return count, count*((HEIGHT+7)//8), make, replay


def power_controls():
    rng = Random(216697)
    powers = 0
    for count in (2, 3, 4):
        for span in range(1, count+1):
            for bits in range(1, 6//span+1):
                for _ in range(8):
                    exponents = [rng.getrandbits(rng.randint(1, 150)) or 1 for _ in range(count)]
                    widths = [e.bit_length() for e in exponents]
                    ops = Products(rng.randrange(3, 2**32))
                    x = rng.randrange(ops.n)
                    result = masked_powers(x, exponents, bits, span, ops)
                    assert result == [pow(x, e, ops.n) for e in exponents]
                    assert ops.count <= mask_bound(widths, bits, span)
                    powers += count
    for window in (5, 9):
        for e in (1, 2, 31, 255, 257, 2**512-1, rng.getrandbits(512)):
            ops = Products(65537)
            assert sliding(53, e, window, ops) == pow(53, e, ops.n)
            assert ops.count <= sliding_bound(e.bit_length(), window)
    print("Masked powers compared with direct powers", powers)


def certificate_controls():
    cases = accepted = 0
    for factors in ((3, 7), (7, 151), (3, 5, 7, 11), (2, 3, 5, 7, 11, 13, 17)):
        q = prod(factors)
        for k in range(1, 21):
            n = 1+q*k
            for base in (2, 3, 5):
                expected = verify(n, factors, base)
                for block in range(1, len(factors)+1):
                    roots = issue(n, factors, block, base)
                    direct = [pow(base, (n-1)//prod(g), n) for g in chunks(factors, block)]
                    assert roots == direct and verify_cut(n, factors, block, roots) == expected
                    if expected:
                        assert fmpz(n).is_prime()
                        assert not verify_cut(n, factors, block, roots[:-1]+[1])
                    cases += 1
                    accepted += expected
    for n, factors in ((5461, (3, 7)), (26_824_547, (7, 151))):
        for block in (1, 2):
            assert not verify_cut(n, factors, block, issue(n, factors, block, 5))
    assert not verify_cut(7, (3, 3), 1, [2, 2])
    assert not verify_cut(7, (2, 3), 1, [6])
    assert not verify_cut(7, (2, 3), 1, [6, 8])
    assert verify_cut(7, (2, 3), 1, [6, 2])
    print("Scaled certificates checked, accepted", cases, accepted)


def saved_factors():
    """Replay only a small prefix of the saved prime chains."""
    starts = [p for p in small_primes(1023) if p >= 813 and SEED % (p-1) == 0]
    seeds = {p for _, _, row in progressions(starts, LOW, LAST)
             for p in row if fmpz(p).is_prime()}
    assert len(seeds) == 573
    with FILE.open("rb") as stream:
        factors = [int(check(stream.read(SIZE), seeds)) for _ in range(16)]
    assert len(set(factors)) == 16
    for size in (2, 3, 4, 7, 16):
        group = factors[:size]
        ops = Products(65537)
        values = list(complements(3, group, BITS, ops))
        common = prod(group)
        assert values == [pow(3, common//p, ops.n) for p in group]
        assert ops.count <= plan(size, BITS).cost
        print("Saved factors, products, bound", size, ops.count, plan(size, BITS).cost)


def report():
    assert (LEAVES, BITS, HEIGHT) == (216_697, 512, 332_192_854)
    assert sliding_bound(BITS, 5) == 629
    assert plan(2, BITS) == Plan(740, 2, 3, 2)
    assert plan(3, BITS) == Plan(1618, 3, 2, 3)
    assert [budget(k)[3] for k in (1, 2, 3, 4)] == [
        136_519_109, 148_545_737, 162_522_629, 179_208_221]
    print("Block, residues, bytes, creation, verification, combined")
    for block in (1, 2, 3, 4, 16, 64, 256, 1024, 4096, 16384, LEAVES):
        count, size, make, replay = budget(block)
        print(block, count, size, make, replay, make+replay)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    report()
    power_controls()
    certificate_controls()
    saved_factors()
