"""Shared odd-window powers and storage-bounded scheduling for affine proofs."""
from collections import Counter
from functools import cache
from math import gcd, prod
from random import Random
from time import process_time
from typing import NamedTuple

from flint import ctx, fmpz

from grid_circle_certified import discriminant_allows_prime
from grid_order_new_theta36_reuse import PLANS, direct_order, product_budget, seed_masses
from grid_radial_order_tree import HEIGHT, child_sizes
from grid_radial_step import FILE, SIZE, check


LIMIT = 282


class Schedule(NamedTuple):
    products: int
    fanout: int
    window: int
    slots: int


def bound(widths, window):
    buckets = 1 << (window-1)
    return max(widths)-1 + sum((w+window-1)//window+buckets-1 for w in widths)


@cache
def tree(bits, count, waiting=0):
    if count == 1:
        # Reserve a scalar width-eight window at the leaf.
        return Schedule(0, 0, 0, waiting+128+6)
    options = []
    for fanout in range(2, min(count, 8)+1):
        sizes = child_sizes(count, fanout)
        widths = [bits*(count-size) for size in sizes]
        windows = [w for w in range(1, 10) if waiting+6+fanout*(1 << (w-1)) <= LIMIT]
        window = min(windows, key=lambda w: bound(widths, w))
        cost = bound(widths, window)
        slots = waiting+6+fanout*(1 << (window-1))
        for index, size in enumerate(sizes):
            child = tree(bits, size, waiting+fanout-index-1)
            cost += child.products
            slots = max(slots, child.slots)
        options.append(Schedule(cost, fanout, window, slots))
    return min(options)


def estimate(bits, count):
    plan = tree(bits, count)
    initial = HEIGHT-(bits-1)*count
    scalar = min(bound([bits], w) for w in range(1, 9))
    products = bound([initial], 9) + plan.products + scalar + count-1
    assert max(plan.slots, 256+6) <= LIMIT
    original = sum(product_budget(bits, count))
    assert products < original
    print("Width, leaves, old, new, saving %, slots", bits, count, original, products,
          round(100*(original-products)/original, 4), max(plan.slots, 256+6))
    return products


def odd_powers(value, exponents, modulus, window):
    """One sequence of squarings. Consume odd digits from the low end."""
    widths = [e.bit_length() for e in exponents]
    assert all(widths) and min(exponents) > 0
    buckets = 1 << (window-1)
    mask = 2*buckets-1
    rows = [[None]*buckets for _ in exponents]
    remaining = list(exponents)
    count = 0

    def multiply(left, right):
        nonlocal count
        if left is None:
            return right
        count += 1
        return left*right % modulus

    while True:
        for index, row in enumerate(rows):
            e = remaining[index]
            if e & 1:
                digit = e & mask
                row[digit//2] = multiply(row[digit//2], value)
                e -= digit
            remaining[index] = e//2
        if not any(remaining):
            break
        value = multiply(value, value)
    output = []
    for row in rows:
        running = upper = None
        for k in range(buckets-1, -1, -1):
            if row[k] is not None:
                running = multiply(running, row[k])
            if k and running is not None:
                upper = multiply(upper, running)
        if upper is not None:
            running = multiply(running, multiply(upper, upper))
        output.append(running)
        row.clear()
    assert count <= bound(widths, window)
    return output


def leaves(value, primes, modulus, bits, waiting=0):
    if len(primes) == 1:
        yield value
        return
    plan = tree(bits, len(primes), waiting)
    groups = []
    offset = 0
    for size in child_sizes(len(primes), plan.fanout):
        groups.append(primes[offset:offset+size])
        offset += size
    total = prod(primes)
    exponents = [total//prod(group) for group in groups]
    children = odd_powers(value, exponents, modulus, plan.window)
    del value
    children.reverse()
    for group in groups:
        pending = waiting+len(children)-1
        yield from leaves(children.pop(), group, modulus, bits, pending)


def controls():
    rng = Random(2310)
    tested = 0
    for window in range(1, 10):
        for _ in range(50):
            modulus = rng.randrange(3, 2**65)
            base = rng.randrange(modulus)
            exponents = [1, 2**window-1, 2**(window+1), 2**(3*window)-1]
            exponents.extend(rng.randrange(1, 2**256) for _ in range(4))
            powers = odd_powers(base, exponents, modulus, window)
            assert powers == [pow(base, e, modulus) for e in exponents]
            tested += len(exponents)
    print("Powers checked", tested)
    seeds = set(seed_masses()[0])
    with FILE.open("rb") as source:
        sample = [int(check(source.read(SIZE), seeds)) for _ in range(16)]
    q = prod(sample)
    for modulus in (65537, 3*65537):
        powers = list(leaves(3, sample, modulus, 512))
        assert powers == [pow(3, q//p, modulus) for p in sample]
    print("Saved 512-bit leaves checked at two moduli", len(sample))
    checks = Counter()
    for primes, repeated in (((5, 7), 1), ((7, 11, 13, 17, 19), 2),
                             ((5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43), 4)):
        bits = max(primes).bit_length()
        assert all(fmpz(p).is_prime() for p in primes)
        radical = prod(primes)
        q = radical*prod(primes[:repeated])
        for trial in range(256):
            k = 2*rng.randrange(1, q*q//2)
            n = 1+k*q
            base = rng.randrange(1, n)
            if trial == 0 and primes == (5, 7):
                n, base = 701*3851, 470387
                k = (n-1)//q
                assert n == 1+k*q and direct_order(n, primes, base)
                assert not discriminant_allows_prime(k, q)
            assert n < q**3
            initial, = odd_powers(base, [(n-1)//radical], n, 9)
            values = list(leaves(initial, primes, n, bits))
            assert values == [pow(base, (n-1)//p, n) for p in primes]
            end, = odd_powers(values[0], [primes[0]], n, 3)
            valid = end == 1 and gcd(prod(v-1 for v in values), n) == 1
            assert valid == direct_order(n, primes, base)
            prime = bool(fmpz(n).is_prime())
            certified = valid and discriminant_allows_prime(k, q)
            assert certified == (valid and prime)
            checks["primes" if prime else "composites"] += 1
            checks["certified"] += certified
    print("Certificates", dict(checks))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    assert estimate(512, 216697) == 1428812220
    for bits, _, count, _ in PLANS:
        result = estimate(bits, count)
    assert result == 961141200
    controls()
    print("CPU seconds", round(process_time()-start, 3))
