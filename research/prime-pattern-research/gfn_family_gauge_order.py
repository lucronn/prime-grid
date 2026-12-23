"""Check complementary inverse roles, forward row products and the common exchange."""

from itertools import combinations_with_replacement, product
from math import prod
from time import process_time

from structure import progression_primes


def exponents(reflected, r):
    """Follow each original quadratic term through a 16-word cyclic product."""
    indices = [(r-1-i if reflected else i-r) % 16 for i in range(16)]
    terms = [set() for _ in indices]
    for a, b in combinations_with_replacement(range(16), 2):
        turn, i = divmod(a+b, 16)
        wrap, j = divmod(indices[a]+indices[b], 16)
        # The changed reflected dot swaps 7 and 15. Only old row 7
        # acquires the extra factor of the reciprocal modulus.
        gain = wrap + (j >= 8) + (reflected and j == 7)
        power = (1-2*reflected)*gain - (a < r) - (b < r) - turn
        target = j ^ 8 if reflected and j % 8 == 7 else j
        terms[i].add((target, power))
    assert all(len(group) == 1 for group in terms)
    entries = [group.pop() for group in terms]
    assert sorted(row for row, _ in entries) == list(range(16))
    powers = [power for _, power in entries]
    assert powers == [-2*reflected + (i-2*r+8)//16 for i in range(16)]
    return powers


def complementary():
    # Label the four nodes by their distinct powers at coefficient zero.
    # Ignore all other pairing constraints, allowing additional assignments.
    options = {e: [] for e in range(-3, 1)}
    for h, r in product((0, 1), range(17)):
        powers = exponents(h, r)
        if powers[0] in options:
            options[powers[0]].append((h, r, powers))
    passed = []
    for nodes in product(*options.values()):
        if sum(p[-1] for _, _, p in nodes) != -6:
            continue
        for i in range(16):
            assert sorted(p[i] for _, _, p in nodes) == list(options)
        passed.append([(h, r) for h, r, _ in nodes])
    assert passed == [[(1, 12), (1, 4), (0, 12), (0, 4)]]
    print("Monomials, initial assignments, surviving orders", 34*136,
          prod(map(len, options.values())), passed)


def row_products():
    """Evaluate all sign-free row products on one complete fibre per field."""
    fields = [q for q in progression_primes(1 << 19, 1_103_626_241) if q >= 810_024_961]
    assert len(fields) == 64
    patterns = tuple(product((0, 1), repeat=4))
    for q in fields:
        seed = next(i for i in range(2, q) if pow(i, q//2, q) == q-1)
        first = pow(seed, (q-1) >> 18, q)
        c = pow(first, 16, q)
        assert pow(c, 8192, q) == q-1
        points = [pow(first, 1+(k << 14), q) for k in range(16)]
        assert len(set(points)) == 16 and all(pow(y, 16, q) == c for y in points)
        ordinary = pow(prod(pow(first, j, q) for j in range(16)), 8192, q)
        assert ordinary*ordinary % q == q-1
        for y in points:
            # Each of four butterfly weights occurs in eight entries.
            # The product is unaffected by row or column order.
            inverse = pow(y, -1, q)
            roots = [(pow(y, m, q), pow(inverse, m, q)) for m in (8, 4, 2, 1)]
            for flags in patterns:
                weights = [pair[flag] for pair, flag in zip(roots, flags)]
                tag = pow(prod(weights), 8*8192, q)
                assert tag == (q-ordinary if flags[-1] else ordinary)

        # Change one of eight d16 directions in the mixed region.
        # Squaring away arbitrary signs must still detect the change.
        shifted = [a % 2 for a in range(8)]
        shifted[0] ^= 1
        tags = [pow(prod(pow(y, j-shifted[k % 8], q) for j in range(16)), 8192, q)
                for k, y in enumerate(points)]
        assert tags.count(q-ordinary) == 10
    print("Fields, path products, rejected changes", len(fields), len(fields)*16*16, len(fields))


def exchange():
    """Store at stride 256 with a column-dependent bit flip, read at stride 16."""
    stores = {}
    for sub in range(16):
        for warp in range(8):
            banks = set()
            for lane in range(32*warp, 32*warp+32):
                logical = (lane & 215) | ((lane & 8) << 2) | ((lane & 32) >> 2)
                m, i = divmod(logical, 16)
                group = 68*sub + 17*(m >> 2) + i
                slot = 4*group + ((m & 3) ^ (i < 4))
                assert slot < 4352 and slot not in stores
                stores[slot] = sub, i, m
                banks.add(slot % 32)
            assert len(banks) == 32
    assert len(stores) == 4096
    for sub in range(16):
        mask = 4*(sub & 3)
        for base in range(0, 16, 4):
            for first in (0, 8):
                banks = set()
                for i in range(first, first+8):
                    group = 68*sub + 17*((base ^ mask) >> 2) + i
                    for j in range(4):
                        slot = 4*group + j
                        assert stores.pop(slot) == (sub, i, (base+j) ^ mask ^ (i < 4))
                        banks.add(slot % 32)
                assert len(banks) == 32
    assert not stores
    for i, a in product(range(16), (0, 1)):
        assert ((i < 4) ^ (a == 1 and 4 <= i < 12)) == (i < 4+8*a)
    print("Scratch words, scalar and vector bank sets", 4096, 128, 128)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification assertions")
    start = process_time()
    complementary()
    row_products()
    exchange()
    print("CPU milliseconds", round(1000*(process_time()-start), 2))
