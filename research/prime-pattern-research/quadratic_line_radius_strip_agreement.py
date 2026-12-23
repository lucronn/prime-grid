"""Prime-marker coefficient products with directed agreement of local bit copies."""

from collections import Counter
from itertools import combinations, product
from math import isqrt, prod
from random import Random

from quadratic_line_radius_bilateral import positive_parity
from quadratic_line_radius_rotation import reference
from quadratic_line_radius_strip_difference import address, signed


def plane(p, deleted, extend=False):
    chosen = [(i, j) for i in range(p) for j in range(p) if (i, j) not in deleted]
    lines = [[t for t, (i, j) in enumerate(chosen) if (j-i*m) % p == b]
             for m in range(p) for b in range(p)]
    for fixed in range(p):
        line = [t for t, (i, j) in enumerate(chosen) if i == fixed]
        if extend:
            line.append(len(chosen))
        lines.append(line)
    return [line for line in lines if len(line) > 1]


def triples(n):
    # Bose triples on Z_15 times Z_3 or affine lines in three ternary digits.
    if n == 9:
        points = list(product(range(3), repeat=3))
        lines = [block for block in combinations(range(27), 3)
                 if all(sum(points[i][d] for i in block) % 3 == 0 for d in range(3))]
        return [[i for i in block if i != 26] for block in lines]
    assert n == 15
    lines = [[3*x, 3*x+1, 3*x+2] for x in range(n)]
    for x, y in combinations(range(n), 2):
        midpoint = (x+y)*pow(2, -1, n) % n
        for k in range(3):
            lines.append([3*x+k, 3*y+k, 3*midpoint+(k+1) % 3])
    return [[i for i in block if i < 3*n-1] for block in lines]


def optimal():
    blocks = [[24, 25]]+[[i, i+6, i+12, i+18] for i in range(6)]
    for i in range(24):
        blocks.append([i, (i+2) % 24, 24+(i//2) % 2])
        for u, v in [(1, 4), (3, 10), (7, 8)]:
            blocks.append([i, (i+u) % 24, (i+u+v) % 24])
    return blocks


def positions(blocks, n):
    owners = [[] for _ in range(n)]
    pairs = Counter()
    for index, block in enumerate(blocks):
        pairs.update(combinations(sorted(block), 2))
        for i in block:
            owners[i].append(index)
    assert pairs == Counter(combinations(range(n), 2))
    return owners


def guards(count, a):
    primes = []
    for p in range(7, 2**20, 8):
        if pow(2, a, p) == 1 or any(p % j == 0 for j in range(3, isqrt(p)+1, 2)):
            continue
        primes.append(p)
        if len(primes) == count:
            break
    assert len(primes) == count
    modulus = prod(primes)**2
    shifts = []
    for p in primes:
        local = p*p
        X = pow(2, a, local)
        outside = modulus//local
        residue = ((X-1)**2-p)*pow(8*X*outside, -1, local) % local
        shift = outside*residue
        assert (8*X*shift-(X-1)**2+p) % local == 0 and shift % outside == 0
        shifts.append(shift)
    return primes, shifts, modulus


def corrections(owners, a):
    edges = [(bit, ring[i-1], ring[i]) for bit, ring in enumerate(owners)
             for i in range(len(ring)) if len(ring) > 1]
    primes, shifts, modulus = guards(len(edges), a)
    values = Counter()
    for (bit, left, right), shift in zip(edges, shifts):
        values[right, bit] += shift
        values[left, bit] -= shift
    assert all(sum(values[b, i] for b in ring) == 0 for i, ring in enumerate(owners))
    return values, list(zip(edges, primes)), modulus


def triangle(x):
    return x*(x+1)//2


def compile_blocks(blocks, a, base, steps, L):
    owners = positions(blocks, len(steps))
    adjust, edges, modulus = corrections(owners, a)
    assert L**2 % modulus == 0
    tables = []
    for idx, block in enumerate(blocks):
        terms = []
        for mask in range(1 << len(block)):
            chosen = [b for i, b in enumerate(block) if (mask >> i) & 1]
            linear = sum(base*steps[b]+triangle(steps[b]) for b in chosen
                         if idx == owners[b][0])
            cross = sum(steps[i]*steps[j] for i, j in combinations(chosen, 2))
            charge = sum(adjust[idx, b] for b in chosen)
            terms.append((L**2*(linear+cross)+charge, set(chosen)))
        tables.append(terms)
    return address(1+2*base, L), tables, edges


def inspect_term(constant, terms, edges, a):
    power = constant+sum(t for t, _ in terms)
    for (bit, left, right), p in edges:
        if bit in terms[right][1] and bit not in terms[left][1]:
            X = pow(2, a, p*p)
            assert ((X-1)**2-X*(1+8*power)) % (p*p) == p
            return power, False
    return power, True


def designs():
    a = 166096417
    rng = Random(442537)
    for name, n, blocks in [
        ("line deletion", 44, plane(7, {(0, i) for i in range(5)})),
        ("arc deletion", 44, plane(7, {(i, i*i % 7) for i in range(5)})),
        ("triples", 44, triples(15)),
        ("extra point", 26, plane(5, set(), True)),
        ("triples", 26, triples(9)),
        ("optimal terms", 26, optimal()),
    ]:
        owners = positions(blocks, n)
        degrees = [len(ring) for ring in owners]
        terms = sum(2**len(b) for b in blocks)
        bare = prod(2**k-2 for k in degrees)
        assert terms*3 >= 8*n*(n-1)//2
        if name == "optimal terms":
            assert terms == 868 and terms-4 < 8*n*(n-1)//6
        print(name, n, "blocks, sizes, terms, copies, nonconstant log floor",
              len(blocks), dict(Counter(map(len, blocks))), terms, sum(degrees),
              bare.bit_length()-1)
        if name not in ("line deletion", "extra point", "optimal terms"):
            continue
        primes, _, modulus = guards(sum(degrees), a)
        L = prod(primes)
        base = rng.randrange(10**9)
        steps = [rng.randrange(-10**9, 10**9) for _ in range(n)]
        constant, tables, edges = compile_blocks(blocks, a, base, steps, L)
        for _ in range(12):
            bits = [rng.randrange(2) for _ in range(n)]
            indices = [sum(bits[b] << i for i, b in enumerate(block)) for block in blocks]
            terms = [table[i] for table, i in zip(tables, indices)]
            power, consistent = inspect_term(constant, terms, edges, a)
            j = base+sum(d*bit for d, bit in zip(steps, bits))
            assert consistent and power == address(2*j+1, L)
        # Isolate each directed guard as the only rising edge.
        for (bit, left, right), p in edges:
            terms = [table[0] for table in tables]
            terms[right] = tables[right][1 << blocks[right].index(bit)]
            _, consistent = inspect_term(constant, terms, edges, a)
            assert not consistent
        print("Last wheel prime, guard bits, packed CRT bytes",
              primes[-1], modulus.bit_length(), len(primes)*((modulus.bit_length()+7)//8))


def three_bits():
    blocks = [[0, 1], [1, 2], [2, 0]]
    a = 73
    X = 2**a
    L = prod(guards(6, a)[0])
    Q = isqrt((X-2)//(L*L))+1
    Q += (Q+1) % 2
    counts = Counter()
    # For two independent centered directions put the *sum* in a window
    # where the signed lift uses only 0 and 1.
    for base, b, c in product((0, 1, Q//2, Q-1), (0, 1, Q//5), (0, 1, Q//5)):
        assert base+b+c < (3*Q-1)//2
        steps = [b, c, -Q]
        constant, tables, edges = compile_blocks(blocks, a, base, steps, L)
        kept = []
        for terms in product(*tables):
            value, valid = inspect_term(constant, terms, edges, a)
            counts["local assignments"] += 1
            if not valid:
                counts["wheel zeros"] += 1
                continue
            if 0 <= value < X//8:
                kept.append(value)
        expected = [address(signed(base+b*i+c*j, Q), L)
                    for i, j in product(range(2), repeat=2)]
        assert sorted(kept) == sorted(t for t in expected if t < X//8)
        counts["repeated"] += len(set(kept)) != len(kept)
    print("Three bits, period, counts", Q, dict(counts))


def grouped_lifts():
    # Double each affine point, then add three points at infinity.
    lines = plane(3, set())
    blocks = []
    for i, line in enumerate(lines):
        block = [2*t+k for t in line for k in range(2)]
        if i < 9:
            block.append(18+i//3)
        blocks.append(block)
    blocks.extend([3*i, 3*i+1, 3*i+2, 21, 22, 23, 24] for i in range(7))
    pairs = set()
    for block in blocks:
        pairs.update(combinations(sorted(block), 2))
    assert pairs == set(combinations(range(25), 2))
    assert all(any(set(range(21, 25)) | {i} <= set(b) for b in blocks)
               for i in range(21))
    assert sum(1 << len(b) for b in blocks) == 2240
    assert sum(map(len, blocks)) == 130
    checks = 0
    for Q in (13, 31, 97, 101):
        for b, c in product(range(Q), repeat=2):
            steps = sorted((min(d, Q-d) for d in (b*2**i % Q for i in range(21))))
            group = steps[-3:]+[c]
            values = sorted({sum(t*x for t, x in zip(group, bits)) % Q
                             for bits in product(range(2), repeat=4)})
            gap = max(v-u for u, v in zip(values, values[1:]+[values[0]+Q]))
            assert sum(steps[:-3]) <= 6*Q and sum(steps[:-3])+Q-gap < 7*Q
            checks += 1
    print("Grouped lift checks, blocks, input terms, guards", checks, len(blocks), 2240, 130)


def small_tapes():
    counts = Counter()
    L = 7*23
    for a, Q in [(17, 3), (19, 5)]:
        X = 2**a
        J = X//8-1
        section = reference(X, 16)
        def lookup(t):
            return section[J-t] if 0 <= t <= J else 0

        actual = {}
        for y in range(1, Q+1, 2):
            label = (X-1)**2-X*(L*y)**2
            actual[y] = positive_parity(label) if label > 0 else 0
            assert lookup(address(y, L)) == actual[y]
        for start, step, offset in product(range(Q), repeat=3):
            base = start
            positive = []
            flips = []
            for d in (step, offset):
                flip = d > Q//2
                positive.append(Q-d if flip else d)
                flips.append(flip)
                if flip:
                    base = (base+d) % Q
            # Power of two lift range includes all surviving representatives.
            directions = positive+[-Q, -2*Q]
            blocks = [[0], [0, 1, 2, 3]]
            constant, tables, edges = compile_blocks(blocks, a, base, directions, L)
            computed = Counter()
            unguarded = Counter()
            for i, j in product(range(2), range(16)):
                pair = [tables[0][i], tables[1][j]]
                t, valid = inspect_term(constant, pair, edges, a)
                counts["products"] += 1
                if not valid:
                    assert not lookup(t)
                    counts["rejected"] += 1
                key = (i ^ flips[0], (j >> 1 & 1) ^ flips[1])
                computed[key] ^= lookup(t)
                raw = base+sum(d*((j >> k) & 1) for k, d in enumerate(directions))
                shifted = address(1+2*raw, L)+L**2*(i-(j & 1))*(
                    base*directions[0]+triangle(directions[0]))
                unguarded[key] ^= lookup(shifted)
            for key, bit in computed.items():
                h, v = key
                raw = 1+2*(start+step*h+offset*v)
                y = signed(start+step*h+offset*v, Q)
                assert bit == actual[abs(y)]
                counts["positions"] += 1
                counts["negative"] += y < 0
                counts["bad wrap"] += lookup(address(raw, L)) != bit
                counts["no agreement"] += unguarded[key] != bit
            for keys in [list(computed), [(0, 0), (1, 0)], [(0, 1), (1, 1)]]:
                result = sum(computed[i] for i in keys) % 2
                direct = sum(actual[abs(signed(start+step*h+offset*v, Q))]
                             for h, v in keys) % 2
                assert result == direct
                counts["queries"] += 1
                counts["odd"] += result
                counts["cancellation"] += not result and any(computed[i] for i in keys)
    assert counts["bad wrap"] and counts["no agreement"] and counts["cancellation"]
    print("Signed controls", dict(counts))


if __name__ == "__main__":
    designs()
    three_bits()
    grouped_lifts()
    small_tapes()
