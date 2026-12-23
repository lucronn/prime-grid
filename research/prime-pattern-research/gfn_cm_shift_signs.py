"""All split quadratic signs on the two square-predecessor point branches."""

from collections import Counter
from itertools import combinations
from math import comb

from structure import primes_through


def branch(m):
    p = m*m+1
    square = bytearray(p)
    for y in range(1, (p+1)//2):
        square[y*y % p] = 1
    # The only possible zeros at x=0, ±1 are excluded. Negating x
    # exchanges the branches, so a single table suffices.
    counts = Counter(pow(x, m, p) for x in range(2, p-1)
                     if not square[x] and square[x-1] and not square[x+1])
    assert sum(counts.values()) == m*m//8
    support = [q for q in primes_through(m) if m % q == 0]
    root = next(g for g in range(2, p) if all(pow(g, (p-1)//q, p) != 1 for q in support))
    z = pow(root, m, p)
    step = z*z % p
    orbit = []
    for _ in range(m//2):
        assert pow(z, m//2, p) == p-1
        assert counts[z] % 2 == 1-square[(1-z) % p]
        assert counts[z] == counts[pow(z, -1, p)]
        orbit.append(z)
        z = z*step % p
    assert len(set(orbit)) == m//2 and set(counts) <= set(orbit)
    return square, counts, root, orbit, step


def literal(p, support):
    # This control uses Euler's criterion on the product, with no sign words.
    plus = minus = 0
    for a, b in combinations(range(p), 2):
        regular = ((z-a)*(z-b) % p for z in support if z != a and z != b)
        values = {pow(v, (p-1)//2, p) for v in regular}
        plus += values == {1}
        minus += values == {p-1}
    return plus, minus


def collapsed(m, square, counts, root, orbit, step):
    p, width = m*m+1, len(orbit)
    full = (1 << width)-1
    domain = sum(1 << j for j, z in enumerate(orbit) if z in counts)
    assert domain.bit_count() >= 3
    # A column with a zero can be completed two ways. On each pair there
    # is at least one common nonzero entry, and their holes are distinct.
    seen = {0: 1}  # a=0 has positive character at every regular input
    plus = minus = single = 0
    coset = 1
    for _ in range(2*m):
        a = coset
        negative = zero = 0
        for j, z in enumerate(orbit):
            if z == a:
                zero = 1 << j
            elif not square[(z-a) % p]:
                negative |= 1 << j
        for _ in range(width):
            bits = negative & domain
            options = (bits, bits | zero) if zero & domain else (bits,)
            for word in options:
                plus += seen.get(word, 0)
                minus += seen.get(word ^ domain, 0)
                single += word == 0 or word == domain
                seen[word] = seen.get(word, 0)+1
            negative = ((negative << 1) & full) | (negative >> (width-1))
            zero = ((zero << 1) & full) | (zero >> (width-1))
            a = a*step % p
        assert a == coset
        coset = coset*root % p
    assert sum(seen.values()) == p+len(counts)
    return plus, minus, single


def run():
    primes = primes_through(400)
    totals = Counter()
    hits = []
    for m in range(16, 401, 4):
        p = m*m+1
        if any(p % q == 0 for q in primes if q <= m):
            continue
        square, counts, root, orbit, step = branch(m)
        plus, minus, single = collapsed(m, square, counts, root, orbit, step)
        if m <= 20:
            assert literal(p, counts) == (plus, minus)
        if plus or minus:
            hits.append(m)
        totals.update(inputs=1, affine_x=sum(counts.values()), missing=m//2-len(counts),
                      sign_pairs=comb(p, 2), plus=plus, minus=minus, single=single)
        print(m, len(counts), min(counts.values()), max(counts.values()), plus, minus, single)
    assert totals["inputs"] == 29
    print("M with a regular constant sign", hits)
    print("Totals", dict(totals))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable sign and support assertions")
    run()
