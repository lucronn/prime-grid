"""Independent check of the binary tree at A = 8*4^k.

Freeze all rows 1..16, all sign subcubes through k=9 and a finite
endpoint automaton modulo 32. Compare the representation tree with
exact divisor counts by a root sieve. Test the subcube boundary and
its next two coefficients. On the full row predict [z^(k+1)]=k mod 2.
"""

from collections import Counter
from math import comb, isqrt

from structure import primes_through


def square_roots(limit):
    """Odd split primes. For q=1 mod 8 use a primitive eighth root."""
    result = []
    for q in primes_through(limit):
        if q % 8 == 1:
            b = 2
            while pow(b, (q-1)//2, q) == 1:
                b += 1
            t = pow(b, (q-1)//8, q)
            root = (t+pow(t, -1, q)) % q
        elif q % 8 == 7:
            root = pow(2, (q+1)//4, q)
        else:
            continue
        assert (root*root-2) % q == 0
        result.append((q, root))
    return result


def divisors(k, roots):
    center = 8*4**k
    top = isqrt(center)
    residual = [center-w*w for w in range(top+1)]
    tau = [1]*(top+1)
    for q, root in roots:
        if q > top:
            break
        pos = (root << (k+1)) % q
        for start in (pos, q-pos):
            if start % 2 == 0:
                start += q
            for w in range(start, top+1, 2*q):
                if w % 3 == 0:
                    continue
                assert residual[w] % q == 0
                power = 1
                while residual[w] % q == 0:
                    residual[w] //= q
                    power += 1
                tau[w] *= power
    for w in range(1, top+1, 2):
        if w % 3:
            yield w, tau[w]*(2 if residual[w] > 1 else 1)


def step(node, sign):
    u, v, y = node
    return 3*y+sign*v, 2*u, y-sign*v


def parent(node):
    """Select the sign of U that gives U+Y divisible by four."""
    u, v, y = map(abs, node)
    if (u+y) % 4:
        u = -u
    assert (u+y) % 4 == 0 and v % 4 == 2
    return v//2, abs(u-3*y)//4, abs(u+y)//4


def ordered(nodes, k, stats):
    center = 8*4**k
    parity = bytearray(isqrt(center)+1)
    exponents = []
    for u, v, y in nodes:
        for sign in (1, -1):
            w, x = abs(u+sign*v), abs(u-sign*v)
            assert w % 2 and w % 3 and w*w+x*x+6*y*y == center
            parity[w] ^= 1
            exponents.append((w*w-1)//8)
    stats['representations'] += len(exponents)
    return parity, exponents


def subsets(mask):
    choice = mask
    while choice:
        yield choice
        choice = (choice-1) & mask
    yield 0


def endpoints(g0, g1, flips, r):
    assert (g0+g1-r) % 2 == 0
    h = (g0+g1-r)//2
    coeff = h*(h-1)//2
    for g in flips:
        delta = g-g0
        assert delta % 2
        coeff += (delta*delta-1)//8
    return h % 2, coeff % 2


def subcubes(exponents, k, table, stats):
    full = 2**k-1
    for free in range(full+1):
        r = free.bit_count()
        powers = [2**i for i in range(k) if free & 2**i]
        for base in subsets(full ^ free):
            word = 0
            for choice in subsets(free):
                word ^= table[exponents[base+choice] % 32]
            first, second = endpoints(exponents[base], exponents[base+free],
                                      (exponents[base+i] for i in powers), r)
            assert word % (1 << (r+3)) == (1+2*first+4*second) << r
            stats['subcubes'] += 1


def replay():
    roots = square_roots(isqrt(8*4**16))
    table = [sum((comb(i, j) % 2) << j for j in range(i+1)) for i in range(32)]
    nodes = [(3, 2, 1)]
    assert parent(nodes[0]) == (1, 0, 1)
    stats = Counter()
    tails = []
    for k in range(1, 17):
        parity, exponents = ordered(nodes, k, stats)
        word = 0
        classes = [0]*32
        for w, tau in divisors(k, roots):
            assert tau % 2 == 0 and parity[w] == tau//2 % 2
            stats['labels'] += 1
            stats['prime'] += tau == 2
            stats['extra'] += tau > 2 and tau % 4 == 2
            if parity[w]:
                index = (w*w-1)//8 % 32
                classes[index] ^= 1
                word ^= table[index]
        assert word % (2 << k) == 1 << k
        tails.append((word >> (k+1)) % 4)
        if k <= 9:
            subcubes(exponents, k, table, stats)
        for width in (1, 2, 4, 8, 16):
            if k >= width-1:
                for i in range(width):
                    assert sum(classes[i::width]) % 2 == (k == width-1)
                    stats['class checks'] += 1
        if k < 16:
            children = []
            for node in nodes:
                left, right = step(node, 1), step(node, -1)
                assert abs(left[0]) != abs(right[0])
                assert parent(left) == parent(right) == tuple(map(abs, node))
                children.extend((left, right))
                stats['inverse edges'] += 2
            nodes = children
        if k in (8, 16):
            print("Through k", k, dict(stats))
    print("Two tail bits, least significant first", tails)
    return tails


def reduced(node, sign):
    return tuple(z % 32 for z in step(node, sign))


def exponent(node, sign):
    u, v, _ = node
    return ((u+sign*v)**2-1)//8 % 8


def finite_state(tails):
    # Only the parity of the count of each single-flip state is needed.
    plus = minus = (3, 2, 1)
    single = set()
    seen = {}
    bits = []
    k = 1
    while True:
        state = plus, minus, frozenset(single), k % 8
        if state in seen:
            break
        seen[state] = k
        flips = [exponent(node, 1) for node in single]+[exponent(plus, -1)]
        first, second = endpoints(exponent(plus, 1), exponent(minus, -1), flips, k)
        bits.append(first+2*second)
        updated = {reduced(plus, -1)}
        for node in single:
            updated ^= {reduced(node, 1)}
        single = updated
        plus, minus = reduced(plus, 1), reduced(minus, -1)
        k += 1
        assert k < 4096
    start = seen[state]
    for i, expected in enumerate(tails, 1):
        index = i if i < k else start+(i-start) % (k-start)
        assert bits[index-1] == expected
    print("State prefix, period, two-bit outputs", start-1, k-start, bits)
    assert all((value-i) % 2 == 0 for i, value in enumerate(bits, 1))


if __name__ == "__main__":
    finite_state(replay())
