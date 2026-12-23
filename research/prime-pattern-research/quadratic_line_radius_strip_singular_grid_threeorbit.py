"""Finite binary recurrences for odd and mixed square classes of the tree."""

from math import isqrt
from quadratic_line_radius_strip_singular_grid_tree_check import divisors, square_roots


def relation(basis, vector, index):
    polynomial = 1 << index
    while vector:
        pivot = vector.bit_length()-1
        if pivot not in basis:
            basis[pivot] = vector, polynomial
            return 0
        bits, multiplier = basis[pivot]
        vector ^= bits
        polynomial ^= multiplier
    return polynomial


def projected(outputs, full, width):
    """The full recurrence makes each r consecutive outputs a sufficient test."""
    rank = full.bit_length()-1
    assert len(outputs) == rank
    terms = [i for i in range(rank) if full >> i & 1]
    seq = list(outputs)
    for j in range(rank):
        total = 0
        for i in terms:
            total ^= seq[i+j]
        seq.append(total)
    basis = {}
    window = sum(seq[j] << (width*j) for j in range(rank))
    for j in range(rank+1):
        poly = relation(basis, window, j)
        if poly:
            return poly
        window = (window >> width) | seq[j+rank] << (width*(rank-1))
    raise AssertionError("No projected recurrence")


def period(poly):
    pre = (poly & -poly).bit_length()-1
    poly >>= pre
    if poly == 1:
        return pre, 1
    rem = 1
    for i in range(1, 10001):
        rem <<= 1
        if rem.bit_length() == poly.bit_length():
            rem ^= poly
        if rem == 1:
            return pre, i
    return pre, None


def remainder(word, divisor):
    while word.bit_length() >= divisor.bit_length():
        word ^= divisor << (word.bit_length()-divisor.bit_length())
    return word


def product(left, right, divisor):
    result = 0
    while left:
        if left & 1:
            result ^= right
        right <<= 1
        left >>= 1
    return remainder(result, divisor)


def power(exponent, poly):
    factor, answer = 2, 1
    while exponent:
        if exponent & 1:
            answer = product(answer, factor, poly)
        factor = product(factor, factor, poly)
        exponent >>= 1
    return answer


def large_period(poly):
    assert all(poly >> i & 1 == 0 for i in range(1, poly.bit_length(), 2))
    root = sum(((poly >> (2*i)) & 1) << i for i in range(poly.bit_length()//2+1))
    x, length, remaining = 2, 2, root
    degrees = []
    for i in range(1, root.bit_length()):
        x = product(x, x, root)
        f, g = remaining, x ^ 2
        while g:
            f, g = g, remainder(f, g)
        if f != 1:
            length *= 2**i-1
            degrees.append(i)
            quotient = 0
            while remaining:
                shift = remaining.bit_length()-f.bit_length()
                remaining ^= f << shift
                quotient |= 1 << shift
            remaining = quotient
        if remaining == 1:
            break
    print("Root, factor degrees, remaining", hex(root), degrees, hex(remaining))
    assert remaining == 1
    assert power(length, poly) == 1
    primes = {2}
    for j in degrees:
        n, prime = 2**j-1, 3
        while prime*prime <= n:
            while n % prime == 0:
                primes.add(prime)
                n //= prime
            prime += 2
        if n > 1:
            primes.add(n)
    for prime in sorted(primes):
        while length % prime == 0 and power(length//prime, poly) == 1:
            length //= prime
    assert all(power(length//p, poly) != 1 for p in primes if length % p == 0)
    print("Exact period", length)
    return length


def direct(maximum):
    roots = square_roots(isqrt(8*4**maximum))
    return [[w for w, tau in divisors(k, roots) if tau % 4 == 2]
            for k in range(1, maximum+1)]


def trace(w, d, r, modulus=None):
    """Trace X^r in the quadratic quotient, with X²=wX−2^d."""
    q = 2**d if modulus is None else pow(2, d, modulus)
    u, v = 1, 0
    for bit in bin(r)[2:]:
        u, v = u*u-q*v*v, 2*u*v+w*v*v
        if bit == '1':
            u, v = -q*v, u+w*v
        if modulus is not None:
            u, v = u % modulus, v % modulus
    return 2*u+w*v


def exact_toys():
    roots = square_roots(isqrt(8*4**16))
    cases = {}
    for a, b in ((3, 5), (3, 11)):
        n = a*b
        marked = {w for w, count in divisors((n-1)//2, roots) if count % 4 == 2}
        for d in (a, b):
            for w in range(1, isqrt(2**(d+2))+1, 2):
                if w % 3:
                    marked.discard(abs(trace(w, d, n//d)))
        cases[a, b] = marked
    return cases


def residue(w, q, s, signed):
    odd = (w if w % 4 == 1 else -w) if signed else w*w
    return odd % q, (w*w-1)//8 % (1 << (s-3))


def production(outputs, rec, q, s, signed, toys):
    modulus = q << s
    representatives = {residue(w, q, s, signed): w for w in range(1, modulus, 2) if w % 3}

    def raw(n):
        if n == 1:
            return {residue(1, q, s, signed)}
        weights = power((n-3)//2, rec)
        answer = 0
        while weights:
            bit = weights & -weights
            answer ^= outputs[bit.bit_length()-1]
            weights ^= bit
        scale = pow(2, (n-3)//2 if signed else n-3, q)
        classes = set()
        while answer:
            bit = answer & -answer
            binary, odd = divmod(bit.bit_length()-1, q)
            classes.add((scale*odd % q, binary))
            answer ^= bit
        return classes

    def corrected(a, b):
        n = a*b
        result = raw(n)
        for d in (1, a, b):
            for cell in raw(d):
                w = representatives[cell]
                value = trace(w, d, n//d, modulus)
                result ^= {residue(value, q, s, signed)}
        return result

    for (a, b), marked in toys.items():
        control = set()
        for w in marked:
            control ^= {residue(w, q, s, signed)}
        assert corrected(a, b) == control
    totals, candidate = [], []
    for a in (59, 61):
        for b in (11260861, 11260877, 11260889):
            result = corrected(a, b)
            totals.append(len(result))
            candidate.append(sorted(z for z, m in result if m == 0))
    print("Exact-order total", totals)
    if (q, s, signed) in ((9, 6, True), (27, 5, False), (81, 3, False)):
        print("Odd classes for T=0", candidate)


def orbit(q, s, truth, toys, signed=False):
    # At two it suffices to track w modulo 2^(s-1).
    binary = 1 if s == 3 and not signed else 1 << (s-1)
    modulus = q*binary
    multiplier = 1+binary*((-pow(2*binary, -1, q)) % q)
    assert 2*multiplier % q == 1 and (multiplier-1) % binary == 0

    def representative(a, b, c):
        return tuple(min(x % modulus, -x % modulus) for x in (a, b, c))

    def symbol(w):
        odd = (w if w % 4 == 1 else -w) if signed else w*w
        return 1 << ((odd % q)+(q*((w*w-1)//8 % (1 << (s-3)))))

    def action(node):
        a, b, c = node
        children = [representative(2*b*multiplier, (3*c+d*a)*multiplier,
                                   (c-d*a)*multiplier) for d in (1, -1)]
        return children, symbol(b+a) ^ symbol(b-a)

    vector = {representative(2, 3, 1)}
    table, basis, outputs = {}, {}, []
    visits = 0
    rank = 0
    full = 0
    while not full or rank < len(truth):
        following = set()
        word = answer = 0
        for node in vector:
            if node not in table:
                table[node] = len(table), *action(node)
            index, children, mask = table[node]
            word |= 1 << index
            answer ^= mask
            for child in children:
                following ^= {child}
        visits += len(vector)
        if rank < len(truth):
            actual = 0
            scale = pow(multiplier, rank, modulus)
            for w in truth[rank]:
                actual ^= symbol(w*scale)
            assert actual == answer, (q, s, rank, actual, answer)
        if not full:
            full = relation(basis, word, rank)
            if not full:
                outputs.append(answer)
        rank += 1
        vector = following
        assert visits < 1000000 and rank < 1000
    rec = projected(outputs, full, q << (s-3))
    print("q,s,signed, states, visits, full rank/period, output rank/period and polynomial",
          q, s, signed, len(table), visits, full.bit_length()-1, period(full),
          rec.bit_length()-1, period(rec), hex(rec))
    if q == 9:
        pre = period(rec)[0]
        print("First two recurrent rows",
              [[(v >> (q*i)) % (1 << q) for i in range(1 << (s-3))]
               for v in outputs[pre:pre+2]])
    if q == 81:
        large_period(rec)
    production(outputs, rec, q, s, signed, toys)


if __name__ == "__main__":
    data = direct(11)
    examples = exact_toys()
    for modulus in (9, 27, 81):
        depths = {9: (3, 4, 5, 6), 27: (3, 4, 5), 81: (3,)}
        for depth in depths[modulus]:
            orbit(modulus, depth, data, examples)
            if modulus == 9 or (modulus == 27 and depth == 4):
                orbit(modulus, depth, data, examples, True)
