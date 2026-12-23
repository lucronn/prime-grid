"""Binary tree and a finite excess-degree transfer for the selection at five."""

from collections import Counter
from functools import cache
from math import isqrt

from quadratic_line_radius_strip_singular_grid_tree_check import square_roots


START = (-1, -1, 1)
EXCESS = 6
DEPTH = EXCESS+1
PHASE = 1 << DEPTH.bit_length()
UNIT_PERIOD = 1 << (DEPTH+1).bit_length()
ONE = frozenset({(0, 0, 0)})


def step(node, e):
    u, v, x = node
    return e*v, 2*e*(v-u)-x, x+2*e*(v-3*u)


def invert(child):
    u, v, x = child
    e = 1 if u % 4 == 3 else -1
    assert (4*u-v-x) % 8 == 0
    return (e*((4*u-v-x)//8), e*u, (4*u-3*v+x)//4), e


def direct(k):
    bound = 4**(k+2)
    triples = set()
    for x in range(1, isqrt(bound//2)+1, 2):
        for b in range(1, isqrt((bound-2*x*x)//5)+1, 2):
            rest = bound-2*x*x-5*b*b
            a = isqrt(rest)
            if a*a == rest:
                triples.add((a, b, x if x % 4 == 1 else -x))
    return triples


def labels(k, counts, stats):
    # Sieve the roots of the entire quadratic progression at small odd divisors.
    bound = 8*4**k
    top = isqrt(bound)
    residual = [bound-x*x for x in range(1, top+1, 2)]
    tau = [1]*len(residual)
    for p, root in square_roots(top):
        first = (root << (k+1)) % p
        for residue in (first, p-first):
            r = residue if residue % 2 else residue+p
            for j in range(r//2, len(residual), p):
                factor = 1
                while residual[j] % p == 0:
                    factor += 1
                    residual[j] //= p
                tau[j] *= factor
    for j, value in enumerate(residual):
        x = 2*j+1
        size = tau[j]*(1 if value == 1 else 2)
        mark = (size//2) % 2
        selected = (bound-x*x) % 5 in (2, 3)
        assert counts[x] % 2 == mark*selected
        stats["labels"] += 1
        stats["selected"] += selected
        stats["primes"] += selected and size == 2
        stats["composite marks"] += selected and mark and size > 2
        stats["unselected errors"] += mark and not selected


def multiply(left, right):
    terms = set()
    for d, a, b in left:
        for f, c, g in right:
            if d+f <= DEPTH+1:
                key = d+f, a+c, b+g
                if key in terms:
                    terms.remove(key)
                else:
                    terms.add(key)
    return frozenset(terms)


def power(poly, exponent):
    # Frobenius turns a unit into one at the next power above the precision.
    if exponent < 0:
        assert (0, 0, 0) in poly
        exponent %= UNIT_PERIOD
    answer = ONE
    for _ in range(exponent):
        answer = multiply(answer, poly)
    return answer


def shift(poly):
    assert all(d > 0 for d, _, _ in poly)
    return frozenset((d-1, a, b) for d, a, b in poly)


@cache
def substitutions(e):
    # The three exponents are for z, A and B in that order.
    p = ONE ^ {(1, 0, 0), (1, 1, 0)}
    q = ONE ^ {(1, 0, 1)}
    r = ONE ^ {(1, 0, 0), (1, 0, 1)}
    first = multiply(power(q, -e), power(r, -3*e)) ^ ONE
    second = power(multiply(multiply(p, q), r), 2*e) ^ ONE
    third = multiply(power(q, -1), r) ^ ONE
    scale = shift(second ^ third)
    inverse = power(scale, -1)
    new_a = multiply(shift(first), inverse) ^ ONE
    new_b = multiply(shift(second), inverse)
    factor = multiply(power(p, (1-e)//2), power(r, e))
    return scale, new_a, new_b, factor


@cache
def transfer_term(degree_mod, a, b):
    total = frozenset()
    for e in (1, -1):
        scale, new_a, new_b, factor = substitutions(e)
        poly = multiply(factor, power(scale, degree_mod))
        poly = multiply(poly, power(new_a, a))
        poly = multiply(poly, power(new_b, b))
        total ^= poly
    assert all(d >= 1 for d, _, _ in total)
    return total


def transfer(excess):
    state = frozenset({(0, 0, 0)})
    seen = {}
    states = []
    values = []
    k = 0
    while (k % PHASE, state) not in seen:
        assert k < 4096
        seen[k % PHASE, state] = k
        states.append(state)
        value = 0
        out = set()
        for j, a, b in state:
            assert a+b <= 2*(j+1)
            if b == 0:
                value ^= 1 << j
            if a+b > excess+1-j:
                continue
            for d, c, g in transfer_term((k+j) % PHASE, a, b):
                if j+d <= excess+1:
                    out ^= {(j+d-1, c, g)}
        values.append(value)
        state = frozenset(out)
        k += 1
    start = seen[k % PHASE, state]
    print("Prefix, period, bit width, words", start, k-start, excess+1, values)
    checked = 0
    for degree in range(excess+1):
        period = 3 << degree.bit_length()
        for h in range(degree+1, max(start, degree+1)+(k-start)):
            i = h if h < start else start+(h-start) % (k-start)
            j = h+period if h+period < start else start+(h+period-start) % (k-start)
            assert all(d != degree for d, _, _ in states[i] ^ states[j])
            checked += 1
    print("Checked polynomials", checked)
    return start, k-start, values


def subcubes(exponents, k, stats):
    words = [1 << (i % 16) for i in exponents]
    for free in range(1 << k):
        covered, last = 1, 0
        for j in range(k):
            if free >> j & 1:
                covered, last = last ^ (covered if j < k-1 else 0), covered
            else:
                last = 0
        sums = {}
        for i, word in enumerate(words):
            key = i & ~free
            sums[key] = sums.get(key, 0) ^ word
        r = free.bit_count()
        for word in sums.values():
            projected = 0
            for i in range(16):
                if word >> i & 1:
                    projected ^= WORDS[i]
            assert projected % (2 << r) == covered << r
            stats["subcubes"] += 1
            stats["monomer errors"] += covered != int(not (free & (1 << (k-1))))


def expand(i):
    result = 1
    for bit in range(i.bit_length()):
        if i >> bit & 1:
            result ^= result << (1 << bit)
    return result


WORDS = tuple(expand(i) for i in range(32))


def replay():
    transfer(3)
    start, period, values = transfer(EXCESS)
    nodes = [START]
    stats = Counter()
    for k in range(17):
        if k <= 10:
            seen = {(abs(2*u+v), abs(2*u-v), x) for u, v, x in nodes}
            assert len(seen) == 1 << k and seen == direct(k)
            stats["direct"] += len(seen)
        if k <= 14:
            labels(k, Counter(abs(x) for u, v, x in nodes), stats)
        exponents = [(x-1)//4 for u, v, x in nodes]
        if 1 <= k <= 8:
            subcubes(exponents, k, stats)
        actual = 0
        for exponent in exponents:
            actual ^= WORDS[exponent % 32]
        index = k if k < start else start+(k-start) % period
        assert actual % (1 << (EXCESS+1+k)) == values[index] << k
        stats["word checks"] += 1
        if k < 16:
            following = []
            for e in (1, -1):
                for node in nodes:
                    child = step(node, e)
                    assert invert(child) == (node, e)
                    following.append(child)
                    stats["inverse"] += 1
            nodes = following
    print("Totals", dict(stats))


if __name__ == "__main__":
    replay()
