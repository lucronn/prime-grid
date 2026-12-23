"""Check sparse signed equations, endpoint witnesses and rank bounds on small inputs."""

from collections import Counter
from itertools import product
from math import isqrt
from random import Random


def check_bounds():
    # All powers in these inequalities are base two. The interval product
    # estimates for SS and S^4 cost 22 and 65 bits respectively.
    row_bits = 50
    digit_bits = 29
    cut = 44_000
    small_overlap = 180
    intervals = 21
    square_loss = intervals+1
    density_loss = small_overlap+2*square_loss
    mult_doubling = 3+3*intervals+density_loss
    add_doubling = 13+6*density_loss
    bound = 8+32*max(add_doubling, mult_doubling)
    assert density_loss == 224 and bound == 43_432
    assert cut-density_loss-1 > bound and cut-square_loss > bound
    # One complete radix box contains at least T/(8·2^29) active
    # entries. Each heavy row produces at most three light children.
    assert 8*3 < 100
    assert 100*2**(2*row_bits+2*digit_bits) < 2**small_overlap
    print("log2 limits from sum-product, graph and ambient field",
          bound, cut-density_loss-1, cut-square_loss)

    lower, upper = 332_192_816, 332_196_041
    assert upper < 2**digit_bits
    assert 2+upper*7//10 < 2**28 and 3**80 < 2**127
    assert 1+2**intervals*2*2**28 < 2**51
    rows, shifts, k = 40_000_000, 42_000_000, 2**18
    # The cutoff at the first number of digits exceeding each bit target
    # enlarges the two sizes by < 4 each. The box costs a factor < 12.
    ratio = rows+shifts+8
    diagonal = ratio+6-2*shifts
    singleton = ratio+24+4*k*52-lower//2
    assert max(diagonal, singleton) < -1_000_001
    assert 4*(cut+56) < 1_000_000
    log_vectors = (k//2)*(rows-17)
    assert log_vectors*80 > 3_300_000_000_000*127
    assert log_vectors > 187_000_000_000*28
    print("fourth-moment upper exponents and log2 vector lower bound",
          diagonal, singleton, log_vectors)


def solution(p, rhs, field):
    """Superpose half-orbits, then check every signed equation separately."""
    assert all(p % q for q in range(2, isqrt(p)+1))
    assert p % 24 == 17
    y = [0]*p
    b = [0]*p
    half = pow(2, -1, field)
    for start, coefficient in rhs.items():
        assert 0 < start <= p//2
        b[start] = coefficient % field
        b[-start] = -coefficient % field
        x = start
        while x != p-start:
            y[x] = (y[x]+half*coefficient) % field
            y[-x] = -y[x] % field
            x = 3*x % p
            assert x != start
    assert all((y[3*i % p]-y[i]) % field == b[3*i % p] for i in range(p))
    return y, b


def segments(y, b, field):
    """Split at every source and check only modular powers at the endpoints."""
    p = len(y)
    arcs = []
    for x in range(1, p):
        if not (b[x] and y[x]):
            continue
        t = 1
        end = 3*x % p
        while not b[end]:
            end = 3*end % p
            t += 1
        start = x if x <= p//2 else x-p
        end = end if end <= p//2 else end-p
        arcs.append((start, t, end, y[x]))
    assert sum(t for _, t, _, _ in arcs) == sum(bool(v) for v in y)
    assert len(arcs) <= sum(bool(v) for v in b)
    check = [0]*p
    for x, t, end, value in arcs:
        assert (pow(3, t, p)*x-end) % p == 0
        check[x] += value
        check[end] -= value
    assert [z % field for z in check] == b
    return arcs


def graph_check(support, p, intervals):
    """Reconstruct the dense-neighborhood argument at a real maximum overlap."""
    count = len(support)
    square = {u*v % p for u in support for v in support}
    fourth = {u*v % p for u in square for v in square}
    assert len(square) <= 2*intervals*count
    assert len(fourth) <= 4*intervals**3*count
    differences = Counter((v-u) % p for u in support for v in support if u != v)
    shift, overlap = differences.most_common(1)[0]
    pairs = {x for x in support if (x+shift) % p in support}
    n = len(square)
    edges = count*overlap
    left = {x: set() for x in square}
    right = {x: set() for x in square}
    for u in support:
        for x in pairs:
            a, b = u*x % p, u*(x+shift) % p
            left[a].add(b)
            right[b].add(a)
    assert sum(map(len, left.values())) == edges
    bad = {a: {b for b in square if 32*n**3*len(left[a] & left[b]) < edges**2}
           for a in square}

    def score(vertices):
        return len(vertices)**2-16*sum(len(vertices & bad[v]) for v in vertices)

    chosen = max(right.values(), key=score)
    assert 2*n**2*score(chosen) >= edges**2
    heavy = {a for a in chosen if 4*len(chosen & bad[a]) <= len(chosen)}
    assert 2*n*len(heavy) >= edges
    reps = {}
    for a, b in product(heavy, repeat=2):
        reps[(a-b) % p] = (a, b)
    for a, b in reps.values():
        paths = sum(len(left[a] & left[x])*len(left[b] & left[x]) for x in chosen)
        assert 4096*n**7*paths >= edges**5
    assert len(reps)*edges**5 <= 4096*n**7*count**4
    return len(heavy)


def private_columns(support, radix, order):
    """Find the largest group of rows each having its own nonzero column."""
    best = 0
    positions = [radix**i for i in order]
    rows = {x: 0 for x in support}
    for place in positions:
        for x in rows:
            rows[x] += x//place % radix*place
        counts = Counter(x-r for x, r in rows.items())
        private = {r for x, r in rows.items() if counts[x-r] == 1}
        best = max(best, len(private))
    return best


def small_checks():
    rng = Random(62358)
    trials = graphs = 0
    for p in (17, 113, 257, 449, 3329):
        for size in (1, 2, 3, 5):
            rhs = {a: rng.choice((1, 2)) for a in rng.sample(range(1, p//2+1), size)}
            for field in (3, 134_217_773):
                y, b = solution(p, rhs, field)
                arcs = segments(y, b, field)
                if p <= 113:
                    assert graph_check({i for i, u in enumerate(y) if u}, p, len(arcs))
                    graphs += 1
                trials += 1
    print("signed solutions with checked segments, neighborhood graphs", trials, graphs)

    for p, end, length, universal in ((449, 81, 4, True), (113, 17, 5, False)):
        arcs = segments(*solution(p, {1: 1, end: -1}, 3), 3)
        assert len(arcs) == 2
        assert all(t == length and (3**t*x == z) == universal for x, t, z, _ in arcs)
        print("endpoint check", p, arcs)
    assert pow(3, 5, 65) == 65-17
    assert all(pow(3, i, 65) != 64 for i in range(12)) and pow(3, 12, 65) == 1

    p = 23_297
    y, b = solution(p, {1: 1, pow(3, 64, p): -1}, 3)
    assert len(segments(y, b, 3)) == 2
    for radix in (2, 3):
        digits = 0
        while radix**(digits+1) <= p//4:
            digits += 1
        start = radix**digits
        support = [x for x in range(start) if y[start+x]]
        orders = [list(range(digits)), list(reversed(range(digits))),
                  sorted(range(digits), key=lambda i: i % 2), rng.sample(range(digits), digits)]
        sizes = [private_columns(support, radix, order) for order in orders]
        assert min(sizes) >= 2
        print("radix, active entries, private-column minor sizes", radix, len(support), sizes)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    check_bounds()
    small_checks()
