"""Run-length scalar for the closed transfer and an algebraic height filter."""

from collections import Counter
from itertools import combinations, product
from math import comb

from quadratic_line_radius_strip_singular_grid_cmcycle import (
    graph, mobius, step, START, target, trace_label,
)


def root(modulus):
    beta = 1
    bits = 2
    while bits < modulus:
        if (beta*beta-beta+4) % (2*bits):
            beta += bits
        bits *= 2
    assert (beta*beta-beta+4) % modulus == 0
    return beta


def parameters(modulus):
    beta = root(modulus)
    a = beta-3
    b = -beta-2
    ratio = a*pow(b, -1, modulus) % modulus
    g = (beta-2)*pow(3, -1, modulus) % modulus
    assert ratio % 8 == 2 and g % 4 == 1
    return beta, ratio, g, a, b


def expansion(lengths, c, modulus):
    total = 0
    for subset in product((0, 1), repeat=len(lengths)):
        blocks = sum(x and not subset[i-1] for i, x in enumerate(subset))
        length = sum(gap*bit for gap, bit in zip(lengths, subset))
        total += (-1)**sum(subset)*(-2)**blocks*pow(c, length, modulus)
    return total % modulus


def word_controls():
    modulus = 1 << 13
    _, c, g, a, b = parameters(modulus)
    stats = Counter()
    for n in range(1, 10):
        for word in product((-1, 1), repeat=n):
            marks = [i for i, e in enumerate(word) if e == -1]
            j = len(marks)
            if j:
                gaps = [y-x for x, y in zip(marks, marks[1:]+[n+marks[0]])]
                base = pow(g, j, modulus)*pow(b, n-j, modulus)
                trace = base*expansion(gaps, c, modulus)
                wrong = gaps[:-1]+[gaps[-1]-marks[0]]
                errors = base*expansion(wrong, c, modulus)
                stats["wrap errors"] += (errors**2-trace**2) % modulus != 0
                if marks[0]:
                    stats["wrapped"] += 1
            else:
                trace = a**n+b**n
            assert (trace**2-trace_label(word)*5**(n-j)) % modulus == 0
            stats["words"] += 1
    assert stats["wrap errors"]
    print("Cyclic subset expansion", dict(stats))


def scalar(k, cuts, modulus, params, sort=False):
    beta, c, g, _, _ = params
    lengths = [y-x for x, y in zip((0,)+cuts, cuts)]
    if sort:
        lengths.sort()
    q, r, s = 1, 1, -1
    for length in lengths:
        z = pow(c, length, modulus)
        left = r*z
        right = s*z*z
        q, r, s = ((q+4*left+2*right) % modulus,
                   (q+left-right) % modulus,
                   (2*q-4*left+right) % modulus)
    center = 1+2*(k-(cuts[-1] if cuts else 0))
    value = (q+s*pow(c, center, modulus)) % modulus
    weight = g*pow(beta, k, modulus)*pow(-3, -len(cuts), modulus)
    answer = weight*value % modulus
    if k == 0:
        assert answer == modulus-1
        return 1
    assert answer % 4 == 1
    return answer


def traces(rows, limit):
    """Walk from every source simultaneously in widely packed columns."""
    n = len(rows)
    period = 2*n
    one = (1 << period)-1
    repeated = ((1 << (period*n))-1)//one
    masks = [((1 << (period-i))-1)*repeated for i in range(period)]
    active = [1 << (i*period) for i in range(n)]
    results = [0]
    for _ in range(limit):
        update = [0]*n
        for value, edges in zip(active, rows):
            for dest, i in edges:
                low = value & masks[i]
                update[dest] ^= (low << i) ^ ((value ^ low) >> (period-i))
        active = update
        diag = 0
        for i, value in enumerate(active):
            diag ^= (value >> (period*i)) & one
        results.append(diag)
    return results


def levels():
    maximum = 12
    modulus = 1 << 12
    params = parameters(modulus)
    open_nodes = [START]
    rows = []
    sorted_rows = []
    stats = Counter()
    for k in range(maximum+1):
        normal = Counter()
        wrong = Counter()
        for d in range(k+1):
            for cuts in combinations(range(1, k+1), d):
                normal[scalar(k, cuts, modulus, params)] += 1
                wrong[scalar(k, cuts, modulus, params, True)] += 1
        assert normal == Counter(x % modulus for _, _, x in open_nodes)
        stats["paths"] += sum(normal.values())
        rows.append(normal)
        sorted_rows.append(wrong)
        if k < maximum:
            open_nodes = [step(node, e) for node in open_nodes for e in (-1, 1)]
    for h in range(8):
        period = 2 << h
        mod = period*4
        first = traces(graph(h), 2*maximum+1)
        second = traces(mobius(h), 2*maximum+1)
        assert first == second
        stats["matched traces"] += len(first)-1
        for k in range(maximum+1):
            n = 2*k+1
            support = {target(pow(5, t, mod), n, mod)
                       for t in range(period) if first[n] >> t & 1}
            parity = Counter()
            wrong = Counter()
            for w, count in rows[k].items():
                parity[w % (mod//2)] ^= count % 2
            for w, count in sorted_rows[k].items():
                wrong[w % (mod//2)] ^= count % 2
            for w in range(1, mod//2, 4):
                bit = w*w % mod in support
                assert bit == parity[w]
                stats["confirmation" if k >= 10 else "initial"] += 1
                stats["sorted errors"] += bit != wrong[w]
                stats["odd"] += bit
    print("Scalar, direct and both cyclic", dict(stats))
    assert stats["sorted errors"]


def order_checks():
    count = 0
    for i in range(1, 7):
        modulus = 1 << (2*i+5)
        c = parameters(modulus)[1]
        x = pow(c, i, modulus)
        for j in range(i+1, i+4):
            y = pow(c, j, modulus)
            for center in range(i | 1, i+8, 2):
                z = pow(c, center, modulus)
                lhs = expansion([i, j, center, j, i], c, modulus)
                rhs = expansion([j, i, center, i, j], c, modulus)
                diff = 6*(x-y)*(2*x*y-x-y+z*(2-x-y))
                assert (lhs-rhs-diff) % modulus == 0
                assert (diff & -diff) == 1 << (2*i+1)
                count += 1
    print("Equal-window order checks", count)


def exclusion(k, m, pairs, short):
    modulus = 1 << (2*m)
    beta = 1
    precision = 2
    while precision < modulus:
        precision = min(modulus, precision**2)
        inverse = pow(2*beta-1, -1, precision)
        beta = (beta-inverse*(beta**2-beta+4)) % precision
    assert (beta**2-beta+4) % modulus == 0 and beta % 2
    if m <= 512:
        assert beta == root(modulus)
    a, b = 0, 1
    for _ in range(m):
        a, b = a+b, -4*a
    assert (a*beta-a-b) % modulus == 0
    denominator = 3**(pairs+1) << short
    multiplier = a*denominator*pow(beta, -k, modulus) % modulus
    return modulus, multiplier, denominator << m


def check_filter():
    tests = hits = misses = 0
    for k in (41, 48, 60):
        mod, multiplier, bound = exclusion(k, 12, 2, 3)
        params = parameters(mod)
        for d in range(3):
            for cuts in combinations(range(1, k+1), d):
                lengths = [y-x for x, y in zip((0,)+cuts, cuts)]
                center = 1+2*(k-(cuts[-1] if cuts else 0))
                short = sum(x for x in lengths+[center]+lengths if x < 24)
                if short > 3:
                    continue
                actual = scalar(k, cuts, mod, params)
                for w in (actual, 1, 5, 9, 13, 17):
                    residue = multiplier*w % mod
                    excluded = min(residue, mod-residue) > bound
                    assert w != actual or not excluded
                    hits += w == actual
                    misses += excluded
                    tests += 1
    assert hits and misses
    print("Filter checks, actual matches, excluded", tests, hits, misses)
    k = 166096422
    mod, multiplier, bound = exclusion(k, 512, 129, 257)
    gap = min(multiplier, mod-multiplier)
    classes = comb(k-512-129*1024+129, 129)
    print("Bound bits, distance bits, pruned count bits",
          bound.bit_length(), gap.bit_length(), classes.bit_length())
    assert gap > bound
    for i in range(5):
        m = 16*5**i
        mod, multiplier, bound = exclusion(k, m, 4, m-16)
        gap = min(multiplier, mod-multiplier)
        print("Multiscale M, bound and distance bits", m, bound.bit_length(), gap.bit_length())
        assert gap > bound
    assert 4*sum(16*5**i for i in range(5)) < 2*k+1
    print("At most four mirrored pairs", sum(comb(k, i) for i in range(5)))


if __name__ == "__main__":
    word_controls()
    levels()
    order_checks()
    check_filter()
