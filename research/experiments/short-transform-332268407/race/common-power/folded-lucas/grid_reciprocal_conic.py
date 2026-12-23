"""Read the three signed-square parities through two sorted lists of local residues."""
from bisect import bisect_left
from collections import Counter, defaultdict
from math import gcd, isqrt, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_circle_certified import verify
from grid_reciprocal_binary import advance, encode, power, roots
from grid_reciprocal_conic_bounds import HIGH, LOW, N, prime_count
from grid_reciprocal_flat import LARGE_Y, LEAVES, SAVED_Y, SMALL_Y
from grid_reciprocal_strip_theta import packed_strip
from grid_strip_holdout import small_primes
from grid_twin_rectangles import FIRST, SECOND


def local_rule(p, start, coefficient, other, stride):
    """A coordinate x=1+stride*j is legal if (start-coefficient*x²)/other is a square."""
    inverse = pow(other, -1, p)
    squares = {i*i % p for i in range(p//2+1)}
    return [j for j in range(p)
            if ((start-coefficient*(1+stride*j)**2)*inverse) % p in squares]


def paired_lists(rules):
    """Balance Cartesian products by their numbers of alternatives."""
    total = prod(p for p, _ in rules)
    lists = [[0], [0]]
    for p, choices in sorted(rules, key=lambda pair: -len(pair[1])):
        scale = (total//p)*pow(total//p, -1, p)
        shifts = [scale*j % total for j in choices]
        index = int(len(lists[0]) > len(lists[1]))
        lists[index] = [(s+t) % total for s in lists[index] for t in shifts]
    small, large = sorted(lists, key=len)
    return total, small, sorted(large)


def sums_in_range(total, small, large, length):
    """All sums of two CRT residues modulo total in the interval [0, length)."""
    if length >= total:
        for a in small:
            for b in large:
                yield from range((a+b) % total, length, total)
        return
    for a in small:
        for origin in (-a, total-a):
            if origin+length <= 0 or origin >= total:
                continue
            low = bisect_left(large, origin)
            high = bisect_left(large, origin+length, lo=low)
            for i in range(low, high):
                yield large[i]-origin


def survivors(factors, start, coefficient, other, step, bound, stats, drop=0):
    """Emit positive coordinates that survive all restrictions, including omitted factors."""
    assert 0 <= drop <= len(factors)
    length = (bound+step-1)//step
    rules = [(p, local_rule(p, start, coefficient, other, step)) for p in factors]
    total, small, large = paired_lists(rules[:len(rules)-drop])
    rest = [(p, set(choices)) for p, choices in rules[len(rules)-drop:]]
    stats["initial coordinates"] += length
    stats["partial list entries"] += len(small)+len(large)
    for j in sums_in_range(total, small, large, length):
        stats["interval pairs"] += 1
        if all(j % p in choices for p, choices in rest):
            stats["surviving coordinates"] += 1
            yield 1+step*j


def read(starts, factors, width, *, drop=0):
    """One pass per row and signed square form. No primality oracle in the producer."""
    stride = 2*prod(factors)
    stats = Counter()
    marks = set()
    for row, start in enumerate(starts):
        assert 0 < start < stride and gcd(start, stride) == 1
        highest = start+width*stride
        for c in (4, 2, -2):
            # For the negative form n > 2 y², so x² < 2n.
            xmax = isqrt(highest if c > 0 else 2*highest-1)
            ymax = isqrt((highest-1)//abs(c))
            table = defaultdict(list)
            for x in survivors(factors, start, 1, c, 2, xmax, stats, drop):
                square = x*x
                table[square % stride].append(square)
                # For square n, correct the central divisor when sqrt(n) = 3 mod 4.
                if c == 4 and x % 4 == 3 and square % stride == start and square > start:
                    d = (square-start)//stride
                    stats["axis corrections"] += 1
                    marks.symmetric_difference_update((row*width+d,))
            y_step = 1 if c == 4 else 2
            for y in survivors(factors, start, c, 1, y_step, ymax, stats, drop):
                shift = c*y*y
                for square in table.get((start-shift) % stride, ()):
                    stats["joined pairs"] += 1
                    n = square+shift
                    d = (n-start)//stride
                    if 1 <= d <= width and n > -shift:
                        stats["representations"] += 1
                        marks.symmetric_difference_update((row*width+d,))
    first = third = 0
    for i in range(len(starts)*width, 0, -1):
        bit = int(i in marks)
        first = advance(first ^ bit)
        third = advance(advance(advance(third ^ bit)))
    return (first, third), stats, marks


def verify_grid():
    """Reproduce an earlier grid and compare even when interval wraps are present."""
    factors = (3, 5, 7, 11, 29, 31)
    q, wheel = 29*31, 2310
    starts = [1+q*c for c in range(wheel) if gcd(1+q*c, wheel) == 1]
    starts = starts[1::2]+starts[::2]
    truth = packed_strip(starts, q*wheel, 4, q)[0]
    for drop in (0, 1, 3):
        words, stats, marks = read(starts, factors, 4, drop=drop)
        assert marks == truth and words == (4_261_378, 2_567_074)
        print("1920 positions, omitted primes, counts", drop, dict(stats))
    starts = [a for a in range(1, 210) if gcd(a, 210) == 1]
    words, stats, marks = read(starts, (3, 5, 7), 64)
    labels = [a+210*d for a in starts for d in range(1, 65)]
    expected = {i for i, n in enumerate(labels, 1) if int(fmpz(n).divisor_sigma(0))//2 % 2}
    assert marks == expected and words == encode(marks)
    assert stats["axis corrections"] > 0
    print("Including squares, labels, corrections", len(labels), stats["axis corrections"])
    # A final label of 19² needs the upper endpoint of the axis.
    assert read([151], (3, 5, 7), 1)[2] == {1}
    # Direct root membership, including 0 and a coordinate equal to the upper bound.
    checks = 0
    for c in (4, 2, -2):
        for a, b, step in ((1, c, 2), (c, 1, 1 if c == 4 else 2)):
            for start in (1, 17, 43, 101):
                bound = 4621
                subset = factors[:4]
                square = [{i*i % p for i in range(p)} for p in subset]
                want = [x for x in range(1, bound+1, step)
                        if all((start-a*x*x)*pow(b, -1, p) % p in residues
                               for p, residues in zip(subset, square))]
                for drop in range(len(subset)+1):
                    got = list(survivors(subset, start, a, b, step, bound, Counter(), drop))
                    assert sorted(got) == want
                    checks += len(want)
    print("Direct root coordinates reproduced", checks)


def row_inputs(limit):
    """The grid corners select two different admissible row starts."""
    factors = tuple(small_primes(limit))[1:]
    known = tuple(p for p in factors if p >= 17)
    q = prod(known)
    stride = 2*prod(factors)
    wheel = stride//q
    starts = []
    for seed in (FIRST, SECOND):
        offset = seed % wheel
        while gcd(1+q*offset, wheel) > 1:
            offset = (offset+1) % wheel
        starts.append(1+q*offset)
    assert len(set(starts)) == 2
    return factors, known, starts, stride


def benchmark(limit, width, repeats=3):
    factors, known, starts, stride = row_inputs(limit)
    labels = [fmpz(s+d*stride) for s in starts for d in range(1, width+1)]
    assert max(labels) < prod(known)**3
    timings = []
    direct = []
    for _ in range(repeats):
        t = process_time()
        words, stats, marks = read(starts, factors, width)
        timings.append(1000*(process_time()-t))
        t = process_time()
        primes = {i for i, n in enumerate(labels, 1) if n.is_prime()}
        direct.append(1000*(process_time()-t))
    expected = {i for i, n in enumerate(labels, 1) if int(n.divisor_sigma(0))//2 % 2}
    assert primes <= marks == expected and words == encode(marks)
    print("Cutoff, width, largest label, prime and extra counts, words",
          limit, width, int(max(labels)), len(primes), len(marks-primes), words)
    print("Work", dict(stats))
    print("CPU ms for read and direct", median(timings), median(direct))
    if 0 < len(marks) <= 2:
        located = roots(*words)
        assert located == tuple(sorted(power(2, i) for i in marks))
        for i, n in enumerate(labels, 1):
            if power(2, i) in located:
                base = next((a for a in range(2, 32) if verify(int(n), known, a)), None)
                assert (base is not None) == (i in primes)
                if base is not None:
                    print("Located and proved, rank, label, base", i, int(n), base)


def scale():
    """Work counts on the actual size, independently of all unknown prime flags."""
    n_min = prime_count(SMALL_Y)-1+LEAVES
    n_max = prime_count(LARGE_Y)-1+LEAVES
    n_saved = prime_count(SAVED_Y)-1+LEAVES
    assert n_saved == 8_843_347 and n_max == 8_848_279
    # p=2 is omitted. The product of (1+3/p) over odd p is <34^3<2^16.
    assert 34**3 < 2**16
    drop = 17_400
    assert drop*511 > n_max
    for name, k in (("minimum", n_min), ("saved", n_saved), ("maximum", n_max)):
        # Greedy partial products differ by at most one local list of <2^512.
        side = (N+27-511*drop-(k-drop)+16+512+1)//2
        upper = HIGH-(k-drop)+17
        lower = LOW-k-30
        assert side < lower < upper
        print(name, "odd factors, log2 side upper, final lower, partial upper",
              k, side, lower, upper)
    assert 6*1100 < 2**13
    print("All rows and forms, log2 interval pair upper", HIGH-(n_min-drop)+17+13)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    scale()
    verify_grid()
    benchmark(29, 4)
    benchmark(29, 5000)
    benchmark(31, 5000)
