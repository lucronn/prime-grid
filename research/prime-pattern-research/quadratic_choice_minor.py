"""CRT identity minors at a fixed Mersenne first coordinate. No target products."""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz

from probe import HI, LO
from quadratic_single_bounds import B, LIVE, M
from quadratic_spectrum_bounds import split_quotients
from structure import primes_through


EXPONENT = 166_096_417
CUT = 43_250_000
TEST_PRIMES = (7, 17)
STRIDE = 128


def census():
    # One quotient table includes all three endpoints and every integer through 4096.
    split, inert = split_quotients(27)
    small = set(primes_through(4096)[1:])
    for group, table in enumerate((split, inert)):
        count = total = 0
        for x in range(1, 4097):
            if x in small and int(x % 8 in (3, 5)) == group:
                count += 1
                total += x
            assert table[x] == (count, total)
    counts = [split[t*B][0] for t in (1, 2, 4)]
    assert counts == [1_031_727, 1_978_665, 3_801_441]
    assert counts[0]+inert[B][0] == 2_063_688

    # Tangent to log2 at 3/4 in each dyadic band.
    assert 3**1000 < 2**1585
    wheel = Q()
    for j in range(2, 26):
        k, s = split[2**j]
        h, t = split[2**(j-1)]
        tangent = Q(4*(s-t), 3*2**j)-(k-h)
        wheel += (j-Q(415, 1000))*(k-h)+max(tangent/LO, tangent/HI)
    assert wheel < 24_228_000
    print("Split counts, wheel log2 upper", counts, float(wheel))
    return counts


def order_bounds():
    factors = (67, 751, 3301)
    assert prod(factors) == EXPONENT and all(fmpz(p).is_prime() for p in factors)
    orders = sorted(prod(d) for d in product(*[(1, p) for p in factors]))
    # Check possible small divisors by order instead of repeating the segmented sieve.
    for e in orders[1:]:
        assert all(pow(2, e, p) != 1 for p in range(2*e+1, B+1, 2*e))
    proper = sum(e//25 for e in orders[:-1])
    full = 3_500_000
    assert proper == 110_184
    assert 2*EXPONENT*full > 3*2**48 and 48*full > EXPONENT
    losses = [sum(min(e//25, (top-1)//(2*e)-(B-1)//(2*e)) for e in orders)
              for top in (2*B, 4*B)]
    assert losses == [580, 1413]
    print("Proper orders, full order strict bound, band losses", proper, full, losses)
    return proper+full, losses


def certify():
    counts = census()
    omega, losses = order_bounds()
    assert counts[1]-counts[0]-losses[0] >= 900_000
    assert counts[2]-counts[0]-losses[1] >= 1_500_000
    width_bits = EXPONENT+1-55-M//2-24_228_000
    assert width_bits == 86_502_888 and width_bits-2 >= 2*CUT
    for r in (LIVE, B//2):
        lower = (Q(1, 2)-Q(1, 2**100))**2
        lower -= (Q(1, 4*r)+Q(3, 2**56))**2*(2*r-1)**2
        assert lower > Q(1, 2**29) and 2*r <= B
    assert (2*(EXPONENT+1)-29)*3010299956639811 > 99_999_999*10**16
    assert Q(omega, B)+Q(omega, 2**100) < Q(11, 100)
    assert Q(89, 200)-Q(1, 2**100) > Q(44, 100)
    for parity, letters in ((True, 1_400_000), (False, 1_500_000)):
        crt_bits = 26*900_000+27*(letters-900_000)
        colors = omega+(letters if parity else 0)
        spare = CUT-crt_bits-colors
        assert spare >= 39_816
        # Each side has at most side/Q + 1 completions. End effects cost < 2^-100.
        bias = 1/(1-Q(colors, B))
        assert (1+Q(1, 2**100))*bias+Q(1, 2**100) < Q(118, 100)
        assert Q(44, 100)/Q(118, 100)**2 > Q(1, 4)
        print("Parity, letters, CRT bits, colors, spare, rank log2 lower",
              parity, letters, crt_bits, colors, spare, letters-26-int(parity))


def norm(a, beta):
    return a*a-2*(8*beta)**2


def roots(a, q):
    lifts = [z for z in range(q*q) if norm(a, z) % (q*q) == 0]
    assert len(lifts) == 2 and sum(lifts) == q*q
    return lifts


def rectangle():
    a = 2**23-1
    assert a == 47*178481 and fmpz(178481).is_prime()
    xs, ys = range(1, 120), range(119)
    primes = {(x, y) for x in xs for y in ys if fmpz(norm(a, x+STRIDE*y)).is_prime()}
    assert all(gcd(x+STRIDE*y, a) == 1 for x, y in primes)
    stats = Counter()
    rows = {(x % 7, x % 17): x for x in xs}
    assert len(rows) == len(xs)
    for z, w in product(*[roots(a, q) for q in TEST_PRIMES]):
        cols = {((z-STRIDE*y) % 7, (w-STRIDE*y) % 17): y for y in ys}
        assert len(cols) == len(ys)
        marginals = [Counter() for _ in range(4)]
        for u, v in product(permutations(range(7), 2), permutations(range(17), 2)):
            stats["draws"] += 1
            symbols = list(product(u, v))
            edges = [(rows[key], cols[symbols[3-i]]) for i, key in enumerate(symbols)]
            for index, edge in enumerate(edges):
                marginals[index][edge] += 1
            if all(edge in primes for edge in edges):
                stats["four prime diagonals"] += 1
                off = [x+STRIDE*y for i, (x, _) in enumerate(edges)
                       for j, (_, y) in enumerate(edges) if i != j]
                assert all(gcd(norm(a, beta), 119) > 1 for beta in off)
                if all(gcd(a, beta) == 1 for beta in off):
                    stats["valid four-word minors"] += 1
            # Words 00,11 have distance two. Test both cross directions.
            (x, y), (xx, yy) = edges[0], edges[3]
            cross = (x+STRIDE*yy, xx+STRIDE*y)
            assert all(norm(a, beta) % 119 == 0 for beta in cross)
            if (x, y) not in primes or (xx, yy) not in primes:
                continue
            stats["two prime diagonals"] += 1
            valid = all(gcd(beta, a) == 1 for beta in cross)
            compatible = all({x % p, xx % p}.isdisjoint({-STRIDE*y % p, -STRIDE*yy % p})
                             for p in (47, 178481))
            assert compatible == valid
            if not valid:
                stats["gcd conflicts"] += 1
                continue
            simple = all(norm(a, beta) % (q*q) for beta in cross for q in TEST_PRIMES)
            compatible = all({x % (q*q), xx % (q*q)}.isdisjoint(
                {(root-STRIDE*t) % (q*q) for t in (y, yy)})
                for q, root in zip(TEST_PRIMES, (z, w)))
            assert compatible == simple
            if not simple:
                stats["square conflicts"] += 1
                continue
            stats["valid identity minors"] += 1
            for beta in cross:
                tau = prod(e+1 for _, e in fmpz(norm(a, beta)).factor())
                assert tau % 4 == 0
        for marginal in marginals:
            assert len(marginal) == 11424 and set(marginal.values()) == {1}
            assert sum(marginal[p] for p in primes) == len(primes)
    assert stats["draws"] == 4*11424
    assert min(stats[k] for k in ("gcd conflicts", "square conflicts", "valid identity minors",
                                  "valid four-word minors"))
    # With one square instead of two simple factors the half-divisor bit can be odd.
    assert norm(31, 1) == 833 == 7**2*17
    assert sum(833 % i == 0 for i in range(1, isqrt(833)+1)) == 3
    print("Prime cells, two-letter controls", len(primes), dict(stats))


def color_masks(edges, red, blue):
    """Count local colorings by the bitset of retained edges."""
    vertices = sorted(set(red+blue))
    choices = []
    for vertex in vertices:
        left = sum(1 << i for i, (x, _) in enumerate(edges) if red[x] == vertex)
        right = sum(1 << i for i, (_, y) in enumerate(edges) if blue[y] == vertex)
        choices.append((left, right))
    masks = Counter({(1 << len(edges))-1: 1})
    for pair in choices:
        new = Counter()
        for mask, count in masks.items():
            for excluded in pair:
                new[mask & ~excluded] += count
        masks = new
    assert sum(masks.values()) == 2**len(vertices)
    return masks


def moments():
    a = 5**9
    length = 9
    xs = [1+7*i for i in range(length)]
    ys = [7*i for i in range(length)]
    stats = Counter()
    for root in roots(a, 7):
        assert root % 7 != 1
        red = [[x % 5 for x in xs], [x % 49 for x in xs]]
        blue = [[-STRIDE*y % 5 for y in ys], [(root-STRIDE*y) % 49 for y in ys]]
        valid = [(i, j) for i, x in enumerate(xs) for j, y in enumerate(ys)
                 if gcd(a, x+STRIDE*y) == 1]
        primes = [(i, j) for i, j in valid if fmpz(norm(a, xs[i]+STRIDE*ys[j])).is_prime()]
        assert primes
        side = Q(length*6*8, 5*7)+4
        for i in range(length):
            direct = sum(2**sum((i-j) % p == 0 for p in (5, 7)) for j in range(length))
            assert direct <= side
        for edges in (valid, primes):
            low, high = [color_masks(edges, l, r) for l, r in zip(red, blue)]
            hist = Counter()
            for m, c in low.items():
                for n, d in high.items():
                    hist[(m & n).bit_count()] += c*d
            terms = 0
            for (i, j), (k, l) in product(edges, repeat=2):
                if any(x[i] == y[l] or x[k] == y[j] for x, y in zip(red, blue)):
                    stats["conflicts"] += 1
                    continue
                ties = sum(x[i] == x[k] for x in red)+sum(y[j] == y[l] for y in blue)
                terms += 2**ties
                stats["tied" if ties else "untied"] += 1
            total = sum(hist.values())
            assert sum(c*k for k, c in hist.items())*16 == total*len(edges)
            assert sum(c*k*k for k, c in hist.items())*256 == total*terms
            assert Q(total-hist[0], total) >= Q(len(edges), 1)/side**2
            stats["colorings"] += total
    assert min(stats[k] for k in ("tied", "untied", "conflicts"))
    print("Second moment controls", dict(stats))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    certify()
    rectangle()
    moments()
    print("CPU seconds excluding imports", process_time()-start)
