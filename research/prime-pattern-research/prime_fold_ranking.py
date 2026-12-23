"""Check the reflected-window ranking inequalities and two-cut reconstruction."""

from collections import Counter
from fractions import Fraction as F
from math import factorial, prod
from random import Random

from prime_shared_distance import addresses, distance
from probe import EULER, HI, exp_upper, log_error
from torsion_word import exp_lower


def bounds():
    size, half = 2**24, 83_048_426
    d = 36_000
    ratio = F(d*d, size)
    term = head = F(1)
    for j in range(1, 6):
        term *= 3+F(d*(d+1), j*(size-6))
        head += term
    assert head**2*(1+10/(ratio-9))*2**60 < exp_lower(ratio/16)**16
    degree = d-1
    spacing = (size-1)//degree
    assert 3*74*(size-1) < 256*spacing*degree
    assert (2**24+1)*2**1590 < 2**1615
    assert 2*1615 < 16_000
    # One wrong comparison can alter two membership indicators.
    disagreement = F(size*(size-1), 2*2**71)
    assert disagreement < F(1, 2**24)
    mass = 6+F(2*size, 2**30)+2*disagreement
    for bits, r, limit in ((0, 0, ".039902"), (0, 32_000_000, ".095500"),
                           (0, 50_000_000, ".441711"), (32, 30_000_000, ".457658"),
                           (64, 8_000_000, ".438609"), (85, 0, ".488341")):
        a = 18_000*(bits+8)+4100
        u = r+4*a+16384
        v = 2*half-2*u
        z = (u+v-2*r-4*a-128)*a//(4*(a+6))
        assert r < u <= v and 22*a <= z < half
        assert 2*z < 332_192_807
        assert (HI+log_error(a))*(1+F(1, 2**84))**2 < F(72, 100)
        assert F(2*r, 84*2**84) < F(1, 2**60)

        def endpoint(j):
            loss = sum(max(0, 2*j+3+r-width) for width in (u, v))
            return 1-j*F(a-6, a)+F(loss, 2)

        factor = 1+degree*(bits+8)
        worst = max(endpoint(2*a), endpoint(2*z-1))
        total = worst+(2*z).bit_length()+24+8000+factor
        assert total < -54
        inverse = EULER*a*exp_upper(log_error(a)+F(1, 2**60))/z
        cap = disagreement+inverse*(F(31, 30)*mass+F(1, 2**54))
        assert cap < F(limit)
        print("bits, r, a, u, v, z, error exponent, cap",
              bits, r, a, u, v, z, float(total), float(cap))


def compare(row, column, width):
    """A signed threshold as a sum of equal-prefix skew comparisons."""
    value = int(row == column)
    for j in range(width):
        if row >> (j+1) == column >> (j+1):
            value += ((row >> j) & 1)-((column >> j) & 1)
    return value


def threshold_checks():
    exact = reduced = errors = 0
    for width in range(1, 7):
        for x in range(2**width):
            for y in range(2**width):
                assert compare(x, y, width) == (1 if x >= y else -1)
                exact += 1
    # Every threshold, including both constant columns, over unequal bins.
    for rows in (5, 13, 29):
        for bins in (2, 4, 8):
            for threshold in range(rows+1):
                # Select the first actual row as representative of each bin.
                first = {}
                for i in range(rows):
                    first.setdefault(i*bins//rows, i)
                lower = [first[i*bins//rows] for i in range(rows)]
                wrong = sum((i >= threshold) != (lower[i] >= threshold) for i in range(rows))
                assert wrong*bins <= 2*rows
                reduced += 1
                errors += wrong
    assert errors
    # Three additive scores, quantized comparisons separately by pair.
    rng = Random(107061)
    cycles = 0
    for _ in range(80):
        scores = [[rng.randrange(21) for _ in range(3)] for _ in range(9)]
        # Independent quantization can produce a directed three-cycle.
        for row in range(9):
            edges = []
            for left, right in ((0, 1), (1, 2), (0, 2)):
                order = sorted(range(9), key=lambda i: scores[i][left]-scores[i][right])
                representative = order[3*(order.index(row)//3)]
                edges.append(scores[representative][left] >= scores[representative][right])
            cycles += edges[0] == edges[1] != edges[2]
    assert cycles
    print("thresholds, binned columns, mistakes, cycles", exact, reduced, errors, cycles)


def interpolation():
    checks = 0
    for degree in range(2, 10):
        count = degree*13+3
        spacing = (count-1)//degree
        nodes = [2*F(i*spacing, count-1)-1 for i in range(degree+1)]
        data = [F(int(i < 2)) for i in range(degree+1)]
        for point in range(count):
            x = 2*F(point, count-1)-1
            bases = [prod((x-y)/(t-y) for y in nodes if y != t) for t in nodes]
            assert sum(bases) == 1
            assert sum(v*t**degree for v, t in zip(bases, nodes)) == x**degree
            if x in nodes:
                assert sum(v*s for v, s in zip(bases, data)) == data[nodes.index(x)]
            checks += 1
        for gamma in (1, 3, 8):
            raw = sum(prod((gamma+abs(y))/abs(t-y) for y in nodes if y != t) for t in nodes)
            coarse = F((gamma+1)*(count-1), spacing)**degree/factorial(degree)
            assert raw <= coarse <= F(3*(gamma+1)*(count-1), degree*spacing)**degree
    print("interpolation points", checks)


def paired(word, length):
    mask = (1 << length)-1
    reflected = int(format(word >> length & mask, "0"+str(length)+"b")[::-1], 2)
    return ((word & mask) ^ reflected).bit_count(), (word & reflected).bit_count()


def top(scores):
    return sorted(range(len(scores)), key=lambda i: (-scores[i], i))[:6]


def mix(counts):
    """Mix scores across all slots, then add nonlinear functions of parity sketches."""
    size = len(counts)
    weights = [[(3*i+7*j) % 11-5 for j in range(size)] for i in range(size)]
    values = [d+2*t for d, t in counts]
    return [sum(w*v for w, v in zip(row, values)) for row in weights]


def sketch(counts):
    mask = sum((t % 2) << i for i, (_, t) in enumerate(counts))
    return [((mask & (255 ^ (1 << i))).bit_count() % 2) +
            2*((mask & (255 ^ (1 << ((i+1) % 8)))).bit_count() % 2) for i in range(8)]


def grid(k, n, wheel, u, stats):
    length, v = n//2, n-1-2*u
    scale, period = 1 << (k-7), 1 << (2*k+3)
    primes = (67, 71, 73)
    _, _, shifts = addresses(scale*wheel, period, 64, primes, (1, 1, 1))
    base, fixed = 2**(2*k-1)//scale, scale//2-1
    base += ((1-fixed)*pow(scale, -1, wheel)-base) % wheel
    constants = [base+wheel*t for t in shifts]
    assert v > 0 and v % 2 == 0 and len(set(constants)) == 8
    rng = Random(107000+k)
    for anchor in [0, (1 << n)-1]+[rng.randrange(1 << n) for _ in range(96)]:
        rest, x = divmod(anchor, 1 << u)
        high, y = divmod(rest, 1 << v)
        interior, exterior, direct = [], [], []
        for offset in constants:
            word = offset+wheel*anchor
            physical = fixed+scale*word
            assert physical % wheel == 1 and physical < period//8
            carry1, low = divmod(offset+wheel*x, 1 << u)
            carry2, inner = divmod(carry1+wheel*y, 1 << v)
            upper = carry2+wheel*high
            assert low+(inner << u)+(upper << (u+v)) == word
            direct.append((distance(word, length),
                           sum((word >> i) & (word >> (2*length-1-i)) & 1 for i in range(length))))
            interior.append(paired(inner, v//2))
            exterior.append(paired(low+(upper << u), u))
            assert direct[-1] == tuple(x+y for x, y in zip(interior[-1], exterior[-1]))
            for label, missing in (("first carry", carry1-(offset >> u)),
                                   ("second carry", carry2-(carry1 >> v))):
                shift = u if label == "first carry" else u+v
                stats[label] += paired(word-(missing << shift), length) != direct[-1]
            stats["transformed"] += distance(prod(primes)*word, length) != direct[-1][0]
            stats["labels"] += 1
        local = [x+y for x, y in zip(mix(exterior), mix(interior))]
        hints = [x ^ y for x, y in zip(sketch(exterior), sketch(interior))]
        assert local == mix(direct) and hints == sketch(direct)
        composite = [x+h*h for x, h in zip(local, hints)]
        literal = [x+h*h for x, h in zip(mix(direct), sketch(direct))]
        assert top(composite) == top(literal)
        stats["ties"] += len(set(composite)) != len(composite)
        stats["rankings"] += 1


if __name__ == "__main__":
    bounds()
    threshold_checks()
    interpolation()
    result = Counter()
    grid(64, 57, 3, 7, result)
    grid(80, 67, 105, 15, result)
    assert all(result[key] for key in ("first carry", "second carry", "transformed", "ties"))
    print("folded ranking controls", dict(result))

