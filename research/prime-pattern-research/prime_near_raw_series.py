"""Independent geometric parity sums with optional dyadic alignment."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as F
from itertools import permutations
from math import ceil, prod

from prime_near_parity_budget import ANNUAL, DENSITY, RISK, SURVIVAL, proof_time
from structure import primes_through
from theta_decode import Field, logarithms, moments


SCALE = 10**16
LOW = int(DENSITY*SCALE)
HIGH = 7*SCALE//100
TARGET = 51*SCALE//100


def lengths(d, bits):
    cap = 2**bits-1
    line = [1]
    while line[-1] < cap:
        n = line[-1]
        line.append(min(cap, n+(n+d-1)//d))
    return line


def aligned(line, mode):
    """Return (length, grid spacing, excess coefficient times length)."""
    rows = []
    for n in line:
        if mode == "exact":
            h = 1 << max(0, (n.bit_length()-4)//2)
            step = max(1, h*h//2)
            rows.append((n//step*step, h, 0))
        elif mode == "wide":
            h = 1 << max(0, n.bit_length()-6)
            rows.append((n//h*h, h, h if h > 1 else 0))
        else:
            rows.append((n, 1, 0))
    return rows


def score(rows, left, right, upper=False):
    """Certify a whole density interval downward, or one point upward."""
    g = 0
    div = 2*SCALE*SCALE
    for n, _, extra in reversed(rows):
        if n*left >= SCALE:
            continue
        linear = 2*SCALE*(SCALE-g)*n
        quadratic = n*(n+extra)*(2*SCALE-g)
        increment = min(t*(linear-t*quadratic) for t in (left, right))
        g = max(0, g+(increment+(div-1 if upper else 0))//div)
    return g


def certificate(rows, low=LOW):
    worst, witness = SCALE, 0
    left = low
    while left < HIGH:
        right = min(HIGH, left+left//100)
        lower = score(rows, left, right)
        if lower < worst:
            worst, witness = lower, left
        left = right
    return worst, witness


def grid():
    assert SURVIVAL < D(".07")
    results = []
    for d in (1, 2, 3, 4, 8):
        for bits in (24, 26):
            line = lengths(d, bits)
            for copies in range(1, 9):
                rows = aligned(line, "raw")
                points = (LOW+1, SCALE//16, 69*SCALE//1000)
                point = min(score(rows, t, t, upper=True) for t in points)
                if point >= TARGET:
                    floor, witness = certificate(rows)
                    if floor >= TARGET:
                        print("menu", d, bits, copies, len(rows), sum(line), floor/SCALE, witness/SCALE)
                        results.append((sum(line), len(rows), d, bits, line))
                        break
                line = line+[line[-1]]
            else:
                print("uncertified", d, bits, "last control", point/SCALE)
    _, _, d, bits, line = min(results)
    assert (d, bits) == (2, 24)
    print("selected", line)
    return line


def calendar(line):
    for mode in ("raw", "exact", "wide"):
        rows = aligned(line, mode)
        assert all(n % h == 0 and (extra or 2*n % (h*h) == 0) for n, h, extra in rows)
        count = sum(n for n, _, _ in rows)
        floor, witness = certificate(rows)
        stress, _ = certificate(rows, 9*LOW//10)
        net = D(floor)/SCALE-RISK-D(".0001")*len(rows)
        print("calendar", mode, "positions", count, "max h", max(h for _, h, _ in rows),
              "gross", floor/SCALE, "worst", witness/SCALE, "net", float(net),
              "lower density", stress/SCALE, "last", rows[-3:])
        fixed = D(1060)*len(rows)+D(".0010003")*count+80*ceil(510*len(rows)/41524201)+7200
        for ms in (0, 1):
            available = ANNUAL-fixed-proof_time(ms, 1)
            assert available > 0
            print("clock", ms, float(fixed), float(available), float(available/count))
        if mode == "raw":
            assert floor > TARGET and net > D(".50")


def paired():
    tests = Counter()
    for size in (4, 8, 16, 32):
        for j in range(size.bit_length()):
            h = 1 << j
            for n in range(h, size+1, h):
                for step in (2, 4):
                    if step == 4 and (h < 4 or 2*n % (h*h)):
                        continue
                    singles = Counter()
                    pairs = Counter()
                    draws = 0
                    for start in range(0, size, h):
                        for slope in range(1, size, step):
                            positions = [(start+i*slope) % size for i in range(n)]
                            singles.update(positions)
                            pairs.update(permutations(positions, 2))
                            draws += 1
                    assert len(singles) == size and set(singles.values()) == {draws*n//size}
                    maximum = max(pairs.values(), default=0)*size**2
                    assert maximum <= n*(n+h)*draws
                    if 2*n % (h*h) == 0:
                        assert maximum <= n*n*draws
                        tests["exact"] += 1
                    if h >= 2 and 2*size % (h*h) == 0:
                        r = n//h % (h//2)
                        excess = h*h*min(r, h//2-r)
                        assert pairs[1, 1+h//2]*size**2 == draws*(n*n+excess)
                        tests["witness"] += 1
                        tests["strict"] += excess > 0
                    tests["ordered pairs"] += size*(size-1)
    assert tests["strict"]
    print("alignment", dict(tests))


def small_search():
    field = Field(4)
    z = field.generator()
    sizes = (2, 3, 5)
    aliases = 0
    for flags in range(256):
        actual = ideal = F(0)
        density = F(flags.bit_count(), 8)
        for n in reversed(sizes):
            outcomes = Counter()
            for start in range(8):
                for slope in range(1, 8, 2):
                    marked = [i for i in range(n) if flags >> ((start+i*slope) % 8) & 1]
                    code, = moments(field, z, marked, 1)
                    outcomes["zero"] += code == 0
                    outcomes["none"] += not marked
                    outcomes["one"] += len(marked) == 1
                    if code:
                        i, = logarithms(field, z, (code,))
                        outcomes["hit"] += i in marked
                        aliases += i < n and i not in marked
            actual = (outcomes["hit"]+outcomes["zero"]*actual)/32
            ideal = (outcomes["one"]+outcomes["none"]*ideal)/32
            assert actual >= ideal
        bound = score(aligned(sizes, "raw"), int(SCALE*density), int(SCALE*density))
        assert F(bound, SCALE) <= ideal
    assert aliases > 0
    print("toy supports", 256, "false tag aliases", aliases)


def field_checks():
    for degree, cap in ((24, 2**24-1), (28, 2**26-1)):
        field = Field(degree)
        z = field.generator()
        indices = (0, 1, cap//2, cap-1, field.order-1)
        tags = [field.power(z, i) for i in indices]
        assert logarithms(field, z, tags) == indices
        assert field.power(z, field.order) == 1
        print("geometric", degree, "generator", z, "positions", indices)


def endpoints():
    active = [p for p in primes_through(2927) if p % 8 in (1, 7)]
    assert len(active) == 207 and prod(active) > 2**2040
    assert 8*8192*2927**2 < 2**40
    field = Field(4)
    totals = Counter()
    for size in (8, 16):
        for slope in range(1, size, 2):
            for n in range(1, size//2+1):
                gap = n*slope % size
                # One marked site makes the other endpoint contributions explicit.
                for marked in range(size):
                    for z in (1, 2):
                        tags = [field.power(z, i) for i in range(n)]
                        data = [0]*size
                        for i, tag in enumerate(tags):
                            data[(marked-i*slope) % size] = tag
                        weight = field.power(z, n)
                        for a, value in enumerate(data):
                            diff = value ^ field.mul(z, data[(a+slope) % size])
                            expected = int(a == marked) ^ (weight if (a+gap) % size == marked else 0)
                            assert diff == expected
                            totals["checked"] += 1
                            totals["no endpoint"] += diff != int(a == marked)
                            totals["no weight"] += value ^ data[(a+slope) % size] != expected
    assert totals["no endpoint"] and totals["no weight"]
    print("endpoints", dict(totals), "active product bits", prod(active).bit_length())
    eps = 8*(D(2)**-271+2*D(2)**(D("746.5")-1010))
    mu = D("1.0131028")
    upper = D(".5")-((mu-1)**2-eps*D(2)**D("245.5"))/(4*mu-2)
    assert upper < D(".49996")
    assert 41*2**24*(1+2**19)**24 < 2**490
    print("real-rank ceiling", float(upper))


if __name__ == "__main__":
    paired()
    small_search()
    field_checks()
    endpoints()
    calendar(grid())
