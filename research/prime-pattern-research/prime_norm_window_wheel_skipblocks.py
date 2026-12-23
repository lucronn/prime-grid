"""Exact whole-class skips on a binary progression with shared low bits."""

from collections import Counter
from math import isqrt
from random import Random
from time import process_time_ns

from prime_norm_window_wheel_smallmatch import low_root


STATS = Counter()


def ceildiv(a, b):
    return -((-a)//b)


def restrict(bounds, a, c):
    """Intersect an integer interval with a*x <= c."""
    lo, hi = bounds
    if a > 0:
        hi = min(hi, c//a)
    elif a < 0:
        lo = max(lo, ceildiv(c, a))
    elif c < 0:
        return 1, 0
    return lo, hi


def convergent(num, den, cap):
    old_p, old_q, p, q = 0, 1, 1, 0
    while den:
        digit, rem = divmod(num, den)
        if digit*q+old_q > cap:
            break
        old_p, p = p, digit*p+old_p
        old_q, q = q, digit*q+old_q
        num, den = den, rem
    return p, q


def short(a, b, c, limit):
    """Compile a*x+b*y <= c for the square [-limit,limit]^2."""
    span = (abs(a)+abs(b))*limit
    if c >= span or c < -span:
        return c >= span
    swap = abs(a) < abs(b)
    if swap:
        a, b = b, a
    sign = 1 if a > 0 else -1
    a = abs(a)
    p, q = convergent(-b, a, 4*limit)
    delta = -q*b-p*a
    assert 4*limit*abs(delta) < a
    base = (q*c-abs(delta)*limit)//a
    side = 1 if delta >= 0 else -1
    cut = limit+1
    if delta:
        cut = min(cut, ceildiv((base+1)*a-q*c, abs(delta)))
    assert -limit <= cut <= limit+1
    assert abs(base) <= 8*limit**2+2
    return swap, sign*q, -p, base, side, cut


def apply(bounds, test, y):
    if isinstance(test, bool):
        return bounds if test else (1, 0)
    swap, a, b, base, side, cut = test
    if not swap:
        return restrict(bounds, a, base+(side*y >= cut)-b*y)
    pieces = []
    for bit in (0, 1):
        part = restrict(bounds, -side if bit else side, -cut if bit else cut-1)
        lo, hi = restrict(part, b, base+bit-a*y)
        if lo <= hi:
            pieces.append((lo, hi))
    if not pieces:
        return 1, 0
    return min(pair[0] for pair in pieces), max(pair[1] for pair in pieces)


def basis(slope, v):
    p, q, s, t = v, 0, slope, 1
    while True:
        if p*p+q*q > s*s+t*t:
            p, q, s, t = s, t, p, q
        norm = p*p+q*q
        dot = p*s+q*t
        if 2*abs(dot) <= norm:
            break
        multiple = (2*dot+norm)//(2*norm)
        s, t = s-multiple*p, t-multiple*q
    if p*t-q*s < 0:
        s, t = -s, -t
    assert p*t-q*s == v and 3*norm*norm <= 4*v*v
    return p, q, s, t


def setup(v, h, width, common, z0):
    """One low root, one lattice basis and one shared inequality setup."""
    d = v//h
    n0 = low_root(common-z0*(9*z0-2), v.bit_length()-1)
    inverse = pow(4*n0+1, -1, v)
    slope = (2-18*z0)*inverse % v
    origin = ((common-n0*(2*n0+1)-z0*(9*z0-2))//v)*inverse % v
    p, q, s, t = basis(slope, v)
    a, a0 = divmod(t*origin, h)
    c, c0 = divmod(-q*origin, h)
    radius = (abs(p)*(width//2)+abs(q)*width)//2
    assert 2*radius < v
    first = ceildiv(-radius-c0, h)
    last = (radius-c0)//h
    signs = []
    for left, right, size in ((p, s, width), (q, t, width//2)):
        residual = left*a0+right*c0
        signs.append((left, right, ((size//2-1)*v-residual)//h))
        signs.append((-left, -right, ((size//2)*v+residual)//h))
    limit = 2*d*d
    if first >= last:
        lo, hi = -v*(width+1), v*(width+1)
        for left, right, bound in signs:
            lo, hi = restrict((lo, hi), left, bound-right*first)
        base_word = lo % d
        last_gap = max(-1, min(d-1, hi-lo))
        tests = None
        STATS["single or empty"] += 1
    else:
        tests = [short(*row, limit) for row in signs]
        STATS["multiple"] += 1
    word = a % d, t*inverse % d, c % d, -q*inverse % d

    def query(panel):
        ax, bx, ay, by = word
        xmod = (ax+bx*panel) % d
        y = (ay+by*panel+d//2) % d-d//2
        if not first <= y <= last:
            return []
        if tests is None:
            gap = (xmod-base_word) % d
            if gap > last_gap:
                return []
            lower, upper = lo, hi
        else:
            lower, upper = -limit, limit
            for test in tests:
                lower, upper = apply((lower, upper), test, y)
                if lower > upper:
                    return []
            gap = (xmod-lower) % d
            if gap > upper-lower:
                return []
        out = []
        for x in range(lower+gap, upper+1, d):
            alpha, beta = a0+h*x, c0+h*y
            u, rem = divmod(p*alpha+s*beta, v)
            w, rem2 = divmod(q*alpha+t*beta, v)
            assert not rem and not rem2
            out.append((n0+v*u, z0+v*w))
        return out

    return slope, n0, query


def norm(n, z):
    return n*(2*n+1)+z*(9*z-2)


def compare(v, h, b, width, common, panels, ranks, marginal=False):
    step = 2*v*v
    assert v % h == 0 and v*h % b == 0 and width % (b//v) == 0
    starts = [common+v*h*j for j in panels]
    panel_digits = [t % (v//h) for t in panels]
    assert all(0 <= e < step for e in starts)
    slopes = Counter()
    actual = [Counter() for _ in panels]
    totals = 0
    for z0 in range(v):
        slope, n0, query = setup(v, h, width, common, z0)
        slopes[slope] += 1
        if not slope:
            STATS["zero slopes"] += 1
        lifts = {}
        for u in range(-width//2, width//2):
            n = n0+v*u
            for w in range(-width//4, width//4):
                z = z0+v*w
                lifts.setdefault(norm(n, z) % (v*v), set()).add((n, z))
        for index, panel in enumerate(panel_digits):
            sites = query(panel)
            assert set(sites) == lifts.get(starts[index] % (v*v), set())
            assert len(sites) == len(set(sites))
            totals += len(sites)
            STATS["panel blocks"] += 1
            STATS["empty"] += not sites
            STATS["multiple survivors"] += len(sites) > 1
            for n, z in sites:
                i, residual = divmod(norm(n, z)-starts[index], step)
                if residual or i < 0 or i >= ranks:
                    STATS["alias"] += 1
                    continue
                actual[index][i, abs(12*n+3), abs(18*z-2)] += 1
                STATS["exact triples"] += 1
    assert slopes == Counter({s: 2 for s in range(0, v, 2)})
    if marginal:
        return totals
    for e, answers in zip(starts, actual):
        direct = Counter()
        for i in range(ranks):
            label = 17+72*(e+i*step)
            for z in range(-v*width//4, v*width//4):
                y = abs(18*z-2)
                square = label-2*y*y
                if square > 0:
                    x = isqrt(square)
                    if x*x == square:
                        direct[i, x, y] += 1
        assert direct == answers
    print("grid", v, h, "survivors", totals, "exact", sum(sum(a.values()) for a in actual))


def inequalities():
    rng = Random(20261220)
    for limit, bits, attempts in ((4, 4, 400), (8, 150, 450)):
        for _ in range(attempts):
            a, b = (rng.randrange(-(1 << bits), 1 << bits) for _ in range(2))
            x0, y0 = (rng.randrange(-limit, limit+1) for _ in range(2))
            c = a*x0+b*y0+rng.choice((-1, 0, 1))
            test = short(a, b, c, limit)
            for y in range(-limit, limit+1):
                target = restrict((-limit, limit), a, c-b*y)
                out = apply((-limit, limit), test, y)
                assert target == out or (target[0] > target[1] and out[0] > out[1])
                if not isinstance(test, bool):
                    missing = apply((-limit, limit), (*test[:-1], limit+1), y)
                    STATS["lost thresholds"] += missing != out and out[0] <= out[1]
                STATS["compressed rows"] += 1


def physical():
    r, m, b = 166096404, 221459963, 110730963
    for v in range(110730941, b+1, 2):
        l = r-v+7
        assert 2*l-v <= -1 and b-v <= l and v <= b <= m <= 2*v
        assert 2*v-b <= 221461835
        if v != 110730941 and (v-110730943) % 4:
            continue
        print("modulus", v, "short bits", 2*v-m, "mean per panel exponent", 2*l-1,
              "ratios at 108,110", *(g*2.0**(2*l-1-v) for g in (108, 110)))
    for g in (108, 110):
        for loss in (0, 32):
            best = min(((1 << (v-110730880))+g*(1 << (2*(r-v+7)-1+loss-110730880)), v)
                       for v in range(110730941, b+1))
            print("minimum", g, loss, best[1], best[0]/2**(best[1]-110730880))


def square_root_code(target, bits):
    """The inverse-square-root iteration from pell.py with general target."""
    radicand = (1+8*target) % (1 << (bits+3))
    z, precision = 1, 3
    while precision < bits+3:
        precision = min(bits+3, 2*precision-2)
        z = (z*(3-radicand*z*z)//2) % (1 << precision)
    return ((radicand*z-1)//4) % (1 << bits)


def matched(r, exponent, z0):
    v = 1 << exponent
    h, bits = v//1024, 2*exponent-10
    width, step = 128 << (r-exponent), 1 << (2*r-6)
    base = ((1 << (2*r))+12*v-16)//72
    words = 1 << (2*r-exponent-10)
    n0 = low_root(base-z0*(9*z0-2), exponent)
    for u in range(-width//2, width//2):
        n = n0+u*v
        rank, shift = divmod(norm(n, z0)-base, step)
        if 0 <= rank < 509479 and shift < words*v:
            break
    else:
        raise AssertionError("missing planted lift")
    panel0, residual = divmod(shift, v*h)
    common = base+residual
    rng = Random(r+z0)
    panels = [panel0, panel0]+[rng.randrange(words//h) for _ in range(108)]

    def individual():
        lookup = {}
        for j, t in enumerate(panels):
            lookup.setdefault(t, []).append(j)
        answers = set()
        mask = (1 << bits)-1
        for w in range(-width//4, width//4):
            z = z0+v*w
            vertical = z*(9*z-2)
            residue = square_root_code(common-vertical, bits)
            x = (residue+width*v//2 & mask)-width*v//2
            if x >= width*v//2:
                continue
            i, t = divmod((x*(2*x+1)+vertical-common) >> bits, step >> bits)
            if 0 <= i < 509479:
                for j in lookup.get(t, ()):
                    answers.add((j, i, x, z))
        return answers

    def blocked():
        _, _, query = setup(v, h, width, common, z0)
        digits = [t % (v//h) for t in panels]
        answers = set()
        for j, digit in enumerate(digits):
            for x, z in query(digit):
                i, rem = divmod(norm(x, z)-common-v*h*panels[j], step)
                if not rem and 0 <= i < 509479:
                    answers.add((j, i, x, z))
        return answers

    results = []
    for method in (blocked, individual, individual, blocked):
        start = process_time_ns()
        results.append(method())
        STATS["CPU ns", method.__name__, r] += process_time_ns()-start
    assert (0, rank, n, z0) in results[0] and (1, rank, n, z0) in results[0]
    assert all(result == results[0] for result in results)
    for j, i, x, z in results[0]:
        assert norm(x, z) == common+panels[j]*v*h+i*step
    STATS["timed sites"] += len(results[0])


if __name__ == "__main__":
    inequalities()
    for size, low, base in ((128, 8, 128), (512, 4, 1024), (1024, 128, 1024)):
        slots = size//low
        compare(size, low, base, 8, 17+base, [0, 1, 3, 3, slots-1, slots+2], 7)
    for b in (32, 64):
        v, width = 32, 4
        for h in (4, 8):
            total = sum(compare(v, h, b, width, 17+b*offset, range(v//h), 4, True)
                        for offset in range(v*h//b))
            assert total == (v*v//b)*width*(width//2)
            print("marginal", b, h, total)
    print(STATS)
    for key in ("single or empty", "multiple", "multiple survivors", "alias",
                "exact triples", "empty", "zero slopes", "lost thresholds"):
        assert STATS[key] > 0, key
    physical()
    for r, exponent in ((33, 27), (39, 33)):
        for z0 in (0, 1, (1 << exponent)-1):
            matched(r, exponent, z0)
        print("timing", r, STATS["CPU ns", "individual", r],
              STATS["CPU ns", "blocked", r], "ns")
    print("matched sites", STATS["timed sites"])
