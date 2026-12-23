"""Sharing a 2-adic triangular inverse under a common low-word draw."""

from collections import Counter, defaultdict
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from itertools import product
from math import comb, gcd, isqrt, log, log2

import prime_norm_window_wheel_binaryline as line


S = 110_729_000
HIGH = line.W-S
M_BITS = line.A-2+S
Z_HIGH = HIGH//2-200
TINY = D(2)**-300
CAP = D(".53")
GAMMA = D(59)/282
LOSS = D(".002002")
DEBIT = line.LATE+D(2)**-67+D(2)**-293


def exponents():
    assert line.K-M_BITS == HIGH+4
    assert line.R+10 < M_BITS-1 and line.A+5+S < 2*line.R
    assert 4*2**20*256 < 18*2**26
    assert (257*48+194+1)*2**28 < 2**43
    rms = 43+10-27+line.R-line.W+S//2
    assert rms == -905 and rms+28 < -800
    tail = 32+2*Z_HIGH-HIGH+2*log2(1+Z_HIGH*log(2))
    assert tail < -300
    assert log(5)/4+log(5/4) < 1
    print("high, M bits, z high, rms, error log2", HIGH, M_BITS, Z_HIGH, rms, f"{tail:.5f}")


def inverse(target, bits):
    root = target & 1
    precision = 1
    while precision < bits:
        precision = min(2*precision, bits)
        modulus = 1 << precision
        error = 2*root*root+root-target
        root = (root-error*pow(4*root+1, -1, modulus)) % modulus
    return root if root < (1 << (bits-1)) else root-(1 << bits)


def literal(f, stride, ranks):
    hits = Counter()
    for i in range(ranks):
        label = 17+72*(f+i*stride)
        for low in (2, 16):
            for y in range(low, isqrt(label//2)+1, 18):
                square = label-2*y*y
                if square > 0 and isqrt(square)**2 == square:
                    hits[i] += 1
    return hits


def miniature():
    for r, a, s in ((12, 5, 9), (15, 11, 9)):
        w = 2*r-a-8
        bits = a-2+s
        modulus, stride = 1 << bits, 1 << (2*r-6)
        ranks = 7
        assert modulus**2//2-modulus//2 >= ranks*stride
        stats = Counter()
        for prefix in (0, 1, (1 << s)-1):
            f = ((1 << (2*r))+3*(1 << a)-16)//72+(prefix << (a-2))
            words = [*range(1 << (w-s)), 0, 1, 2, 3]
            index = defaultdict(list)
            for panel, word in enumerate(words):
                index[word].append(panel)
            expected = {t: literal(f+t*modulus, stride, ranks) for t in index}
            actual = [Counter() for _ in words]
            wrong = [Counter() for _ in words]
            for low in (2, 16):
                for y in range(low, isqrt(36*(ranks*stride-1)+4)+1, 18):
                    u = (y*y-4)//36
                    n = inverse(f-u, bits)
                    t = 2*n*n+n
                    assert (t+u-f) % modulus == 0
                    stats["verticals"] += 1
                    if t >= ranks*stride:
                        continue
                    q = (t+u-f)//modulus
                    i, word = divmod(q, stride//modulus)
                    stats["negative"] += q < 0
                    if 0 <= i < ranks:
                        for panel in index.get(word, ()):
                            actual[panel][i] += 1
                            stats["hits"] += 1
                            stats["folded"] += n < 0
                            stats["duplicate"] += panel >= len(expected)
                            stats["edge"] += i in (0, ranks-1)
                    bad = t//modulus+u//modulus-f//modulus
                    j, key = divmod(bad, stride//modulus)
                    if 0 <= j < ranks:
                        for panel in index.get(key, ()):
                            wrong[panel][j] += 1
            for panel, word in enumerate(words):
                assert actual[panel] == expected[word]
                stats["checked"] += ranks
                stats["zeros"] += ranks-len(expected[word])
                stats["wrong"] += actual[panel] != wrong[panel]
        print("inverse", r, dict(stats))
        assert all(stats[key] for key in ("folded", "duplicate", "edge", "wrong", "zeros"))


def harmonic():
    for p in (5, 7, 11, 13, 17):
        extra = Q(1, p*(p-2))
        ratio = Q(p, p-1)
        for dim in (1, 2):
            assert (1+extra)*ratio**dim == 1+Q(dim, p-2)
            assert (1+extra)*ratio**dim > ratio**dim
        assert sum(Q(1, p**i) for i in range(10)) < ratio
        assert 1+Q(1, p-1) == ratio
        omega = 1-Q(1, (p-1)**2)
        assert omega+(ratio-omega)/p == 1
        assert extra/(1+extra) == 1-omega
    tests = 0
    for size in (10, 31, 80, 200, 501, 1000):
        for a, b, e in ((1, 1, 1), (5, 7, 11), (1, 35, 13), (25, 1, 7)):
            for dim in (1, 2):
                total = Q(0)
                for d in range(1, size+1):
                    if gcd(d, 6) > 1:
                        continue
                    x, p, term = d, 5, Q(1)
                    while x > 1:
                        if p*p > x:
                            p = x
                        if x % p == 0:
                            x //= p
                            if x % p == 0 or (dim == 1 and a*e % p == 0):
                                term = 0
                                break
                            if a*b*e % p == 0:
                                term *= Q(1, p-1)
                            else:
                                term *= Q(dim, p-2)
                        p += 2
                    total += term
                bad = 1
                gain = 1
                for p in (5, 7, 11, 13, 17, 19, 23, 29, 31):
                    if a*b*e % p:
                        gain *= 1+1/(p*(p-2))
                    elif dim == 2 or a*e % p == 0:
                        bad *= p/(p-1)
                target = gain*(log(size)-1)**dim/(3**dim*dim*bad)
                assert total >= target
                tests += 1
    print("finite Selberg checks", tests)


def gaps():
    tests = missed = 0
    for c, ab in product((1, 5, 7), (1, 5, 7, 35)):
        factors = (5, 7, 11)
        ceiling = Q(1)
        for p in factors:
            if ab % p == 0:
                ceiling *= Q(p, p-1)
        for width in (4, 12, 28, 67, 129, 273):
            total = wrong = Q(0)
            for gap in range(c*c, width, c*c):
                e = gap//(c*c)
                weight = control = Q(1)
                for p in factors:
                    ordinary = 1-Q(1, (p-1)**2)
                    weight *= Q(p, p-1) if ab*e % p == 0 else ordinary
                    control *= Q(p, p-1) if ab*gap % p == 0 else ordinary
                total += c*c*(width-gap)*weight
                wrong += c*c*(width-gap)*control
            assert total <= ceiling*comb(width, 2)
            missed += total != wrong
            tests += 1
    assert missed
    print("gaps, wrong common root", tests, missed)


def continuation():
    cases = 0
    for cap, penalty in ((Q(53, 100), Q(59, 282)), (Q(5, 9), Q(1, 4))):
        for j, k in product(range(10), repeat=2):
            score = j-comb(j, 2)-Q(j*k, 2)-penalty*comb(k, 2)
            for later in (0, cap):
                actual = 1 if j and j+k <= 2 else later if j+k <= 3 else 0
                assert later+(1-later)*score <= actual
                cases += 1
        assert cap+(1-cap)*(1-Q(3, 2)-3*penalty) == 0
    mixtures = 0
    for g, b, den in product((2, 7, 108), (1, 4, 9), (3, 8, 13)):
        a, upper = Q(1, 100), Q(b, 1000)
        def chance(loss):
            return 1-(1-a+loss)**g
        for j in range(1, den):
            t = Q(j, den)
            mean = t*upper
            chord = chance(0)*(1-t)+chance(upper)*t
            assert chord < chance(mean)
            actual = (chance(mean/2)+chance(mean)+chance(mean*Q(3, 2)))/3
            if 3*mean <= 2*upper:
                assert chord <= actual
            mixtures += 1
    print("scores, strict Jensen counterexamples", cases, mixtures)


def constants():
    u, v = D(1), D(1)
    for p in line.small_primes():
        delta = D(p)/((p-1)*(p*p-1))
        u *= 1+delta
        v *= (1+2*delta)/(1-D(1)/p**4)
    u = u*(D(3)/line.LIMIT).exp()+D("1e-40")
    v = v*(D(4)/line.LIMIT).exp()+D("1e-40")
    print("C1, C2", f"{u:.13f}", f"{v:.13f}")
    return u, v


def rates(constants, gamma):
    u, v = constants
    factor = u+gamma*(1+v-2*u)
    avg = 3*line.PU*factor/(line.Z*line.LN2-1)+TINY
    high = 18*factor/(Z_HIGH*line.LN2-1)**2+TINY
    assert avg < high and (line.N-1)*high < line.PL
    return avg, high


def net(g, h, mode, cap, avg, high):
    a = h*line.PL
    pair = comb(h, 2)*avg
    def gross(x):
        return min(cap, 1-(1-x)**g)
    if mode == "independent":
        success = gross(a-pair)
    else:
        upper = a if mode == "full" else comb(h, 2)*high
        first = gross(a)
        success = first-pair/upper*(first-gross(a-upper))
        success -= D(2)**-800
    return success-LOSS-g*h*DEBIT


def calendar(g, h, shared):
    room, tape, powers = line.schedule(g, h)
    if not shared:
        return room, tape, powers, 0
    bits = S+g*HIGH
    small = (bits+7)//8
    room += D(tape-small)*(D(1)/10**9+D(1)/line.TRANSPORT)
    # Index only the offsets. Bound two full-width reads per merge comparison.
    reads = 2*g*(g-1).bit_length()*((HIGH+14)//8)
    room -= D(reads+8*g)/10**9+D(8*g)/line.TRANSPORT
    return room, small, powers, reads


def grid():
    uv = constants()
    plans = (
        ("independent", D(".51"), D(53)/294),
        ("full", CAP, GAMMA),
        ("restricted", D(5)/9, D(".25")),
        ("restricted", CAP, GAMMA),
    )
    counts = sorted(set(range(16, 513, 8)) | set(range(96, 181)))
    for mode, cap, gamma in plans:
        avg, high = rates(uv, gamma)
        cells = []
        for g in counts:
            # The full chord decreases once its upper endpoint reaches the cap.
            top = line.N
            if mode == "full":
                corner = (1-(1-cap)**(D(1)/g))/line.PL
                top = min(line.N, int(corner))
            def floor_at(h):
                return net(g, h, mode, cap, avg, high)
            if floor_at(top) < D(".5"):
                assert top == line.N
                # The concave floor is still increasing at the last grid point.
                assert floor_at(top-1) < floor_at(top)
                continue
            left, right = 1, top
            while left+1 < right:
                mid = (left+right)//2
                if floor_at(mid) < D(".5"):
                    left = mid
                else:
                    right = mid
            before, after = floor_at(left), floor_at(right)
            assert before < D(".5") <= after
            assert 1-(1-line.PL*right)**g < D(".54")
            room, tape, powers, reads = calendar(g, right, mode != "independent")
            cells.append((room/(g*right), g, right, room, before, after, tape, reads))
        best = max(cells)
        price, g, h, room, before, after, tape, reads = best
        print(mode, f"{cap:.7f}", "first", cells[0][1:3], "best", g, h, g*h, tape, reads)
        print("threshold", f"{before:.13f}", f"{after:.13f}", "room", f"{room:.7f}",
              "price", f"{price:.10f}", "shared", f"{room/h:.8f}")
        print("split", f"{room*D('.8')/h:.9f}", f"{price*D('.2'):.10f}",
              "proof", f"{powers:.7f}")
        if mode == "independent":
            control = price
        if mode == "restricted" and cap == CAP:
            print("moments", *(f"{x:.14f}" for x in
                (h*line.PL, comb(h, 2)*avg, comb(h, 2)*high, 1-(1-h*line.PL)**g)))
            for ref in (D(".3384325253"), control, D("3.828599722718")):
                saving = room-ref*g*h
                print("matched price", f"{ref:.9f}", f"{saving:.5f}",
                      f"{100*saving/line.YEAR:.6f}", f"{line.YEAR/(line.YEAR-saving):.8f}")
            ylog = line.R-3+log2(h)/2+log2(2/3)
            print("log2 verticals and seconds each", f"{ylog:.6f}", f"{log2(float(room))-ylog:.6f}")
            first = cells[0][1]
            print("first", *(f"{x:.13f}" for x in cells[0][4:6]))
            print("max", [(i, f"{net(i,line.N,mode,cap,avg,high):.13f}")
                          for i in (first-1, first)])
            ratio = control/price
            print("required per-position ratio", f"{ratio:.9f}", "per inverse", f"{g/ratio:.6f}")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 56
        exponents()
        miniature()
        harmonic()
        gaps()
        continuation()
        grid()

