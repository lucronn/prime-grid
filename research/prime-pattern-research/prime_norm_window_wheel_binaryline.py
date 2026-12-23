"""A shared binary progression and compatible-square sieve estimates."""

from collections import Counter, defaultdict
from decimal import Decimal as D
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, gcd, isqrt, prod

import prime_norm_window_wheel_rowword as words


R = 166_096_404
A = 110_730_965
W = 2*R-A-8
K = 2*R-6
BITS = 2*R+20
Z = (W-R)//2-200
LIMIT = 65536
N = 524287
LN2 = D(2).ln()
PL = 3/(BITS*LN2)-D(2)**-200
PU = 3/((2*R-121)*LN2)+D(2)**-200
LATE = PU/LIMIT+D(2)**-60+D(2)**-200
UNION = PU*(D("3.141592653589794")**2/9-1)+D(2)**-60+D(2)**-200
TRANSPORT = words.ordered.TRANSPORT
YEAR = words.ordered.YEAR
CAP = (W+1)//2+150000+28


def bounds():
    assert A+5+32+2*Z < R
    assert R+44+32+2*Z-W < -300
    assert R+44+10-W < -1000
    assert BITS-A-1-W == 27 and BITS-3*A == -67
    assert -D(2)*150000**2/W < -293*LN2
    assert PL > D(2)**-27
    assert pow(2, 2*R, 72) == 64 and pow(2, A, 72) == 32
    assert 1+18/256 < 9/8 and 9*(N+1) < 8*2**20
    assert int(2*R*D(2).log10())+1 == 100000000
    print("w k z maxdigits", W, K, Z, int(BITS*D(2).log10())+1)
    print("p-, p+, late, all", *(f"{v:.14g}" for v in (PL, PU, LATE, UNION)))


def small_primes():
    prime = bytearray([1])*(LIMIT+1)
    for p in range(2, isqrt(LIMIT)+1):
        if prime[p]:
            prime[p*p::p] = bytes((LIMIT-p*p)//p+1)
    return [p for p in range(5, LIMIT+1) if prime[p]]


def products():
    c0 = c1 = c2 = D(1)
    primes = small_primes()
    for p in primes:
        t = D(1)/(p*(p-1))
        a = 1+t
        extra = D(p)/((p-1)*(p*p-1))
        c0 *= a
        c1 *= a+extra
        c2 *= (a+2*extra)/(1-D(1)/p**4)
    print("primes", len(primes), "lower products", *(f"{v:.13f}" for v in (c0, c1, c2)))
    upper = [c*(D(factor)/LIMIT).exp()+D("1e-40")
             for c, factor in zip((c0, c1, c2), (1, 3, 4))]
    print("upper products", *(f"{v:.13f}" for v in upper))
    return upper


def schedule(g, h):
    visits = g*h
    tape = (g*W+7)//8
    arithmetic = 2*(BITS-2)*D(".0066899224")+CAP*D(".005")
    powers = arithmetic*(D(BITS)/(2*R+1))**2+2
    fixed = 75*86400+1+powers+9411*g
    fixed += visits*D(".0010043")+D(tape)/10**9
    fixed += D(tape+8*(visits+g))/TRANSPORT
    room = YEAR-fixed
    assert room > 0
    return room, tape, powers


def chance(g, h, mode, multiplier):
    pure = mode.startswith("union")
    rate = PU*3*multiplier/(Z*LN2)+D(2)**-300
    a = h*PL-comb(h, 2)*rate
    success = 1-(1-a)**g
    ceiling = D(2)/3 if pure else D(".51")
    success = min(ceiling, success)
    lost = UNION if pure else LATE
    return success-D(".002002")-g*h*(lost+D(2)**-67+D(2)**-293)


def minimum(g, name, multiplier):
    def net(h):
        return chance(g, h, name, multiplier)
    # Stop the union comparison before its linear debit dominates the cap.
    last = min(N, int(D('1.04')/(PL*g))) if name.startswith('union') else N
    if net(last) < D(".5"):
        assert last == N
        return None
    lo, hi = 0, last
    while hi-lo > 1:
        mid = (lo+hi)//2
        if net(mid) < D(".5"):
            lo = mid
        else:
            hi = mid
    assert net(lo) < D(".5") <= net(hi)
    room, tape, powers = schedule(g, hi)
    return room/(g*hi), g, hi, room, net(lo), net(hi), tape, powers


def grid():
    c0, c1, c2 = products()
    refined = (c0+3*c1+c2)/5
    tight = c1+D(53)/294*(c0+c2-2*c1)
    modes = {"union coarse": D(".25").exp(), "union": c0, "all pairs": c2,
             "weighted": refined, "tight": tight}
    counts = sorted(set(range(16, 513, 8)) | set(range(96, 181)))
    best = {}
    for name, mult in modes.items():
        valid = [cell for g in counts if (cell := minimum(g, name, mult))]
        winner = max(valid)
        best[name] = winner
        price, g, h, room, before, after, tape, powers = winner
        print(name, "multiplier", f"{mult:.10f}", "first", valid[0][1:3],
              "best", g, h, g*h, "tape", tape, "proof seconds", f"{powers:.7f}")
        print("net", f"{before:.14f}", f"{after:.14f}", "room", f"{room:.6f}",
              "per raw", f"{price:.10f}", "shared", f"{room/h:.8f}")
        if name == "tight":
            for cell in (winner, max(valid, key=lambda v: v[3]/v[2])):
                p, count, length, funds = cell[:4]
                print("split", count, length, "shared", f"{funds/length:.9f}",
                      "80:20", f"{D('.8')*funds/length:.9f}", f"{D('.2')*p:.9f}")
            first = valid[0][1]
            print("threshold", [(i, f"{chance(i, N, name, mult):.13f}") for i in (first-1, first)])
    price, g, h, room = best["tight"][:4]
    for name, mult in modes.items():
        print("matched odds", name, f"{chance(g,h,name,mult):.13f}")
        if name == "tight":
            continue
        reference = best[name][0]
        saving = room-reference*g*h
        print("saving", f"{saving:.5f}", f"{100*saving/YEAR:.6f}",
              f"{YEAR/(YEAR-saving):.8f}", "rate ratio", f"{price/reference:.8f}")
    print("wheel ratio", f"{D('3.828599722718')/price:.8f}")


def check_local():
    stats = Counter()
    for x, y in product(range(5), repeat=2):
        for h in range(1, 70):
            f, g = 5**x, 5**y
            c = gcd(f, g)
            if h % (c*c):
                stats["incompatible"] += 1
                continue
            a, b, e = f//c, g//c, h//(c*c)
            # a^2 p1 - b^2 p2 = -e. Solve in one integer class.
            first = -e*pow(a*a, -1, b*b) % (b*b)
            second = (first*a*a+e)//(b*b)
            pairs = [(first+b*b*i, second+a*a*i) for i in range(5)]
            units = [q for p, q in pairs if p % 5]
            if not units:
                assert b % 5 == 0
                stats["nonreduced"] += 1
                continue
            rate = Q(sum(q % 5 == 0 for q in units), len(units))
            if b % 5 == 0:
                assert rate == Q(1, 5)
                stats["one fifth"] += 1
            elif a % 5 == 0 or e % 5 == 0:
                stats["excluded"] += 1
            else:
                assert rate == Q(1, 4)
                stats["one quarter"] += 1
    for f, g in product((1, 5, 7, 25, 35), repeat=2):
        c = gcd(f, g)
        a, b = f//c, g//c
        for h in range(1, 51):
            compat = h % (c*c) == 0
            assert ((72*h) % gcd(f*f, g*g) == 0) == compat
            if not compat:
                continue
            # Use an ordinary label y and y+72h in the two prescribed classes.
            r = (-72*(h//(c*c))*pow(a*a, -1, b*b)) % (b*b)
            value = f*f*r
            assert value % (f*f) == 0 and (value+72*h) % (g*g) == 0
            assert gcd(a, b) == 1
            stats["mixed CRT"] += 1
    for n in range(2, 65):
        for d in range(1, 128):
            actual = sum(n-h for h in range(d, n, d))
            assert d*actual <= comb(n, 2)
            stats["triangles"] += 1
    for p in (5, 7, 11, 13):
        aa, bb = 1+Q(1, p*(p-1)), Q(p, p-1)
        for bound in range(1, 7):
            x = Q(1, p*p)
            z = sum((aa if i == j else bb)*x**(i+j)
                    for i, j in product(range(bound), repeat=2))
            assert z < (aa+2*bb/(p*p-1))/(1-x*x)
            stats["local product"] += 1
    for n in range(1, 70):
        for support in ((), (5,), (5, 7), (5, 7, 11)):
            def factor(d):
                return prod(Q(p, p-1) for p in support if d % p == 0)
            upper = prod(1+Q(1, p*(p-1)) for p in support)
            assert sum((n-i)*factor(i) for i in range(1, n)) <= comb(n, 2)*upper
            stats["harmonic"] += 1
    print("local", dict(stats))
    assert stats["nonreduced"] and stats["one fifth"]


def screens():
    poly = 0b100101
    reg = words.register(poly)
    roots = (1, 1, 5, 7, 11, 25, 35)
    # Same nonsquare norm class, with a distinct prime to make each label unique.
    labels = []
    for i, f in enumerate(roots):
        p = 17+24*i
        while (p*f*f) % 72 != 17 or any(p % j == 0 for j in range(2, isqrt(p)+1)) or p*f*f in labels:
            p += 24
        labels.append(p*f*f)
        assert words.law.row.direct(labels[-1]) % 2 == 1
    stats = Counter()
    for size in range(4):
        for support in combinations(range(len(roots)), size):
            word = 0
            for i in support:
                word ^= words.power(i, reg)
            got = words.decode(word, len(roots), poly, reg)
            kept = [i for i in got if gcd(labels[i], 35) == 1]
            actual = [i for i in support if roots[i] == 1]
            if size == 3:
                assert not kept
                stats["triples"] += 1
            elif 4 in support:
                assert 4 in kept
                stats["late survives"] += 1
            else:
                assert actual == kept
                stats["clean"] += 1
    assert words.law.row.direct(17**5) % 2 == 1
    assert words.law.row.direct(17**3) % 2 == 0
    print("screen", dict(stats))


def crt_periods():
    counts = Counter()
    for f, g in product((1, 5, 7, 25), repeat=2):
        c = gcd(f,g)
        period = (f*g//c)**2
        observed = Counter()
        for v in range(period):
            if v % (f*f) == 0:
                observed[v % (g*g)] += 1
        for gap in range(1, 61):
            expected = int(gap % (c*c) == 0)
            assert observed[-72*gap % (g*g)] == expected
            counts[expected] += 1
    print("periods", dict(counts))


def continuations():
    stats = Counter()
    for j, k in product(range(10), repeat=2):
        score = j-comb(j, 2)-Q(j*k, 2)-Q(53, 294)*comb(k, 2)
        for later in (Q(0), Q(1, 3), Q(1, 2), Q(51, 100)):
            if j+k <= 2:
                actual = 1 if j else later
            elif j+k == 3:
                actual = later
            else:
                actual = 0
            assert later+(1-later)*score <= actual
            stats["cases"] += 1
        stats["too high"] += Q(3, 5)+Q(2, 5)*score > 0 and j+k >= 4
    assert stats["too high"]
    assert 1-Q(3,2)-3*Q(53,294) == -Q(51,49)
    print("scores", dict(stats))


def common():
    g = words.register(0b100101)
    changed = 0
    for r in (9, 12):
        a = 5
        w = 2*r-a-8
        n = 13
        step = 1 << (2*r-6)
        origins = [(2**(2*r)+(3+18*v)*2**a-16)//72 for v in (0, 1, 2, 3, 2**w-1)]
        assert 0 <= min(origins) <= max(origins) < step
        target = n*step
        horizontal, vertical = defaultdict(list), defaultdict(list)
        stats = Counter()
        j = 0
        while (t := j*(j+1)//2) < target:
            q, residue = divmod(t, step)
            horizontal[q].append(residue)
            j += 1
        for y in range(2, isqrt(36*(target-1)+4)+1, 2):
            if y % 18 in (2, 16):
                t, residue = divmod((y*y-4)//36, step)
                vertical[t].append(residue)
        table = defaultdict(int)
        ans = [[0]*len(origins) for _ in range(4)]
        for q in range(n):
            b = n-1-q
            for key in horizontal[q]:
                table[key] ^= words.power(q, g)
            for pos, origin in enumerate(origins):
                for variant in ans:
                    variant[pos] = words.shift(variant[pos], g)
                for t in (b, b-1):
                    for residue in vertical.get(t, ()):
                        key = (origin-residue) % step
                        value = table[key]
                        if t == b:
                            ans[1][pos] ^= value
                        if t+(residue > origins[0]) == b:
                            ans[2][pos] ^= value
                        if t+(residue > origin) == b:
                            ans[0][pos] ^= value
                            if q != n-1:
                                ans[3][pos] ^= value
                            stats["carry"] += residue > origin
        for pos, origin in enumerate(origins):
            counts = [words.law.row.direct(17+72*(origin+j*step)) for j in range(n)]
            exact = words.mod(sum((c % 2) << i for i, c in enumerate(counts)), g)
            assert ans[0][pos] == exact
            for c, name in zip(ans[1:], ("carry omitted", "fixed split", "row dropped")):
                stats[name] += c[pos] != exact
            stats["labels"] += n
        print("shared", r, dict(stats))
        changed += stats["fixed split"]
        assert stats["carry"] and stats["carry omitted"] and stats["row dropped"]
    assert changed


if __name__ == "__main__":
    bounds()
    check_local()
    crt_periods()
    screens()
    continuations()
    common()
    grid()
