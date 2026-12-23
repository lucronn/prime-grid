"""Shorter roughness cutoff on independent large affine panels."""

from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, isqrt, log, prod

import prime_norm_window_wheel_caps as caps


getcontext().prec = 65
H = 2*caps.R
SHIFT = 6_962_400
SLOPE_BITS = caps.R+SHIFT
V_BITS = SLOPE_BITS+80
P_BITS = 48_402_918
MINIMUM = (H+31)//32
PANELS = (16, 32, 48, 64, 96, 120, 128, 192, 256, 384, 512)
PADDING = 1+D(2)**-59
EXTRA = D(2)**-27+D(2)**-215+D(2)**-70+D(2)**-1000
CAP = (V_BITS+P_BITS+1)//2+180000+6
SQUARES = (H-1)*D(".0066899224")
PRIMARY = SQUARES+CAP*D(".002")+1
REPLAY = SQUARES+CAP*D(".003")+1


def analytic_checks():
    lower = 110730965+4+P_BITS-2+SLOPE_BITS-H
    upper = 110730965+5+P_BITS+V_BITS+1-H
    assert lower > -130 and upper <= -35
    assert 110730965+5+P_BITS+20 < 160_000_000
    assert MINIMUM*32 >= H and MINIMUM*33 > H+1
    assert V_BITS+P_BITS+5 < H-110730965-1
    assert V_BITS > P_BITS and V_BITS > 110730965
    tail = caps.N*D(24).sqrt()*(-D(2)*180000**2/(V_BITS+3*P_BITS)).exp()
    assert tail < D(2)**-259
    assert (160_000_000+8)*D(2).ln() < 2**27
    assert 6*2**28*2**27+2**30 < 2**60
    assert (H+2)*D(2).ln() < 2**29
    assert (2**31+100)*2**60 < 2**100
    assert 6*factorial(32) < 2**121
    assert H/D(2)**28-SHIFT+3200+205+121+2 < -1000
    assert (MINIMUM-1)//2 > 130+64+1000
    assert D(1)/((MINIMUM-1)*D(2).ln())**2 < D("1e-10")
    assert (1/D(".568")).ln() < D(".568")
    assert (D(H+1)/(H-1)*(1+D(2)**-68)*D("1e-10").exp()
            +D(2)**-990 < 1+D("1e-6"))
    print("width exponents", lower, upper, "minimum", MINIMUM,
          "cap", CAP, "tail", f"{tail:.5e}")
    print("primary, successful replay", PRIMARY, REPLAY)


def buchstab(step):
    # On [j/h, (j+1)/h] use monotonicity of B and of 1/t separately.
    low = [0.0]*step+[1.0]*(step+1)
    high = low.copy()
    for j in range(step, 32*step):
        low.append(low[-1]+low[j]/(j+1))
        high.append(high[-1]+high[j+1]/j)
    assert len(low) == len(high) == 33*step+1
    assert low[3*step] <= 1+log(2) <= high[3*step]
    assert all(a <= b for a, b in zip(low, high))
    bound = max(high[j]*step/j for j in range(2*step, 33*step+1))
    print("quadrature", step, "peak upper", bound, "at 33",
          low[-1]/33, high[-1]/33)
    return low[-1]/33, high[-1]/33, bound


def calendar(g, attempts, all_replays):
    spent = 75*86400+9400*g+caps.N*D(".0010003")
    spent += attempts*(PRIMARY+1)+(attempts if all_replays else 1)*REPLAY
    tape = (g*(V_BITS+SLOPE_BITS)+7)//8
    return caps.YEAR-spent, tape


def stopped(g, attempts, hit, success):
    # Credit the first clean panel before exhausting the proposal quota.
    one = type(hit)(1)
    assert 0 < success <= hit < one and attempts <= g
    bad = hit-success
    # All paths with fewer than c hits and no clean panel, plus
    # the probability of at least c hits times the c initial failures.
    sparse = one-hit
    term = sparse**g
    fewer = term
    none = term
    miss = bad/hit
    power = one
    for j in range(1, attempts):
        term = term*(g+1-j)*hit/(j*sparse)
        fewer += term
        power *= miss
        none += term*power
    return one-none-(one-fewer)*power*miss


def floor(g, attempts, bits, scalar, global_loss=False, omega=D(".568")):
    length = caps.N//g
    ratio = omega*(H+1)/(bits-1)
    upper = ratio*caps.PU
    hit = length*upper
    mixed = PADDING*upper*caps.PU
    lost = (1+int(scalar))*comb(length, 2)*mixed
    success = length*caps.PL-lost
    if hit >= 1 or success <= 0:
        return D(-1)
    debit = caps.ERRORS+caps.PAD+EXTRA
    if not global_loss:
        debit += (attempts-1)*D(".002002")
    return stopped(g, attempts, hit, success)-debit


def crossover(g, attempts, scalar, global_loss=False, omega=D(".568")):
    def price(bits):
        return floor(g, attempts, bits, scalar, global_loss, omega)
    low, high = MINIMUM-1, H//2
    if price(high) < D(".5"):
        return None
    while high-low > 1:
        mid = (low+high)//2
        if price(mid) < D(".5"):
            low = mid
        else:
            high = mid
    assert high == MINIMUM or price(low) < D(".5")
    assert price(high) >= D(".5")
    return high


def schedule():
    for scalar in (False, True):
        for all_replays in (True, False):
            rows = []
            for attempts in range(1, 10):
                for g in PANELS:
                    free, tape = calendar(g, attempts, all_replays)
                    if free <= 0:
                        continue
                    bits = crossover(g, attempts, scalar)
                    if bits is not None:
                        rows.append((bits, g, attempts, free, tape))
            print("scalar", scalar, "replay all", all_replays, "viable", len(rows))
            best = min(rows)
            robust = min(row for row in rows if row[3] >= 1_000_000)
            for bits, g, attempts, free, tape in dict.fromkeys([best, robust]):
                print("cut", bits, "g", g, "length", caps.N//g, "tries", attempts,
                      "previous", f"{floor(g, attempts, bits-1, scalar):.14f}",
                      "net", f"{floor(g, attempts, bits, scalar):.14f}",
                      "seconds", f"{free:.4f}", "per panel", f"{free/g:.6f}",
                      "bytes", tape, "global", crossover(g, attempts, scalar, True))
            print("best per quota", [min(r[:2] for r in rows if r[2] == k)
                                     for k in sorted({r[2] for r in rows})])


def products():
    limit = 2048
    primes = [p for p in range(2, limit+1)
              if all(p%d for d in range(2, isqrt(p)+1))]
    counts = Counter()
    for z in (2, 3, 5, 7):
        large = [p for p in primes if p > z]
        ways = Counter()
        freed = Counter()

        def visit(n, k, first):
            if k:
                ways[n] += F(1, factorial(k))
                freed[n] += log(first)/factorial(k-1)
            for p in large:
                if n*p > limit:
                    break
                visit(n*p, k+1, first or p)
        visit(1, 0, 0)
        for n in range(2, limit+1):
            rough = all(n%d for d in range(2, z+1))
            distinct = all(n%(p*p) for p in large if p*p <= n)
            assert bool(ways[n]) == rough
            assert (ways[n] == 1) == (rough and distinct)
            assert abs(freed[n]-float(ways[n])*log(n)) < 1e-10
            counts["products"] += 1
            counts["repeats"] += rough and not distinct
            counts["3+ factors"] += rough and n not in large and all(
                n%p or n//p not in large for p in large if p*p <= n)
            counts["omitted factorial"] += rough and distinct and n not in large
        for a in range(1, 30):
            if any(a%p == 0 for p in (2, 3, 5)):
                continue
            got = sum(v for n, v in ways.items() if n%30 == a)
            exact = sum(ways[n] for n in range(a, limit+1, 30))
            assert got == exact
            counts["classes"] += 1
    assert all(counts[k] for k in ("repeats", "3+ factors", "omitted factorial"))
    print(counts)


def controls():
    counts = Counter()
    for g in range(1, 6):
        paths = list(product(range(3), repeat=g))
        for s in range(1, 4):
            for h in range(s, 4):
                mass = (4-h, h-s, s)
                for c in range(1, g+1):
                    wins = 0
                    for path in paths:
                        hits = [i for i in path if i]
                        if 2 in hits[:c]:
                            wins += prod(mass[i] for i in path)
                    exact = F(wins, 4**g)
                    assert exact == stopped(g, c, F(h, 4), F(s, 4))
                    if h < 3:
                        assert exact >= stopped(g, c, F(h+1, 4), F(s, 4))
                    counts["stopping"] += 1
    # One coin chooses clean panels throughout or empty panels throughout.
    assert stopped(5, 1, F(1, 2), F(1, 2)) == F(31, 32) > F(1, 2)
    for length in range(1, 9):
        modulus = 1 << length.bit_length()
        for flags in product(range(2), repeat=length):
            hits = [j for j, h in enumerate(flags) if h]
            word = sum(j+1 for j in hits)%modulus
            if len(hits) == 1:
                assert word-1 == hits[0]
                counts["singletons"] += 1
            if hits and word == 0:
                counts["cancel"] += 1
            if 0 < word <= length and word-1 not in hits:
                counts["spurious"] += 1
    assert counts["cancel"] and counts["spurious"]
    for i in (0, 2**19-1):
        assert (i+1)%2**20-1 == i
    print(counts)


def traffic():
    n = caps.N
    rate = 8*320*10**9
    assert (D(caps.R)/25).ln()+D(".01") < 16
    assert caps.R+48 < 2**28 and caps.R+1000 < V_BITS
    # Every distinct prime costs at most log2(p)+48 bits.
    absolute = (n*(H+1)*73+24)//25+512*28
    print("deterministic bits and seconds", absolute, absolute/rate)
    for g, b, tries in [(256, crossover(256, 1, False), 1),
                        (256, 17040602, 8), (192, 18000000, 8)]:
        free, _ = calendar(g, tries, False)
        mean = n*(b+2+16*48+1)+g*28
        assert mean < absolute and absolute < free*rate
        assert D("1.25506")/D(2).ln() < 2
        # pi(z) > z/log z, with wheel primes deducted.
        power = b-(b.bit_length()+1)
        assert 2**(b-power) > 2*b*D(2).ln() and power > 1000
        print("traffic", g, b, "tries", tries,
              "net", f"{floor(g, tries, b, False):.12f}",
              "scalar", f"{floor(g, tries, b, True):.12f}",
              "mean bits", mean, "mean seconds", mean/rate,
              "free", free, "after worst", f"{free-D(absolute)/rate:.3f}",
              "per 16n rows", f"{(free-D(absolute)/rate)/(16*n):.9f}",
              "log2 visit floor", power)


def transcripts():
    tally = Counter()
    for start in range(7, 100, 2):
        for length in (1, 3, 8):
            labels = [start+i*30 for i in range(length)]
            for bound in (7, 19, 61):
                # Wheel primes 2, 3, 5 are absent on these toy progressions.
                if start%3 == 0 or start%5 == 0:
                    continue
                rows = []
                for p in range(7, bound+1):
                    if any(p%d == 0 for d in range(2, isqrt(p)+1)):
                        continue
                    for i, n in enumerate(labels):
                        if n%p == 0:
                            rows.append((i, p))
                # The rank is the only field needed to clear candidates.
                live = (1 << length)-1
                for i, p in reversed(rows+rows):
                    assert labels[i]%p == 0
                    live &= ~(1 << i)
                keep = [i for i, n in enumerate(labels)
                        if all(n%d for d in range(7, bound+1))]
                assert live == sum(1 << i for i in keep)
                assert (live & -live).bit_length()-1 == (keep[0] if keep else -1)
                assert sum(i+1 for i in range(length) if live >> i & 1) == sum(keep)+len(keep)
                tally["streams"] += 1
                tally["empty"] += not keep
                tally["untouched"] += len(keep) == length
                if rows:
                    # Losing every record at a selected rank must change the mask.
                    j = rows[0][0]
                    missed = set(range(length))-{i for i, p in rows if i != j}
                    assert missed == set(keep) | {j} and j not in keep
                    tally["lost rank"] += 1
    assert min(tally.values()) > 0
    print(tally)


if __name__ == "__main__":
    analytic_checks()
    products()
    controls()
    first = buchstab(256)
    second = buchstab(1024)
    assert first[0] < second[0] < second[1] < first[1] and second[2] < .568
    schedule()
    traffic()
    transcripts()
