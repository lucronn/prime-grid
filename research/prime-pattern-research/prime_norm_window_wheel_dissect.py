"""Complete residue classes on the extended two-offset line."""

from collections import Counter
from decimal import Decimal as D
from math import comb

import prime_norm_window_wheel_highrows as row
import prime_norm_window_wheel_orderedblocks as ordered


G = ordered.G
H0 = 2*row.R+1
LOSS = ordered.LOSS+D(2)**-42
TARGET = 1-(D(".5")-LOSS)**(D(1)/G)


def physical():
    s, d = row.V_BITS, row.P_BITS
    assert row.A+s+39+d-2-2*row.R == -4
    assert 18/16 > 1+2**-35 and (18/4+2**-100)*row.LENGTH+2 < 2**22
    height = 2*row.R+22
    logarithm = D(height)*D(2).ln()
    assert logarithm < 2**28
    assert logarithm/24+1+(D(1)/6+D(3)/2**27)*160000000*D(2).ln() < 2**30
    prime = ordered.C
    assert prime.P0*H0/height-D(2)**-83 > prime.PL
    assert prime.P1*H0/(2*row.R)+D(2)**-83 < prime.PU
    assert prime.PL > D(2)**-23
    bad = prime.P1*H0/((2*row.R-120)*2**25)+D(2)**-60+D(2)**-1000
    assert bad < prime.P1/2**23
    assert height-3*row.A+23 == -42
    assert height-row.A-1 == s+d+62
    tail = D(2)**23*D(24).sqrt()*(-D(2)*179943**2/(s+3*d)).exp()
    assert tail < D(2)**-259
    cap = (s+d+1)//2+179943+62+1
    assert cap == ordered.draw.offset.draw.CAP
    old = (H0-2)*D(".0066899224")*2+cap*D(".005")
    print("false parity", f"{bad:.10g}", "cap", cap, "tail", f"{tail.ln()/D(2).ln():.5f}")
    for extra in (20, 22):
        bits = 2*row.R+extra
        flat = (bits-H0)*D(".0066899224")*2
        scaled = (old+flat)*(D(bits)/H0)**2-old
        digits = int(D(bits)*D(2).log10())+1
        assert scaled < 1
        print("band", extra, "digits", digits, "flat", flat, "quadratic", f"{scaled:.9f}")
    for d in (77, 78):
        r, a = 207, 95
        v = 1 << (2*r-19-a-78-22)
        x = 1 << (2*r)
        for wheel in (2**(d-1)+1, 2**d-1):
            mul, shift = row.shaped(wheel, 2*r+1, a)
            for offset, extra in ((v << 39, 22), (mul << shift, 20)):
                upper_n0 = x+1+(3 << a)+(18 << a)*wheel*(2*v+1)
                smallest = (18 << a)*wheel*(offset+5)
                largest = (18 << a)*wheel*(offset+4*(v >> 80))
                assert smallest > upper_n0
                assert upper_n0+(row.LENGTH-1)*largest < x << extra


def weight(h, prefix, u, step):
    size = (h-1-u)//step+1
    return size+(prefix+u)//step, size


def split(h, prefix, u, step):
    parts = [(u, 2*step), (u+step, 2*step)]
    return sorted(parts, key=lambda p: weight(h, prefix, *p))


def run_panel(h, prefix, m, ask, last=True):
    classes = sorted([(i, m) for i in range(m)], key=lambda p: weight(h, prefix, *p),
                     reverse=True)
    if last:
        u, step = classes.pop()
        while u+step < h:
            small, (u, step) = split(h, prefix, u, step)
            classes.append(small)
        classes.append((u, step))
    rows = visits = calls = 0

    def query(u, step):
        nonlocal rows, visits, calls
        assert 0 <= u < step and u < h
        price, n = weight(h, prefix, u, step)
        rows += price
        visits += n
        calls += 1
        return ask(u, step)

    for u, step in classes:
        if query(u, step):
            while u+step < h:
                small, large = split(h, prefix, u, step)
                u, step = small if query(*small) else large
            return u, rows, visits, calls
    return None, rows, visits, calls


def logceil(n):
    return (n-1).bit_length()


def paths():
    results = Counter()
    for h in range(1, 10):
        for m in range(1, h+1):
            for prefix in (0, 17):
                for mask in range(1 << h):
                    def ask(u, step):
                        return sum(mask >> j & 1 for j in range(u, h, step)) % 2
                    found, rows, raw, calls = run_panel(h, prefix, m, ask)
                    assert rows <= prefix+h and raw <= h
                    assert calls <= m+logceil(h//m)
                    if not mask:
                        assert (rows, raw, calls) == (prefix+h, h, m+logceil(h//m))
                        results["tight"] += 1
                    if found is not None:
                        assert mask >> found & 1
                    assert found is not None or not any(ask(i, m) for i in range(m))
                    results["paths"] += 1
    # Without peeling, a hit in a 3-class at the end costs extra reads.
    assert run_panel(6, 0, 2, lambda u, step: 1 in range(u, 6, step), False)[2] > 6
    # Asking the larger child first for a hit at 0 in {0,1,2} costs 2+1 > b-1.
    assert len(range(0, 3, 2))+len(range(0, 3, 4)) > len(range(3))-1
    print("path checks", dict(results))


def direct_checks():
    for f in (1, 1471):
        stats = Counter()
        h = 23
        for stride in (f+1, 2*f+5):
            values = [row.direct(17+72*(f+i*stride)) for i in range(h)]
            for m in (1, 3, 5, 8, 11):
                tested = set()
                def ask(u, step):
                    count = len(values[u::step])
                    assert (f+u*stride)//(step*stride) == 0
                    delta = stats["outer"]
                    parity = row.sweep(f+u*stride, step*stride, count, stats)
                    assert stats["outer"] == delta+count
                    assert parity == sum(values[u::step]) % 2
                    tested.add((u, step))
                    return parity
                todo = [(j, m) for j in range(m)]
                while todo:
                    u, step = todo.pop()
                    ask(u, step)
                    if u+step < h:
                        todo.extend(split(h, 0, u, step))
                found, used, visits, calls = run_panel(h, 0, m, ask)
                assert found is None or values[found] % 2
                assert used == visits <= h and calls <= m+logceil(h//m)
                stats["nodes"] += len(tested)
            delta = stats["outer"]
            row.sweep(f+17*stride, stride, 3, stats)
            assert stats["outer"]-delta == 20
        print("counts", f, dict(stats))


def score(h, m):
    k, rem = divmod(h, m)
    pairs = comb(h, 2)+m*comb(k, 2)+rem*k
    return ordered.FIRST*h-ordered.PAIR*pairs


def minimum(m):
    lo, hi = 315000, 360000
    while hi-lo > 1:
        mid = (lo+hi)//2
        if score(mid, m) >= TARGET:
            hi = mid
        else:
            lo = mid
    assert score(lo, m) < TARGET <= score(hi, m)
    return hi


def prices():
    cash = ordered.budget(False)
    candidates = [(minimum(m), m) for m in range(1, 2049)]
    def profile(h, m, price, prefix=0):
        raw = G*h
        rows = G*(h+prefix)
        calls = G*m+logceil(h//m)
        room = cash-(18 if prefix == 0 else 17)-calls*price
        room -= D(raw+rows)/10**6+D(rows+calls)/ordered.TRANSPORT
        return room/rows, h, m, calls, rows
    for price in map(D, (".01", 1, 10, 100)):
        best = max(profile(h, m, price) for h, m in candidates)
        rate, h, m, calls, rows = best
        matched = profile(h, m, price, row.LENGTH)
        before, after = (1-(1-score(x, m))**G-LOSS for x in (h-1, h))
        gain = (rate-matched[0])*rows
        print("unit", price, "H m replies rows", h, m, calls, rows, "range", divmod(h, m))
        print("net", f"{before:.15f}", f"{after:.15f}",
              "rates", f"{rate:.10f}", f"{matched[0]:.10f}", "ratio", f"{rate/matched[0]:.8f}",
              "saving", f"{gain:.4f}", f"{100*gain/ordered.YEAR:.6f}",
              f"{ordered.YEAR/(ordered.YEAR-gain):.7f}")
        if price == 1:
            print("single", profile(candidates[0][0], 1, price))


if __name__ == "__main__":
    physical()
    paths()
    direct_checks()
    prices()
