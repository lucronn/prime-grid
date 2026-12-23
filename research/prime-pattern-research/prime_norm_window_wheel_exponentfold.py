"""Multi-exponent compact reciprocal prime panels with exact period strikes."""

from collections import Counter
from decimal import Decimal as D, localcontext
from math import ceil, gcd, lcm, prod
from time import process_time

from prime_norm_window_wheel_narrowfold import R, TRIAL, exact_root, old


SPAN = 2**22
BAND = 4096
GEOMETRIES = (101 << 15, 51 << 16)
MULTIPLIERS = range(3, 316, 6)
PRIMES = [p for p in TRIAL if 5 <= p <= 2**14]
POSITIONS = SPAN//BAND
PRICE = D(".0066899224")
YEAR = 36525*864


def height(n, r, u):
    a, v = divmod(2*r, n)
    return (u+2)*(((n+v) << (a-1))+(4*u << (r//n))+2*u*u)


def field_list(n):
    odd = n//(n & -n)
    order = lcm(odd, 33, 5) << 33
    factors = [p for p in (2, 3, 5, 11, 17, 101) if order % p == 0]
    start = 2**64//order
    pool = []
    for j in range(start, start-4096, -1):
        p = j*order-1
        if pow(2, p-1, p) != 1:
            continue
        root = exact_root(p, order, factors)
        for half in (n, 33 << 17, 5 << 20):
            assert order % (2*half) == 0
            zeta = old.power(root, order//half, p)
            assert all(old.power(zeta, half//q, p) != old.ONE
                       for q in factors if half % q == 0)
        pool.append(p)
        if len(pool) == 24:
            print("order, first and last field", order, pool[0], pool[-1])
            return pool
    raise AssertionError("bounded field search exhausted")


def widths(n):
    pool = field_list(n)
    end = R+SPAN-1
    assert height(n, R, 321) >= 2**128
    assert 49 <= R//n <= end//n <= 52
    assert 6*2**128+2**83+2**52 < 2**(49+83)
    assert 315*2**83+2**46+2**53 < 2**(49+46)
    assert 99_999_999 < 2*R*D(2).log10()
    widths = {}
    misses = []
    for u in MULTIPLIERS:
        fields = [p for p in pool if old.split(p, u)]
        if len(fields) < 2:
            misses.append(u)
            continue
        q = fields[0]*fields[1]
        assert all(height(m, end, u) < q for m in (33 << 17, 5 << 20))
        lo, hi = -1, SPAN
        while hi-lo > 1:
            mid = (lo+hi)//2
            if height(n, R+mid, u) < q:
                lo = mid
            else:
                hi = mid
        if hi:
            assert height(n, R+hi-1, u) < q
            widths[u] = hi
        if hi < SPAN:
            assert height(n, R+hi, u) >= q
    print("n, split misses, widths", n, misses, list(widths.items()))
    return widths


def algebra():
    count = 0
    for j in range(1, 31):
        x = 1 << j
        t = x**5
        assert (t*t+123*t+1) % (x*x+3*x+1) == 0
        count += 1
    special = []
    for v in range(3, 316):
        a, b = 2, v
        for degree in range(2, 10):
            a, b = b, v*b-a
            if degree % 2 and b in MULTIPLIERS:
                special.append((v, degree, b))
    assert special == [(3, 5, 123)]
    print("algebra checks and odd powers", count, special)


def period_strikes():
    # Scan just the first half of each trace cycle, then reflect the hits.
    hits = {u: [] for u in MULTIPLIERS}
    stats = Counter()
    for p in PRIMES:
        inv = pow(6, -1, p)
        factor = (p+5)//2 % p
        a, b = 2, factor
        contacts = []
        for j in range(p//2+1):
            first = (-(a+3)*inv) % p
            if first < len(MULTIPLIERS):
                for i in range(first, len(MULTIPLIERS), p):
                    contacts.append((3+6*i, j))
            if a == p-2:
                period = 2*j
                break
            if a == b:
                period = 2*j+1
                break
            a, b = b, (factor*b-a) % p
        else:
            raise AssertionError("missing trace midpoint")
        assert pow(2, period, p) == 1 and (p-1) % period == 0
        stats["primes"] += 1
        stats["non-generator"] += period < p-1
        stats["phases"] += j+1
        for u, residue in contacts:
            t = pow(2, residue, p)
            assert (t*t+u*t+1) % p == 0
            classes = {residue, -residue % period}
            stats["repeated"] += len(classes) == 1
            stats["classes"] += len(classes)
            for s in classes:
                hits[u].append((period, s))
    print("wheel details", dict(stats))
    return hits


def order_strikes():
    # Strip the existing wheel first. Any new contact still has a proper divisor.
    wheel = prod(PRIMES)
    result = {u: [] for u in MULTIPLIERS}
    for d in range(1, 193):
        odd = (1 << d)-1
        while (shared := gcd(odd, wheel)) > 1:
            odd //= shared
        if odd == 1:
            continue
        for j in range(d//2+1):
            x = 1 << j
            for u in MULTIPLIERS:
                divisor = gcd(x*x+u*x+1, odd)
                if divisor > 1:
                    for residue in {j, -j % d}:
                        t = pow(2, residue, divisor)
                        assert (t*t+u*t+1) % divisor == 0
                        result[u].append((d, residue, divisor))
    for s in (18, 48):
        assert (66, s, 20857) in result[51]
    print("order contacts", sum(map(len, result.values())))
    return result


def clear(live, period, residue):
    start = (residue-R) % period
    if start < len(live):
        live[start::period] = bytes(1+(len(live)-1-start)//period)


def direct(r, u, wheel, period_moduli):
    t = pow(2, r, wheel)
    if gcd(t*t+u*t+1, wheel) > 1 or (u == 123 and r % 5 == 0):
        return False
    return all(gcd((1 << (2*(r % d)))+(u << (r % d))+1, m) == 1
               for d, m in period_moduli)


def census(n, hits, orders):
    rows = widths(n)
    histogram = [0]*POSITIONS
    totals = Counter()
    extras = []
    wheel = prod(PRIMES)
    all_orders = [(d, (1 << d)-1) for d in range(1, 193)]
    for u, width in rows.items():
        live = bytearray([1])*width
        totals["raw"] += width
        if u == 123:
            clear(live, 5, 0)
        totals["algebra"] += live.count(1)
        for period, j in hits[u]:
            clear(live, period, j)
        normal = live.count(1)
        totals["TF14"] += normal
        for d, j, _ in orders[u]:
            if d <= 128:
                clear(live, d, j)
        first = live.count(1)
        totals["orders128"] += first
        for d, j, _ in orders[u]:
            if d > 128:
                clear(live, d, j)
        last = live.count(1)
        totals["orders192"] += last
        if normal != last:
            extras.append((u, normal-first, first-last))
        for index in (0, 1, width//3, width//2, width-2, width-1):
            assert bool(live[index]) == direct(R+index, u, wheel, all_orders)
            totals["independent"] += 1
        for start in range(0, width, BAND):
            histogram[start//BAND] += live.count(1, start, start+BAND)
    assert sum(histogram) == totals["orders192"]
    naive = totals["algebra"]*prod(1-1/p for p in PRIMES)
    print("census", n, dict(totals), "uniform", f"{naive:.4f}",
          "observed/uniform", f"{totals['TF14']/naive:.8f}")
    print("extra unique hits by u", extras)
    return histogram, totals

def budget(n, histogram, totals, upper, multiplier):
    target = D(".497998")
    numerator = D(".577215664901532860606512090082402431").exp()*14*multiplier
    failure = D(1)
    squares = tests = 0
    crossing = False
    for j, count in enumerate(histogram):
        if count == 0:
            continue
        r = R+j*BAND+(BAND-1 if upper else 0)
        miss = 1-numerator/(2*r+1)
        if failure*miss**count <= target:
            count = ceil((target/failure).ln()/miss.ln())
            before = 1-failure*miss**(count-1)-D(".002002")
            crossing = True
        failure *= miss**count
        tests += count
        squares += (2*r-1)*count
        if crossing:
            break
    score = 1-failure-D(".002002")
    if crossing:
        assert before < D(".5") <= score
    # Common selected labels and square count for all three layouts.
    fixed = D(75*86400+1000)+D(totals["raw"])/1000
    fixed += D(8*(totals["raw"]+tests))/320_000_000_000
    fixed += D("1.018")*tests+D("1.027")
    squares += 2*r-1
    def years(width):
        return (fixed+D(squares)*PRICE*width/(9*2**20*92))/YEAR
    actual = years(2*n*128)
    control = years((33 << 18)*128)
    larger = years((10 << 20)*128)
    anchor = years((9 << 20)*92)
    print("price", n, "upper" if upper else "lower", multiplier, tests, r,
          f"{before:.12f}" if crossing else "all", f"{score:.12f}",
          *(f"{v:.5f}" for v in (actual, control, larger, anchor,
                                  100*(1-actual/control), control/actual)))
    return tests, score


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 48
        start = process_time()
        algebra()
        hits = period_strikes()
        middle = process_time()
        orders = order_strikes()
        for half in GEOMETRIES:
            frame, counts = census(half, hits, orders)
            for factor in (D(".5"), D(1), D(2)):
                budget(half, frame, counts, True, factor)
                if factor == 1:
                    budget(half, frame, counts, False, factor)
        print("CPU wheel, other", f"{middle-start:.4f}", f"{process_time()-middle:.4f}")
