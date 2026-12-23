"""Exact centered trinomial square bounds and optimistic compact-panel supply."""

from collections import Counter, defaultdict
from itertools import product
from math import ceil, exp, gcd, log, log1p

from flint import fmpz, nmod_poly

from character import jacobi

from prime_norm_window_wheel_mixedsign import prime
from prime_norm_window_wheel_narrowfold import TRIAL, exact_root, old, peak


MIN_BITS = 332_192_808
END_BITS = MIN_BITS + 2**23
COEFFICIENTS = (-3, -1, 1, 3)
SMALL = [p for p in TRIAL if 5 <= p <= 251]
SHAPES = [(d, s) for d in range(3, 13) for s in range(d//2+1, d)]


def fold(row, d, s, c):
    return [row[i+s]-row[(i+s+d) % (2*d)]-c*row[i if i < s else d+i]
            for i in range(d)]


def polynomial(row, d, s, c):
    work = [-c*x for x in row]+[0]*(d-s)
    for i, value in enumerate(row):
        work[i+d-s] -= value
    for i in reversed(range(d, len(work))):
        work[i-d] -= work[i]
        work[i-d+s] -= c*work[i]
    return work[:d]


def cap(n, a, d, s, c, monotone):
    bits, v = divmod(2*a, n)
    cycle = ((n+v) << (bits-1)) if monotone else peak(n, a)
    return (d+s*abs(c))*(cycle+(4*abs(c) << (a//n))+2*c*c)


def sharp(d, s, c):
    # The last inner site of block s-1 for two digits per block.
    edges = defaultdict(list)
    for j, k in product(range(d), repeat=2):
        row = [0]*(2*d)
        row[j+k] = 1
        weight = fold(row, d, s, c)[s-1]
        if weight:
            sign = 1 if weight > 0 else -1
            edges[j].append((d+k, sign))
            edges[d+k].append((j, sign))
    signs = {}
    for start in range(2*d):
        if start in signs:
            continue
        signs[start] = 1
        queue = [start]
        while queue:
            v = queue.pop()
            for w, sign in edges[v]:
                required = signs[v]*sign
                if w not in signs:
                    signs[w] = required
                    queue.append(w)
                assert signs[w] == required
    x = [8*signs[j+side*d] for j in range(d) for side in range(2)]
    raw = old.raw(x, [4*i for i in range(4*d)])
    assert fold(raw[1::2], d, s, c)[s-1] == (d+s*abs(c))*2*8**2


def toy():
    stats = Counter()
    for (d, s), c in product(SHAPES, COEFFICIENTS):
        sharp(d, s, c)
        stats["sharp"] += 1
        for n, fractional in product(range(2, 6), (0, 1)):
            a = 4*n+fractional
            t = 1 << a
            modulus = t**d+c*t**s+1
            e = [(i*a+n-1)//n for i in range(2*d*n+1)]
            bounds = [1 << (e[j+1]-e[j]-1) for j in range(d*n)]
            for alternating, trit in product((False, True), (-1, 0, 1)):
                x = [v-1 if alternating and j % 2 else -v for j, v in enumerate(bounds)]
                value = sum(v << e[j] for j, v in enumerate(x))+trit*t**d
                plain = old.raw(x, e)
                original = x.copy()
                x[0] -= trit
                x[s*n] -= c*trit
                raw = old.raw(x, e)
                answer = 0
                for k in range(n):
                    row = raw[k::n]
                    out = fold(row, d, s, c)
                    assert out == polynomial(row, d, s, c)
                    adjusted = fold(plain[k::n], d, s, c)
                    for i in range(d):
                        cross = (original[(i-d+s)*n+k] if i >= d-s
                                 else -original[(i+s)*n+k])
                        if i >= s:
                            cross -= c*original[i*n+k]
                        adjusted[i] += 2*trit*cross
                    if k == 0:
                        adjusted[0] += c*trit**2
                        adjusted[d-s] -= trit**2
                        adjusted[s] += c*c*trit**2
                    assert adjusted == out
                    assert max(map(abs, fold(plain[k::n], d, s, c))) <= (d+s*abs(c))*peak(n, a)
                    assert max(map(abs, out)) <= cap(n, a, d, s, c, False)
                    answer += sum(v << e[j*n+k] for j, v in enumerate(out))
                    stats["sites"] += d
                assert (answer*t**s-value*value) % modulus == 0
                stats["wrong center"] += (answer*t**(s-1)-value*value) % modulus != 0
                stats["squares"] += 1
                stats["top"] += trit != 0
        for a in range(3, 31//d+1):
            t = 1 << a
            value = t**d+c*t**s+1
            if value % 24 != 17 or value >= 2**30:
                continue
            label = prime(value)
            for base in (3, 6):
                assert (pow(base, (value-1)//2, value) == value-1) == label
            stats["labels"] += 1
            stats["primes"] += label
    print("toy", dict(stats))


def interval(n, d, s, c, capacity):
    start = (MIN_BITS+d-1)//d
    end = (END_BITS+d-1)//d
    lo, hi = start-1, end
    while lo+1 < hi:
        mid = (lo+hi)//2
        if cap(n, mid, d, s, c, True) < capacity:
            lo = mid
        else:
            hi = mid
    if hi > start:
        assert cap(n, hi-1, d, s, c, True) < capacity
    if hi < end:
        assert cap(n, hi, d, s, c, True) >= capacity
    return start, hi


def screened(d, s, c, start, end):
    size = end-start
    flags = bytearray(size)
    for residue in (0, 1):
        t = (-1)**residue
        if (1+t**d+c*t**s) % 3 == 2:
            first = (residue-start) % 2
            flags[first::2] = bytes([1])*((size-first+1)//2)
    raw = flags.count(1)
    if raw == 0:
        return 0, 0
    for p in SMALL:
        period = p-1
        step_d, step_s = pow(2, d, p), pow(2, s, p)
        x = y = 1
        for j in range(period):
            if (1+x+c*y) % p == 0:
                first = (j-start) % period
                flags[first::period] = bytes((size-first+period-1)//period)
            x, y = x*step_d % p, y*step_s % p
    for a in {start, end-1, (start+end)//2}:
        valid = (1+pow(2, d*a, 3)+c*pow(2, s*a, 3)) % 3 == 2
        valid &= all((1+pow(2, d*a, p)+c*pow(2, s*a, p)) % p for p in SMALL)
        assert flags[a-start] == valid
    return raw, flags.count(1)


def supply():
    rate = exp(.5772156649015329)*17/MIN_BITS
    tests = ceil(log(.497998)/log1p(-rate))
    print("TF17 rate and optimistic tests", rate, tests)
    for units in (96, 99, 100, 101):
        width = units << 16
        raw = survivors = 0
        by_degree = Counter()
        for (d, s), c in product(SHAPES, COEFFICIENTS):
            if width % d or gcd(d, s) != 1:
                continue
            start, end = interval(width//d, d, s, c, 2**128)
            if start == end:
                continue
            count, live = screened(d, s, c, start, end)
            raw += count
            survivors += live
            by_degree[d] += live
        chance = max(0., 1-exp(survivors*log1p(-rate))-.002002)
        square_price = .0066899224*width*128/(9*2**20*92)
        seconds = 75*86400+(tests+1)*(1+(MIN_BITS-1)*square_price)
        print("units, raw, TF251, .50 ceiling, floor years, by degree", units, raw,
              survivors, round(chance, 9), round(seconds/31557600, 2), dict(by_degree))


def rescue():
    # Favor all nonzero coefficients and correct the top trit after CRT.
    width = 96 << 16
    counts = Counter()
    for d, s in SHAPES:
        if width % d or gcd(d, s) != 1:
            continue
        n = width//d
        start = (MIN_BITS+d-1)//d
        end = (END_BITS+d-1)//d

        def fits(a, magnitude):
            bits, v = divmod(2*a, n)
            return (d+s*magnitude)*((n+v) << (bits-1)) < 2**128

        magnitude = 1
        while fits(start, magnitude):
            lo, hi = start, end
            while lo+1 < hi:
                mid = (lo+hi)//2
                if fits(mid, magnitude):
                    lo = mid
                else:
                    hi = mid
            for c in (-magnitude, magnitude):
                for parity in (0, 1):
                    t = (-1)**parity
                    if (1+t**d+c*t**s) % 3:
                        first = start+(parity-start) % 2
                        counts[d, s, c] += (hi-first+1)//2
            magnitude += 1
    rate = exp(.5772156649015329)*17/MIN_BITS
    print("96 units expanded", dict(counts), sum(counts.values()),
          1-exp(sum(counts.values())*log1p(-rate))-.002002)


def recover(roots, values, p):
    coeff = [0, 0, 0]
    for j, t in enumerate(roots):
        v, w = roots[j-1], roots[j-2]
        scale = values[j]*pow((t-v)*(t-w), -1, p)
        for i, weight in enumerate((v*w, -v-w, 1)):
            coeff[i] = (coeff[i]+weight*scale) % p
    return coeff


def bilinear(left, right, c):
    row = [0]*6
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            row[i+j] += x*y
    result = fold(row, 3, 2, c)
    assert result == polynomial(row, 3, 2, c)
    return result


def collision():
    cases = 0
    for n in range(2, 66, 2):
        for a in range(3*n, 4*n):
            e = [(j*a+n-1)//n for j in range(n)]
            weights = [1 << (e[j]+e[n-1-j]-e[-1]) for j in range(n)]
            assert weights.count(1) == a % n+gcd(a, n)
            assert weights == weights[::-1] and max(weights) <= 2
            cases += 1
    n = 3 << 20
    a = 110_730_936
    limit = (1 << (a//n-1))-1
    q = (2**31-1)*(2**61-1)
    light = (a % n+gcd(n, a))//2
    heavy = n//2-light
    print("cycles, light and heavy pairs", cases, light, heavy)
    plus, tail = (1, 1, 1), (1, 1, -1)
    alt, both = (1, -1, 1), (1, -1, -1)
    for c in COEFFICIENTS:
        if c == 1:
            pairs = [(plus, tail)]
        elif c == 3:
            pairs = [(alt, alt)]
        else:
            pairs = [(plus, plus), (alt, both)]
        step = [sum(v) for v in zip(*(bilinear(x, y, c) for x, y in pairs))]
        size = max(map(abs, step))
        direction = [v//size for v in step]
        assert step == [size*v for v in direction]
        rows = []
        for target in (q//2, -(q//2+1)):
            remaining = abs(target)
            output = [0, 0, 0]
            orientation = 1 if target > 0 else -1
            for weight, available in ((2, heavy), (1, light-72)):
                groups = available//len(pairs)
                amount = min(remaining//(weight*size*limit), groups*limit)
                full, partial = divmod(amount, limit)
                assert full+bool(partial) <= groups
                remaining -= amount*weight*size*limit
                for i, v in enumerate(step):
                    output[i] += 2*orientation*v*amount*weight*limit
            assert remaining <= 24*limit
            for i, v in enumerate(direction):
                left = (0, 0, 1)
                right = tuple(int(k == i) for k in range(3))
                assert bilinear(left, right, c) == list(right)
                output[i] += 2*orientation*v*remaining
            assert output == [2*v*target for v in direction]
            rows.append(output)
        delta = [x-y for x, y in zip(*rows)]
        assert any(delta) and all(z % (2*q) == 0 for z in delta)
        print("collision c, difference over 2Q", c, [z//(2*q) for z in delta])


def cubic_checks():
    # Newton traces for Y^3+hY+1 with zero trace and norm -1.
    for h in (-1, 0, 1):
        traces = [3, 0, -2*h]
        for j in range(3, 8):
            traces.append(-h*traces[j-2]-traces[j-3])
        assert traces[3] == -3
        print("h and power traces through 7", h, traces)
    assert -6**3+6*5**2+5**3 > 0 and 6**5 > 2*5**5
    assert -3**3-3*4**2+4**3 < 0 and 4**5 > 4*3**5
    stats = Counter()
    for c in (-1, 1):
        for a in range(3, 129):
            t = 1 << a
            n = t**3+c*t**2+1
            if c == 1:
                if a % 2 == 0:
                    assert n % 3 == 0
                    stats["factor 3"] += 1
                    continue
                base = 5
                kind = "5"
            elif a % 2:
                base = 3
                kind = "3"
            elif a % 4 == 0:
                base = t-2
                kind = "T-2"
                assert (base*(t*t+t+2)+5) % n == 0
            elif a % 3 == 2:
                assert n % 7 == 0
                stats["factor 7"] += 1
                continue
            elif a % 3 == 1:
                base = 7
                kind = "7"
            else:
                base = t+3
                kind = "T+3"
                assert (base*(t*t-4*t+12)-35) % n == 0
            stats[kind] += 1
            assert jacobi(base, n) == jacobi(2*base, n) == -1
            if n < 2**64:
                label = bool(fmpz(n).is_prime())
                if n < 2**30:
                    assert label == prime(n)
                    stats["trial"] += 1
                for b in (base, 2*base):
                    assert (pow(b, (n-1)//2, n) == n-1) == label
                stats["checked"] += 1
                stats["prime"] += label
    print("cubic witnesses", dict(stats))


def cubic_fields():
    order = 33 << 33
    n = 33 << 16
    assert order % (2*n) == 0
    start = 2**64//order
    fields = defaultdict(list)
    stats = Counter()
    for j in range(start, start-4096, -1):
        p = j*order-1
        if pow(2, p-1, p) != 1:
            continue
        root = exact_root(p, order, (2, 3, 11))
        assert (2**33-1)**2 > p
        stats["certified"] += 1
        for c in COEFFICIENTS:
            if len(fields[c]) == 2:
                continue
            polynomial_mod = nmod_poly([1, 0, c % p, 1], p)
            values = sorted(int(t) for t, _ in polynomial_mod.roots())
            if len(values) != 3:
                continue
            assert len(set(values)) == 3
            assert all((t**3+c*t*t+1) % p == 0 for t in values)
            fields[c].append((p, root, values))
        if stats["certified"] == 64 or all(len(fields[c]) == 2 for c in COEFFICIENTS):
            break
    for c in COEFFICIENTS:
        if len(fields[c]) != 2:
            print("insufficient cubic fields", c)
            continue
        q = fields[c][0][0]*fields[c][1][0]
        lo, hi = interval(n, 3, 2, c, q)
        raw, live = screened(3, 2, c, lo, hi)
        print("cubic c, fields, interval, eligible, TF251",
              c, [field[0] for field in fields[c]], (lo, hi), raw, live)
        for p, root, roots in fields[c]:
            eta = old.power(root, order//(2*n), p)
            assert old.power(eta, n, p) == (p-1, 0)
            for j in range(6):
                row = [(i+1)*(-1)**(i+j) if i != j else 17 for i in range(6)]
                channels = [sum(x*pow(t, i, p) for i, x in enumerate(row))*pow(t, -2, p) % p
                            for t in roots]
                assert recover(roots, channels, p) == [x % p for x in fold(row, 3, 2, c)]
                stats["recoveries"] += 1
            for t in roots:
                for a in (lo, hi-1) if lo < hi else ():
                    v = t*pow(2, -a, p) % p
                    negative = pow(v, (p-1)//2, p) != 1
                    base = pow(-v if negative else v, pow(n, -1, (p-1)//2), p)
                    h = old.mul((base, 0), eta if negative else old.ONE, p)
                    assert old.power(h, n, p) == (v, 0)
                    stats["twists"] += 1
                for j in range(6):
                    row = [(i+1)*(-1)**(i+j) if i != j else 17 for i in range(6)]
                    coeff = fold(row, 3, 2, c)
                    before = sum(x*pow(t, i, p) for i, x in enumerate(row))
                    after = sum(x*pow(t, i, p) for i, x in enumerate(coeff))
                    assert (after*t*t-before) % p == 0
                    stats["evaluations"] += 1
    print("field controls", dict(stats))


if __name__ == "__main__":
    toy()
    supply()
    rescue()
    cubic_fields()
    cubic_checks()
    collision()
