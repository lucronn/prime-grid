"""Post-overlap parity, translated cells and rounded-root controls."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb, gcd, isqrt, log, log2
from random import Random

from prime_norm_window_load import K_BITS, R, dyadic, positions
from prime_norm_window_origins import insert, interval
from prime_norm_window_zero import submasks, xor_sum


def even_mask(bits):
    return sum(1 << i for i in range(0, bits, 2))


def witness(bits, delta):
    even = even_mask(bits)
    kappa = even | delta
    eligible = sum(1 << i for i in range(0, bits-1, 4) if (delta >> i) & 3 == 1)
    return kappa, even, eligible


def exposed():
    stats = Counter()
    for bits in (3, 5, 7, 9, 11):
        width = 1 << bits
        even = even_mask(bits)
        squares = {5*u*u % width for u in range(width)}
        origins = defaultdict(set)
        for delta in range(width):
            kappa, j0, eligible = witness(bits, delta)
            assert not (delta & ~kappa)
            for missing in submasks(eligible):
                j = j0 ^ missing
                assert kappa ^ delta == (kappa ^ delta) & j
                origins[kappa].add(j)
                stats["witnesses"] += 1
        for kappa, masks in origins.items():
            possible = [(kappa+t) % width for t in squares]
            for j in masks:
                assert [s for s in possible if j & ~s == 0] == [kappa]
                stats["isolations"] += 1
                stats["wrong origins"] += not any(j & ~((s+1) % width) == 0 for s in possible)
        kappa = dyadic(-4, 3, width)
        assert kappa == even-1
        b1 = bits//2
        counts = Counter()
        for missing in submasks(kappa):
            j = kappa ^ missing
            isolated = sum(j & ~((kappa+t) % width) == 0 for t in squares) == 1
            if missing & ((1 << 2) | (1 << (bits-1))):
                assert not isolated
            elif missing & (missing >> 2):
                assert not isolated
                stats["adjacent failures"] += 1
            else:
                assert isolated
                counts[missing.bit_count()] += 1
        if b1 >= 2:
            for z in range(b1//2+1):
                assert counts[z] == comb(b1-1-z, z)
            stats["path counts"] += 1
    assert stats["adjacent failures"] and stats["wrong origins"]
    print("isolation", dict(stats))


def power(exponent):
    row = 1
    while exponent:
        low = exponent & -exponent
        row ^= row << low
        exponent ^= low
    return row


def section_product(left, right, order, width):
    left &= (1 << (order+1))-1
    aligned = int(format(left, f"0{order+1}b")[::-1], 2) & right
    size = width
    while size <= order:
        size *= 2
    while size > width:
        size //= 2
        aligned = (aligned >> size) ^ (aligned & ((1 << size)-1))
    return aligned


def clipped():
    stats = Counter()
    for bits in (3, 5, 7):
        width = 1 << bits
        modulus = 1 << (bits//2+1)
        odd, n, period = 75, 4, 512*width
        order = period-1-(n-1)*width
        target = period//2
        while (72*(target+period)+17) % 25 != 5:
            target += 1
        for band in range(3):
            t = target+25*band
            xs, vs, pairs, wraps, inv = positions(period, width, n, odd, t)
            assert not wraps
            singular = Counter()
            for x, v, left, right, offset in pairs:
                if (9*v-1) % modulus == 0:
                    singular[-offset//odd % width] += 1
            for first, second in combinations(pairs[:160], 2):
                x, v, _, right, offset = first
                y, u, _, other, offset2 = second
                change = (offset2-offset)//odd
                eta = (-offset2//odd % width)-(-offset//odd % width)
                zeta = inv*(right-other) % width
                dp = (4*y+1)**2-(4*x+1)**2
                dq = (9*u-1)**2-(9*v-1)**2
                assert (change+eta) % width == 0 and (dq+9*odd*zeta) % width == 0
                assert 9*dp+8*dq == 72*odd*change
                stats["translations"] += 1
                stats["axis"] += not (dp and dq)
            stats["singular"] += sum(singular.values())
            origins = {dyadic(-4, 3, width), width-1}
            origins.update(witness(bits, delta)[0] for delta in singular)
            for kappa in origins:
                sigma = (kappa-dyadic(inv, 9, width)) % width
                lrow = xor_sum(power((-1+inv*(t-left)-sigma) % period) for _, left in xs)
                right_by_class = [0, 0]
                for v, right in vs:
                    right_by_class[(9*v-1) % modulus == 0] ^= power((sigma-inv*right) % period)
                totals = []
                for omit in (False, True):
                    rrow = right_by_class[0] ^ (0 if omit else right_by_class[1])
                    direct = section_product(lrow, rrow, order, width)
                    physical = 0
                    for x, v, left, right, offset in pairs:
                        if omit and (9*v-1) % modulus == 0:
                            continue
                        s = (sigma-inv*right) % width
                        physical ^= interval(s, -offset//odd % width)
                    assert direct == physical
                    truth = sum(offset % (width*odd) == 0 for x, v, _, _, offset in pairs
                                if not omit or (9*v-1) % modulus)
                    assert direct.bit_count() % 2 == truth % 2
                    totals.append(direct)
                    stats["sections"] += width
                assert (totals[0] ^ totals[1]).bit_count() % 2 == singular[0] % 2
                stats["changed"] += (totals[0] ^ totals[1]).bit_count()
                for delta in singular:
                    chosen, j0, eligible = witness(bits, delta)
                    if chosen != kappa:
                        continue
                    for missing in submasks(eligible):
                        j = j0 ^ missing
                        count = sum(c for d, c in singular.items()
                                    if d & ~kappa == 0 and missing & ~d == 0
                                    and (kappa ^ d) & ~j == 0)
                        assert (totals[0] >> j) & 1 == count % 2
                        assert not (totals[1] >> j) & 1
                        stats["multiple"] += count > 1
                        stats["private"] += count == 1
    assert stats["private"] and stats["multiple"]
    print("clips", dict(stats))


def factorization(n):
    out = {}
    p = 2
    while p*p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0)+1
            n //= p
        p += 1
    if n > 1:
        out[n] = 1
    return out


def divisors(n):
    values = [1]
    for p, exponent in factorization(n).items():
        values = [d*p**i for i in range(exponent+1) for d in values]
    return values


def short_divisors():
    stats = Counter()
    for cutoff in (4, 8, 16, 32):
        for n in range(1, min(2500, cutoff**5)):
            factors = factorization(n)
            bins = [1]
            for p, e in factors.items():
                if p <= 3 or p > cutoff:
                    continue
                for _ in range(e):
                    if bins[-1]*p > cutoff:
                        bins.append(1)
                    bins[-1] *= p
            assert len(bins) <= 9
            relevant = {p: e for p, e in factors.items() if p > 3}
            tau = 1
            for e in relevant.values():
                tau *= e+1
            assert tau <= 16*max(len(divisors(d)) for d in bins)**9
            stats["packing"] += 1
    for d in (5, 7, 11, 13, 25, 35, 49, 125):
        counts = Counter((a*a-b*b) % d for a in range(d) for b in range(d))
        for c in range(d):
            assert counts[c] <= d*len(divisors(d))
            stats["differences"] += 1
    for n in range(1, 1025):
        ds = divisors(n)
        for a, b in combinations(ds, 2):
            weighted = sum(log2(p)*abs(factorization(a).get(p, 0)-factorization(b).get(p, 0))
                           for p in factorization(n))
            assert abs(weighted-log2(a*b/gcd(a, b)**2)) < 1e-8
            stats["distances"] += 1
    assert 16 % 16 == 32 % 16 and 32//gcd(16, 32) < 16
    print("divisors", dict(stats))


def spectral():
    stats = Counter()
    for d in range(1, 128):
        freq = Counter((2*y*y) % d for y in range(d))
        for x in range(1, 65):
            assert freq[-9*x*x % d] <= 4*(1 << len(factorization(d)))*gcd(3*x, d)
            stats["roots"] += 1
    for step in (2, 4, 8, 16, 32):
        for size in (4, 8, 16, 32, 64):
            freq = Counter(9*(step*u)**2+2*v*v for u in range(1, 2*size//step+1)
                           for v in range(-2*size, 2*size+1))
            for m, count in freq.items():
                assert count <= 2*len(divisors(m))
                stats["radii"] += 1
            assert sum(v*v for v in freq.values()) <= sum(2*len(divisors(m))*v for m, v in freq.items())
            stats["shells"] += 1
    print("spectral", dict(stats))



def batch_rank():
    stats = Counter()
    rng = Random(268)
    for _ in range(150):
        labels = [tuple(rng.choices(range(3), k=10)) for _ in range(6)]
        def mask(label, i):
            return sum(1 << p for p, t in enumerate(label) if t == i)
        def vector(label):
            return interval(mask(label, 1) | mask(label, 2), mask(label, 2))
        for first, second in combinations(labels, 2):
            v, w = vector(first), vector(second)
            common = (v & w).bit_count()
            if not common:
                continue
            distance = sum(x != y for x, y in zip(first, second))
            assert common**2 * 2**distance == v.bit_count()*w.bit_count()
            stats["overlaps"] += 1
        left = [vector(row[:5]) for row in labels]
        right = [vector(row[5:]) for row in labels]
        def rank(rows):
            pivots = {}
            return sum(insert(pivots, v) for v in rows)
        flat = [xor_sum(v for v, w in zip(left, right) if (w >> i) & 1) for i in range(32)]
        if rank(left) == rank(right) == len(labels):
            assert rank(flat) == len(labels)
            stats["full"] += 1
        else:
            stats["dependent"] += 1
    assert interval(0, 0) ^ interval(1, 0) == interval(1, 1)
    assert stats["full"] and stats["dependent"]
    print("batches", dict(stats))


def rounding():
    scale, length = 1 << 47, 1 << 9
    target = (scale**2-17+71)//72+17
    first = scale//128
    count = first//length
    precision = 1 << 55
    stats = Counter()
    def root(j):
        v = first+j*length
        value = 1+8*(target-9*v*v+2*v)
        return (isqrt(value*precision**2)-precision)//4
    def slope(j):
        return root(j)-root(j+1)
    for grid in (4, 8, 16, 32, 64):
        for level in range(230, 445, 19):
            low, high = 0, count-1
            threshold = level*precision+precision//(4*grid)
            assert slope(low) < threshold < slope(high)
            while low+1 < high:
                mid = (low+high)//2
                if slope(mid) < threshold:
                    low = mid
                else:
                    high = mid
            assert slope(high+8*grid) < level*precision+precision//(2*grid)
            hits = {root(j)*grid//precision % grid for j in range(high, high+8*grid+1)}
            assert len(hits) == grid
            stats["crossings"] += 1
            low, high = 0, count-1
            while low+1 < high:
                mid = (low+high)//2
                if slope(mid) < level*precision:
                    low = mid
                else:
                    high = mid
            wrong = {root(j)*grid//precision % grid for j in range(high, high+8*grid+1)}
            stats["misses"] += len(wrong) < grid
    assert stats["misses"] > 0
    for degree in range(1, 6):
        for coefficients in product((-1, 0, 1), repeat=degree):
            poly = list(coefficients)+[1]
            def values(x, d):
                return sum(c*comb(i, d)*x**(i-d) for i, c in enumerate(poly) if i >= d)
            bad = 0
            for v in range(-4, 4):
                if any(values(v, d)*values(v+1, d) <= 0 for d in range(degree+1)):
                    bad += 1
                    continue
                assert all(values(v+i/8, 0)*values(v, 0) > 0 for i in range(9))
                stats["safe cells"] += 1
            assert bad <= degree*(degree+1)
    print("rounding", dict(stats))


def entropy(t):
    return -t*log2(t)-(1-t)*log2(1-t)


def estimates():
    k, half = K_BITS, K_BITS//2
    positions_log = log2(24*4*32768*.9999847)
    word_bits, start_bits = R-k+1, 221229684
    assert 5*word_bits > 2*R-2*(half+1)
    assert log2(1+word_bits*log(2)) < 26
    pair = 2*word_bits+65+1024*26+39+k-start_bits
    same_q = R-half+12+39+k-start_bits
    assert max(pair, same_q) < 260000
    assert 2*(k-2)-(2*R+2)/8 > .52*(2*R+2)
    print("pair logs relative to 1/A", pair, same_q)
    z = 11700000
    length = half-1-z
    runs = length*entropy(z/length)-log2(length+1)
    assert runs+positions_log-z-2 > 24913590
    print("odd support log", runs+positions_log-z-2)
    eligible = (half+1)//2
    loss = 2*(.25-6000000/eligible)**2*eligible/log(2)
    assert loss > 88000
    assert 2*(.5-12000000/(eligible-1))**2*(eligible-1)/log(2) > 300000
    print("atypical log", -loss)
    odd_bits = 49116055
    bbits = half+1
    log_m = odd_bits+bbits
    bulk = log_m/2+2063687+41000
    axis = 2*2063687+(R+bbits)/2 + 15+half-R+7284+200
    assert max(axis, bulk) < 54400000
    print("rms logs", bulk, axis)
    for distance in (3100000, 9000000):
        upper = distance+2*k*entropy(distance/(2*k))+234100+512
        print("near-pair logs", distance, upper)
        assert upper < (26867323 if distance < 4e6 else 63541000)
        assert (2*62000+1)*log(2) < distance/32
    for budget in (.5, .50001):
        depth = 1
        while .500027405556-7340032*2**(-depth) <= budget:
            depth += 1
        print("omit", budget, depth, .500027405556-7340032*2**(-depth))
    for library, degree in ((0, 2**25), (67, 2**18)):
        log_q = 6+library+2*log2(degree+1)
        log_m = 68392615+log2(18)
        loss = 2*(degree+1) if library == 0 else (5+library)*degree
        log_h = 22+R-log_m+loss
        single = 9+library+R-log_m+(log_h-R)/2
        other = 7+library+(R-log_m)/2+log_h/4
        exception = 29311174+library+log_q+log2(2*degree+1)+35
        print("library", library, log_q, single, other, exception, 97703782-max(single, other, exception)-2)


if __name__ == "__main__":
    exposed()
    clipped()
    short_divisors()
    spectral()
    batch_rank()
    rounding()
    estimates()
