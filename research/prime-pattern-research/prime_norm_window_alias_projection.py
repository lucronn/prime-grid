"""Project the live signed conic, then count all extra cyclic matches."""

from collections import Counter, defaultdict
from cmath import exp, pi
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, isqrt, prod


def left(i):
    return 2*i*i+i


def right(i):
    return 9*i*i-2*i


def squares(p):
    return {i*i % p for i in range(p)}


def residue_count(p, shift):
    if shift % p == 0:
        return p
    return (p+1)//2 if pow(shift, (p-1)//2, p) == 1 else (p-1)//2


def local():
    stats = Counter()
    for p in range(5, 114, 2):
        if any(p % j == 0 for j in range(2, isqrt(p)+1)):
            continue
        a = [9*(4*x+1)**2 % p for x in range(p)]
        c = [8*(9*v-1)**2 % p for v in range(p)]
        aa, cc = set(a), set(c)
        for shift in range(p):
            xhits = sum((x-shift) % p in aa for x in a)
            vhits = sum((v-shift) % p in cc for v in c)
            assert xhits == residue_count(p, shift*pow(9, -1, p))
            assert vhits == residue_count(p, shift*pow(8, -1, p))
            stats["axes"] += 2
            if shift and p % 8 in (3, 5):
                assert 4*xhits*vhits == p*p-1
            if p <= 31:
                total = 0
                for x, v in product(a, c):
                    target = (x+v-shift) % p
                    keep = (target-v) % p in aa and (target-x) % p in cc
                    total += keep
                    stats["wrong sign"] += keep != ((x+shift) % p in aa and (v+shift) % p in cc)
                assert total == xhits*vhits
                stats["pairs"] += p*p
        for target in range(1, p):
            for side, other in ((a, cc), (c, aa)):
                size = sum((target-val) % p in other for val in side)
                assert size >= (p-1)//2
                stats["true axes"] += 1
    print("local", dict(stats))


def tile_counts():
    stats = Counter()
    for primes, step in (((5, 7), 8), ((5, 11), 4)):
        modulus = prod(primes)
        period = 64
        square = {i*i % modulus for i in range(modulus)}
        horizontal = [((4*x+1)**2) % modulus for x in range(step*modulus)]
        vertical = [((9*v-1)**2) % modulus for v in range(step*modulus)]
        for h in (-55, -7, -1, 0, 1, 5, 11, 35):
            delta = 72*period*h
            xs = [x for x, a in enumerate(horizontal)
                  if (a-delta*pow(9, -1, modulus)) % modulus in square]
            vs = [i for i, c in enumerate(vertical)
                  if (c-delta*pow(8, -1, modulus)) % modulus in square]
            direct = sum((left(x)+right(v)-3) % step == 0 for x, v in product(xs, vs))
            formula = step*prod(residue_count(p, delta*pow(e, -1, p))
                                for p in primes for e in (8, 9))
            assert direct == formula
            stats["tiles"] += 1
            stats["points"] += direct
    for primes in ((5, 7), (5, 7, 11, 13)):
        for base, height in product((2, 4), (1, 12, 385, 8191)):
            observed = sum(base**sum(h % p == 0 for p in primes)
                           for h in range(1, height+1))
            exact = sum((base-1)**k*(height//prod(divs))
                        for k in range(len(primes)+1) for divs in combinations(primes, k))
            assert observed == exact
            assert exact <= height*prod(1+Q(base-1, p) for p in primes)
            stats["divisor sums"] += 1
    print("CRT", dict(stats))


def clipped(fn, limit):
    return [(i, fn(i)) for i in range(-isqrt(limit), isqrt(limit)+1) if fn(i) < limit]


def cyclic():
    """Two evaluations: project before folding, or reconstruct a start from each pair."""
    stats = Counter()
    for primes, step in (((5, 7), 4), ((5, 11), 2), ((5, 7, 11), 2)):
        w = prod(primes)
        t0 = 7
        clip = t0+3*step*w
        horiz, vert = clipped(left, clip), clipped(right, clip)
        squares_w = {i*i % w for i in range(w)}
        xvalues = [(f, 9*(4*x+1)**2 % w) for x, f in horiz]
        vvalues = [(b, 8*(9*v-1)**2 % w) for v, b in vert]
        aa = {9*z % w for z in squares_w}
        bb = {8*z % w for z in squares_w}
        raw = Counter(f+b for _, f in horiz for _, b in vert)
        for period in (32, 128, 512):
            starts = defaultdict(list)
            observed = Counter()
            unsieved = Counter()
            for s, n in raw.items():
                unsieved[s % period] += n
            for y in range(w):
                base = t0+step*y
                norm = 72*base+17
                if gcd(norm, w) > 1:
                    continue
                xf = [f for f, a in xvalues if (norm-a) % w in bb]
                vf = [b for b, c in vvalues if (norm-c) % w in aa]
                one = Counter((f+b) % period for f in xf for _, b in vert)
                both = Counter((f+b) % period for f in xf for b in vf)
                no_zero = Counter((f+b) % period for f, a in xvalues
                                  if (norm-a) % w in bb and gcd(norm-a, w) == 1
                                  for b in vf)
                for high, rank in product(range(2), repeat=2):
                    t = base+step*w*(high+rank)
                    starts[t % period].append((t, high, rank))
                    truth = raw[t]
                    folded = both[t % period]
                    assert truth <= folded <= one[t % period] <= unsieved[t % period]
                    observed[t, high, rank] = folded-truth
                    stats["ranks"] += 1
                    stats["true"] += truth
                    stats["before"] += unsieved[t % period]-truth
                    stats["one"] += one[t % period]-truth
                    stats["both"] += folded-truth
                    stats["parity"] += (folded-truth) % 2
                    stats["zero required"] += no_zero[t % period] < truth
            predicted = Counter()
            for (f, a), (b, c) in product(xvalues, vvalues):
                for t, high, rank in starts[(f+b) % period]:
                    h = (f+b-t)//period
                    if not h:
                        continue
                    delta = h*period*72
                    if (a-delta) % w in aa and (c-delta) % w in bb:
                        predicted[t, high, rank] += 1
                        stats["negative"] += h < 0
                        stats["singular"] += gcd(72*(f+b)+17, w) > 1
            assert +observed == predicted
    print("folded", dict(stats))
    assert stats["before"] > stats["one"] > stats["both"] > 0
    assert min(stats[k] for k in ("parity", "zero required", "negative", "singular")) > 0

def layer_tests():
    stats = Counter()
    for bits in range(4, 15):
        a = 1 << bits
        inverse = {left(i) % a: i for i in range(a)}
        assert len(inverse) == a
        for offset in (0, 11):
            fibres = defaultdict(Counter)
            for v in range(a):
                u = 9*v-1
                k = (u & -u).bit_length()-1
                if 2*k+3 <= bits:
                    fibres[k][inverse[(offset-right(v)) % a]] += 1
            for k, table in fibres.items():
                assert sum(table.values()) == a >> (k+1)
                assert set(table.values()) == {1 << (k+2)}
                stats["point counts"] += sum(table.values())
                stats["four roots"] += len(table)
    print("layers", dict(stats))


def fourier():
    stats = Counter()
    for p in (5, 7, 11, 13, 17, 19, 23, 29):
        qr = squares(p)
        for delta in range(1, p):
            mask = [x for x in range(p) if (x*x-delta) % p in qr]
            for j in range(1, p):
                value = sum(exp(2j*pi*j*x/p) for x in mask)
                assert abs(value) <= p**.5+1+1e-10
                stats["frequencies"] += 1
    for primes in ((5,), (5, 7), (7, 11)):
        w = prod(primes)
        for step, length in product((4, 16, 128), (1, 5, 19, 151)):
            for divisor in (d for d in range(2, w+1) if w % d == 0):
                sums = [sum(exp(2j*pi*j*step*i/divisor) for i in range(length))
                        for j in range(1, divisor)]
                rest = length % divisor
                assert abs(sum(abs(z)**2 for z in sums)-rest*(divisor-rest)) < 1e-7
                stats["geometric"] += 1
            for shift in (1, 2, -1):
                residues = {x*x % w for x in range(w)}
                mask = [(x*x-shift) % w in residues for x in range(w)]
                mean = Q(sum(mask), w)
                count = [sum(mask[(v+step*i) % w] for i in range(length)) for v in range(w)]
                centered = [(n-length*mean)**2 for n in count]
                actual = sum(centered[(v-step//2) % w] for v in range(step))
                assert actual <= ((step+w-1)//w)*sum(centered)
                # A rational upper bound for (1+1/sqrt(p))^2.
                factors = [(1+Q(1, isqrt(p)))**2 + Q(residue_count(p, shift), p)**2
                           for p in primes]
                assert sum(centered) <= w*length*prod(factors)
                stats["variance"] += 1
    print("Fourier", dict(stats))


def signed_weight(n):
    """Minimum count of signed dyadic lengths with the given displacement."""
    terms = 0
    while n:
        if n % 2:
            n -= 1 if n % 4 == 1 else -1
            terms += 1
        n //= 2
    return terms


def length_checks():
    for bits in range(2, 10):
        modulus = 1 << bits
        distance = {0: 0}
        queue = [0]
        for at in queue:
            for k in range(bits):
                for sign in (-1, 1):
                    jump = (at+sign*2**k) % modulus
                    if jump not in distance:
                        queue.append(jump)
                        distance[jump] = distance[at]+1
        for d in range(1+modulus//2):
            assert distance[d] == signed_weight(d)
    print("signed circle distances", sum(1+2**i for i in range(1, 9)))


def block_work(widths, length, charge, cheaper):
    """Cost of this block's parity, then worst cost to reach a single rank."""
    whole = sum(map(charge, widths))
    if len(widths) == 1:
        return whole, length.bit_length()-1
    left_half, right_half = [], []
    offset = length//2
    for width in widths:
        take = min(width, offset)
        if take:
            left_half.append(take)
        if take < width:
            right_half.append(width-take)
        offset -= take
    lc, ld = block_work(left_half, length//2, charge, cheaper)
    rc, rd = block_work(right_half, length//2, charge, cheaper)
    return whole, (min(lc, rc) if cheaper else lc)+max(ld, rd)


def schedule(path, charge, cheaper):
    lower = Q(14288242377, 10**17)
    upper = Q(14288242912, 10**17)
    pair = Q("12.00009761")
    total = prefix = worst = 0
    failure = Q(1)
    for i, starts in enumerate(path):
        width = 1 << (22-min(i, len(path)-2))
        base, extra = divmod(width, starts)
        sizes = [base+int(j < extra) for j in range(starts)]
        assert max(sizes) <= 2**18 and sum(sizes) == width
        total += width
        odd = Q(0)
        for n in sizes:
            credit = Q(".999999")*n*lower-pair*n*(n-1)*lower**2
            odd = odd*(1-credit)+(1-odd)*credit
        failure *= 1-odd
        parity, descent = block_work(sizes, width, charge, cheaper)
        if i+1 < len(path):
            prefix += parity
        worst = max(worst, prefix+descent)
    assert total == 2**23
    net = 1-failure-Q(".002002")-upper-sum(Q(1, 2**j) for j in (60, 80, 260))
    return net, worst


def prices():
    square = 332192807*Q(".0066899224")
    primary = square+Q(".002")*110880916+1
    replay = square+Q(".003")*110880916+1
    available = Q("290.25")*86400-primary-1-replay-2**23*Q(".0010003")
    print("powers and budget", float(primary), float(replay), float(available))
    for path, expected in (((19, 11, 6, 3, 3), 500934997585),
                           ((22, 12, 7, 3, 2, 1, 1), 519353601356),
                           ((32, 16, 8, 4, 2, 1, 1), 548158485524)):
        counts = []
        for charge in (int.bit_count, signed_weight):
            for cheaper in (False, True):
                net, cost = schedule(path, charge, cheaper)
                assert net*10**12//1 == expected
                counts.append(cost)
        left_over = available-sum(path)*4700
        print("starts, net, work, seconds per best term", sum(path), float(net),
              counts, float(left_over/min(counts)))


def dyadic_path(block):
    """Bisect occupied Kraft slots, ignoring empty children, count whole-start terms."""
    if len(block) == 1:
        return block[0].bit_length()-1
    split = 1 << ((sum(block)-1).bit_length()-1)
    used = 0
    index = 0
    while used < split:
        used += block[index]
        index += 1
    assert used == split
    return min(index, len(block)-index)+max(dyadic_path(block[:index]),
                                           dyadic_path(block[index:]))


def dyadic_choices():
    lower = Q(14288242377, 10**17)
    upper = Q(14288242912, 10**17)

    def bias(n):
        return 1-2*n*lower*(Q(".999999")-Q("12.00009761")*(n-1)*lower)

    small, large = 2**17, 2**18
    assert 0 < bias(large) < bias(small) < 1
    states = {0: (Q(1), [])}
    for cap in (32, 16, 8, 4, 2, 1, 1):
        updated = {}
        for count in range(cap+1):
            big = min(count, cap-count)
            block = [large]*big+[small]*(count-big)
            even = (1+bias(large)**big*bias(small)**(count-big))/2
            for before, (miss, path) in states.items():
                total = before+count
                if total not in updated or miss*even < updated[total][0]:
                    updated[total] = miss*even, path+[block]
        states = updated
    best_previous = Q(0)
    for starts, (miss, path) in sorted(states.items()):
        gross = 1-miss-Q(".002002")
        full = gross-upper-sum(Q(1, 2**j) for j in (60, 80, 260))
        if full < Q(1, 2):
            best_previous = max(best_previous, gross)
            continue
        assert best_previous < Q(1, 2)
        print("dyadic first", starts, "earlier ceiling", float(best_previous))
        for size in sorted({starts, 48, 54}):
            if size < starts:
                continue
            miss, path = states[size]
            credit = 1-miss-Q(".002002")-upper-sum(Q(1, 2**j) for j in (60, 80, 260))
            prefix = maximum = 0
            slots = 0
            for i, block in enumerate(path):
                if not block:
                    continue
                slots += sum(block)
                if i != len(path)-1:
                    prefix += len(block)
                maximum = max(maximum, prefix+dyadic_path(block))
                assert (sum(block)-1).bit_length() <= 22-min(i, 5)
            print("dyadic", size, [(b.count(large), b.count(small)) for b in path],
                  slots, float(credit), maximum)
        return
    raise AssertionError("no passing dyadic plan")


def exposed():
    """Single-start parities, with the last start chosen without a gating bit."""
    p_lo = Q(14288242377, 10**17)
    p_hi = Q(14288242912, 10**17)
    factor = Q("12.00009761")
    debit = Q(".002002")+sum(Q(1, 2**k) for k in (59, 80, 259))
    best = None
    upper = p_hi*(Q("1.000001")+Q(1, 2**23))
    for count in (18, 19):
        ceiling = 1-(1-2**18*upper)**count+Q(1, 2**80)
        print("queries, single-start ceiling", count+17, float(ceiling))
        assert (ceiling < Q(1, 2)) == (count == 18)
    for cost in range(1, 55):
        miss = Q(1)
        slots = 0
        first = None
        for depth in range(cost+1):
            n = 1 << min(18, cost-depth)
            failure = 1-Q(".999999")*n*p_lo+factor*n*(n-1)*p_lo**2
            gross = 1-miss*failure
            used = slots+n
            assert used <= 2**24
            net = gross-debit-used*p_hi/2**23
            if net > Q(1, 2) and first is None:
                first = depth+1, used, net
            if depth < cost:
                head = 1 << min(18, cost-depth-1)
                miss *= 1-Q(".999999")*head*p_lo+factor*head*(head-1)*p_lo**2
                slots += head
        if first is not None or cost >= 48:
            print("budget", cost, "full net", float(net), "earliest",
                  (first[0], first[1], float(first[2])) if first else None)
        if first:
            count, used, net = first
            powers = 2*(332192807*Q(".0066899224")+1)+110880916*Q(".005")
            residual = Q("290.25")*86400-powers-1-used*Q(".0010003")-count*4700
            if best is None or residual/cost > best[0]:
                best = residual/cost, cost, count, used, net
    price, cost, count, used, net = best
    print("largest unit allowance", float(price), cost, count, used, float(net))
    stats = Counter()
    for widths in ((4, 4, 2, 2), (4, 2, 1, 1), (2, 2, 2)):
        for word in range(1 << sum(widths)):
            offset = 0
            bits = []
            for n in widths:
                bits.append(((word >> offset) & ((1 << n)-1)).bit_count() % 2)
                offset += n
            if not any(bits):
                continue
            choice = bits.index(1)
            start = sum(widths[:choice])
            size = widths[choice]
            while size > 1:
                size //= 2
                if not ((word >> start) & ((1 << size)-1)).bit_count() % 2:
                    start += size
            assert word >> start & 1
            stats["recovered"] += 1
            stats["even group"] += sum(bits) % 2 == 0
    print("single-start miniature", dict(stats))


def physical():
    r, a, w = 166096404, 110730963, 221461823
    cutoff, slots = 12100000, 23
    m1, m2 = 2063687, 6046252
    odd_bits = 151846106
    assert 2*r-a-w == 22
    assert 49000000+a < r
    assert 2*cutoff+3 < a
    assert (cutoff+9)//10 <= m2-m1
    assert odd_bits-25*((cutoff+9)//10) > a
    assert 5**1000 < 2**2322
    assert 5*(isqrt(105250000)+1)*1000 < 75000*693
    # 1 extra bit for A plus the reduced odd period.
    original = 1000*(1+odd_bits+75000-r)+2322*m2
    assert original < -135899000
    assert 25 >= 2*10
    print("variance exponent upper at k=0", original/1000)
    layers = Q(1, 2)+sum(Q(4, 2**(k+1)) for k in range(1, 11))/(1-Q(4, 1024))
    assert layers < 3 and 4*layers+1 < 13
    assert 2*m2 < cutoff
    assert 13*12**6 < 2**26
    for m, axes, bits in ((m1, 1, 2063523), (m1, 2, 4127210), (m2, 2, 12092340)):
        loss = 22+slots+1+26+bits-axes*m
        assert loss <= -80
        assert 2*r-bits > a+odd_bits+18
        assert 2*r-bits > r+2
        print("primes", m, "axes", axes, "b", bits,
              "period log2", 2*r-bits, "risk exponent", loss)
    assert r-6-odd_bits > 1
    print("explicit horizontal support exceeds 2^", r-6-1-m2-4)


if __name__ == "__main__":
    local()
    tile_counts()
    cyclic()
    layer_tests()
    fourier()
    physical()
    length_checks()
    prices()
    dyadic_choices()
    exposed()
