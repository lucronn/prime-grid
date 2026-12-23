"""Exact arithmetic checks for the two complete middle intervals."""

from collections import Counter
from math import isqrt

from prime_norm_window_phases import reduced, word
from prime_norm_window_ternary import digit_root, square_root


def centered(length):
    return range(-(length//2), length//2+1)


def root(label, y, n):
    modulus = 3**(2*n)
    return square_root(label-3*y*y, 2*n)*pow(2, -1, modulus) % modulus


def site(label, x, n):
    """Positive lift, high root quotient and integral norm defect."""
    U = 3**n
    C = U//3
    y = C+16*x
    w = root(label, y, n)
    i = (-(w+1)//3)*pow(2, -1, C) % C
    r = 6*i+1
    h, residue = divmod(w+r, U)
    assert residue == 0
    defect, residue = divmod(4*r*r+3*y*y-label, 32*U)
    assert residue == 0
    return w, r, h, defect


def trace(exponents, U):
    C = U//3
    return reduced(word((a//C for a in exponents if a % C == 0), 3), 3)


def integer_count(label, center):
    """Search the full integer ellipse with the prescribed free residue."""
    if label <= 0:
        return 0
    limit = isqrt(label//3)
    total = 0
    for y in range(-limit+(center+limit) % 16, limit+1, 16):
        value = label-3*y*y
        z = isqrt(value)
        if z*z == value and z % 4 == 2:
            assert z % 3
            total += 1
    return total


def project(label, n, small, stats):
    U = 3**n
    C = U//3
    Q = U*U
    q = Q//3
    aliases = Counter()
    high = []
    defects = []
    moved = []
    signed = []
    for x in centered(C):
        y = C+16*x
        if small and y > 8*C-5:
            y -= 16*C
        w = root(label, y, n)
        assert 2*w % Q == digit_root(label-3*y*y, 2*n)
        normal = [6*i+1 for i in range(-C, C) if (w+6*i+1) % U == 0]
        assert len(normal) == 2 and normal[1]-normal[0] == 2*U
        center = normal[0]+U
        assert center % 2 == 0 and -U < center < U
        alpha = (w+center)//U
        signed.extend((alpha-1, alpha+1))
        for r in normal:
            delta = 4*r*r+3*y*y-label
            a, rem = divmod(delta, 32*U)
            assert rem == 0
            h = (w+r)//U
            assert (a-r*pow(4, -1, U)*h) % U == 0
            assert (delta % (32*q) == 0) == (h % C == 0)
            if h % C == 0:
                k = delta//(32*q)
                assert 0 <= k <= (2 if small else 3)
                assert h//C % 3 == k % 3
                aliases[k] += 1
            high.append(h)
            moved.append(h+2)
            defects.append(a)
        if not small:
            assert site(label, x, n) == (w, normal[1], alpha+1, defects[-1])
        stats["sites"] += 1
    assert high == signed
    assert aliases[0] == integer_count(label, C)
    result = trace(high, U)
    assert result == trace(defects, U)
    assert result == reduced(word(aliases.elements(), 3), 3)
    if sum(aliases.values()) == aliases[0]:
        assert result == aliases[0] % 2
        stats["clean"] += 1
        stats["lost by absolute trace"] += result
    stats["unguarded mismatch"] += result != aliases[0] % 2
    stats["moved mismatch"] += result != trace(moved, U)
    stats["panels"] += 1
    stats.update({f"k={k}": v for k, v in aliases.items()})
    return result


def geometry():
    for small in (False, True):
        stats = Counter()
        for n in (2, 6):
            U = 3**n
            Q = U*U
            C = U//3
            assert C % 16 == 3
            labels = [31+96*k for k in range(7)] if n == 2 else [
                31+96*(Q*77//960+j) for j in range(64)]
            if n == 6:
                labels.append(4059487)
            for label in labels:
                assert 0 < label < 8*Q
                project(label, n, small, stats)
        print("smaller" if small else "centered", dict(stats))
        assert stats["moved mismatch"] and stats["unguarded mismatch"]
        assert stats["lost by absolute trace"] and stats["k=1"] and stats["k=2"]
        assert small or stats["k=3"]


def labels(n):
    """Preserve the norm residue also at intermediate, nonphysical n."""
    U = 3**n
    C = U//3
    return [4+3*C*C+96*(7*U*U//96+j) for j in (0, 1, 4, 7, 11, 19)]


def reflection():
    stats = Counter()
    for n in range(2, 8):
        U = 3**n
        C = U//3
        Q = U*U
        for label in labels(n):
            sites = {x: site(label, x, n) for x in centered(C)}
            hist = Counter()
            ratios = set()
            slopes = Counter()
            for x, (w, r, h, a) in sites.items():
                v, s, k, b = sites[-x]
                assert s == r and a-b == 2*x
                assert (k-h-8*x*pow(w, -1, U)) % U == 0
                assert (v-w-U*(k-h)) % Q == 0
                assert (k-h) % U or x == 0
                ratios.add((k-h) % C)
                base = root(label, 16*x, n)
                assert (w-base+U*(C+4*x*pow(base, -1, U))) % Q == 0
                hist[a] += 1
                hist[a+(U-r)//2] += 1
                if x % 3:
                    slopes[pow(w, -1, U)] += 1
                stats["reflections"] += 1
            assert len(ratios) == C and len(slopes) == C//3
            assert set(slopes.values()) == {2}
            stats["unit slopes"] += len(slopes)
            for step in (1, 5):
                coefficients = [0]*C
                inv = pow(step, -1, U)
                for a, count in hist.items():
                    j = a*inv % C
                    if count % 2:
                        coefficients[j] ^= reduced(1 << (((a-step*j)//C) % 3), 3)
                for j in range(min(5, C)):
                    moved = label+32*U*step*j
                    raw = []
                    for x, (w, r, h, a) in sites.items():
                        v, s, k, b = site(moved, x, n)
                        assert s == r and a-b == step*j
                        assert (k-h-4*step*j*pow(w, -1, U)) % U == 0
                        raw.extend((k, k-2))
                    assert trace(raw, U) == coefficients[j]
                    assert hist[step*j] == integer_count(moved, C) or moved >= 16*Q
                    stats["slots"] += 1
    print("reflection", dict(stats))


def siblings():
    stats = Counter()
    for n in range(3, 8):
        U = 3**n
        C = U//3
        H = C//3
        for label in labels(n):
            sites = {x: site(label, x, n) for x in centered(C)}
            for k in range(1, n-2):
                modulus = 3**k
                good = 0
                for x in centered(H):
                    w, r, h, a = sites[x]
                    top = ((r-1)//6)//H
                    y = C+16*x
                    slope = 2*y*pow(w, -1, 3*modulus) % (3*modulus)
                    high = [sites[x+j*H][2] % modulus for j in (-1, 0, 1)]
                    predicted = [(h-2*((top+j*slope)//3)) % modulus for j in (-1, 0, 1)]
                    assert high == predicted
                    same = len(set(high)) == 1
                    assert same == (slope == 0 or (slope in (1, 3*modulus-1) and top == 1))
                    if k == 1:
                        assert high == [sites[x+j*H][3] % 3 for j in (-1, 0, 1)]
                    good += same
                    stats["congruences"] += 1
                    stats["nonconstant"] += not same
                assert good*modulus <= H
            for power in range(1, n):
                b = 3**power
                step = C//b
                raw = Counter()
                normalized = Counter()
                for x, (w, r, h, a) in sites.items():
                    for e in (h, h-2):
                        raw[x % step, e % C] += 1
                    for e in (a, a+(U-r)//2):
                        normalized[x % step, e % C] += 1
                for name, bucket in (("raw", raw), ("normalized", normalized)):
                    pairs = sum(t*(t-1)//2 for t in bucket.values())
                    assert pairs < 8*b*b
                    assert sum(t == 1 for t in bucket.values()) >= 2*C-2*pairs
                    stats[name+" pairs"] += pairs
                stats["blocks"] += step
    print("siblings", dict(stats))


def line_tests():
    from math import gcd
    from itertools import combinations

    stats = Counter()
    for n in range(2, 6):
        U = 3**n
        C = U//3
        sites = []
        counts = Counter()
        for x in centered(C):
            for i in range(-C, C):
                norm = 4*(6*i+1)**2+3*(C+16*x)**2
                counts[norm % U] += 1
                sites.append((x, i, norm))
        assert len(counts) == C and set(counts.values()) == {2*C}
        stats["low classes"] += C
        for power in range(1, n):
            b = 3**power
            step = C//b
            buckets = {}
            for x, i, norm in sites:
                key = x % step, norm % (32*U*C)
                buckets.setdefault(key, []).append((x, i))
            lines = Counter()
            for bucket in buckets.values():
                for (x, i), (xp, ip) in combinations(bucket, 2):
                    d, shift = divmod(xp-x, step)
                    delta, rem = divmod(ip-i, step)
                    assert d and not shift and not rem
                    value = delta*(6*i+1+3*delta*step)+2*d*(C+16*x+8*d*step)
                    k, rem = divmod(value, b*C)
                    assert not rem and abs(k) < 30
                    lines[d, delta, k] += 1
            for (d, delta, k), count in lines.items():
                assert (count-1)*max(d, abs(delta)) <= 16*C*gcd(d, delta)
            stats["lines"] += len(lines)
            stats["pairs"] += sum(lines.values())
    print("line controls", dict(stats))


def transforms():
    stats = Counter()
    for n in (2, 3, 4, 5, 6):
        U = 3**n
        C = U//3
        X = centered(C)
        label = labels(n)[1]
        sites = {x: site(label, x, n) for x in X}
        raw = [sites[x][2] for x in X]
        ratio = [sites[-x][2]-sites[x][2] for x in X]
        assert len({e % C for e in ratio}) == C
        def wave(x, shifted):
            w, r, h, a = sites[x]
            if shifted and r > U:
                return (a+(U-r)//2, a+2*U-r)
            return (a, a+(U-r)//2)
        for c in (range(C) if C <= 27 else (0, 1, 3, C-1)):
            raw_count = 0
            normal_count = [0, 0]
            for freq in range(C):
                twist = [3*(c*x*x+freq*x) for x in X]
                raw_count += bool(reduced(word((a+t for a, t in zip(raw, twist)), U), U))
                assert reduced(word((a+t for a, t in zip(ratio, twist)), U), U)
                for shifted in (0, 1):
                    terms = [a+t for x, t in zip(X, twist) for a in wave(x, shifted)]
                    normal_count[shifted] += bool(reduced(word(terms, U), U))
                stats["frequencies"] += 1
            assert raw_count**2 >= C
            assert min(normal_count)*2 >= C+1
            stats["charts"] += 1
        # Removing the nonperiodic linear weight can leave a constant.
        unweighted = [x for x in X]
        assert sum(bool(reduced(word((x-x+3*freq*x for x in unweighted), U), U))
                   for freq in range(C)) == 1
    print("transforms", dict(stats))


def field_rank(rows, U):
    from prime_norm_half_lottery_carries import cyclic_product

    def multiply(a, b):
        return reduced(cyclic_product(a, b, U), U)

    basis = {}
    for row in rows:
        row = [reduced(1 << (e % U), U) for e in row]
        for j, value in enumerate(row):
            if not value:
                continue
            if j not in basis:
                basis[j] = row
                break
            pivot = basis[j]
            for k in range(j, len(row)):
                row[k] = multiply(pivot[j], row[k]) ^ multiply(value, pivot[k])
    return len(basis)


def digit_split():
    stats = Counter()
    for n in (4, 6, 8):
        U = 3**n
        C = U//3
        g = isqrt(U)
        for label in labels(n)[:2]:
            raw, ratio = [], []
            slopes = set()
            for a in centered(g):
                w = root(label, C+16*a, n)
                slope = 16*label*pow(2*w, -3, g) % g
                slopes.add(slope)
                high, diff = [], []
                for b in centered(C//g):
                    x = a+b*g
                    h = site(label, x, n)[2]
                    k = site(label, -x, n)[2]
                    assert (k-h-8*a*pow(w, -1, U)-slope*b*g) % U == 0
                    high.append(h)
                    diff.append(k-h)
                    stats["entries"] += 1
                raw.append(high)
                ratio.append(diff)
            assert len(slopes) == len({a*a % (g//9) for a in range(g)})
            assert 27*len(slopes) >= g
            if n <= 6:
                assert field_rank(ratio, U) == len(slopes)
                assert field_rank(raw, U)**2 >= len(slopes)
                stats["eliminations"] += 2
    print("digit split", dict(stats))



def protected():
    from flint import fmpz

    stats = Counter()
    for n in (2, 6):
        U = 3**n
        C = U//3
        Q = U*U
        q = Q//3
        counts = Counter(4*(6*i+1)**2+3*(C+16*x)**2
                         for i in range(-C, C) for x in centered(C))
        assert max(counts) < 43*Q
        triples = set()
        for v in range(11*Q+(31-11*Q) % 96, 16*Q, 96):
            if (v+32*q) % 25 not in (5, 10, 15, 20) or not fmpz(v).is_prime():
                continue
            assert counts[v] == integer_count(v, C) == 1
            assert counts[v+32*q] == 0
            assert v+96*q > 43*Q and v-64*q < 0
            assert v % (32*q) not in triples
            triples.add(v % (32*q))
            stats["primes"] += 1
    assert stats["primes"] > 1000
    print("protected", dict(stats))


def physical():
    from fractions import Fraction as F
    from flint import arb, ctx

    ctx.prec = 144
    m, n = 166096402, 104795162
    assert pow(3, n-1, 16) == 3
    log2, log3 = arb(2).log(), arb(3).log()
    ratio = (n*log3-m*log2).exp()
    assert ratio > arb("1.0188") and ratio < arb("1.0191")
    for k, p, quotient in ((1, 3041, 385), (2, 5, 4), (3, 5231, 1456)):
        v = -(11 if p == 5 else 172096)*24*pow(2, 332192817, p*p)
        assert p % 3 == 2 and (v+32*k*pow(3, 2*n-1, p*p)) % (p*p) == p*quotient
    assert 1+n*log3 < 2**27
    assert 2**209 < 3**132
    assert 3*3**132 > 4*2**208
    logQ = 2*n*log3
    mean = 1-640*27/(5*840*(logQ+arb(11).log()))
    upper = 2*(logQ+arb(16).log())/(n*log3-arb(160).log())
    assert mean > arb(".999999") and upper < arb("4.000001")
    chance = (mean-arb(1)/256)/(upper-arb(1)/256)-arb(2)**-397
    assert chance > arb(".249") and 1-(1-chance)**15 > arb(".986")
    assert 3*ratio*2**40 > 32*256*(logQ+arb(16).log())
    print("protected mean, upper, fraction", float(mean), float(upper), float(chance))

    slots = 2**22
    marginal = F(".2811038975")/2**21
    false_mark = F("8.4e-9")/2**21
    clean = marginal-slots*false_mark
    beta = F("30.865")/(83048000*F(".69314718"))
    assert F("5.801e-13")/clean < F("5e-6")
    fourth = 24*(1+F(1, 2**700))*slots**3*beta**4/clean
    assert fourth < 1250
    assert all(k*(k-1)*(k-2) >= 1320+362*(k-12) for k in range(60))
    miss = ((arb("5e-6").log()-arb(".57"))/12+arb(".83")/144).exp()
    assert miss < arb(".35")
    print("fourth, pivot loss", float(fourth), float(miss))

    for degree in (32, 64):
        blocks = slots//degree
        passes = 15+blocks.bit_length()-1
        assert passes == (32 if degree == 32 else 31)
        failure = F(blocks-1, 2**degree)
        grouped = F(15*blocks-1, 2**degree)
        assert grouped < F(".001")
        assert F(slots-1+2**(degree//2), 2**degree) < F(".001")
        for price in (0, F(".001")):
            fixed = 75*86400+10800+15*22+4*15*slots*F(".001")
            proof = 553440983*F(".0066899224")+774689161*price
            available = 365*86400-fixed-2*proof-F(".001")*(passes+1)
            print("degree, loss, grouped loss, seconds, seconds per probe", degree,
                  float(failure), float(grouped), float(available), float(available/passes))


# Polynomial bases for the small response fields. The variable is encoded by 2.
MODULI = {4: 0x13, 8: 0x11d, 32: (1 << 32) | 0x8d, 64: (1 << 64) | 0x1b}


def times(a, b, degree=4):
    value = 0
    while b:
        if b & 1:
            value ^= a
        a <<= 1
        if a >> degree:
            a ^= MODULI[degree]
        b >>= 1
    return value


def power(a, n, degree=4):
    value = 1
    while n:
        if n % 2:
            value = times(value, a, degree)
        a = times(a, a, degree)
        n //= 2
    return value


def evaluate(blocks, weight, degree):
    value = 0
    for block in reversed(blocks):
        value = times(value, weight, degree) ^ block
    return value


def locate(blocks, weight, degree):
    """Each query uses the local block index, even after a right descent."""
    start, length = 0, len(blocks)
    value = evaluate(blocks, weight, degree)
    if not value:
        return None
    while length > 1:
        half = length//2
        left = evaluate(blocks[start:start+half], weight, degree)
        right = evaluate(blocks[start+half:start+length], weight, degree)
        assert value == left ^ times(power(weight, half, degree), right, degree)
        if left:
            value, length = left, half
        else:
            start += half
            length -= half
            value = right
        assert value
    assert value == blocks[start]
    return degree*start+(value & -value).bit_length()-1


def field_tests():
    from flint import nmod_poly
    from random import Random

    rng = Random(237)
    stats = Counter()
    for degree, bits in MODULI.items():
        poly = nmod_poly([(bits >> i) & 1 for i in range(degree+1)], 2)
        unit, factors = poly.factor()
        assert unit == 1 and factors == [(poly, 1)]
        assert power(2, 2**degree, degree) == 2
        assert power(2, 2**(degree//2), degree) != 2
        for _ in range(24):
            blocks = [rng.getrandbits(degree) if rng.randrange(6) == 0 else 0
                      for _ in range(15*8)]
            weight = rng.getrandbits(degree)
            pos = locate(blocks, weight, degree)
            if pos is not None:
                assert (blocks[pos//degree] >> (pos % degree)) & 1
                stats["grouped hits"] += 1
            stats["grouped"] += 1
    for bitmap in range(256):
        blocks = [bitmap & 15, bitmap >> 4]
        bits = [(bitmap >> j) & 1 for j in range(8)]
        misses = raw_misses = 0
        for z in range(16):
            pos = locate(blocks, z, 4)
            raw = locate(bits, z, 4)
            assert pos is None or bitmap >> pos & 1
            assert raw is None or bitmap >> raw//4 & 1
            if bitmap:
                misses += pos is None
                raw_misses += raw is None
            if power(z, 4) != z:
                decoding = {evaluate([(w >> j) & 1 for j in range(4)], z, 4): w
                            for w in range(16)}
                assert len(decoding) == 16
                assert decoding[evaluate(bits[4:], z, 4)] == bitmap >> 4
            stats["draws"] += 1
        assert misses <= 1 and raw_misses <= 7
        stats["block misses"] += misses
        stats["raw misses"] += raw_misses
    assert stats["block misses"] and stats["raw misses"]
    for z in range(16):
        first = [z, 1]
        assert not evaluate(first, z, 4)
        assert locate(first+[1, 1], z, 4) is None or z not in (0, 1)
        if z:
            assert locate(first+[1, 0], z, 4) == 8
    print("fields", dict(stats))



def extension_queries():
    """Independent trace in F16[X]/(X^C + rho), rho of order three."""
    rho = power(2, 5)
    assert rho != 1 and power(rho, 3) == 1
    stats = Counter()
    for n in (3, 4, 6):
        U = 3**n
        C = U//3
        factors = (1, rho, times(rho, rho))

        def collect(terms):
            vec = {}
            for exponent, coefficient in terms:
                quotient, k = divmod(exponent, C)
                vec[k] = vec.get(k, 0) ^ times(factors[quotient % 3], coefficient)
            return {k: v for k, v in vec.items() if v}

        def product(left, right):
            return collect((a+b, times(u, v)) for a, u in left.items()
                           for b, v in right.items())

        def kernel(exponent, value, length):
            factor = collect([(0, 1), (exponent, value)])
            result = {0: 1}
            for _ in range(length-1):
                result = product(result, factor)
            assert result == collect((i*exponent, power(value, i)) for i in range(length))
            return result

        def orbit(vec):
            steps = [pow(16, j, U) for j in range(C)]
            assert len(set(steps)) == C
            result = collect((k*s, v) for s in steps for k, v in vec.items())
            expected = {0: vec[0]} if 0 in vec else {}
            assert result == expected
            return result.get(0, 0)

        for label in labels(n)[:2]:
            terms = []
            for x in centered(C):
                w, r, h, a = site(label, x, n)
                terms.extend([a, a+(U-r)//2])
            beta = collect((a, 1) for a in terms)
            step = 5
            for start, length in ((0, 8), (4, 4), (0, 4)):
                slots = []
                for j in range(start, start+length):
                    shifted = label+32*U*step*j
                    high = []
                    for x in centered(C):
                        h = site(shifted, x, n)[2]
                        high.extend((h, h-2))
                    value = trace(high, U)
                    slots.append((value & 1) ^ (rho if value & 2 else 0))
                origin = product(beta, collect([(-step*start, 1)]))
                blocks = [evaluate(slots[j:j+4], 2, 4) for j in range(0, length, 4)]
                for z in (range(16) if n < 6 else (0, 1, 7)):
                    direct = evaluate(slots, z, 4)
                    pack = evaluate(blocks, z, 4)
                    raw_kernel = kernel(-step, z, length)
                    packed_kernel = product(kernel(-step, 2, 4), kernel(-4*step, z, length//4))
                    assert orbit(product(origin, raw_kernel)) == direct
                    assert orbit(product(origin, packed_kernel)) == pack
                    wrong = product(origin, kernel(step, z, length))
                    stats["wrong generator"] += wrong.get(0, 0) != direct
                    # A rational endpoint evaluation, computed site by site.
                    denominator = 1 ^ times(power(z, C), factors[-step % 3])
                    assert denominator
                    def endpoint(offset):
                        value = 0
                        for a in terms:
                            j = (a*pow(step, -1, C)-offset) % C
                            phase = (a-(offset+j)*step)//C
                            value ^= times(power(z, j), factors[phase % 3])
                        return times(value, power(denominator, 14))
                    assert endpoint(start) ^ times(power(z, length), endpoint(start+length)) == direct
                    stats["paired traces"] += 1
                    stats["binary intervals"] += all(bit in (0, 1) for bit in slots)
    assert stats["wrong generator"] and stats["binary intervals"]
    print("extension", dict(stats))



def weighted_support():
    stats = Counter()
    n = 4
    U = 3**n
    C = U//3
    step = 5
    label = labels(n)[2]
    for d in (8, 32, 64):
        def mul(a, b):
            return times(a, b, d)

        rho = 1
        for a in range(2, 30):
            rho = power(a, (2**d-1)//3, d)
            if rho != 1:
                break
        assert rho != 1 and mul(rho, rho) == rho ^ 1
        factors = (1, rho, rho ^ 1)

        def move(vec, shift, scale):
            out = [0]*C
            for i, val in enumerate(vec):
                q, r = divmod(i-step*shift, C)
                out[r] = mul(mul(val, factors[q % 3]), scale)
            return out

        def add(a, b):
            return [u ^ v for u, v in zip(a, b)]

        def two_terms(vec, shift, scale):
            return add(vec, move(vec, shift, scale))

        def geometric(vec, stride, weight, length):
            while length > 1:
                vec = two_terms(vec, stride, weight)
                stride *= 2
                weight = mul(weight, weight)
                length //= 2
            return vec

        beta = [0]*C
        for x in centered(C):
            w, r, h, a = site(label, x, n)
            for k in (a, a+(U-r)//2):
                beta[k % C] ^= factors[k//C % 3]
        assert any(beta)
        alpha_d = power(2, d, d)
        span = {u ^ mul(v, alpha_d) for u in (0, *factors) for v in (0, *factors)}
        assert len(span) == 16
        bad = {mul(u, power(v, 2**d-2, d)) for u in span for v in span if v}
        assert len(bad) <= 76
        for h in (1, 2, 4):
            draws = range(256) if d == 8 else (0, 1, 2, 3, 7)
            for z in draws:
                leading = power(z, h, d)
                independent = leading not in bad
                start = move(beta, 2*d, 1)
                packed = geometric(geometric(start, 1, 2, d), d, z, h)
                left = two_terms(two_terms(packed, 1, 2), d, z)
                right = two_terms(two_terms(start, d, alpha_d), d*h, leading)
                assert left == right
                if independent:
                    assert all(not u or v for u, v in zip(start, right))
                    assert 4*sum(map(bool, packed)) >= sum(map(bool, start))
                    stats["independent"] += 1
                else:
                    stats["dependent"] += 1
                    stats["lost input"] += any(u and not v for u, v in zip(start, right))
    assert stats["independent"] and stats["lost input"]
    print("weighted", dict(stats))



def endpoint_jets():
    from math import comb

    stats = Counter()
    rho = power(2, 5)
    d = 4
    for n in (2, 3, 4):
        U = 3**n
        C = U//3
        step = 5
        wrap = power(rho, -step % 3)
        for label in labels(n)[:2]:
            terms = []
            for x in centered(C):
                w, r, h, a = site(label, x, n)
                terms.extend((a, a+(U-r)//2))
            cycle = []
            for j in range(C):
                value = trace([a-j*step for a in terms], U)
                cycle.append((value & 1) ^ (rho if value & 2 else 0))

            def bit(j):
                return times(cycle[j % C], power(wrap, j//C))

            def jet_endpoint(start, weight, phase):
                numerator = [bit(start+i) for i in range(C)]
                denominator = [1]+[0]*(C-1)+[phase]
                def jet(coeffs):
                    return [evaluate([c if comb(j, k) % 2 else 0
                                      for j, c in enumerate(coeffs) if j >= k], weight, d)
                            for k in range(d)]
                top, bottom = jet(numerator), jet(denominator)
                assert bottom[0]
                for i in range(d):
                    for k in range(1, i+1):
                        top[i] ^= times(bottom[k], top[i-k])
                    top[i] = times(top[i], power(bottom[0], 14))
                return evaluate(top, weight ^ 2, d)

            for start in (0, C-1, 2*C+1):
                blocks = [evaluate([bit(start+k*d+i) for i in range(d)], 2, d)
                          for k in range(max(C, 8))]
                for weight in range(16):
                    z = power(weight, d)
                    endpoint = jet_endpoint(start, weight, wrap)
                    denominator = 1 ^ times(power(wrap, d), power(z, C))
                    assert times(endpoint, denominator) == evaluate(blocks[:C], z, d)
                    if power(weight, C) != 1:
                        stats["wrong wrap"] += endpoint != jet_endpoint(start, weight, 1)
                    if weight == 2:
                        simple = evaluate([bit(start+i) for i in range(C)], weight, d)
                        assert times(endpoint, 1 ^ times(wrap, power(weight, C))) == simple
                        stats["coincident"] += 1
                    for count in (1, 2, 8):
                        tail = jet_endpoint(start+d*count, weight, wrap)
                        assert endpoint ^ times(power(z, count), tail) == evaluate(blocks[:count], z, d)
                        stats["intervals"] += 1
    assert stats["wrong wrap"]
    print("jets", dict(stats))



def random_bases():
    from random import Random

    rng = Random(237)
    stats = Counter()
    for d in (4, 32, 64):
        draws = range(16) if d == 4 else [0, 1]+[rng.getrandbits(d) for _ in range(8)]
        for alpha in draws:
            basis = {}
            value = 1
            for i in range(d):
                col, mask = value, 1 << i
                while col and col.bit_length() in basis:
                    vector, coeff = basis[col.bit_length()]
                    col ^= vector
                    mask ^= coeff
                if col:
                    basis[col.bit_length()] = col, mask
                value = times(value, alpha, d)
            assert value == power(alpha, d, d)
            assert (len(basis) < d) == (power(alpha, 2**(d//2), d) == alpha)
            if len(basis) < d:
                stats["charged"] += 1
                continue
            data = [rng.randrange(2) for _ in range(4*d)]
            blocks = [evaluate(data[j:j+d], alpha, d) for j in range(0, len(data), d)]
            assert evaluate(blocks, value, d) == evaluate(data, alpha, d)
            for k, block in enumerate(blocks):
                bits = 0
                while block:
                    vector, coeff = basis[block.bit_length()]
                    block ^= vector
                    bits ^= coeff
                assert [(bits >> j) & 1 for j in range(d)] == data[k*d:(k+1)*d]
                stats["decoded blocks"] += 1
    print("random bases", dict(stats))



if __name__ == "__main__":
    geometry()
    reflection()
    siblings()
    line_tests()
    transforms()
    digit_split()
    protected()
    physical()
    field_tests()
    extension_queries()
    weighted_support()
    endpoint_jets()
    random_bases()
