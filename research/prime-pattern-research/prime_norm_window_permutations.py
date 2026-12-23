"""Small signed-norm and dyadic row replays. No production-sized integers."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt

from flint import arb, ctx

from prime_norm_prefix import H as E
from prime_norm_window_crt import (
    centered, hasse, horizontal, local, valuation, vertical, windows,
)
from prime_norm_window_sections import rank
from structure import primes_through


def sites(e):
    (left, right), (low, high) = windows(e)
    by_height = {vertical(t): t for t in range(low, high+1)}
    return {(i, by_height[v]) for i in range(left, right+1)
            if (v := e-horizontal(i)) in by_height}


def vertical_root(rhs, side):
    """Lift the unique root, doubling dyadic precision each time."""
    root, modulus = rhs % 2, 2
    while modulus < side:
        modulus = min(modulus*modulus, side)
        correction = (vertical(root)-rhs)*pow(16*root+3, -1, modulus)
        root = (root-correction) % modulus
    return centered(root, side)


def paired(side, origin):
    intercept = -pow(3, -1, 2*side)
    for i in range(-side, side, 2):
        partner = centered(intercept-i, 2*side)
        branch, rem = divmod(3*(i+partner)+1, 2*side)
        assert not rem and partner % 2
        assert branch in ((1, -2) if side % 3 == 2 else (-1, 2))
        t = vertical_root(origin-horizontal(i), side)
        y, rem = divmod(horizontal(i)+vertical(t)-origin, side)
        assert not rem
        other = y+branch*(partner-i)
        assert horizontal(partner)+vertical(t) == origin+side*other
        yield t, (i, y), (partner, other)


def parity(indices):
    word = 0
    for j in indices:
        word ^= 1 << j
    return word


def binary_section(indices, size, width):
    """Shift the desired addresses to the last dyadic block, then invert translation."""
    shifted = hasse(((j-width) % size for j in indices), size)
    last = shifted >> (size-width)
    return hasse((j for j in range(width) if last >> j & 1), width)


def dyadic():
    stats = Counter()
    for side in (16, 32, 64, 128, 256, 512):
        wheel = 15 if side < 256 else 105
        size = 1 << (side.bit_length()-wheel.bit_length())
        step = side*(wheel//3)
        assert 32*side**2 <= 96*step*size < 64*side**2
        offsets = range(0, step, max(1, step//23))
        reference = {offset % side: Counter() for offset in offsets}
        for i in range(-side, side):
            g = horizontal(i)
            for t in range(-side//2, side//2):
                e = g+vertical(t)
                if e % side in reference:
                    reference[e % side][e] += 1
        for offset in offsets:
            origin = step*size+offset
            roots = list(paired(side, origin))
            assert len({t for t, _, _ in roots}) == side
            assert len({pair[0] for _, a, b in roots for pair in (a, b)}) == 2*side
            histogram = Counter(origin+side*y for _, a, b in roots
                                for _, y in (a, b))
            assert reference[origin % side] == histogram
            first = Counter(y for _, (_, y), _ in roots)
            second = Counter(y for _, _, (_, y) in roots)
            stats["shared heights"] += len(first.keys() & second.keys())
            stats["negative quotient"] += sum(v for y, v in first.items() if y < 0)
            stats["root calls"] += len(roots)
            by_index = defaultdict(set)
            wrapped = Counter()
            for t, even, odd in roots:
                for i, y in (even, odd):
                    x, rem = divmod(y, wheel//3)
                    if not rem:
                        wrapped[x % size] += 1
                        if 0 <= x < size:
                            by_index[x].add((i, t))
            for x in range(size):
                direct = sites(origin+x*step)
                assert by_index[x] == direct
                stats["labels"] += 1
                stats["repeated"] += len(direct) > 1
                stats["marks"] += len(direct) % 2
                stats["no clipping"] += (wrapped[x]-len(direct)) % 2
                for branch in range(2):
                    stats[f"drop parity {branch}"] += sum(i % 2 == branch for i, _ in direct) % 2
            for a, b in ((0, 1), (size-1, 3), (size//2, size-1)):
                inverse = pow(b, -1, size)
                indices = [(x-a)*inverse % size for x in by_index for _ in by_index[x]]
                word = parity(indices)
                assert word == parity(j for j in range(size)
                                      if len(by_index[(a+b*j) % size]) % 2)
                stats["bad wrap"] += word != parity(j for j in range(size)
                                                     if len(by_index[a+b*j]) % 2)
                stats["no inverse"] += word != parity((x-a) % size for x in by_index
                                                       for _ in by_index[x])
                for power in range(size.bit_length()):
                    width = 2**power
                    expected = word % (1 << width)
                    assert binary_section(indices, size, width) == expected
                    stats["sections"] += 1
                    stats["wrong block"] += (hasse(indices, size) >> (size-width)) != expected
                repeated = {(a+2*j) % size for j in range(size)}
                assert len(repeated) == size//2
                stats["nonunit misses"] += any(len(by_index[x]) % 2 for x in by_index.keys()-repeated)
    assert all(stats[key] for key in ("negative quotient", "shared heights", "repeated", "marks",
                                     "no clipping", "drop parity 0", "drop parity 1",
                                     "bad wrap", "no inverse", "wrong block", "nonunit misses"))
    print("dyadic", dict(stats))


def pair_law():
    stats = Counter()
    for size in (4, 8, 16, 32, 64):
        for gap in range(1, size):
            split = 2*(gap & -gap)
            counts = Counter(((a+3*b) % size, (a+(3+gap)*b) % size)
                             for a in range(size) for b in range(1, size, 2))
            expected = {(x, y): split//2 for x in range(size) for y in range(size)
                        if (y-x) % split == split//2}
            assert counts == expected
            stats["gaps"] += 1
            stats["draws"] += counts.total()
            stats["nonempty classes"] += len(counts)
    print("pair law", dict(stats))


def inert_prime():
    p = 2**25+1
    while p % 3 != 2 or any(p % i == 0 for i in range(2, isqrt(p)+1)):
        p += 2
    return p


def calendar():
    k = E//2
    side_bits = k-19
    j_min = side_bits+1-48_574_163
    j_max = side_bits+1-48_397_931
    d_min, d_max = 117_521_799, 117_698_032
    with ctx.workprec(192):
        assert 99_999_999*arb(10).log() < (E-33)*arb(2).log()
        assert arb(".69314718055994530941") < arb(2).log() < arb(".69314718055994530942")
    ln_lo, ln_hi = Q(".69314718055994530941"), Q(".69314718055994530942")
    product_lo, product_hi = Q(".03240017066179"), Q(".03240017180909")
    assert (1+3*Q(1, 2**64))*(E-34) < E-33
    assert product_lo*2/48 > Q(1, 840)
    assert (E-33)*ln_lo > 2**27
    assert 65*48*2**28+96*(2*2**28+2)+2**28+1 < 2**41
    lower = 1/(product_hi*(E-31)*ln_hi)-Q(1, 2**180)
    upper = 1/(product_lo*(E-34)*ln_lo)
    miss = upper*(E-34)/((E-289)*2**25)+Q(1, 2**127)
    for w in (48_397_931, 48_397_932, 48_574_162, 48_574_163):
        ell = w+457+w % 2
        d = k-ell
        assert d_min <= d <= d_max and d % 2
        assert side_bits+4-d+side_bits+1-w in (k+424, k+425)
    anchor_min = k+424
    count_min = E-33-10-d_max-1
    assert anchor_min-k-30 > 180 and 3*d_min-E-26 > 60
    assert (lower-Q(1, 2**60))*2**23 > 1
    mse_power = 28+E-(anchor_min+side_bits-10-25)
    assert mse_power <= -342
    pair = (upper+Q(1, 2**170))**2
    print("exponents J, TJ, all draws, RMS squared", j_min, j_max, anchor_min,
          count_min, mse_power)
    print("p lower, p upper, composite", float(lower), float(upper), float(miss))
    acceptance = Q(35, 16)*product_lo
    # A smaller rational acceptance keeps the exact power check cheap.
    assert acceptance > Q(7, 100) and Q(93, 100)**1024 < Q(1, 2**100)
    base_bits = k+425+j_max-1
    residue_bits = 48_574_163-6
    print("stream expected upper, cap", int((base_bits+residue_bits/acceptance)/8)+1,
          (base_bits+1024*residue_bits+7)//8)
    prefix = E-31-d_min-1
    squares = 2*prefix+d_min-2
    linear = 3*prefix+d_min-2
    print("proof per path", squares, linear)
    for power, r in ((23, 2), (25, 5)):
        n = 2**power
        gross = (2*r*n*lower-n*(n-1)*pair)/(r*(r+1))
        net = gross-n*miss-Q(1, 2**60)-Q(1, 2**100)-Q(".002002")
        assert net > (Q(".53688") if power == 23 else Q(".82291"))
        budget = (365-75)*86400-10800-60-4*n*Q(".001")-2*squares*Q(".0066899224")
        print("slots, mean, gross, net, acquisition seconds", n, float(n*lower),
              float(gross), float(net), int(budget-2*linear*Q(".001")), int(budget))
    p = inert_prime()
    assert 2*p < 2**27
    print("inert prime, cyclic rank exponent", p, j_min-27)
    assert 320*10**9*8*365*86400 < 2**67
    assert len(primes_through(2**20)) == 82_025
    assert 3*side_bits+13 < 2**29
    print("fixed displacement exponent", (side_bits+1)//2+3+3+82_025*29+
          (3*side_bits+12+19)//20)


def cyclic():
    stats = Counter()
    for size in (32, 64, 128):
        for offset in range(14):
            e = size*5+offset
            step = 5
            word = parity(x for x in range(size) if len(sites(e+step*x)) % 2)
            if not word:
                continue
            shifts = [(word << j | word >> (size-j)) % (1 << size) for j in range(size)]
            degree = rank(shifts)
            transformed = hasse((x for x in range(size) if word >> x & 1), size)
            assert degree == size-valuation(transformed, size)
            period = next(j for j in range(1, size+1) if shifts[j % size] == word)
            assert period//2 < degree <= period
            p = 11
            for stride in (1, 2, 4):
                if size < 2*p*stride:
                    continue
                for start in range(stride):
                    labels = [96*(e+step*x)+31 for x in range(start, size, stride)]
                    i = next(j for j, n in enumerate(labels) if n % p == 0 and n % (p*p))
                    assert not (word >> (start+stride*i) & 1)
                    stats["forced zeros"] += 1
                assert period > stride
            stats["ranks"] += 1
    print("high histogram", dict(stats))



def displacement():
    stats = Counter()
    for side in (16, 32, 64, 128, 256):
        plus, minus = side+1, side-1
        period = plus*minus
        limit = side//4
        for x, y in product(range(-limit, limit), repeat=2):
            d, s = x-y, x+y
            w = s-side*d
            recovered = (-w+side//2-1)//side
            assert recovered == d and w+side*d == s
            stats["wrong ties"] += (-w+side//2)//side != d
        for e in range(side**2//3-4, side**2//3+5):
            if e >= horizontal(-side//2):
                continue
            rows = []
            for modulus in (plus, minus):
                row = defaultdict(list)
                for i, t in local(modulus, e):
                    i, t = centered(i, modulus), centered(t, modulus)
                    if abs(i) < side//2 and -limit <= t < limit:
                        row[i].append(t)
                rows.append(row)
            joined = {(i, x, y) for i in rows[0].keys() & rows[1].keys()
                      for x, y in product(rows[0][i], rows[1][i])}
            assert {(i, x) for i, x, y in joined if x == y} == sites(e)
            rebuilt = set()
            for i, x, y in joined:
                d, s = x-y, x+y
                delta = d*(8*s+3)
                u = 2*horizontal(i)+4*s*s+4*d*d+3*s-2*e
                assert (u-side*delta-period*d) % (2*period) == 0
                assert (2*horizontal(i)+4*(s-side*d)**2+3*(s-side*d)-2*e) % period == 0
                lift = (side*delta+period*d+7*period//10) % (2*period)-7*period//10
                assert lift == u
                stats["lost parity"] += (u-side*delta) % (2*period) != 0
                stats["negative lift"] += u < 0
                stats["outer lift"] += u > period//2
                bound = isqrt(plus)+1
                r, q = min((centered(8*d*q, plus), q) for q in range(1, bound+1)
                           if abs(centered(8*d*q, plus)) <= bound)
                v = (horizontal(i)+vertical(y)-e)//minus
                c = q*v-r*y
                assert (2*c-q*d*(8*d+3)) % plus == 0
                norm = q*q*(96*e+31)+96*minus*q*c-18*minus*q*r+3*minus**2*r**2
                assert (2*q*(6*i+1))**2+3*(q*(16*y+3)-minus*r)**2 == norm
                assert 0 < norm < 2**12*side**3
            for x, y in product(range(-limit, limit), repeat=2):
                d, s = x-y, x+y
                u = (side*d*(8*s+3)+period*d+7*period//10) % (2*period)-7*period//10
                discriminant = 1+12*(u-4*s*s-4*d*d-3*s+2*e)
                if discriminant < 0:
                    continue
                root = isqrt(discriminant)
                if root*root != discriminant:
                    continue
                for sign in (1, -1):
                    i, remainder = divmod(sign*root-1, 6)
                    if not remainder and abs(i) < side//2:
                        rebuilt.add((i, x, y))
            assert rebuilt == joined
            stats["panels"] += 1
            stats["tuples"] += len(joined)
            stats["occupied gaps"] += len({x-y for i, x, y in joined})
            stats["multiple"] += len(sites(e)) > 1
            for fold in (1, 2, 4, 8):
                width = side//fold
                matrix = defaultdict(int)
                for i, x, y in joined:
                    matrix[i] ^= 1 << ((x-y) % width)
                weight = sum(row.bit_count() for row in matrix.values())
                stats["canceled"] += len(joined)-weight
                stats["folded rank sum"] += rank(matrix.values())
                stats["folded matrices"] += 1
    assert all(stats[key] for key in ("wrong ties", "negative lift", "lost parity",
                                     "outer lift", "canceled", "multiple"))
    print("displacement", dict(stats))


def whole_conic():
    stats = Counter()
    for side in (16, 32, 64, 128, 256):
        period = side**2-1
        half = side//2
        for e in range(side**2//3-4, side**2//3+8):
            conics = []
            for modulus in (side+1, side-1):
                points = {(centered(i, modulus), centered(t, modulus))
                          for i, t in local(modulus, e)}
                conics.append(points)
            common = conics[0] & conics[1]
            a, b = [{(i+side*t) % (side**2): (i, t) for i, t in pts}
                    for pts in conics]
            keys = a.keys() & b.keys()
            assert all(a[w] == b[w] for w in keys)
            assert {a[w] for w in keys} == common
            levels = Counter((horizontal(i)+vertical(t)-e)//period for i, t in common)
            assert levels.keys() <= {0, 1, 2}
            if e >= horizontal(-half):
                stats["past endpoint"] += levels[0] != len(sites(e))
                continue
            assert levels[0] == len(sites(e))
            stats["panels"] += 1
            for turn, count in levels.items():
                stats[f"turn {turn}"] += count
        matrix = [0]*(side+1)
        for t in range(1-half, half):
            matrix[vertical(t) % (side+1)] ^= 1 << (vertical(t) % (side-1))
        stats["vertical rank sum"] += rank(matrix)
    power = E//2-19
    period = (pow(2, 2*power, 187**2)-1) % 187**2
    residue = 10338
    assert period == 5800
    for turn, p in enumerate((11, 17), 1):
        assert (residue+96*turn*period) % (p*p) == p
        assert residue % p
        assert all((4*x*x+3*y*y-p) % (p*p) for x, y in product(range(p*p), repeat=2))
        stats["guard checks"] += p**4
    assert pow(2, E//2+368, 187) == 135
    assert all(stats[f"turn {j}"] for j in range(3))
    print("whole conic", dict(stats))



def cauchy():
    """Replay complete vertical matching on every pair of target residues."""
    from theta_decode import Field

    stats = Counter()
    for bits in (4, 6):
        side = 2**bits
        field = Field(2*bits)
        mul, power = field.mul, field.power
        half = side//2

        def orbit_system(order):
            root = field.generator(order)
            result = {}
            for j in range(order):
                z = power(root, j)
                phase = power(z, -3*pow(16, -1, order))
                amplitudes = [0]*order
                for t in range(order):
                    amplitudes[vertical(t) % order] ^= mul(phase, power(z, -t))
                if j == 0:
                    result[0] = (1, amplitudes)
                    continue
                x = field.inverse(1 ^ z)
                u = mul(x, 1 ^ x)
                assert power(u, side) == u
                assert power(x, side) == x ^ int(order > side)
                if u in result:
                    other, old = result[u]
                    assert mul(z, other) == 1 and amplitudes == old
                else:
                    result[u] = (z, amplitudes)
            return result

        left = orbit_system(side+1)
        right = orbit_system(side-1)
        assert len(left) == half+1 and len(right) == half
        assert left.keys() & right.keys() == {0}
        direct = [[0]*(side-1) for _ in range(side+1)]
        for t in range(1-half, half):
            direct[vertical(t) % (side+1)][vertical(t) % (side-1)] ^= 1
        computed = [[0]*(side-1) for _ in range(side+1)]
        for u, (xi, values) in left.items():
            transformed = [0]*(side-1)
            for v, (eta, other) in right.items():
                if not u:
                    kernel = int(v == 0)
                elif not v:
                    kernel = power(u, -11) ^ power(u, -9)
                else:
                    w = u ^ v
                    k10 = power(w, -10) ^ power(w, -8) ^ power(w, -6)
                    k14 = power(w, -14) ^ power(w, -12) ^ power(w, -8)
                    kernel = (mul(mul(power(u, -11), power(v, 5)), k10)
                              ^ mul(mul(power(u, -9), power(v, 7)), k14))
                    # Cardinal interpolation polynomial T(X)/(X+v).
                    coeff = [0]*half
                    last = 0
                    for degree in range(half, 0, -1):
                        last = int(degree & (degree-1) == 0) ^ mul(last, v)
                        coeff[degree-1] = last

                    def operators(indices):
                        result = 0
                        for k in indices:
                            for j in range(k, half):
                                if j & k == k:
                                    result ^= mul(coeff[j], power(u, j-k))
                        return result

                    assert operators((0, 5, 7, 8, 9)) == k10
                    assert operators((0, 7, 8, 11, 12, 13)) == k14
                    stats["Hasse identities"] += 2
                actual = 0
                for z1 in {xi, field.inverse(xi)}:
                    for z2 in {eta, field.inverse(eta)}:
                        z = mul(z1, z2)
                        geom = 0
                        term = power(z, 1-half)
                        for _ in range(side-1):
                            geom ^= term
                            term = mul(term, z)
                        stats["moved window"] += mul(z, geom) != geom
                        actual ^= mul(power(z, 3), power(geom, 16))
                assert actual == kernel
                stats["orbit pairs"] += 1
                unpowered = power(kernel, side**2//16)
                for b, second in enumerate(other):
                    if second:
                        transformed[b] ^= mul(unpowered, second)
            for a, value in enumerate(values):
                if value:
                    for b, term in enumerate(transformed):
                        computed[a][b] ^= mul(value, term)
        assert direct == computed
        stats["vertical targets"] += side**2-1
        stats["odd"] += sum(map(sum, computed))
    print("conjugate windows", dict(stats))



def fixed_start():
    ln_lo, ln_hi = Q(".69314718055994530941"), Q(".69314718055994530942")
    product_lo, product_hi = Q(".03240017066179"), Q(".03240017180909")
    delta = Q(1, 2**64)
    assert (1-4*delta)*(E-30) > E-31
    assert (1+4*delta)*(E-290) < E-289
    assert (E-289)*ln_lo > 2**27
    lower = 1/(product_hi*(E-30)*ln_hi)
    upper = 1/(product_lo*(E-34)*ln_lo)
    tolerance = Q(1, 2**100)
    false = upper*(E-34)/((E-290)*2**25)+tolerance+Q(1, 2**51)
    assert false < Q(1, 2**47)
    # Base RMS squared exponent, with C_1 J^2 > 2^(E+395).
    base = 2*41-2*27-395
    dyadic = base+25+27+200
    squares = base+14+200
    tail = -127+51
    translates = base+2+112+54+113
    exceptional = sum(Q(1, 2**(-s)) for s in (dyadic, squares, tail, translates))
    assert exceptional < Q(1, 2**75)
    print("conditional exception exponents", dyadic, squares, tail, translates)
    for power, r in ((23, 2), (25, 5)):
        n = 2**power
        gross = (2*r*n*(lower-tolerance)-n*(n-1)*(upper+tolerance)**2)/(r*(r+1))
        net = gross-n*false-Q(1, 2**60)-tolerance-Q(".002002")
        print("fixed-start net", n, float(net))
        assert net > (Q(".53688") if power == 23 else Q(".82291"))
    assert (332_121_519-48_574_163)//28-117_698_471//25 > 2**22
    epsilon = Q(1, 2**27)
    assert lower-epsilon > Q(1, 2**23)
    assert upper*(1+Q(1, 2**24))**2+epsilon < Q(1, 2**22)
    distance = Q(1, 64)*(Q(1, 2**23)-Q(1, 16*2**22))-false*2
    assert distance > Q(1, 2**30)
    print("all-translates distance fraction", float(distance))
    assert 117_522_239-67-25-1-117_522_000 == 146


def shift_controls():
    from flint import fmpz

    stats = Counter()
    for size, step in ((64, 5), (128, 5), (256, 35)):
        for offset in (0, 1, 7, 19):
            energies = [step*(size+x)+offset for x in range(size)]
            labels = [96*e+31 for e in energies]
            primes = {x for x, label in enumerate(labels) if fmpz(label).is_prime()}
            marked = {x for x, e in enumerate(energies) if len(sites(e)) % 2}
            assert primes <= marked
            false = marked-primes
            stats["labels"] += size
            stats["primes"] += len(primes)
            stats["extra marks"] += len(false)
            for gap in range(1, size//2+1):
                pool = [p for p in (5, 7, 11, 13, 17, 19, 23, 29) if gcd(p, gap*step) == 1]
                divisors = [{x for x in primes if x < size//2 and labels[x+gap] % p == 0}
                            for p in pool[:5]]
                first = sum(map(len, divisors))
                second = sum(len(a & b) for j, a in enumerate(divisors) for b in divisors[:j])
                forced = set.union(*divisors)
                assert first-second <= len(forced)
                changed = {x for x in marked if (x+gap) % size not in marked}
                assert forced-changed <= {x-gap for x in false}
                distance = len(marked ^ {(x+gap) % size for x in marked})
                assert distance == 2*len(changed) >= 2*(first-second-len(false))
                stats["shifts"] += 1
                stats["intersection required"] += first > len(forced)
                stats["composite corrections"] += len(forced-changed)
                if gap == size//2 and changed:
                    observed = rank(parity((x+j) % size for x in marked) for j in range(size))
                    assert observed > size//2
                    stats["full periods"] += 1
    assert stats["intersection required"] and stats["composite corrections"]
    print("shift replay", dict(stats))


def partial_information():
    stats = Counter()
    for size in (32, 64, 128):
        for slope in (1, 3, size-1):
            width = 2
            for bias in (0, 1, 2, 4):
                groups = defaultdict(set)
                for a in range(size):
                    message = (a % 4 if bias == 0 else min(a, bias))
                    groups[message].add(a)
                for group in groups.values():
                    best = 0
                    for x in range(size):
                        preimage = {(v-j*slope) % size for v in (x, (3*x+1) % size)
                                    for j in range(width)}
                        best = max(best, len(group & preimage))
                    stats["optimal group hits"] += best
                    stats["anchors"] += len(group)
                    assert best <= min(len(group), 2*width)
                assert all(a in {(v-j*slope) % size for v in (a, (3*a+1) % size)
                                 for j in range(width)} for a in range(size))
                stats["full information"] += size
    print("partial information", dict(stats))



if __name__ == "__main__":
    dyadic()
    pair_law()
    calendar()
    cyclic()
    displacement()
    whole_conic()
    cauchy()
    fixed_start()
    shift_controls()
    partial_information()
