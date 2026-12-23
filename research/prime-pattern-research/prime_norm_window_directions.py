"""Exact signed-norm windows by corrected roots and unit directions."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, comb, factorial, gcd, isqrt
from random import Random

from pell import floor_sum
from prime_norm_half_jump import first, positive, rank, second
from prime_norm_hidden_window import menu_bound
from prime_norm_window_rectangles import POSITIONS, ROUNDING, SLOTS, lift
from prime_norm_window_ternary import axis, square_root


def directions(modulus):
    """Enumerate test conics by indexing the possible squares once."""
    values = defaultdict(list)
    for x in range(modulus):
        values[x*x % modulus].append(x)
    return [(x, y) for y in range(modulus) for x in values[(1-3*y*y) % modulus]]


def dot(u, v, x, y):
    return u*x+3*v*y


def incidence():
    stats = Counter()
    rng = Random(232)
    for p, power in ((3, 1), (3, 2), (3, 3), (3, 4), (13, 1), (13, 2)):
        modulus = p**power
        conic = directions(modulus)
        assert len(conic) == (2*modulus if p == 3 else 12*(modulus//13))
        z = 1+p*rng.randrange(modulus//p)
        cut = p**(power//2)
        # Visit each line via its free axis, including nonunit coefficients.
        points, filtered, parallel = Counter(), Counter(), Counter()
        for u, v in conic:
            if u % p:
                inv = pow(u, -1, modulus)
                line = [((z-3*v*y)*inv % modulus, y) for y in range(modulus)]
            else:
                inv = pow(3*v, -1, modulus)
                line = [(x, (z-u*x)*inv % modulus) for x in range(modulus)]
            for x, y in line:
                determinant = x*v-y*u
                points[x, y] += 1
                filtered[x, y] += determinant % p == 0
                parallel[x, y] += determinant % cut == 0
        for x, y in product(range(modulus), repeat=2):
            norm = dot(x, y, x, y)
            expected = int((norm-z*z) % modulus == 0)
            extra = int(p == 13 and norm % p == 0 and (x % p or y % p) != 0)
            assert points[x, y] % 2 == expected+extra
            assert filtered[x, y] % 2 == expected
            if power % 2 == 0:
                assert parallel[x, y] == cut*expected
                stats["parallel"] += 1
            stats["points"] += 1
            stats["isotropic"] += extra
    assert stats["isotropic"]
    print("incidence", dict(stats))


def line_count(modulus, u, v, z, r_axis, t_axis):
    """Ternary tangent in the original signed rectangle, via directed floors."""
    inverse = pow(8*u, -1, modulus)
    value = (z-2*u-9*v-48*v*t_axis.start)*inverse
    slope = -48*v*inverse
    hi = floor_sum(len(t_axis), modulus, -slope, r_axis.stop-1-value)
    lo = floor_sum(len(t_axis), modulus, -slope, r_axis.start-1-value)
    return hi-lo


def line_oracle():
    stats = Counter()
    rng = Random(1232)
    for modulus in (3, 9, 27, 81):
        conic = directions(modulus)
        for _ in range(36):
            r0, t0 = (rng.randrange(-20, 10) for _ in range(2))
            r_axis = range(r0, r0+rng.randrange(22))
            t_axis = range(t0, t0+rng.randrange(22))
            z = 1+3*rng.randrange(modulus//3)
            count = sum(line_count(modulus, u, v, z, r_axis, t_axis) for u, v in conic)
            checks = [(8*r+2, 16*t+3) for r in r_axis for t in t_axis]
            expected = sum((dot(x, y, x, y)-z*z) % modulus == 0 for x, y in checks)
            assert count % 2 == expected % 2
            u, v = rng.choice(conic)
            assert line_count(modulus, u, v, z, r_axis, t_axis) == sum(
                (dot(u, v, x, y)-z) % modulus == 0 for x, y in checks)
            stats["lines"] += len(conic)
            stats["boxes"] += 1
            stats["not integer equality"] += count != expected
    assert stats["not integer equality"]
    print("lines", dict(stats))


def centered(value, modulus):
    return (value+modulus//2) % modulus-modulus//2


def corrected(target, exponent, size, stats):
    """Keep both signed indices after restoring the whole free square."""
    c, modulus = 3**exponent, 3**(exponent+1)
    center = (c-3)//16
    assert c % 16 == 3 and size < modulus
    inverse = pow(8, -1, modulus)
    normals = axis(size, 2)
    for t in axis(size, 8):
        shifted = 32*target+31-768*(t-center)**2
        assert (shifted-32*(target-second(t))-4) % modulus == 0
        z = square_root(shifted, exponent+1)
        for sign in (1, -1):
            r = centered((sign*z-2)*inverse, modulus)
            if r in normals:
                stats["retained"] += 1
                yield r, t


def folded(target, exponent, size, step, stats):
    """Low directions, one signed point each, followed by direct slot recovery."""
    u = 3**(exponent+1)
    assert u > size and step % u == 0
    z = square_root(32*target+31, 2*(exponent+1))
    inv8, inv16 = pow(8, -1, u), pow(16, -1, u)
    root_step = 16*step*pow(z, -1, u*u) % (u*u)
    multiplier = pow(step//u, -1, u)
    sites = set()
    tape = [0]*u
    for x, y in directions(u):
        r = centered((x*z-2)*inv8, u)
        t = centered((y*z-3)*inv16, u)
        if r not in axis(size, 2) or t not in axis(size, 8):
            continue
        assert (r, t) not in sites
        sites.add((r, t))
        difference = first(r)+second(t)-target
        quotient, rem = divmod(difference, u)
        assert not rem
        j = quotient*multiplier % u
        current = (z+j*root_step) % (u*u)
        assert (current**2-32*(target+j*step)-31) % (u*u) == 0
        assert ((8*r+2)**2+3*(16*t+3)**2-current**2) % (u*u) == 0
        tape[j] ^= 1
        stats["wrapped"] += difference != j*step
    return sites, tape


def orbit_rank(tape):
    word = sum(bit << j for j, bit in enumerate(tape))
    mask = (1 << len(tape))-1
    return rank(((word << i) & mask) | (word >> (len(tape)-i)) for i in range(len(tape)))


def windows():
    rng = Random(2232)
    stats = Counter()
    for exponent, size, spacing, width in ((1, 8, 1, 1), (5, 712, 2, 4), (5, 704, 5, 2)):
        modulus = 3**(exponent+1)
        step = modulus*spacing
        start = size**2//4
        start += -start % 3
        maximum = start+step*(width-1)+3*max(0, (size-8)//12)
        assert 10*maximum < 3*size**2
        counts = positive(32*maximum+31)
        for trial in range(10 if exponent == 5 else 1):
            target = start+3*rng.randrange((size-8)//12+1)
            sites, tape = folded(target, exponent, size, step, stats)
            assert sites == set(corrected(target, exponent, size, stats))
            assert size//4 <= len(sites) <= size//2
            for j in range(width):
                current = target+j*step
                hits = [(r, t) for r, t in sites if first(r)+second(t) == current]
                assert len(hits) == counts[32*current+31]
                assert len(hits) % 2 == tape[j]
                stats["addresses"] += 1
                stats["hits"] += len(hits)
            if any(tape):
                assert any(x != y for x, y in zip(tape, tape[modulus//3:]+tape[:modulus//3]))
                assert orbit_rank(tape) >= 2*modulus//3
                stats["primitive"] += 1
            if trial == 0:
                direct = [0]*modulus
                for r, t in product(axis(size, 2), axis(size, 8)):
                    value = first(r)+second(t)-target
                    if value % modulus == 0:
                        j = (value//modulus)*pow(spacing, -1, modulus) % modulus
                        direct[j] ^= 1
                assert direct == tape
                stats["cyclic"] += modulus
    assert stats["wrapped"] and stats["hits"] and stats["primitive"]
    print("windows", dict(stats))


def joined():
    # The tiny analogues use Q=3^(2a) 13^(2b+1) and H=gcd(step,Q).
    stats = Counter()
    for a, b, size in ((1, 0, 8), (1, 1, 136), (2, 1, 400)):
        m, n = 3**(2*a), 13**(2*b+1)
        modulus = m*n
        step = 3**a*13**(b+1)
        assert step**2 % modulus == 0 and modulus > size**2
        target = size**2//4
        target += (21-target) % 39
        label = 32*target+31
        left = lift(label, 3, 2*a)[0]
        right = lift(label, 13, 2*b+1)[0]
        z = left + m*((right-left)*pow(m, -1, n) % n)
        inv = pow(z, -1, modulus)
        nslots = max(1, size**2//(40*step))
        for j in range(nslots):
            current = target+j*step
            root = (z+j*16*step*inv) % modulus
            assert (root**2-32*current-31) % modulus == 0
            stats["roots"] += 1
        signed = 0
        for r, t in product(axis(size, 2), axis(size, 8)):
            energy = first(r)+second(t)
            j, remainder = divmod(energy-target, step)
            good = not remainder and 0 <= j < nslots
            lifted = (j % (modulus//step)) if not remainder else nslots
            assert good == (lifted < nslots)
            if good:
                root = (z+lifted*16*step*inv) % modulus
                x, y = (8*r+2)*pow(root, -1, modulus), (16*t+3)*pow(root, -1, modulus)
                assert (dot(x, y, x, y)-1) % modulus == 0
                signed += 1
            stats["box"] += 1
        stats["joined hits"] += signed
    assert stats["joined hits"]
    print("joined", dict(stats))


def valuation(value, prime):
    assert value != 0
    result = 0
    while value % prime == 0:
        value //= prime
        result += 1
    return result


def normal_walks():
    stats = Counter()
    for e, size in ((5, 712), (9, 57952)):
        c, center = 3**e, (3**e-3)//16
        s = (e+1)//2
        q, modulus = 3**s, 3*c
        target = 3*(size*size//12)
        label = 32*target+31
        base = {}
        walks = set()
        for u in range(c):
            z = square_root(label-768*u*u, e+1)
            speed = 2*q*pow(z, -1, modulus) % modulus
            base[u] = z
            walks.add(speed)
            for j in (1, 2):
                nxt = (z+8*speed*j) % modulus
                assert (nxt*nxt-label+768*u*u-32*j*q) % modulus == 0
                stats["slots"] += 1
        assert len(walks) == (q+5)//8
        assert len(set(base.values())) == (3*c+7)//8
        assert set(walks).isdisjoint((-a) % modulus for a in walks)
        phases = Counter(base.values())
        assert [key for key in phases if phases[key] % 2] == [base[0]]
        slopes = set()
        for start in range(q):
            speed = -32*start*pow(base[start], -1, q//3) % (q//3)
            slopes.add(speed)
            for y in range(q//3):
                assert (base[start+q*y]-base[start]-8*3*q*speed*y) % modulus == 0
                stats["within"] += 1
        assert len(slopes) == q//3
        for natural in (False, True):
            live = Counter()
            for t in axis(size, 4):
                if natural and second(t) > target:
                    continue
                z = base[(t-center) % c]
                for sign in (1, -1):
                    r = centered((sign*z-2)*pow(8, -1, modulus), modulus)
                    if r in axis(size, 2) and (not natural or first(r) <= target):
                        live[z] ^= 1
            odd = sum(live.values())
            print("normal classes", e, len(walks), len(phases), "natural", natural, odd)
            if e == 9:
                assert odd*(900 if natural else 210000) > c
    # At 13 the nonunit root has a surviving quadratic increment.
    p, w = 13, 2
    modulus = p**(2*w+1)
    unit = [u for u in range(p) if pow((1-768*u*u) % p, (p-1)//2, p) == 1]
    assert unit == [0, 2, 6, 7, 11]
    distinct = {u*u % (p**w) for u in range(p**w) if u % p in unit}
    assert len(distinct) == (57*p**(w-1)+15)//28
    # Use X_j²=13²+j·13³. All roots are 13 times a unit.
    sets = []
    for j in range(3):
        z = lift(1+j*p, p, 3)[0]
        sets.append({p*((sign*z) % p**3 + a*p**3) for sign in (-1, 1) for a in range(p)})
    assert all((2*b-a) % modulus not in sets[2] for a, b in product(*sets[:2]))
    for j in range(p):
        z, y = lift(1+j*p, p, 3)
        for k in range(6):
            root = (z+k*p*p*y*pow(2, -1, p**3)) % (p**3)
            for sign, a in product((-1, 1), range(p)):
                x = p*((sign*root) % (p**3)+a*p**3)
                assert (x*x-p*p-(j+p*k)*p**3) % modulus == 0
                stats["split"] += 1
    print("walks", dict(stats), "singular failures", len(sets[0])*len(sets[1]))


def pair_controls():
    stats = Counter()
    e, s, size = 5, 3, 712
    c, q = 3**e, 3**s
    scale, width = 3*2**7, 2**7
    # Partition exact witnesses by initial energy mod L, low word and signed X.
    bins = defaultdict(list)
    for r, t in product(axis(size, 2), axis(size, 4)):
        energy = first(r)+second(t)
        y = 16*t+3
        if energy % 3 or y % 3 == 0:
            continue
        word, start = divmod(energy, scale)
        bins[start, word % c, (8*r+2) % q, y % 3].append((word, r, t))
    lines = Counter()
    for (start, _, _, _), sites in bins.items():
        for (a, r, t), (b, rr, tt) in combinations(sites, 2):
            if a == b:
                continue
            dr, dt = rr-r, tt-t
            assert dr % q == 0 and dt % (q//3) == 0 and (b-a) % c == 0
            common = gcd(dr, dt)
            v, w = dr//common, dt//common
            assert common % width != 0 and v % 2 and w % 2
            assert ((4*r+1)*v+(48*t+9)*w+common*(2*v*v+24*w*w))*common == scale*(b-a)
            divisor = gcd(v, 12)
            step_r, step_t = 12*w//divisor, -v//divisor
            assert step_r % 2 == 0 and step_t % 2
            lines[start, dr, dt, b-a] += 1
            if stats["cycles"] < 60:
                values = [(first(r+i*step_r)+second(t+i*step_t)) % width for i in range(width)]
                assert len(set(values)) == width and len(set(values[::2])) == width//2
                stats["cycles"] += 1
            stats["pairs"] += 1
            stats["nonprimitive"] += common > q//3
            stats["negative"] += b < a
    for (_, dr, dt, _), count in lines.items():
        m = max(abs(dr), abs(dt))//gcd(dr, dt)
        assert count <= 1+F(3*size, m*width)
    assert stats["nonprimitive"] and stats["negative"]
    # The valuation cutoff is essential: a shift by 2^h need not have two odd components.
    assert (first(width)-first(0)) % width == 0
    print("pairs", len(bins), len(lines), max(lines.values()), dict(stats))


def cell_bound(omit, cut, advice=0, directions_only=False):
    """Use M/(3C) and a rectangular difference count, with outward rounding."""
    c_lo, c_hi = F(".3396"), F(".3397")
    ratio = 3**(2*omit+cut)
    pairs = F(4*ratio, 3)*F("1.000000000001")/c_lo**2
    cells = 1 if directions_only else 4
    square = F(cells*2**(67+advice), 2**396)*c_hi*(1+pairs)
    unit = 2**256
    selected = F(isqrt((square.numerator*unit**2)//square.denominator)+1, unit)
    tail = 0 if directions_only else F("9.39")/3**cut
    return POSITIONS*(selected+tail)


def bounds():
    assert 12*(1+166096402)*10**12 < 2**72
    assert 83048202+72 < 110944625
    assert 55151334+2*120 < 110944625
    assert 110944625+5 < 166096402
    assert 24*F(1, 8)**2 > F(".250001")
    assert 3*F(".3396")*F(".71005") > F(".625")
    assert (3*F(".3396"))**2*F(2, 3) > F(".626")
    assert F(".250001")+F(2, 3)*(3*F(".3397"))**2 < 1
    # The first and second banks have at most this many possible physical slots per draw.
    assert POSITIONS*2**67 < 2**93
    full = F(POSITIONS*2**67, 2**397)
    assert full < F(1, 2**304)
    for omit, cut in ((0, 70), (16, 59), (32, 49), (64, 27), (75, 20), (76, 19)):
        bound = cell_bound(omit, cut)
        print("class bound", omit, cut, float(bound))
        if omit == 0:
            assert bound < F(1, 2**80)
        if omit == 75:
            assert bound < F(".441")
    for advice in (128, 200, 238, 239):
        cut = min(range(1, 121), key=lambda v: cell_bound(0, v, advice))
        print("advice", advice, cut, float(cell_bound(0, cut, advice)))
    for omit in (0, 64, 80, 86, 87):
        print("projected direction", omit, float(cell_bound(omit, 0, directions_only=True)))



def ternary_field():
    """F_64 modulo the ninth cyclotomic polynomial, with a ninth root X."""
    def multiply(a, b):
        value = 0
        while b:
            if b & 1:
                value ^= a
            b >>= 1
            a <<= 1
            if a & 64:
                a ^= 73
        return value

    table = [[multiply(a, b) for b in range(64)] for a in range(64)]
    assert all(len(set(row)) == 64 for row in table[1:])
    roots = [1]
    for _ in range(8):
        roots.append(multiply(roots[-1], 2))
    assert len(set(roots)) == 9 and multiply(roots[-1], 2) == 1
    return table, roots


def spectral_controls():
    table, roots = ternary_field()
    stats = Counter()

    def transform(values, sign=1):
        out = []
        for k in range(9):
            value = 0
            for j, a in enumerate(values):
                value ^= table[a][roots[sign*j*k % 9]]
            out.append(value)
        return out

    def support(values):
        return [i for i, x in enumerate(transform(values)) if x]

    def rotate(values, offset):
        return values[offset:]+values[:offset]

    for mask in range(1, 511):
        binary = [mask >> i & 1 for i in range(9)]
        spectrum = transform(binary)
        assert transform(spectrum, -1) == binary
        assert all(table[x][x] == spectrum[2*k % 9] for k, x in enumerate(spectrum))
        if rotate(binary, 3) != binary:
            assert all(spectrum[k] for k in (1, 2, 4, 5, 7, 8))
            stats["primitive"] += 1
        denominator = [1 ^ table[3][z] for z in roots]
        assert all(denominator)
        left = [b*g for b, g in zip(binary, denominator, strict=True)]
        right = [f ^ g for f, g in zip(left, denominator, strict=True)]
        first_set, second_set = support(left), support(right)
        assert all(table[f][p] == 0 for f, p in zip(left, right, strict=True))
        for period in (1, 3):
            if rotate(binary, period) == binary:
                continue
            order = 2*period
            shifted = rotate(right, period)
            eligible = sum(1 for x, y in product(first_set, second_set)
                           for xx, yy in product(first_set, second_set)
                           if x != xx and (y-yy)*period % 9)
            total = 0
            power = left
            for i in range(6):
                cross = [table[f][p] for f, p in zip(power, shifted, strict=True)]
                assert any(cross)
                assert all(table[h][k] == 0 for h, k in zip(cross, rotate(cross, period), strict=True))
                width = len(support(cross))
                assert width**3 >= order
                total += width
                power = [table[x][x] for x in power]
                stats["descent"] += 1
            assert total*order <= 6*eligible
    # An undefined ratio can be assigned an artificial nonconstant value.
    denominator = [1 ^ z for z in roots]
    assert denominator[0] == 0 and all(denominator[1:])
    # One binary input does not force a single character to be binary everywhere.
    assert roots[0] == 1 and roots[1] not in (0, 1)
    # Exact sparse interpolation with fewer inputs than terms can vanish on a prefix.
    for k in range(1, 9):
        coeffs = [1]
        for root in roots[:k]:
            row = [0]*(len(coeffs)+1)
            for i, value in enumerate(coeffs):
                row[i] ^= table[value][root]
                row[i+1] ^= value
            coeffs = row
        values = transform(coeffs)
        assert not any(values[:k]) and values[k] and all(coeffs)
        stats["short"] += 1
    # Independent Frobenius collision count on several mixed periods.
    for modulus in (9, 13, 27, 39, 117, 169, 351, 507):
        orbit = [1]
        while (2*orbit[-1]) % modulus != 1:
            orbit.append(2*orbit[-1] % modulus)
        for period in (1, 3, 9, 13, 39):
            if modulus % period or modulus == period:
                continue
            orders = Counter()
            for gap in range(1, modulus):
                if gap*period % modulus == 0:
                    continue
                values = Counter(gap*c % modulus for c in orbit)
                assert len(set(values.values())) == 1
                orders[len(values)] += 1
                stats["collisions"] += len(values)
            low = min(orders)
            three = 3**valuation(period, 3)
            thirteen = 13**valuation(period, 13)
            assert low >= min(2*three, 12*thirteen)
    print("spectra", dict(stats))


def common_period(bits, mixed, ratio):
    terms = 2**bits
    period = 1
    for prime in ((3, 13) if mixed else (3,)):
        power = 1
        if ratio:
            # Every omitted order must have 2-orbit strictly above (2s²)^(3/2).
            while ((prime-1)*power)**2 <= (2*terms*terms)**3:
                power *= prime
        else:
            while (prime-1)*power <= terms:
                power *= prime
        period *= power
    return period


def spectral_bound(bits, mixed, ratio, extra):
    lo, hi = (F(".0786"), F(".079")) if mixed else (F(".3396"), F(".3397"))
    period = common_period(bits, mixed, ratio)
    words = 2**(396+extra)
    minimum = int(words/(period*hi))
    maximum = ceil(words/(period*lo))
    level = 83047800
    rate = F("30.865")/(level*F(".69314718"))
    assert 166096402-4 > 2*level+700
    assert (2*2**(2*bits) if ratio else 2*2**bits) < words/hi
    if minimum < 2:
        print("short fiber", bits, mixed, ratio, extra, period.bit_length(), minimum, maximum)
        return
    caps = {}
    for order in range(2, min(32, maximum)+1):
        collision = F(0)
        if maximum > 2**25:
            collision = F(comb(order, 2)*maximum.bit_length(), 25*(2**25-1))
        cap = comb(maximum, order)*factorial(order)*rate**order*ROUNDING/(1-collision)
        caps[order] = POSITIONS*cap*F(maximum, minimum)
    results = []
    for count in (1, 5):
        value, order, pivot = menu_bound(caps, count, maximum)
        results.append((float(value*maximum/minimum), order))
    print("character", bits, mixed, ratio, extra, period.bit_length(), minimum.bit_length(),
          minimum if minimum < 2**32 else None, results)
    if bits == 67 and mixed and extra:
        assert results[1][0] < .001


def spacing():
    rise = 16*F(".079")*F(SLOTS, 2**26)
    assert F(1, 4)+rise+F(1, 2**60) < F(".33")
    assert F(".33") < F(3, 8)
    assert F(7, 8)-F(1, 4) < 3*F(".3396")*F(".71005")
    assert F(".33") < 3*F(".3396")*F(".71005")
    print("input bytes", (15*(166096402+417)+7)//8)
    for mixed in (False, True):
        spectral_bound(67, mixed, False, 0)
        spectral_bound(67, mixed, True, 0)
    spectral_bound(60, True, True, 0)
    spectral_bound(66, True, True, 0)
    spectral_bound(67, True, True, 21)



def cubics():
    rng = Random(3232)
    stats = Counter()
    for s in (2, 3, 4):
        q = 3**s
        u = q*q
        modulus = u*u
        size = 8*((u-1)//8)
        r_axis, t_axis = axis(size, 2), axis(size, 8)
        inv8 = pow(8, -1, u)
        for _ in range(3):
            start = size**2//4
            start += (-start % 3)+3*rng.randrange(q)
            stride = rng.choice((1, 2, 4))
            slots = min(8, 1+(size**2//3-start)//(stride*u))
            totals = [0]*slots
            control = [0]*slots
            for h in range(q):
                points = range(-((h-t_axis.start)//q), (t_axis.stop-1-h)//q+1)
                label = 32*(start-second(h))+4
                z = square_root(label, 2*s)
                for sign in (-1, 1):
                    r = (sign*z-2)*inv8 % u
                    a = 4*r+1
                    inv = pow(a, -1, u)
                    slope = -(48*h+9)*inv % q
                    base, rem = divmod(first(r)+second(h)-start, u)
                    linear, derivative = divmod(a*slope+48*h+9, q)
                    assert rem == derivative == 0
                    quadratic = 2*slope*slope+24
                    assert quadratic % 3 == 0 and quadratic % 9
                    reciprocal = -4*q*slope*inv*inv % u
                    stats["blocks"] += 1
                    for y in points:
                        t = h+q*y
                        raw = r+q*slope*y
                        factor = inv+reciprocal*y
                        assert (4*raw+1)*factor % u == 1
                        defect = base+linear*y+quadratic*y*y
                        assert first(raw)+second(t)-start == defect*u
                        for j in range(slots):
                            target = start+j*stride*u
                            wrap = (defect-j*stride)*factor
                            high = raw-u*wrap
                            count = ((high-r_axis.start)//modulus
                                     -(high-r_axis.stop)//modulus)
                            assert count in (0, 1)
                            actual = centered(high, modulus)
                            assert count == int(actual in r_axis)
                            if count:
                                assert first(actual)+second(t) == target
                            root = square_root(32*(target-second(t))+4, 4*s)
                            expected = (sign*root-2)*pow(8, -1, modulus) % modulus
                            assert actual % modulus == expected
                            totals[j] += count
                            stats["checks"] += 1
                            wrong_slot = high-u*j*stride*reciprocal*y
                            wrong_energy = high+u*quadratic*y*y*factor
                            stats["mixed misses"] += count != int(centered(wrong_slot, modulus) in r_axis)
                            stats["quadratic misses"] += count != int(centered(wrong_energy, modulus) in r_axis)
                            if sign == 1:
                                square = 8*(target-second(t))+1
                                if square >= 0 and isqrt(square)**2 == square:
                                    control[j] += 1
            assert totals == control
            stats["slots"] += slots
            stats["hits"] += sum(totals)
    assert stats["mixed misses"] and stats["quadratic misses"]
    print("cubics", dict(stats))


def clip_bounds():
    small, large = F(".3396"), F(".3397")
    # Natural G and F clips, with slack for the endpoints.
    assert 2*F(".3535")**2 < F(".25") < F(".250001") < 2*F(".354")**2
    assert 24*F(".102")**2 < F(".25") < F(".250001") < 24*F(".103")**2
    assert F(".7081") < F(3, 4)*3*small
    assert F(".7069") > 3*large/2
    assert 1-F(1, 3*small) > F(1, 64)
    assert F(".2039") > large/8 and F(".2061") < 7*small/8
    assert F(1, 2)-large > large/8 and 2*small-F(1, 2) > large/8
    for denominator, run, goal in ((12, 9, 900), (192, 129, 210000)):
        # R=q/3, C=3R². Divide the lower count by C before rounding.
        units = F(1, denominator)-F(2, 2**20)
        groups = (F(1, 8)-F(2, 2**20))/run-F(1, 2**20)
        assert units*groups > F(1, goal)
        print("odd classes per C", float(units*groups), "threshold", 1/goal)
    assert 320*10**9*8*365*86400 < 2**67
    assert 3*small > 1 and 166096402//2 == 83048201
    assert SLOTS == 2**22



def factorial_value(n):
    value = 0
    while n:
        n //= 3
        value += n
    return value


def coefficient_value(i, inverse):
    if inverse:
        return i+factorial_value(2*i)-2*factorial_value(i)
    return i+factorial_value(2*i-2)-2*factorial_value(i-1)-valuation(i, 3)


def global_series(label, precision, inverse):
    """Tiny simultaneous square-root polynomials, ordinary powers of Y."""
    modulus = 3**precision
    z, y = lift(label, 3, precision)
    scale = y if inverse else z
    base = 3*pow(4*label, -1, modulus) % modulus
    coeffs = [scale]
    for i in range(1, precision):
        if inverse:
            term = comb(2*i, i)
        else:
            term = -2*(comb(2*i-2, i-1)//i)
        assert valuation(term, 3)+i == coefficient_value(i, inverse)
        coeffs.extend([0, scale*term*pow(base, i, modulus) % modulus])
    return coeffs


def evaluate(powers, value, modulus):
    result = 0
    for weight in reversed(powers):
        result = (result*value+weight) % modulus
    return result


def newton(values, precision):
    """Recover ordinary integer coefficients on the falling factorial basis."""
    modulus = 3**precision
    coeffs = []
    for i in range(len(values)):
        divisor = gcd(factorial(i), modulus)
        assert values[0] % divisor == 0
        reduced = modulus//divisor
        weight = (values[0]//divisor)*pow(factorial(i)//divisor, -1, reduced)
        coeffs.append(weight % reduced)
        values = [(b-a) % modulus for a, b in zip(values, values[1:])]
    while coeffs and coeffs[-1] == 0:
        coeffs.pop()
    return coeffs


def evaluate_newton(coeffs, value, modulus):
    result = 0
    for i in reversed(range(len(coeffs))):
        result = (coeffs[i]+(value-i)*result) % modulus
    return result


def degree_certificate(precision, degree, inverse):
    i = degree//2
    value = coefficient_value(i, inverse)
    assert degree % 2 == 0 and value+factorial_value(degree) == precision-1
    # For j>value the explicit 3^j already gives strict dominance.
    near = [coefficient_value(j, inverse)-i for j in range(i+1, value+1)]
    assert all(x > value-i for x in near)
    print("degree", precision, degree, factorial_value(degree), value-i, near)


def polynomial_controls():
    stats = Counter()
    for precision in (4, 8, 12, 16, 20, 24):
        modulus = 3**precision
        for label in (31, 127, 319, 415, 607):
            assert label % 3 == 1
            for inverse in (False, True):
                coeffs = global_series(label, precision, inverse)
                for shift in (-97, 0, 23):
                    def value(n):
                        arg = 16*(n+shift)+3
                        z, y = lift(label-3*arg*arg, 3, precision)
                        return y if inverse else z

                    sample = [value(n) for n in range(len(coeffs))]
                    falling = newton(sample, precision)
                    assert falling
                    for n in (-71, -5, 0, 2, len(coeffs), 293):
                        actual = value(n)
                        assert evaluate(coeffs, 16*(n+shift)+3, modulus) == actual
                        assert evaluate_newton(falling, n, modulus) == actual
                        stats["translated"] += 1
                    edge = len(falling)-1
                    assert evaluate_newton(falling[:-1], edge, modulus) != value(edge)
                    stats["essential"] += 1
                    if precision == 12 and label == 31 and shift == 0:
                        print("mini degree", inverse, edge)
    for s, size in ((2, 80), (3, 712), (4, 6400)):
        u, modulus = 3**(2*s), 3**(4*s)
        start = 3*((size**2+11)//12)
        label = 32*start+31
        roots = global_series(label, 4*s, False)
        reciprocal = global_series(label, 2*s, True)
        inv8 = pow(8, -1, modulus)
        r_axis = axis(size, 2)
        for stride in (1, 2, 5):
            slots = min(10, 1+(size**2//3-start)//(stride*u))
            for j in range(slots):
                count = truth = 0
                target = start+stride*u*j
                for t in axis(size, 8):
                    arg = 16*t+3
                    z = evaluate(roots, arg, modulus)
                    y = evaluate(reciprocal, arg, u)
                    high = (z+16*stride*u*j*y) % modulus
                    assert high == square_root(32*target+31-3*arg*arg, 4*s)
                    for sign in (-1, 1):
                        raw = (sign*high-2)*inv8
                        count += (raw-r_axis.start)//modulus-(raw-r_axis.stop)//modulus
                    discriminant = 8*(target-second(t))+1
                    truth += discriminant >= 0 and isqrt(discriminant)**2 == discriminant
                    stats["polynomial sites"] += 1
                assert truth == count
                stats["global slots"] += 1
                stats["global hits"] += count
    assert stats["global hits"]
    print("polynomials", dict(stats))
    degree_certificate(209590324, 209590326, False)
    degree_certificate(104795162, 104795162, True)
    assert pow(2, 2, 9) != 1 and pow(2, 12, 169) != 1
    assert all(pow(2, d, 13) != 1 for d in (1, 2, 3, 4, 6))
    # Fixed-width arrays, charging one full residue per coefficient.
    for degree1, degree2 in ((209590326, 104795162), (104795163, 52397581)):
        memory = (degree1+1)*((332192805+7)//8)+(degree2+1)*((166096403+7)//8)
        print("two global arrays", memory, "seconds once at 320 GB/s", memory/(320*10**9))



def universal_root(precision):
    """Interpolate in w, expand the Newton basis and keep the even part."""
    modulus = 3**precision
    values = [square_root(1-3*w*w, precision) for w in range(2*precision)]
    falling = newton(values, precision)
    powers = [0]*len(falling)
    basis = [1]
    for i, weight in enumerate(falling):
        for j, coefficient in enumerate(basis):
            powers[j] = (powers[j]+weight*coefficient) % modulus
        basis = [((basis[j-1] if j else 0)-i*(basis[j] if j < len(basis) else 0)) % modulus
                 for j in range(len(basis)+1)]
    return powers[::2]


def universal_controls():
    stats = Counter()
    for s, size in ((1, 8), (2, 80), (3, 712), (4, 6400)):
        u, modulus = 3**(2*s), 3**(4*s)
        polynomial = universal_root(4*s)
        inverse = [(1-2*i)*a % u for i, a in enumerate(polynomial)]
        for label in (31, 127, 319, 32*(3*((size**2+11)//12))+31):
            z, inv = lift(label, 3, 4*s)
            signs = Counter()
            roots = []
            clipped = []
            for t in axis(size, 8):
                arg = 16*t+3
                value = (arg*inv)**2 % modulus
                root = z*evaluate(polynomial, value, modulus) % modulus
                reciprocal = inv*evaluate(inverse, value, u) % u
                assert root*reciprocal % u == 1
                assert root == square_root(label-3*arg*arg, 4*s)
                for j in (1, 3, 8):
                    current = (root+16*u*j*reciprocal) % modulus
                    assert current == square_root(label+32*u*j-3*arg*arg, 4*s)
                    stats["shared"] += 1
                normals = [centered((sign*root-2)*pow(8, -1, modulus), modulus)
                           for sign in (-1, 1)]
                hits = sum(r in axis(size, 2) for r in normals)
                clipped.append(hits)
                signs[sum(normals) % modulus, hits % 2] += 1
                roots.append(root)
            assert len({value for value, _ in signs}) == 1
            stats["same sum"] += len(signs) > 1
            if (len(clipped) & (len(clipped)-1)) == 0:
                assert sum(clipped) % 2 == sum(comb(len(clipped)-1, i)*bit
                                               for i, bit in enumerate(clipped)) % 2
            row = roots[:8*s+1]
            total = 0
            for i in range(len(row)):
                total += row[0]*comb(len(roots), i+1)
                row = [(b-a) % modulus for a, b in zip(row, row[1:])]
            assert total % modulus == sum(roots) % modulus
            stats["interval sums"] += 1
    for bits in range(1, 9):
        length = 2**bits
        for site in range(length):
            assert comb(length-1, site) % 2
            stats["impulses"] += 1
    assert stats["same sum"]
    memory = 104795164*((332192805+7)//8)
    print("universal", dict(stats), "bytes", memory, "pass", memory/(320*10**9))



if __name__ == "__main__":
    incidence()
    line_oracle()
    windows()
    joined()
    normal_walks()
    pair_controls()
    bounds()
    spectral_controls()
    spacing()
    cubics()
    clip_bounds()
    polynomial_controls()
    universal_controls()
