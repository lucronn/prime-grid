"""Endpoint and interval identities for one twisted norm coefficient."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import comb, gcd, isqrt, prod
from random import Random

from flint import arb, ctx

from prime_moment_row import monomial
from prime_norm_half_lottery_common_guard import ceildiv, progression
from prime_norm_half_lottery_packed_residues import codebook, signed_lists
from prime_norm_prefix import H, LOSS
from prime_norm_window_masktrace import SLOTS, axis_inputs, trace_product
from prime_norm_window_middle import centered, power, site, times, trace
from primitive import divide, multiply

TAG = 0x20820cd24a0c145433


@lru_cache(maxsize=8192)
def tag(j):
    return monomial(j % SLOTS, TAG)


def tagged(counts):
    result = 0
    for j, value in counts.items():
        if value & 1:
            result ^= tag(j)
    return result


def aligned():
    from prime_norm_window_middle import labels

    stats = Counter()
    for n in range(2, 6):
        U = 3**n
        C = U//3
        q = 3*C*C
        for label in labels(n)[:3]:
            shift = (label-4-3*C*C)//96
            normal = [(3*i*i+i)//2 for i in range(-C, C)]
            free = [8*x*x+C*x for x in centered(C)]
            full = Counter(u+v-shift for u in normal for v in free)
            projected = Counter()
            for e, count in full.items():
                if e % C == 0:
                    projected[e//C] += count
            original = Counter()
            for x in centered(C):
                _, r, _, a = site(label, x, n)
                original.update([a, a+(U-r)//2])
            assert projected == original
            stats["pairs"] += len(normal)*len(free)
            for step in (1, 5):
                for a in (-1, 0, C-1):
                    left = [0, 0, 0]
                    for e, count in full.items():
                        if count % 2 and (e-C*step*a) % (q//3) == 0:
                            left[((e-C*step*a)//(q//3)) % 3] ^= 1
                    right = trace((v-step*a for v in original.elements()), U)
                    assert left[0] ^ left[2] ^ ((left[1] ^ left[2]) << 1) == right
                    for t in (0, 1, 2, 6):
                        rho = power(2, 5)
                        def phase(k):
                            return power(rho, k % 3)
                        numerator = 0
                        for v in original.elements():
                            j = (v*pow(step, -1, C)-a) % C
                            numerator ^= times(power(t, j), phase((v-step*(j+a))//C))
                        check = 0
                        for e, count in full.items():
                            if count % 2 == 0 or e % C:
                                continue
                            for j in range(C):
                                b = e-C*step*(a+j)
                                if b % (q//3) == 0:
                                    check ^= times(power(t, j), phase(b//(q//3)))
                        assert numerator == check
                        assert 1 ^ times(power(t, C), phase(-step))
                        stats["endpoints"] += 1
    print("aligned", dict(stats))


def triple(tag_value, phase):
    # Coordinates in the basis 1, rho of the order-three field.
    return ((tag_value, 0), (0, tag_value), (tag_value, tag_value))[phase % 3]


def plus(left, right):
    return left[0] ^ right[0], left[1] ^ right[1]


def scale(value, shift, phase):
    a, b = value
    left = divide(multiply(a, tag(shift)), TAG)[1]
    right = divide(multiply(b, tag(shift)), TAG)[1]
    return plus(triple(left, phase), triple(right, phase+1))


def pole_numerator(value, g, p):
    common = gcd(p, g)
    if value % common:
        return 0, 0
    length = p//common
    j = (value//common)*pow(g//common, -1, length) % length
    return triple(tag(j), (value-g*j)//p)


def poles():
    stats = Counter()
    assert tag(SLOTS) == 1
    for p in (3, 9, 27, 81, 243):
        for g in (1, 3, 5, 9, 15, 47, p, 3*p, -5):
            length = p//gcd(g, p)
            turn = -g*length//p
            for e in range(-p-2, p+3, max(1, p//23)):
                numerator = pole_numerator(e, g, p)
                brute = (0, 0)
                for j in range(length):
                    if (e-g*j) % p == 0:
                        brute = plus(brute, triple(tag(j), (e-g*j)//p))
                assert brute == numerator
                window = (0, 0)
                for j in range(15):
                    if (e-g*j) % p == 0:
                        window = plus(window, triple(tag(j), (e-g*j)//p))
                    if j not in (0, 2, 6, 14):
                        continue
                    answer = plus(numerator, scale(pole_numerator(e-g*(j+1), g, p), j+1, 0))
                    assert answer == plus(window, scale(window, length, turn))
                    stats["short windows"] += 1
                # Compare a physical-length row through a second geometric identity.
                shifted = plus(numerator, pole_numerator(e-g*SLOTS, g, p))
                step = plus(numerator, scale(pole_numerator(e-g, g, p), 1, 0))
                direct = triple(1, e//p) if e % p == 0 else (0, 0)
                assert step == plus(direct, scale(direct, length, turn))
                if g % (3*p) == 0:
                    assert shifted == (0, 0)
                stats["full corrections"] += shifted != (0, 0)
                stats["monomials"] += 1
    assert stats["full corrections"]
    print("poles", dict(stats))


def row_poles():
    stats = Counter()
    for size, primes in ((64, (5,)), (128, (5, 7)), (256, (5, 7, 11))):
        g = prod(primes)
        start = size*size//12
        for e in range(start, start+11):
            if gcd(96*e+31, g) != 1:
                continue
            left, right = axis_inputs(size, 96*e+31, primes)
            normal = [u for u, ok in left if ok]
            free = [v for v, _, ok in right if ok]
            energies = Counter(u+v-e for u in normal for v in free)
            for p in (27, 81, 243, 729, 2187):
                for step in (g, 3*g, 9*g):
                    width = p//gcd(p, step)
                    answer = (0, 0)
                    for offset, count in energies.items():
                        if count % 2:
                            a = pole_numerator(offset, step, p)
                            b = pole_numerator(offset-7*step, step, p)
                            answer = plus(answer, plus(a, scale(b, 7, 0)))
                    direct = trace_product(normal, free, {e+j*step: tag(j) for j in range(7)}, 3*p)
                    assert answer == plus(direct, scale(direct, width, -width*step//p))
                    stats["correction"] += answer != (0, 0)
                    stats["rows"] += 1
    assert stats["correction"]
    print("masked", dict(stats))


def pivots(value, size, row, a, b):
    """Label sets intersect once for row <= column, never otherwise."""
    lo, hi = 0, size
    while lo < hi:
        assert a and b and hi-lo < comb(a+b, a)
        middle = min(hi-1, lo+comb(a+b-1, a-1)-1)
        if (value <= middle if row else value >= middle):
            yield middle
        if value == middle:
            return
        if value < middle:
            hi = middle
            a -= 1
        else:
            lo = middle+1
            b -= 1


def fenwick(value, size, row):
    t = value+1
    while 0 < t <= size:
        yield t-1
        t += (t & -t) if row else -(t & -t)


def emit(value, size, row, rule):
    """For a normal start u and a free index v, compare u <= v < u+size."""
    block, digit = divmod(value, size)
    if rule == "dense":
        return range(value, value+size) if row else (value,)
    def labels(index, side):
        if rule == "tree":
            return pivots(index, size, side, 13, 13)
        return fenwick(index, size, side)
    terms = [(2*block)*size+t for t in labels(digit, row)]
    # On the second block require free_digit < start_digit.
    if row and digit > 0:
        terms.extend((2*block+1)*size+t for t in labels(digit-1, False))
    if not row:
        terms.extend((2*block-1)*size+t for t in labels(digit, True))
    return terms


def compare_tests():
    stats = Counter()
    for size in (3, 7, 15, 31):
        for rule in ("dense", "tree", "fenwick"):
            for u in range(-size, size+1):
                rows = set(emit(u, size, True, rule))
                for v in range(-size-1, 2*size+1):
                    cols = set(emit(v, size, False, rule))
                    assert len(rows & cols) == int(u <= v < u+size)
                    stats[rule] += 1
    rng = Random(238)
    assert comb(24, 12) < SLOTS+1 <= comb(26, 13)
    for a, b in ((3, 3), (4, 6), (13, 13)):
        size = min(SLOTS, comb(a+b, a)-1)
        cases = [(i, j) for i in range(size) for j in range(size)] if size < 500 else [
            (rng.randrange(size), rng.randrange(size)) for _ in range(500)]
        cases.extend([(0, 0), (0, size-1), (size-1, size-1), (size-1, 0)])
        for i, j in cases:
            x = set(pivots(i, size, True, a, b))
            y = set(pivots(j, size, False, a, b))
            assert len(x) <= a and len(y) <= b
            assert len(x & y) == int(i <= j)
            stats["pivots"] += 1
    for u in (0, -1, 1, -SLOTS, SLOTS-1, 2**60, -2**60):
        for v in (u-1, u, u+1, u+SLOTS-1, u+SLOTS):
            left = set(emit(u, SLOTS, True, "tree"))
            right = set(emit(v, SLOTS, False, "tree"))
            assert max(len(left), len(right)) <= 26
            assert len(left & right) == int(u <= v < u+SLOTS)
            stats["physical"] += 1
    print("comparison", dict(stats))


def lookup(values, e, g, width, primes, normal, rule, fault=None):
    """Return a list of (axis value, matching key, tag exponent)."""
    wheel = prod(primes)
    assert g % wheel == 0
    book = codebook(e % wheel, primes)
    size = len(book)
    entries = []
    for value in values:
        residue = value if normal else e-value
        if fault == "complement" and not normal:
            residue += 1
        upper, lower = divmod(residue % g, wheel)
        if lower not in book:
            continue
        u = (e-value)//g if normal else value//g
        if fault == "floor" and normal:
            u = ceildiv(e-value, g)
        for label in emit(u, width, normal, rule):
            key = (label*(g//wheel)+upper)*size+book[lower]
            entries.append((value, key, -u if normal else u))
    return entries


def intersect(first, second):
    right = defaultdict(list)
    for value, key, j in second:
        right[key].append((j, value))
    return Counter((i+j, a, b) for a, key, i in first for j, b in right[key])


def coefficient(first, second, trit):
    """Independent cyclic multiplication followed by the order-three trace."""
    left, right = Counter(), Counter()
    for axis, entries, sign in ((left, first, 1), (right, second, -1)):
        for _, key, j in entries:
            axis[(sign*key) % (3*trit)] ^= tag(j)
    answer = (0, 0)
    for index, value in left.items():
        for phase in range(3):
            other = right[(phase*trit-index) % (3*trit)]
            answer = plus(answer, triple(divide(multiply(value, other), TAG)[1], phase))
    return answer


def packed_tests():
    stats = Counter()
    for primes in ((5,), (5, 7), (11, 13)):
        wheel = prod(primes)
        for stride in (1, 2, 5):
            g = wheel*stride
            for width in (3, 7, 15):
                for e in (0, g-1, g, 2*g+1, 6*g+3, 15*g-2):
                    if gcd(96*e+31, wheel) != 1:
                        continue
                    normal, free = signed_lists(e+(width-1)*g)
                    truth = Counter()
                    for a in normal:
                        for b in free:
                            j, r = divmod(a+b-e, g)
                            if r == 0:
                                if 0 <= j < width:
                                    truth[j, a, b] += 1
                                else:
                                    stats["outside"] += 1
                    marks = Counter()
                    for (j, a, b), count in truth.items():
                        marks[j] += count
                    stats["first"] += marks[0]
                    stats["last"] += marks[width-1]
                    stats["points"] += sum(marks.values())
                    for rule in ("dense", "tree", "fenwick"):
                        def side(is_left, fault=None):
                            return lookup(normal if is_left else free, e, g, width,
                                          primes, is_left, rule, fault)
                        left, right = side(True), side(False)
                        assert intersect(left, right) == truth
                        keys = [k for _, k, _ in left+right]
                        trit = 1
                        while trit <= max(keys, default=0)-min(keys, default=0):
                            trit *= 3
                        assert coefficient(left, right, trit) == (tagged(marks), 0)
                        if trit > 1:
                            stats["short failures"] += coefficient(left, right, trit//9 or 1) != (tagged(marks), 0)
                        if rule == "tree":
                            assert len(left) <= 26*len(normal) and len(right) <= 26*len(free)
                            stats["wrong floor"] += intersect(side(True, "floor"), right) != truth
                            stats["wrong complement"] += intersect(left, side(False, "complement")) != truth
                        stats["products"] += 1
    assert all(stats[k] for k in ("first", "last", "outside", "short failures",
                                  "wrong floor", "wrong complement"))
    print("packed", dict(stats))


def twisted(left, right, g, e):
    """Compute [Z^e] of a product modulo Z^g=T via independent folds."""
    x, y = Counter(), Counter()
    for seq, poly in ((left, x), (right, y)):
        for a in seq:
            turn, r = divmod(a, g)
            poly[r] ^= tag(turn)
    result = 0
    for r, mask in x.items():
        v = multiply(mask, y[(e-r) % g])
        result ^= divide(v << int(r > e), TAG)[1]
    return result


def guarded():
    stats = Counter()
    for n, strips, guards in ((7, 4, (11, 17)), (15, 8, (23, 29)), (7, 7, (11,))):
        for g in range(16, 122):
            for e in range(g):
                label = 96*e+31
                if any((label+96*g*(n+j)) % p or g % p == 0 for j, p in enumerate(guards)):
                    continue
                assert all(gcd(label+96*g*j, prod(guards)) == 1 for j in range(n))
                clean = all((label+96*g*(n+j)) % (p*p) for j, p in enumerate(guards))
                end = e+(n-1)*g
                normal, free = signed_lists(end)
                block = (len(guards)+1)*g
                actual = 0
                count = Counter()
                for start in range(0, end+1, block):
                    l = [x for x in normal if start <= x < start+block]
                    r = [y for y in free if y <= end-start]
                    actual ^= twisted(l, r, g, e)
                    stats["strips"] += 1
                    for a in l:
                        for b in r:
                            if (a+b-e) % g == 0:
                                count[(a+b-e)//g] += 1
                assert max(count, default=0) < n+len(guards)
                assert ceildiv(end+1, block) <= strips
                assert tagged(count) == actual
                ordinary = Counter((a+b-e)//g for a in normal for b in free
                                   if a+b <= end and (a+b-e) % g == 0)
                if clean:
                    assert count == ordinary
                    stats["clean"] += 1
                else:
                    stats["missing lift"] += count != ordinary
                stats["panels"] += 1
    assert stats["clean"] and stats["missing lift"]
    print("guards", dict(stats))


def polynomial_tests():
    """Test two different cutoff formulas, including reduction by a separable polynomial."""
    stats = Counter()
    for s in (4, 8, 16):
        n = s-1
        for g in (6, 11, 16):
            for e in range(1, g):
                left, right = signed_lists(e+(n-1)*g)
                energies = Counter(a+b for a in left for b in right)
                expected = Counter({j: energies[e+g*j] for j in range(n)})
                selected = Counter()
                folded = Counter()
                for energy, count in energies.items():
                    j, rem = divmod(energy, g)
                    if rem == e:
                        folded[j] += count
                        if comb(j+s+1, s) % 2:
                            selected[j] += count
                assert expected == selected
                stats["fold errors"] += tagged(folded) != tagged(selected)
                # A separable algebra stores all turns, including the clipped ones.
                scale_factor = 2*s
                modulus_degree = scale_factor*g
                values = Counter()
                for energy, count in energies.items():
                    values[energy*scale_factor] = count % 2
                for i in range(max(values), modulus_degree-1, -1):
                    value = values.pop(i, 0)
                    if value:
                        j = i-modulus_degree
                        values[j+1] ^= value
                        values[j] ^= divide(value << 1, TAG)[1]
                assert values[e*scale_factor] == tagged(folded)
                stats["separable"] += 1
    assert stats["fold errors"]
    print("polynomial", dict(stats))



def canonical_tables(p):
    squares = {x*x % p for x in range(p)}
    triples = {3*x % p for x in squares}
    nonsquare = next(x for x in range(1, p) if x not in squares)
    tables = {}
    for target in (1, nonsquare):
        values = sorted(x for x in squares if (target-x) % p in triples)
        tables[target] = {x: i for i, x in enumerate(values)}
    return squares, triples, nonsquare, tables


def canonical_tests():
    from structure import primes_through

    stats = Counter()
    for p in primes_through(127)[2:]:
        squares, triples, nonsquare, tables = canonical_tables(p)
        for n in range(1, p):
            t = 1 if n in squares else nonsquare
            factor = t*pow(n, -1, p) % p
            assert factor in squares
            accepted = {x for x in squares if (n-x) % p in triples}
            image = {factor*x % p for x in accepted}
            assert image == set(tables[t])
            stats["labels"] += 1
            stats["points"] += len(image)
            stats["zero lost"] += 0 in accepted or n in accepted
            stats["wrong class"] += {x*pow(n, -1, p) % p for x in accepted} != set(tables[1])
    assert stats["wrong class"] and stats["zero lost"]
    print("tables", dict(stats))


def separate_codes():
    stats = Counter()
    for primes in ((5, 7), (11, 13), (5, 7, 11)):
        wheel = prod(primes)
        tables = {p: canonical_tables(p) for p in primes}
        for e in (0, 21, 75, 128, 539):
            for step in (3, 5, 7, 15, 35):
                count = 15
                end = e+(count-1)*step
                normal, free = signed_lists(end)
                bound = ceildiv(end+1, wheel)
                radix = prod(max(map(len, tables[p][3].values())) for p in primes)
                first, second = [], []
                truth = Counter()
                for j in range(count):
                    target = e+j*step
                    label = 96*target+31
                    if gcd(label, wheel) > 1:
                        stats["screened"] += 1
                        continue
                    cells = []
                    for p in primes:
                        squares, _, nonsquare, book = tables[p]
                        t = 1 if label % p in squares else nonsquare
                        cells.append((p, t*pow(label, -1, p) % p, book[t]))
                    def encode(a):
                        high, low = divmod(a, wheel)
                        code = 0
                        for p, factor, book in cells:
                            digit = book.get((96*low+4)*factor % p)
                            if digit is None:
                                return None
                            code = code*len(book)+digit
                        return (j*bound+high)*radix+code
                    for values, output, left in ((normal, first, True), (free, second, False)):
                        for a in values:
                            if a <= target:
                                key = encode(a if left else target-a)
                                if key is not None:
                                    output.append((a, key, j if left else 0))
                    truth[j] = sum(a+b == target for a in normal for b in free)
                    stats["retained"] += 1
                trit = 1
                while trit < count*bound*radix:
                    trit *= 3
                assert coefficient(first, second, trit) == (tagged(truth), 0)
                pairs = intersect(first, second)
                direct = Counter()
                for (j, a, b), total in pairs.items():
                    assert a+b == e+j*step
                    direct[j] += total
                assert direct == truth
                stats["integer pairs"] += sum(direct.values())
                stats["rows"] += 1
    print("separate", dict(stats))


def guard_bounds():
    flags = progression(2**25, 5)
    k = H//2
    d = k-48574621
    for strips in (16, 24, 32):
        count = ceildiv(SLOTS, strips)-1
        limit = SLOTS+count
        supply = flags.count(1, (limit-5)//6+1)
        assert supply >= count
        outstanding = count
        failure = F()
        for upper in range(2**25, limit, -2**16):
            lower = max(limit, upper-2**16)
            available = flags.count(1, (lower-5)//6+1, (upper-5)//6+1)
            take = min(outstanding, available)
            failure += F(take, lower)
            outstanding -= take
            if not outstanding:
                break
        assert not outstanding
        failure += F(1, 2**300)
        distance = 3*(d-25*count-1)-H-24
        double = F(count, limit**2)+F(1, 2**300) if supply >= 2*count else None
        print("strips, slots, primes, one, two, squared margin",
              strips, count, supply, float(failure), float(double) if double else None, distance)
        assert ceildiv(SLOTS, count+1) == strips
        if strips == 32:
            assert distance > 60 and double < F(1, 2**27)
            assert F(".52523198")-failure > F(".50")


def physical():
    ctx.prec = 144
    k = H//2
    log3 = arb(3).log()/arb(2).log()
    h = 2063687
    assert F(1, 3)/F(".03240017066179") < 11
    assert F(11**5, 5) < 2**15
    bits = H-36-2*h+15
    assert (206986252-1)*log3 > bits
    assert 206986395-206986252 == 143
    assert H//16+29*2**16+1 < 23000000
    assert k-18-h-9 > 164032700
    assert 2**23*2**(368+1) < 2**400
    assert F(1, 12)+F(1, 2**34)*3 < F(1, 10)
    assert 2*comb(24, 12) < SLOTS+1
    assert 332183723 < H-40
    extended = H-36-3+23-2*12655525+18
    assert 12**5 < 2**18
    exponent = 193620855
    assert (exponent-2)*log3 < extended < (exponent-1)*log3
    print("code bits, ternary levels, individual bits, levels", bits, 206986252, extended, exponent)
    # Check inverse completion and ternary phase margins.
    for drop in (1301888, 2603929):
        depth = 209590324-drop-1
        assert depth*log3/2-(k+368) < -1000000
        assert depth*log3-(k-18)-800010 > 120000000
        assert depth*log3/2-(k+368)+128*log3+65 < -500000
    # Widths for tent centers and high-frequency tails at history length 2^67.
    assert 3*SLOTS < 2**25
    assert 2*(6+25+67+1)+67 < 266
    assert 600-(6+25+67+1+67) > 430
    assert 3000-1800 > 700
    assert 3**129 > 2**204
    assert 2**46 % 9 != 1
    assert F(1, 2)*(F(".5272339")-F(1, 256)) > F(".26166")
    assert F(2)*F("30.865")*F(2**25, 2**25-1)**12/((k+99)*F(".69314718")) < F("5.37e-7")
    assert 320*10**9*8*366*86400 < 2**67
    for extra in (0, 25*(ceildiv(SLOTS, 32)-1)+1):
        d = k-48574621-extra
        assert 3*d-H-24 > 60
        for broad in ((False, True) if not extra else (True,)):
            max_bits = H if broad else H-32
            prefix, final = max_bits-d-1, d-2
            squares, linear = 2*prefix+final, 3*prefix+final
            for unit in (F(".001"), 0):
                available = 290*86400-3*3600-60-4*SLOTS*F(".001")
                available -= 2*(squares*F(".0066899224")+linear*unit)
                print("broad, extra, proof, seconds", broad, extra, squares, linear, float(available))
    single = F(1)/(F(".03240017180909")*H*F(".693147180559946"))-F(1, 2**180)
    high = F(1)/(F(".03240017066179")*(H-33)*F(".693147180559945"))
    pair = high**2+F(1, 2**180)
    false_mark = high*(H-33)/(H-289)/2**25+F(1, 2**127)
    net = (3*SLOTS*single-SLOTS*(SLOTS-1)*pair)/4-SLOTS*false_mark-LOSS-F(1, 2**100)
    assert net > F(".52523198")
    print("net", float(net))



def variance_tests():
    import numpy as np

    stats = Counter()
    for primes in ((5,), (7, 11), (5, 7, 11), (11, 13)):
        period = prod(primes)
        residues = np.arange(period)
        squares = set(int(x*x % period) for x in residues)
        for step, initial, scale, other in ((6, 1, 4, 3), (16, 3, 3, 4)):
            q = ((step*residues+initial)**2*scale) % period
            mask = np.array([int(x*pow(other, -1, period) % period in squares)
                             for x in range(period)])
            density = mask.mean()
            ft = np.fft.fft(mask)/period
            full = np.array([mask[(v-q) % period].sum() for v in residues])
            units = np.gcd(residues, period) == 1
            inverse = prod(p/(p-1) for p in primes)
            assert min(full[units])/period+1e-12 >= density/inverse**2
            assert max(full[units])/period <= density*inverse**2+1e-12
            for length in (1, period//3, period-1, period, 2*period+3, 7*period):
                for start in (-3, 0, 7):
                    partial = q[np.arange(start, start+length) % period]
                    counts = np.array([mask[(v-partial) % period].sum() for v in residues])
                    exact = ((counts-length*full/period)**2).mean()
                    masses = np.bincount(partial, minlength=period)-length*np.bincount(q, minlength=period)/period
                    energy = np.abs(np.fft.fft(masses))**2
                    spectral = np.sum(np.abs(ft)**2*energy)
                    assert abs(exact-spectral) < 1e-7
                    if length % period == 0:
                        assert exact == 0
                        stats["wrong mean"] += (counts != length*density).any().item()
                    for u in range(2, period+1):
                        if period % u:
                            continue
                        subset = np.gcd(residues, period) == period//u
                        h = sum(u % p == 0 for p in primes)
                        tail = length % u
                        assert energy[subset].sum() <= 2**h*tail*(u-tail)+1e-6
                        costs = prod(1+2/p**0.5 for p in primes if u % p == 0 and p % 4 == 1)
                        assert u*(np.abs(ft[subset])**2).max() <= density**2*costs+1e-10
                        stats["bands"] += 1
                    stats["vectors"] += 1
    assert stats["wrong mean"]
    print("centered variance", dict(stats))


def sieve_limits():
    from prime_norm_half_lottery_common_guard import UNIT, census

    ctx.prec = 144
    stops = (230250000, 245000000)
    one = census(1, stops)
    five = census(5, stops)
    k = H//2
    for bound in stops:
        count, low, high, _ = [a+b for a, b in zip(one[bound], five[bound])]
        lower = low//UNIT
        upper = ceildiv(high, UNIT)
        if bound == stops[0]:
            assert count == 12655525 and upper < H-40, (count, upper)
        assert lower > k+400+48574163
        log2 = arb(2).log()
        variance = (count*arb(3).log()+2*arb(bound).sqrt()/3)/log2
        # Two axes, two sizes, two cutoffs and 2^23 positions. 288² < 2^17.
        error = upper+variance+17+26-(k+400+48397900)-(k-21)
        assert error < -160
        lower_terms = k-21-count-9
        upper_terms = k-18-count+12
        print("partner cutoff, primes, bits, log risk, log counts", bound, count, lower, upper,
              float(error), lower_terms, upper_terms)



def hash_index(value, multiplier, bits, kept):
    return ((multiplier*value) % (1 << bits)) >> (bits-kept)


def hash_tests():
    from itertools import combinations

    stats = Counter()
    for bits in range(1, 8):
        length = 1 << bits
        pairs = list(combinations(range(length), 2))
        for kept in range(1, bits+1):
            seen = Counter()
            for multiplier in range(1, length, 2):
                groups = defaultdict(list)
                for value in range(length):
                    groups[hash_index(value, multiplier, bits, kept)].append(value)
                for group in groups.values():
                    seen.update(combinations(group, 2))
            for a, b in pairs:
                assert seen[a, b]*(1 << kept) <= length
                if (b-a) % (1 << (bits-kept)) == 0:
                    assert not seen[a, b]
                    stats["excluded differences"] += 1
                stats["probabilities"] += 1

    for e, g, count in ((13, 3, 7), (0, 7, 7), (51, 11, 3), (35, 5, 15)):
        end = e+(count-1)*g
        bits = end.bit_length()
        normal, free = signed_lists(end)
        for kept in (2, bits-1, bits):
            trit = 1
            while trit < count*2**kept:
                trit *= 3
            for multiplier in range(1, 1 << bits, 2):
                first, second = [], []
                truth = Counter()
                for j in range(count):
                    target = e+j*g
                    if gcd(96*target+31, 35) != 1:
                        continue
                    book = codebook(target % 35, (5, 7))
                    def key(value):
                        return (j << kept)+hash_index(value, multiplier, bits, kept)
                    for x in normal:
                        if x <= target and x % 35 in book:
                            first.append((x, key(x), j))
                    for y in free:
                        if y <= target and (target-y) % 35 in book:
                            second.append((y, key(target-y), 0))
                    truth[j] = sum(x+y == target for x in normal for y in free)
                pairs_found = intersect(first, second)
                marked = Counter()
                extra = 0
                for (j, x, y), c in pairs_found.items():
                    marked[j] += c
                    extra += c*int(x+y != e+j*g)
                assert sum(marked.values()) == sum(truth.values())+extra
                answer = coefficient(first, second, trit)
                assert answer == (tagged(marked), 0)
                if not extra:
                    assert marked == truth
                    stats["clean"] += 1
                else:
                    assert kept < bits
                    stats["alias"] += 1
                    stats["wrong"] += answer != (tagged(truth), 0)
                stats["rows"] += 1
    assert stats["wrong"] and stats["clean"]
    print("hashed", dict(stats))
    log3 = arb(3).log()/arb(2).log()
    for count_bits, depth in ((153440889, 193620978), (152675756, 192655488)):
        kept = 2*count_bits+23+1+162
        assert (depth-2)*log3 < kept+23 < (depth-1)*log3
        assert kept < H-39
        assert 23+2*count_bits+2-kept == -161
        print("index bits, trace depth", kept, depth)
    assert ceildiv(H-40, 8) == 41524100



if __name__ == "__main__":
    aligned()
    poles()
    row_poles()
    compare_tests()
    packed_tests()
    guarded()
    polynomial_tests()
    canonical_tests()
    separate_codes()
    guard_bounds()
    physical()
    variance_tests()
    sieve_limits()
    hash_tests()
