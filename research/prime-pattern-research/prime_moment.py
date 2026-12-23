"""Wheel phases, integer windings and cross-checks of short norm summaries."""

from collections import Counter
from cmath import exp, pi
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from math import comb, factorial, isqrt, prod
from operator import xor

from prime_cache_edges import D, actual_points
from prime_cache_period_check import omitted, product as tree_product
from prime_cube_compact import (
    CAPS, EPS, SLOTS, artin_schreier_basis, density, exceptions, marker_losses,
    prefix_data, primes_through,
)
from quadratic_line_radius_strip_singular_one_word import Circle48, decode
from theta_decode import Field


CHUNKS = ((97, 6), (257, 8), (673, 9))
ORDER = 2**24+1


def prime_floors(primes):
    for row in prefix_data(primes):
        pass
    lo, hi = density(row)
    ordinary = marker_losses(SLOTS, row[0], hi)[0]
    print("mean and ordinary charge", float(SLOTS*lo), float(ordinary))
    assert SLOTS*lo > F(".8995") and SLOTS*hi < F(".9")
    # The two-mark test uses a separate four-row upper on dependent five-sets.
    polynomials = {2: (1, -1, 0, 2, -5),
                   3: (1, -1, 1, -2, 5, -11),
                   4: (1, -1, 1, -1, 0, -1),
                   6: (1, -1, 1, -1, 1, -1)}
    for capacity, coefficients in polynomials.items():
        for z in range(129):
            lower = sum(c*comb(z, j) for j, c in enumerate(coefficients, 1))
            assert lower <= int(1 <= z <= capacity)
        rate = F(0)
        for j, c in enumerate(coefficients, 1):
            dep = exceptions(SLOTS, j, CAPS)
            total = comb(SLOTS, j)
            if c >= 0:
                rate += c*(total-dep)*(1-EPS)*lo**j
            elif j == 5:
                rate += c*(1+EPS)*((total-dep)*hi**j+dep*hi**4)
            else:
                extra = {2: 0, 4: 1100, 6: 200000}[j]
                rate += c*((1+EPS)*total+extra*dep)*hi**j
        base = rate-ordinary-F(".002002")
        debit = F(1, 2**35) if capacity == 2 else F(1, 2**30)
        floor = base-debit
        assert floor > F(1, 2)
        print("capacity, uniform, net", capacity, float(rate), float(floor))
        if capacity == 2:
            # Cyclic geometric envelope, then real-frequency smoothing.
            assert 2**102//(2048*ORDER) >= 2**66
            assert F(2048*ORDER, 2)*(1+F(1, 2**66)) < 2**35
            assert 1+2*2**35*(1+102*F(".694")) < 2**43
            assert 166_096_854+140 < 102*2**21
            assert 51*(75*F(1, 2**30)+F(1, 2**65))+F(8, 2**65) < F(1, 2**18)
            assert 23*F(3, 4)**512 < F(1, 2**190)
            price = 69*F("1.415")/2**18
            print("winding transfer and floor", float(price), float(floor-price))
            assert floor-price > F(1, 2)


def wheel(primes):
    wheel = tree_product(primes[1:])
    assert wheel.bit_length() == 1510927
    assert prod(p for p, _ in CHUNKS) == ORDER
    field = Circle48()
    alpha = field.generator(ORDER)
    basis = artin_schreier_basis(field)
    chunks = []
    addresses = {0, SLOTS-1, SLOTS//2, SLOTS//2-1}
    offset = 0
    for p, width in CHUNKS:
        assert p in primes and 2**width <= p-1 < 2**(width+1)
        nonsquare = next(u for u in range(2, p) if pow(u, (p-1)//2, p) != 1)
        for target in (1, nonsquare):
            forbidden = {target, p-target} if p == 257 else set()
            assert omitted(p, target) == forbidden
        part = wheel//p
        scale = pow(2, D+1, p)*int(part % p) % p
        digits = [(2**j*pow(scale, -1, p)) % p for j in range(width)]
        for j, c in enumerate(digits):
            delta = part*c
            assert 0 < delta < wheel and not delta % part
            assert int(delta % p)*pow(2, D+1, p) % p == 2**j
            addresses.add(1 << (offset+j))
        # Fixed public codewords for checking admissible address components.
        root = field.power(alpha, ORDER//p)
        table = {}
        symbol = root
        for value in range(2**width):
            coeff = sum(c for i, c in enumerate(digits) if value >> i & 1)
            assert (1+coeff*scale) % p == value+1
            assert symbol not in table
            table[symbol] = value
            symbol = field.mul(symbol, root)
        assert 1 not in table
        chunks.append((p, offset, width, table))
        offset += width
    assert offset == 23 and 1+96 == 97 and 96 < 2**7
    assert sum(len(table) for _, _, _, table in chunks) == 832
    tags = {}
    for address in sorted(addresses):
        residue = 0
        for p, shift, width, _ in chunks:
            value = 1+((address >> shift) % (1 << width))
            part = ORDER//p
            residue += value*part*pow(part, -1, p)
        tag = field.power(alpha, residue % ORDER)
        assert tag not in tags
        tags[tag] = address
    count = 0
    for size in range(3):
        for selected in combinations(tags, size):
            roots = decode(field, basis, reduce(xor, selected, 0))
            assert roots == set(selected)
            recovered = set()
            for root in roots:
                assert field.power(root, ORDER) == 1
                value = sum(table[field.power(root, ORDER//p)] << shift
                            for p, shift, _, table in chunks)
                recovered.add(value)
            assert recovered == {tags[t] for t in selected}
            count += 1
    print("physical chunks, bits, packed bytes, support tests", len(chunks), offset, 832*6, count)
    small = (5, 7, 11, 13)
    counts = [p-max(len(omitted(p, n)) for n in range(1, p)) for p in small]
    assert counts == [3, 3, 5, 5] and len(omitted(5, 2)) == 2
    period = 3*257*prod(small)
    repair = 2*prod(counts)*((2**25-1)//period+1)
    assert repair+1 <= 7803 and 832889**2 > 2**25
    print("extra alias pairs at most, reserved primes", repair, 7803)


def subset_totals(steps):
    totals = [0]
    for step in steps:
        totals += [value+step for value in totals]
    return totals


def small_circles(primes):
    field = Field(8)
    alpha = field.generator(17)
    basis = artin_schreier_basis(field)
    powers = [field.power(alpha, i) for i in range(17)]
    for size in range(3):
        for roots in combinations(powers[1:], size):
            assert decode(field, basis, reduce(xor, roots, 0)) == set(roots)
    m = 64*3*5*17
    origin = next(a for a in range(31, m, 64) if a % 3 == 1 and a % 5 == 2 and a % 17 == 1)
    tweaks = [m//17*(2**j*pow(m//17, -1, 17) % 17) for j in range(4)]
    denoms = primes[-4:]
    scale = prod(denoms)
    stats = Counter()
    for k in (14, 15):
        xbound = 1 << (2*k)
        edge = 7*xbound//8
        length = xbound//(256*m)
        stride = 2048
        nums = []
        for j, r in enumerate(denoms):
            target = r*2**j//(12*stride)
            nums.append(target+(r*2**j-target) % 17)
        assert all(1 <= b <= r//stride for b, r in zip(nums, denoms))
        high = [scale//r*b for r, b in zip(denoms, nums)]
        steps = [m*(stride*length*b//r) for r, b in zip(denoms, nums)]
        sums = subset_totals(high)
        assert all(h % 17 == scale*i % 17 for i, h in enumerate(sums))
        left = {}
        for x in range(1, isqrt((edge-1)//4)+1, 2):
            u = 4*x*x
            winding, pos = divmod(scale*((u-4)//8), xbound)
            assert pos not in left
            left[pos] = (u, winding)
        right = []
        for y in range(1, isqrt((edge-1)//3)+1, 2):
            v = 3*y*y
            winding, pos = divmod(scale*((v-3)//8), xbound)
            right.append((v, winding, pos))
        for mode in ("wheel", "winding"):
            shifts = [s+t if mode == "wheel" else s for s, t in zip(steps, tweaks)]
            offsets = [xbound*h-scale*(s//8) for h, s in zip(high, shifts)]
            indices = subset_totals(shifts)
            assert len(set(indices)) == 16
            masks = subset_totals(offsets)
            for j in range(8):
                anchor = ((3*xbound//4+m-1)//m+j)*m+origin
                labels = [anchor+s for s in indices]
                assert max(labels) < edge
                assert all(n % 24 == 7 and n % 5 == 2 for n in labels)
                if mode == "wheel":
                    assert [n % 17 for n in labels] == list(range(1, 17))
                else:
                    assert {n % 17 for n in labels} == {1}
                points = actual_points(labels)
                counts = Counter(i for i, _, _ in points)
                marked = [i for i, n in counts.items() if n % 2]
                tags = [powers[n % 17] if mode == "wheel" else powers[h % 17]
                        for n, h in zip(labels, sums)]
                expected = reduce(xor, (tags[i] for i in marked), 0)
                base, target = divmod(scale*((anchor-7)//8), xbound)
                result = wrong = early = visits = 0
                for i, shift in enumerate(masks):
                    turns, offset = divmod(shift, xbound)
                    for v, vy, pos in right:
                        key = (target-pos-offset) % xbound
                        if key in left:
                            u, ux = left[key]
                            assert u+v == labels[i]
                            carry = (key+pos+offset)//xbound
                            assert ux+vy+turns+carry == base+sums[i]
                            if mode == "wheel":
                                result ^= field.mul(powers[u % 17], powers[v % 17])
                            else:
                                result ^= powers[(ux+vy+turns+carry-base) % 17]
                                early ^= powers[(carry-base) % 17]
                            visits += 1
                        wrong_key = (target-pos+offset) % xbound
                        if wrong_key in left:
                            wrong ^= tags[i]
                assert visits == len(points) and result == expected
                if len(marked) <= 2:
                    assert decode(field, basis, result) == {tags[i] for i in marked}
                    stats["small supports"] += 1
                stats["wrong sign"] += wrong != expected
                if mode == "winding":
                    stats["premature reduction"] += early != expected
                    stats["ordinary circle"] += len(points) % 2 != expected
                stats["even nonempty"] += sum(n % 2 == 0 for n in counts.values())
                stats["records"] += visits
                stats["labels"] += len(labels)
    assert all(stats.values())
    print("two circle controls", dict(stats))


def rounded_lows():
    # Directly sum the stochastic nearest-neighbour law, independently of
    # the triangular envelope, and compare the exact signed-lift decoder.
    freq_cases = signed = negative = 0
    for q in (32, 64):
        for r in (5, 7, 11):
            for f in range(-q//2+1, q//2+1):
                h = (f*pow(q, -1, r)+r//2) % r-r//2
                total = 0j
                for v in range(1, r):
                    l, rho = divmod(q*v, r)
                    total += sum(w*exp(2j*pi*f*(l+j)/q) for j, w in enumerate((r-rho, rho)))
                geom = sum(exp(2j*pi*(h-f/q)*i/r) for i in range(r))
                assert abs(total/(r*(r-1))-(abs(geom)**2/r-1)/(r-1)) < 1e-11
                freq_cases += 1
    primes = (5, 7, 11)
    p = prod(primes)
    q = 2**16
    for coins in product((0, 1), repeat=3):
        low = [q//r+c for r, c in zip(primes, coins)]
        residuals = [q-r*l for r, l in zip(primes, low)]
        weights = [p//r*s for r, s in zip(primes, residuals)]
        lower = 3*sum(min(0, w) for w in weights)
        for counts in product(range(4), repeat=3):
            shift = sum(c*l for c, l in zip(counts, low))
            raw = (-p*shift) % (q//2)
            value = lower+(raw-lower) % (q//2)
            assert value == sum(w*c for w, c in zip(weights, counts))
            assert [value*pow(w, -1, r) % r for w, r in zip(weights, primes)] == list(counts)
            negative += raw != value
            signed += 1
    print("low transforms, signed lifts, nontrivial lifts", freq_cases, signed, negative)


def phase_controls():
    # Check each phase on genuine pairs, including multiple representations.
    xbound = 2**32
    period = 8*xbound
    primes = (113, 127, 131)
    p = prod(primes)
    wheel = 192
    length = period//(64*wheel)
    offsets = subset_totals([wheel*(64*length//r) for r in primes])
    phases = []
    for r in primes:
        part = p//r
        phases.append(part*((r-1)//2*pow(part, -1, r) % r))
    assert F(1, 2*min(primes))+F(6*wheel*p, period) < F(1, 8)
    records = choices = 0
    for i in range(5):
        anchor = (3*xbound//5//wheel+i)*wheel+31
        labels = [anchor+offset for offset in offsets]
        assert max(labels) < xbound
        for address, x, y in actual_points(labels):
            result = 0
            for j, freq in enumerate(phases):
                left = freq*4*x*x % period
                right = freq*(anchor-3*y*y) % period
                rotation = 0
                if not period//8 <= left % (period//2) <= 3*period//8:
                    rotation = period//4
                    choices += 1
                a = (left+rotation) % period >= period//2
                b = (right+rotation) % period >= period//2
                result |= int(a != b) << j
            assert result == address
            records += 1
    assert records and choices
    print("phase records, quarter turns", records, choices)


def additive_checks():
    spacing = borrow_errors = moments = 0
    for address in range(16):
        difference = sum(4**j for j in range(4) if address >> j & 1)
        for right in range(128):
            left = (right+difference) % 128
            word = 0
            for j in range(4):
                bit = (left ^ right) >> (2*j) & 1
                if j:
                    borrow = ((~left & right) >> (2*j-1)) & 1
                    borrow_errors += borrow != 0
                    bit ^= borrow
                word += bit << j
            assert word == address
            spacing += 1
    for a in range(13):
        for b in range(13):
            def trunc(n, k):
                return sum((-1)**i*comb(n, i) for i in range(k+1))
            bound = (a*trunc(a-1, 7) if a else 0)+(b*trunc(a+b-1, 7) if b else 0)
            if a >= 2 and b:
                bound += comb(a, 2)*b*trunc(a+b-3, 5)
            assert bound <= (a == 1 or (a in (0, 2) and b == 1))
    for r, limit in ((6, F(".00047")), (8, F(".0026"))):
        alpha = F(2**(r-2), SLOTS-7)
        excess = sum(comb(r-1, j)*alpha**j*factorial(j+1)*F("16.01")**j
                     *F(3, 2)**comb(j+1, 2) for j in range(1, r))
        assert excess < limit
    radix = 8
    sigma, wheel = 32, 15
    # Two payload bits per half, six digits in all.
    def code(i):
        half = i & 1
        return 1+radix*half+sum(((i >> j) & 1)*radix**(1+j+2*half) for j in (1, 2))

    for size in range(4):
        for support in combinations(range(8), size):
            entries = support+(3, 3, 6, 6)
            total = 0
            for j, i in enumerate(entries):
                n = sigma*wheel*code(i)-1
                u = 4*(2*j+1)**2
                v = n-u
                assert (u+sigma-1)//sigma+v//sigma == (n+1)//sigma
                total += (u+sigma-1)//sigma+v//sigma
            value = (total*pow(wheel, -1, radix**6)) % radix**6
            for half in (0, 1):
                count = sum(i % 2 == half for i in entries)
                count1 = value//radix % radix
                assert count == (count1 if half else value % radix-count1)
                payload = sum((value//radix**(2+j+2*half) & 1) << j for j in range(2))
                assert payload == reduce(xor, (i >> 1 for i in support if i % 2 == half), 0)
            moments += 1
    assert borrow_errors
    print("spaced pairs, required borrows, two-half sums", spacing, borrow_errors, moments)


if __name__ == "__main__":
    primes = primes_through(2**20)
    prime_floors(primes)
    wheel(primes)
    small_circles(primes)
    rounded_lows()
    phase_controls()
    additive_checks()

