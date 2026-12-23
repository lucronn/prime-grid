"""Check whole-row affine lines and shifted prime witnesses in a full-wheel section."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt

from flint import fmpz

from pell import floor_sum
from prime_norm_half_jump import positive
from prime_norm_matched_roots import f, g, lift
from prime_norm_prefix import H
from structure import primes_through


def inverse_panels():
    stats = Counter()
    for h in (2, 4, 6):
        scale = 2**h
        for residue, word in product(range(scale), range(-64, 64)):
            r = lift(residue, 8, 3, h)
            goal = g(r)+scale*word
            high = 2**(2*h+8)
            beta = pow(16*r+3, -1, high)
            linear = beta*word
            z = (linear-8*scale*beta*linear**2) % high
            actual = (lift(goal, 8, 3, 3*h+8)-r)//scale
            assert (z-actual) % (high//2) == 0
            assert (linear-actual) % (8*scale) == 0
            stats["extra bit errors"] += z != actual
            stats["affine errors"] += (linear-actual) % (high//2) != 0
            stats["inversions"] += 1
    assert stats["affine errors"] and stats["extra bit errors"]
    print("inverse", dict(stats))


def affine_line(n, modulus, slope, intercept, low, high):
    """Return first point, lattice step and length of the modular strip."""
    assert 2*n*(high-low) < modulus

    def prefix(stop):
        return (floor_sum(stop, modulus, slope, intercept-low)
                -floor_sum(stop, modulus, slope, intercept-high))

    def select(rank):
        left, right = 0, n
        while left+1 < right:
            middle = (left+right)//2
            if prefix(middle) < rank:
                left = middle
            else:
                right = middle
        i = right-1
        return i, low+(slope*i+intercept-low) % modulus

    count = prefix(n)
    if not count:
        return None
    i, z = select(1)
    if count == 1:
        return i, z, 0, 0, 1
    last_i, last_z = select(count)
    di, ri = divmod(last_i-i, count-1)
    dz, rz = divmod(last_z-z, count-1)
    assert not (ri or rz)
    return i, z, di, dz, count


def solve_row(u, r, scale, start, stride, line):
    if not line:
        return set()
    i, z, di, dz, count = line
    t = r+scale*z
    dt = scale*dz
    a = 8*dt**2
    b = (16*t+3)*dt-stride*di
    c = f(u)+g(t)-start-stride*i
    if count == 1:
        return set() if c else {(i, t)}
    if not a:
        assert b
        roots = {-c//b}
    else:
        discriminant = b*b-4*a*c
        if discriminant < 0:
            return set()
        root = isqrt(discriminant)
        roots = {(-b+root)//(2*a), (-b-root)//(2*a)}
    return {(i+j*di, t+j*dt) for j in roots
            if 0 <= j < count and a*j*j+b*j+c == 0}


def lines():
    stats = Counter()
    for k, h, n in ((9, 4, 4), (10, 6, 7), (10, 5, 3)):
        scale = 2**h
        modulus = 8*scale
        radius = 2**(k-4)
        clip = (2**(2*k)-31)//96
        positive_counts = positive(96*clip+31)
        for base, jump in product((0, 1, 4, 9), (1, 2, 3, 8, 16, 32, 64, 128, 512)):
            stride = jump*scale
            second_start = 1+scale*(base+7)
            if second_start+(n-1)*stride > clip:
                continue
            totals = Counter()
            for u in range(-2**(k-3), 2**(k-3)):
                r = lift(1-f(u), 8, 3, h)
                beta = pow(16*r+3, -1, modulus)
                low = -((radius+r)//scale)
                high = (radius-1-r)//scale+1
                slope = beta*jump % modulus
                for start in (1+scale*base, second_start):
                    intercept = beta*((start-f(u)-g(r))//scale)
                    line = affine_line(n, modulus, slope, intercept, low, high)
                    direct = [(i, z) for i, z in product(range(n), range(low, high))
                              if (f(u)+g(r+scale*z)-start-stride*i) % (modulus*scale) == 0]
                    rebuilt = []
                    if line:
                        i, z, di, dz, count = line
                        rebuilt = [(i+j*di, z+j*dz) for j in range(count)]
                        if count > 1:
                            stats["horizontal"] += not dz
                            divisor = gcd(di, dz)
                            if divisor > 1:
                                assert (slope*(di//divisor)-dz//divisor) % modulus
                                stats["integer primitive errors"] += 1
                    assert direct == rebuilt
                    expected = {(i, t) for t in range(-radius, radius)
                                for i, rem in [divmod(f(u)+g(t)-start, stride)]
                                if rem == 0 and 0 <= i < n}
                    actual = solve_row(u, r, scale, start, stride, line)
                    assert actual == expected and len(actual) <= 2
                    totals.update((start, i) for i, t in actual)
                    stats["rows"] += 1
                    stats["empty"] += not direct
                    stats["single"] += len(direct) == 1
                    stats["multiple"] += len(direct) > 1
                    stats["exact"] += len(actual)
            for start, i in product((1+scale*base, second_start), range(n)):
                assert totals[start, i] == positive_counts[96*(start+i*stride)+31]
                stats["positive"] += 1
    for slope in range(16):
        points = [(i, slope*i % 16) for i in range(8) if slope*i % 16 < 8]
        for (i, z), (j, v), (l, w) in combinations(points, 3):
            det = (j-i)*(w-z)-(l-i)*(v-z)
            assert det % 16 == 0
            stats["wide strip failures"] += bool(det)
    print("lines", dict(stats))
    assert all(stats[key] for key in ("horizontal", "integer primitive errors", "wide strip failures"))


def signed_offsets(i, n, delta, spacing, count):
    lo = -(i*delta//spacing)
    hi = (n-1-i)*delta//spacing
    offsets = [q for q in range(lo, hi+1) if q]
    assert len(offsets) >= count
    return offsets[:count]


def shifted_panels():
    stats = Counter()
    n, m, spacing, count = 5, 5, 4, 9
    primes = {}
    positive_counts = positive(96*900+31)
    for delta in (11, 13, 16):
        offsets = [signed_offsets(i, n, delta, spacing, count) for i in range(n)]
        rows = defaultdict(list)
        for a, b in product(range(8), range(5)):
            tally = Counter()
            for i in range(n):
                first = 1+m*(a+i*(delta+b))
                upper = 1+m*(a+(n-1)*(delta+b))
                for q in offsets[i]:
                    shifted = first+m*spacing*q
                    assert 1+m*a <= shifted <= upper < 900 and shifted != first
                    label = 96*shifted+31
                    if shifted not in primes:
                        primes[shifted] = bool(fmpz(label).is_prime())
                    if primes[shifted]:
                        assert positive_counts[label] == 1
                        stats["prime witnesses"] += 1
                        tally[q] += 1
                    rows[i, q].append(primes[shifted])
                    stats["translated"] += 1
            stats["lost to XOR"] += sum(tally.values())-sum(c % 2 for c in tally.values())
        for (i, q), (j, r) in combinations(rows, 2):
            both = sum(x and y for x, y in zip(rows[i, q], rows[j, r]))
            frozen = 0
            for z in range(8+4*i):
                first = 1+m*(z+i*delta+spacing*q)
                for b in range(5):
                    if 0 <= z-i*b < 8:
                        second = 1+m*(z+j*delta+(j-i)*b+spacing*r)
                        frozen += primes[first] and primes[second]
            assert frozen == both
            stats["frozen pairs"] += 1
    assert stats["lost to XOR"]
    print("signed", dict(stats))


def square_tests():
    stats = Counter()
    for p in [p for p in primes_through(43) if p >= 5]:
        squares = {x*x % p for x in range(p)}
        for norm in range(1, p):
            points = [(x, y) for x, y in product(range(p), repeat=2)
                      if (4*x*x+3*y*y) % p == norm]
            for (x, y), (xx, yy) in product(points, repeat=2):
                for sign in (-1, 1):
                    for dx, dy in ((x-xx, y-sign*yy), (x-sign*xx, y-yy)):
                        value = (4*dx*dx+3*dy*dy) % p
                        assert 12*value*(4*norm-value) % p in squares
                        stats["Gram"] += 1
                        stats["missing 12"] += value*(4*norm-value) % p not in squares
            for delta, (a, b) in product(range(p), ((144, 768), (144, 12), (768, 144), (768, 16))):
                allowed = 0
                for d in range(p):
                    value = (a*delta**2+b*d*d) % p
                    allowed += 12*value*(4*norm-value) % p in squares
                excess = 2*allowed-p-4
                assert excess <= 0 or excess**2 <= 9*p
                stats["field counts"] += 1
    assert stats["missing 12"]
    print("local", dict(stats))


def primitive_lines():
    stats = Counter()
    h = 14
    modulus = 2**h
    s = (h-6)//2
    for a, b in product(range(-5, 6), repeat=2):
        if not (a or b):
            continue
        values = defaultdict(set)
        for index in range(2**(2*s+1)):
            u, t = -7+a*index, 3+b*index
            values[(2*f(u)+2*g(t)) % modulus].add(index % 2**s)
        max_roots = max(map(len, values.values()))
        if gcd(a, b) == 1:
            leading = 3*a*a+16*b*b
            assert leading % 128 and max_roots <= 2
            stats["primitive"] += 1
        else:
            stats["imprimitive failures"] += max_roots > 2
    for scale in (16, 64, 256, 1024, 2**(h-1), 2**h):
        residues = defaultdict(set)
        for i in range(2**s):
            residues[2*f(scale*i) % modulus].add(i)
        stats["imprimitive failures"] += max(map(len, residues.values())) > 2
    assert stats["imprimitive failures"]
    print("line roots", dict(stats))


def anchor_lists():
    stats = Counter()
    for period, length in ((4, 16), (8, 8), (16, 8)):
        m = 20
        upper = 1500
        groups = defaultdict(list)
        for u, t in product(range(-32, 33), range(-16, 17)):
            value = f(u)+g(t)
            if f(u) <= upper and g(t) <= upper and value % m == 1:
                groups[(value-1)//m % period].append((u, t, value))
        for residue, points in groups.items():
            anchors = range(residue, length, period)
            assert len(anchors) <= (length+period-1)//period
            for (u, t, v), (x, y, z) in combinations(points, 2):
                gap = (v-z)//(m*period)
                assert (v-z) == m*period*gap
                for anchor in anchors:
                    assert gap == (v-1-m*anchor)//(m*period)-(z-1-m*anchor)//(m*period)
                    stats["anchor differences"] += 1
                assert g(t)-g(y) == (t-y)*(8*(t+y)+3) == m*period*gap-f(u)+f(x)
                assert 2*(f(u)-f(x)) == (u-x)*(3*(u+x)-1) == 2*(m*period*gap-g(t)+g(y))
                stats["same carry"] += not gap
                stats["repeated anchors"] += len(anchors) > 1
    assert stats["same carry"] and stats["repeated anchors"]
    print("anchors", dict(stats))


def probabilities():
    k = H//2
    n = 2**22-1
    h = 110944625
    assert 3*h+7 >= H and 2*h+3 > k+22
    assert h+k+386 > 265000000
    # Division by 2^j loses at most one from flooring the nominal stride.
    supply = (n-1)*(F(255*2**70, 256*n)-1)
    signed = 199*2**69//100
    assert supply-2 > signed
    assert 2**69 < F(51, 100)*supply-2
    circle = 2**22+1
    live = (circle-92701)//2-2
    assert live == 2050800
    eta = 2*31**2*(1+F(1, 2**820))*(1-F(1, 2**25))**-2/(83048000*F(".69314"))**2
    assert eta < F("5.801e-13")
    u, v = F(".2811038975")/2**21, F(".2811039304")/2**21
    c = F(".0790194197")/2**42
    for slots, width, limit in (((49*n+99)//100, 2**69, ".001804"),
                                (n, signed, ".00001276"), (live, signed, ".00005254")):
        mean = slots*u
        variance = slots**2*(c-u*u)+slots*(eta-c)+slots*v/width
        gap = mean-F(2**67, width)
        risk = variance/(variance+gap*gap)
        assert gap > 0 and risk < F(limit)
        print("panel", slots, "mean lower", float(mean), "variance upper",
              float(variance), "risk", float(risk))
    assert 88*risk < F(".004624")
    print("joint mask risk", float(88*risk), "years at one bit", 2**67/(320e9*8*31557600))
    # Directed bounds: log N < 15, log 2 > .69314 and sqrt rounds upward.
    number = 2063687
    root_up = isqrt(number*10**8//3)+1
    loss = (6*F(root_up, 10000)+F(4, 3)*16)/F(".69314")
    saving = number-int(loss)-1
    assert saving >= 2056476
    failure = 74+24+14+2056600+3-saving-400
    assert failure < -150
    assert 2056600+40+2056477 < (h-6)//2
    print("CRT saving", saving, "failure exponent", failure)


if __name__ == "__main__":
    inverse_panels()
    lines()
    shifted_panels()
    square_tests()
    primitive_lines()
    anchor_lists()
    probabilities()
