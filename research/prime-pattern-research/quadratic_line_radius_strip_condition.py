"""Finite bounds and enumerations for strike-free lines with a random anchor."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, comb, gcd, isqrt

from flint import fmpz

from quadratic_line_radius_strip_coset import EPS, LOW, SLOT, X_MIN, price


SPLIT = 2**23
LOG2 = F(".693147")
U = F("2.684e-6")
U0 = F("1.206e-6")
GRID = 10**24


def up(value):
    return F(ceil(GRID*value), GRID)


def sqrt_upper(value):
    return F(isqrt(int(value*GRID**2))+1, GRID)


def frozen_cap():
    center = (SPLIT-2**20)//2
    error = F("4.144")*(isqrt(SPLIT)+1+1024)
    bits = ceil((center+error)/LOG2)
    level = (82_292_758-bits)//2-100
    assert 1+level*F(".693148") < 2**25
    assert 2*level+50+1+100 < 82_292_758-bits
    cap = F("7.696031554")/(LOW*F(".31161166")*(level-20)*LOG2)+EPS
    print("Frozen bits, level, ceiling", bits, level, float(cap))
    assert cap < U0


def bins():
    """Upper sums of 4 phi(h) h^j, j=-2,...,2 for each bin."""
    limit = 8192
    phi = list(range(limit+1))
    for p in range(2, limit+1):
        if phi[p] == p:
            for a in range(p, limit+1, p):
                phi[a] -= phi[a]//p
    h = 0
    fixed = 2**40
    sums = [0]*5
    for left in range(SPLIT, 2**26, 2**20):
        right = left+2**20
        while h < isqrt(right):
            h += 1
            for j in range(5):
                sums[j] += (4*phi[h]*h**j*fixed+h*h-1)//(h*h)
        main = (F(1, left**2)-F(1, right**2))/4
        error = F("2.2")*F("4.144")/(left**2*isqrt(left))
        cube_sum = (main+error)/((left.bit_length()-1)*LOG2)
        yield left, cube_sum, tuple(F(s, fixed) for s in sums)


def variance(n, table):
    bound = 0
    for l, cube_sum, (a, b, c, d, e) in table:
        t = F(2*n, l)
        square = a*n*n+2*b*n+c*(1+2*n*t)+2*d*t+e*t*t
        bound += up(cube_sum*square/((1-F(2, l))*(1-F(n, l))**2))
    return bound


def clipped(n, v):
    b = F(n, SPLIT-n)
    for exponent in range(1, 7):
        for t in (16, 32, 64, 128):
            log_bound = 6*v*((1+b)**t-1-t*b)/b**2
            if log_bound <= exponent*(t-1)-40:
                return 2**exponent, t
    raise ValueError("No certified clipping threshold")


def first_crossing(n, eff, mu, debit):
    pairs = comb(n, 2)*eff
    assert 0 < n-pairs and (n-2*pairs/3)*eff < 1
    first = int(GRID*(n-pairs)*mu)
    carry = int(GRID*(1-(n-2*pairs/3)*mu))
    value = 0
    prev = 0
    for count in range(1, 513):
        value = first + carry*value//GRID
        low = F(value, GRID) - debit*count*n - EPS
        if low >= F(1, 2):
            return count, prev, low
        assert low+F(3*count, GRID) < F(1, 2)
        prev = low
    raise ValueError("No crossing")


def schedules():
    table = list(bins())
    for k in range(15, 20):
        n = 2**k
        v = variance(n, table)
        assert 4*v < 1
        chi = up(2*v*v/(1-4*v))
        loss = sqrt_upper(chi*(U/X_MIN-1))
        mu = X_MIN*(1-loss)
        cap = U0+U*sqrt_upper(chi)/2
        lam = F(3*n, SPLIT-2*n)
        eff = up((1-lam)*cap+lam*U)
        clip, moment = clipped(n, v)
        debit = clip*SLOT+F(1, 2**40)
        print("Width, V, chi2, relative loss, eff, clip, moment", n, float(v),
              float(chi), float(loss), float(eff), clip, moment)
        calls, prev, low = first_crossing(n, eff, mu, debit)
        slots = n*calls
        # One mixed-radix draw, with a 128-bit rejection margin.
        bits = 2*82_292_760+k*(47_708_000//20)
        byte_count = (bits+128+7)//8
        assert F(calls, 2**128) < EPS
        print("Calls, slots, previous, crossing, price, bytes", calls, slots,
              float(prev), float(low), price(slots, calls)[:2], calls*byte_count)
        if (n-comb(n, 2)*U)*3 > comb(n, 2)*U:
            count, _, control = first_crossing(n, U, X_MIN, SLOT)
            print("Frozen calls, slots, crossing", count, count*n, float(control))
        else:
            print("Frozen limiting floor at most half")


def anchor_draws(q, n):
    """A choice of None names the constant line through the anchor."""
    lines = Counter()
    for i, x, zero in product(range(n), range(2, q), [None, *range(n, q)]):
        step = 0 if zero is None else x*pow(i-zero, -1, q) % q
        start = (x-i*step) % q
        if step and (1-start)*pow(step, -1, q) % q < n:
            start, step = x, 0
        lines[start, step] += 1
    return lines


def local_check(q, n):
    lines = anchor_draws(q, n)
    clean = {(a, b) for a, b in product(range(q), repeat=2)
             if all((a+b*i) % q >= 2 for i in range(n))}
    assert set(lines) == clean and len(clean) == (q-n)**2+n-2
    assert sum(lines.values()) == n*(q-2)*(q-n+1)
    degrees = Counter()
    corrected = Counter()
    joint = Counter()
    for (a, b), mass in lines.items():
        for i in range(n):
            x = (a+b*i) % q
            degrees[i, x] += 1
            corrected[i, x] += mass
            for j in range(i+1, n):
                joint[i, j, x, (a+b*j) % q] += mass
    m = n-1
    for x in range(2, q):
        r = (x-1)*pow(x, -1, q) % q
        d = isqrt(q)
        h = min(max(abs(u), abs(w)) for u, w in product(range(-d, d+1), repeat=2)
                if (u or w) and (w-r*u) % q == 0)
        overlaps = []
        for i in range(n):
            c = sum((w-r*u) % q == 0 for u, w in product(range(-i, n-i), repeat=2))-1
            assert abs((c+1)*q-n*n)*h <= n*q+h*q+2*n*h*h
            assert degrees[i, x] == q-2*m+c
            overlaps.append(c)
        extra = n*m-sum(overlaps)
        assert lines[x, 0] == n+extra
        for i in range(n):
            assert corrected[i, x] == n*(q-n+1+overlaps[i])-sum(overlaps)
        for i, j in combinations(range(n), 2):
            for y in range(2, q):
                b = (y-x)*pow(j-i, -1, q) % q
                a = (x-i*b) % q
                assert joint[i, j, x, y] == n*((a, b) in clean)+extra*(x == y)
    for i in range(n):
        assert sum(degrees[i, x]-q+2*m for x in range(2, q)) == m*(m-1)
    return degrees, corrected, len(clean), sum(lines.values())


def toy_bias():
    cases = {(q, n): local_check(q, n) for q in (7, 11, 13, 17)
             for n in range(2, 6) if q > 2*n}
    print("Local cases, anchor draws", len(cases), sum(c[3] for c in cases.values()))
    for n in range(2, 6):
        p, q = 11, 17
        total = (p-2)*(q-2)
        errors = []
        for mode in (0, 1):
            a, b = cases[p, n][mode], cases[q, n][mode]
            z = n*cases[p, n][mode+2]*cases[q, n][mode+2]
            err = 0
            for x, y in product(range(2, p), range(2, q)):
                diff = total*sum(a[i, x]*b[i, y] for i in range(n))-z
                if mode:
                    assert diff == total*sum(
                        (a[i, x]-n*(p-n+1))*(b[i, y]-n*(q-n+1)) for i in range(n))
                err += diff*diff
            errors.append(F(err, total*z*z))
        print("Width, raw and corrected chi2", n, *map(float, errors))


def signed_check(exponent):
    x = 1 << exponent
    p, q, n = 7, 17, 4
    period = p*q
    height = isqrt((x-1)**2//(x*period**2))+1
    height += (1-height) % 6
    size = period*height
    roots = [r for r in range(q) if ((x-1)**2-x*(1+2*r)**2) % q == 0]
    assert len(roots) == 2
    permitted = [r for r in range(p) if ((x-1)**2-x*(1+2*r)**2) % p]
    labels = []
    checked = 0
    for j in range(size):
        y = (1+2*j+size) % (2*size)-size
        value = (x-1)**2-x*y*y
        bit = 0
        if value > 1 and gcd(value, period) == 1:
            bit = int(pow(2, (value-1)//4, value) == value-1)
            assert bit == fmpz(value).is_prime()
            checked += 1
        labels.append(bit)
    counts = [sum(labels[r::period]) for r in range(period)]
    words = hits = pairs = expected_hits = expected_pairs = 0
    for fixed, ((a, b), weight) in product(permitted, anchor_draws(q, n).items()):
        start = roots[0]+(roots[1]-roots[0])*a
        step = (roots[1]-roots[0])*b
        u = fixed+p*((start-fixed)*pow(p, -1, q) % q)
        v = p*(step*pow(p, -1, q) % q)
        residues = [(u+i*v) % period for i in range(n)]
        assert all(r % p == fixed and r % q not in roots for r in residues)
        expected_hits += weight*height*sum(counts[r] for r in residues)
        expected_pairs += weight*sum(counts[r]*counts[s] for r, s in combinations(residues, 2))
        for high in range(height):
            first = u+period*high
            for stride in range(height):
                delta = v+period*stride
                k = (labels[first]+labels[(first+delta) % size]
                     + labels[(first+2*delta) % size]+labels[(first+3*delta) % size])
                words += weight
                hits += weight*k
                pairs += weight*comb(k, 2)
    assert expected_hits == hits and expected_pairs == pairs
    uniform = F(sum(counts), height*len(permitted)*(q-2))
    assert F(hits, n*words) == uniform
    print("Exponent, H, arrays, checked, mean, joint", exponent, height, words, checked,
          float(uniform), float(F(pairs, comb(n, 2)*words)))


if __name__ == "__main__":
    frozen_cap()
    schedules()
    toy_bias()
    for exponent in (21, 23):
        signed_check(exponent)
