"""Joint high-cell and low-determinant filters on the signed two-band search."""

from cmath import exp
from collections import Counter
from decimal import Decimal as D, ROUND_CEILING
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, pi

from prime_norm_window_wheel_twobands import COUNT, HI, LENGTH, LO, R_BITS, YEAR, population


def physical():
    # The common position bound below allows a larger padded interval than needed.
    variance = 4*(1+D("2.468")/2**18)*((R_BITS+85)//61)/population(61)
    bad = variance*HI*(1+D(2)**-88)/(LO/2)**2
    assert bad < D(".01")
    annual = YEAR*8*320_000_000_000
    open_budget = D("20077978.73")
    available = open_budget*8*320_000_000_000
    print("upper error probability for both grids", bad, "full and open bits", annual, available)
    for gap in (10, 11, 12):
        hits = LO*LENGTH*2**(61+gap)/4
        print("gap, hits, full and open multiples", gap, int(hits), hits/annual, hits/available)
        assert (hits > annual) == (gap >= 11)
    for j in (0, 12, 13, 14):
        whole = LO*2**(104-j)/4
        print("whole box, residue bits, hits, annual", j, int(whole), whole/annual)
        assert (whole > annual) == (j <= 13)
        assert (whole > 2**67) == (j <= 12)
        if j <= 13:
            assert 2**(j+62)*2**9 <= 2**84
    asymmetric = (D(16)/3)*(1+D("2.468")/2**16)*((R_BITS+85)//61)/population(61)
    error = asymmetric*HI*(1+D(2)**-88)/(LO/3)**2
    assert error < D(".026")
    assert LO*LENGTH*2**(61+10)/2 > annual
    assert LO*2**(104-14)/2 > annual
    print("asymmetric failure bound", error)
    for k in range(10, 20):
        m = 2**k
        assert (5*(LENGTH-m)+2+m)*2**62 < 2**84
        assert (2*(LENGTH-m)+1+m)*2**62 < 2**82
        for j in range(k-9):
            assert 2**j <= m/1024
            assert (LENGTH//m)*(m//2**j)*(m*2**61) == LENGTH*2**(61+k-j)
    # Fixed-class site mean and the cost of a list under the original net floor.
    assert 16*2*D(2)**-240 < D(2)**-234
    lower = D(".9999847023903")*COUNT
    upper = D(".9999847024339")*COUNT
    slack = D(".51069252")-D(".50")
    cap = int((upper/slack).to_integral_value(rounding=ROUND_CEILING))
    assert upper/cap <= slack < upper/(cap-1)
    print("site mean endpoints, .50 cap, seconds per site", lower, upper, cap, open_budget/cap)


def first_arm():
    # Every count concerns one binary parity, before making the branch decision.
    cut = 6700
    short = D(2)*(cut-1)**2*((R_BITS+14)//61)/population(61)
    annual = 8*320_000_000_000*YEAR
    for j, alias, groups in [(13, 6, 16), (17, 5, 8)]:
        k = 2**j
        atom = (1+D(2)**-120)*(D(1)/k+D(3)/cut+D(2)**-60)
        variance = 4*(1+D("2.468")/2**(2*alias))*((R_BITS+85)//61)/population(61)
        failure = variance*D(4)/3*HI*(1+D(2)**-88)/(LO*D(".34"))**2
        total = failure+short+28*atom+D(2)**-19
        assert total < D(".05")
        size = groups*(2**(61+38-j) if j == 13 else 2**(104-j))
        assert size == 2**90
        hits = D(".66")*LO*size*3/4
        assert hits > annual
        print("bits, short, atom, Fourier, total failure, hits, annual ratio",
              j, *(f"{x:.14g}" for x in (short, atom, failure, total, hits, hits/annual)))
    assert (LENGTH-1)*(1+D(2)**-18) > LENGTH
    assert 5*LENGTH < 2**22
    assert 2*LENGTH == 2**20


def lattice_checks(stats):
    for q, radix in product((17, 31, 61, 127, 257), (2**11, 2**15, 2**18)):
        shortest = min(max(h, min(radix*h % q, -radix*h % q)) for h in range(1, q+1))
        table = []
        for h in range(1, q):
            rem = h*radix % q
            for e in (-rem, q-rem):
                mass = min(h, q-h)*(q-abs(e))
                table.append((h, e, mass))
        entire = q*(q*q-1)//4
        assert sum(mass for h, e, mass in table) == entire
        for slope, residual in ((1, -(radix % q)), (2, (-2*radix) % q),
                                (q//2, -((q//2)*radix % q))):
            high, g = 2*slope, 3*q+2*residual
            step = (g+radix*high)//q
            assert step*q == g+radix*high
            for k in (8, 16, 32, 64):
                bins = Counter()
                for h, e, mass in table:
                    a = 1+(h*radix+e)//q
                    delta = high*a-step*h
                    assert (high*(e+q)-g*h) == q*delta
                    bins[delta % k] += mass
                peak = Fraction(max(bins.values()), entire)
                collision = Fraction(sum(x*x for x in bins.values()), entire**2)
                correction = Fraction(q*q, q*q-1)
                interior = Fraction(1, k)+Fraction(2, q)
                assert collision <= peak <= correction*(interior+Fraction(3, shortest))
                stats["missing boundary"] += peak > correction*interior
                stats["determinant laws"] += 1
    assert stats["missing boundary"] > 0


def cell(radix, q, m, k, lam, beta, width=None):
    if width is None:
        width = q*m
    modulus = k*radix
    inverse = pow(q-radix*lam, -1, modulus)
    for low in range(width):
        y = (low+radix*beta)*inverse % modulus
        for shift in range(m//k):
            lifted = y+shift*modulus
            high, remainder = divmod(q*lifted-low, radix)
            assert remainder == 0 and 0 <= high < q*m
            yield low, high, lifted, min(y, modulus-y)*4


def local_checks(stats):
    for q, m, k in ((3, 4, 2), (5, 4, 4), (3, 8, 4), (7, 4, 1)):
        radix = 32
        for lam, beta in product(range(k), repeat=2):
            expected = set()
            for low, high in product(range(m*q), repeat=2):
                y, rem = divmod(low+radix*high, q)
                if rem == 0 and (high-lam*y-beta) % k == 0:
                    expected.add((low, high, y))
            values = list(cell(radix, q, m, k, lam, beta))
            assert len(values) == len(expected) == q*m*m//k
            assert {row[:3] for row in values} == expected
            assert len({row[2] for row in values}) == len(expected)
            wrong = {row[:3] for row in cell(radix, q, m, k, lam, -beta)}
            stats["opposite signs"] += wrong != expected
            stats["missing block"] += sum(row[2] >= k*radix for row in values)
            stats["tent masses"] += sum(row[3] for row in values) != len(values)*k*radix
            stats["local grids"] += 1
            stats["points"] += len(values)
            # Also check a clipped width beyond one period of k.
            width = 2*k
            narrow = list(cell(radix, q, m, k, lam, beta, width))
            assert {row[:3] for row in narrow} == {row for row in expected if row[0] < width}
            assert len(narrow) == m*width//k


def characters(stats):
    radix, q, m, k = 16, 3, 4, 4
    length = radix*k
    roots = [exp(2j*pi*t/length) for t in range(length)]
    for lam, beta in product(range(k), repeat=2):
        samples = list(cell(radix, q, m, k, lam, beta))
        phases = [y for _, _, y, _ in samples]
        spectrum = []
        for index in range(length):
            z = index*pow(q-radix*lam, -1, length) % length
            raw = sum(roots[index*y % length] for y in phases)/len(phases)
            direct = sum(roots[(a+radix*beta)*z % length] for a in range(m*q))/(m*q)
            assert abs(direct-raw) < 1e-12
            if index and index % radix == 0:
                assert abs(raw) < 1e-12
                stats["exceptional modes"] += 1
            spectrum.append(raw)
            stats["raw modes"] += 1
        for t in range(2*length):
            theta = t/(2*length)
            def weight(freq):
                first = sum(exp(2j*pi*freq*a) for a in range(length//2))/(length//2)
                return exp(2j*pi*freq)*first**2
            coeffs = [weight(theta-index/length) for index in range(length)]
            assert abs(sum(map(abs, coeffs))-2) < 1e-11
            expected = sum(c*s for c, s in zip(coeffs, spectrum))
            observed = sum(exp(2j*pi*theta*y)*numerator for _, _, y, numerator in samples)
            assert abs(observed/(length*len(samples))-expected) < 1e-11
            stats["interpolations"] += 1
            first = range(length//4)
            second = range(3*length//4)
            def rectangular(freq):
                z = exp(2j*pi*freq)
                return (z*sum(z**a for a in first)*sum(z**b for b in second)
                        /(len(first)*len(second)))
            coeffs = [rectangular(theta-index/length) for index in range(length)]
            assert sum(map(abs, coeffs)) < 4/3**.5+1e-10
            expected = sum(c*s for c, s in zip(coeffs, spectrum))
            observed = sum(exp(2j*pi*theta*y)*min(y, length-y, length//4)
                           for y in phases)*length/(len(phases)*len(first)*len(second))
            assert abs(expected-observed) < 1e-10
            stats["asymmetric weights"] += 1
    # An adaptive origin can avoid a single flag for every intercept.
    subset = {y for _, _, y, _ in cell(radix, q, m, k, 0, 0)}
    assert sum((v+y) % length == 0 for v in range(length) for y in subset) == len(subset)
    for v in range(length):
        shift = next(s for s in range(length) if (-v-s) % length not in subset)
        assert not any((v+y+shift) % length == 0 for y in subset)
        stats["dependent origins"] += 1


def panel_checks(stats):
    radix, length, m, k = 1024, 16, 4, 2
    for q in (3, 5, 7):
        for h, j in product(range(1, q), repeat=2):
            step = 3+2*((h*radix+(j+1) % q)//q)
            a = 1+(j*radix+h)//q
            high_step, g = divmod(step*q, radix)
            high_start, c = divmod(a*q, radix)
            assert g >= q and c+(length-1)*g < radix
            delta = high_step*a-step*high_start
            lam = high_step*pow(step, -1, k) % k
            beta = -delta*pow(step, -1, k) % k
            local = list(cell(radix, q, m, k, lam, beta))
            seen = set()
            for i in range(0, length, m):
                left = (c+i*g)//(m*q)*m*q
                top = (high_start+i*high_step)//(m*q)*m*q
                assert left not in seen
                seen.add(left)
                origin = (left+top*radix)//q
                witnesses = set()
                for low, high, y, _ in local:
                    lo, hi = left+low, top+high
                    assert q*(origin+y) == lo+radix*hi
                    assert (high_step*lo-g*hi-q*delta) % k == 0
                    witnesses.add(origin+y)
                    stats["shifted points"] += 1
                assert a+i*step in witnesses
                stats["occupied cells"] += 1


def annulus(stats):
    for a, wheel in ((2, 5), (4, 7), (8, 35)):
        step = a*wheel
        gamma = Fraction(1)
        for p in (5, 7):
            if wheel % p == 0:
                gamma *= Fraction(p+1, p)
        for start in (2, 13, 21):
            if gcd(72*start+17, wheel) != 1:
                continue
            size = 4096
            end = start+size*step
            bound = isqrt(end)+1
            f = [2*x*x+x for x in range(-bound, bound+1) if 2*x*x+x < end]
            g = [9*z*z-2*z for z in range(-bound, bound+1) if 9*z*z-2*z < end]
            # Count by residue classes, then impose the real annulus explicitly.
            classes = [(x, z) for x, z in product(range(step), repeat=2)
                       if (2*x*x+x+9*z*z-2*z-start) % step == 0]
            assert len(classes) == step*gamma
            direct = sum(start <= x+z < end and (x+z-start) % step == 0 for x in f for z in g)
            grouped = 0
            for x, z in classes:
                for i in range(-bound+(x+bound) % step, bound+1, step):
                    energy = 2*i*i+i
                    for j in range(-bound+(z+bound) % step, bound+1, step):
                        grouped += start <= energy+9*j*j-2*j < end
            assert direct == grouped
            assert abs(direct-pi*size*float(gamma)/18**.5) < 32*float(gamma)*bound
            stats["annuli"] += 1
            stats["signed points"] += direct


if __name__ == "__main__":
    stats = Counter()
    physical()
    first_arm()
    lattice_checks(stats)
    local_checks(stats)
    characters(stats)
    panel_checks(stats)
    annulus(stats)
    print(dict(stats))
    assert all(stats[a] for a in ("opposite signs", "missing block", "tent masses",
                                  "dependent origins", "exceptional modes"))
