"""Cover fixed polynomial gcd probes using index resultants."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz, fmpz_mat, fmpz_poly

from quadratic_line_deep import strike_loss
from quadratic_line_external import HIGH, cantelli, common_fractions, lower_risk
from quadratic_line_masks import budget, lines
from quadratic_line_start import K_BITS, data
from quadratic_line_window import WINDOW


T = fmpz_poly([0, 1])


def quartic(bits, sign):
    k = 2**bits
    a, _, radius = data(k)
    c = sign-k-16*(2**(bits-7)+1+2*T)
    return a*a-2*(radius-c*c)**2


def determinant(f, g):
    degree = g.degree()
    size = 4+degree
    rows = []
    for poly, n in ((f, degree), (g, 4)):
        values = list(reversed(poly.coeffs()))
        for j in range(n):
            rows.append([0]*j+values+[0]*(n-1-j))
    assert all(len(row) == size for row in rows)
    return int(fmpz_mat(rows).det())


def cubic_remainder(f, g):
    lead = int(f[4])
    assert abs(lead) & (abs(lead)-1) == 0
    while g.degree() >= 4:
        g = lead*g-int(g[g.degree()])*T**(g.degree()-4)*f
    if g.is_zero():
        return g
    content = gcd(*(int(v) for v in g.coeffs()))
    two = content & -content
    return fmpz_poly([int(v)//two for v in g.coeffs()])


def size_bound(bits, degree, height):
    return 4*(height+degree.bit_length())+degree*(4*bits+10)


def verify(f, g, bits, rows, counts):
    result = 0
    if not g.is_zero():
        result = int(f.resultant(g))
        assert result == determinant(f, g)
        height = max(abs(int(v)).bit_length() for v in g.coeffs())
        assert abs(result).bit_length() <= size_bound(bits, g.degree(), height)
        counts["determinants"] += 1
    remainder = cubic_remainder(f, g)
    assert (result == 0) == remainder.is_zero()
    reduced = int(f.resultant(remainder)) if result else 0
    output = []
    for i, (n, screened, _) in enumerate(rows):
        hit = gcd(n, int(g(i)))
        assert hit == gcd(n, int(remainder(i)))
        assert result % hit == reduced % hit == 0
        if not result:
            assert hit == n
        counts["gcds"] += 1
        counts["full"] += hit == n
        counts["proper"] += 1 < hit < n
        counts["proper screened"] += screened and 1 < hit < n
        output.append(hit)
    return result, output


def polynomial_controls():
    counts = Counter()
    small = []
    for (bits, sign), (_, rows) in zip(product((12, 14, 16, 18), (-1, 1)), lines()):
        f = quartic(bits, sign)
        assert f.degree() == 4 and gcd(*map(int, f.coeffs())) == 1
        assert f.factor()[1] == [(f, 1)] or f.factor()[1] == [(-f, 1)]
        assert all(f(i) == n for i, (n, _, _) in enumerate(rows))
        if bits == 12:
            small.extend(n for n, keep, _ in rows if keep)
        g, h = f(T+1), f(T-1)
        probes = [g, h, quartic(bits, -sign), f(2*T), f(len(rows)-1-T),
                  f.derivative(), fmpz_poly([7]), 3*T+1, g*g, g*h,
                  (T+1)*f, fmpz_poly([]), f*g]
        cases = [verify(f, probe, bits, rows, counts) for probe in probes]
        right, num = cases[0]
        left, den = cases[1]
        assert cases[-1][0] == 0 and right and left
        for i, (n, _, _) in enumerate(rows):
            # Evaluate g/h only on the locus where its denominator is a unit.
            if den[i] == 1:
                value = int(g(i))*pow(int(h(i)), -1, n) % n
                assert gcd(n, value) == num[i]
                counts["rational"] += 1
            else:
                assert left % den[i] == 0
                counts["nonunit denominators"] += 1
            assert right*left % cases[9][1][i] == 0
            assert int(probes[-1](i))//n == int(g(i))
            counts["lost without cancellation"] += 1 < num[i] < n
        # The two neighboring shifts can have identical absolute resultants.
        for j in (2, 3, 4):
            counts["wrong single probe"] += sum(right % hit != 0 for hit in cases[j][1])
    assert all(counts[k] for k in ("proper screened", "full", "wrong single probe",
                                   "lost without cancellation", "nonunit denominators"))
    print("Polynomial controls", dict(counts))
    return small


def split_product(numbers):
    # For the k=12 miniature, Y=63 and U=2^25. Include 65 and U-1 once.
    end = 2**25
    modulus = prod(numbers)
    begin = process_time()
    residue = 65*(end-1) % modulus
    for low in range(5, end//16, 128):
        terms = prod((16*j)**2-1 for j in range(low, min(low+128, end//16)))
        residue = residue*terms % modulus
    reduced = gcd(residue, modulus)
    elapsed = process_time()-begin
    counts = Counter()
    for n in numbers:
        expected = 1
        for p, exponent in fmpz(n).factor():
            p = int(p)
            assert p > 63 and p % 16 in (1, 15)
            power, total = p, 0
            while power < end:
                limit = (end-1)//power
                total += (limit+15)//16+(limit+1)//16
                power *= p
            expected *= p**min(total, int(exponent))
        hit = gcd(reduced, n)
        assert hit == expected
        assert (hit == 1) == bool(fmpz(n).is_prime())
        counts["primes"] += hit == 1
        counts["full"] += hit == n
        counts["proper"] += 1 < hit < n
    print("Labels, terms, M bits, reduced bits, blocked CPU, outcomes",
          len(numbers), 2*(end//16-4), modulus.bit_length(), reduced.bit_length(), elapsed, dict(counts))


def price():
    total = 2**67
    height = 4*K_BITS+10
    for degree in (1, 4, WINDOW):
        cost = size_bound(K_BITS, degree, height)
        print("Degree, bound, probes within budget", degree, cost, total//cost)
    assert WINDOW*(4*K_BITS+2) < 2**55
    degree = (total-4*(height+67))//(4*K_BITS+10)
    assert size_bound(K_BITS, degree, height) <= total
    print("One covered degree, maximum screened-product bits", degree, WINDOW*(4*K_BITS+2))
    neighbors = 2*(WINDOW-1)*size_bound(K_BITS, 4, 4*K_BITS+10)
    signed = (WINDOW+1)*size_bound(K_BITS, 4, 4*K_BITS+36)
    print("All neighbors charge, one signed sum charge, signed sums per rank",
          neighbors, signed, total//signed)


def seed_controls():
    counts = Counter()
    for width in range(1, 6):
        size = 1 << width
        for shift in range(6-width):
            outside = [a for a in range(32) if not (a >> shift) % size]
            for fixed, stride, rank in product(outside, range(1, 32, 2), range(8)):
                values = [(fixed+(j << shift)+rank*stride) % 32 for j in range(size)]
                for p in (3, 5, 7, 11):
                    hits = Counter(i % p for i in values)
                    endpoint = 1 if shift+width == 5 else 2
                    assert all(p*hits[i] <= size+p*endpoint for i in range(p))
                    counts["single endpoint failures"] += max(hits.values())*p > size+p
                    counts["residues"] += p
    assert counts["single endpoint failures"] > 0
    f = quartic(12, -1)
    period = 16
    for stride, anchor in product(range(1, period, 2), range(period)):
        offsets = [(j-anchor)*stride % period for j in range(period)]
        for i in range(period):
            actual = sum((-1)**j*f((i+offset) % period) for j, offset in enumerate(offsets))
            piece = sum((-1)**j*f(T+offset-period*(i+offset >= period))
                        for j, offset in enumerate(offsets))
            assert piece(i) == actual
            counts["translated sums"] += 1
    print("Seed controls", dict(counts))


def conditional_budget():
    common = common_fractions()
    overhead = cantelli(WINDOW*HIGH*(1-HIGH), 6_500_000-WINDOW*HIGH)
    overhead += strike_loss(WINDOW, 165_000_000)
    draws = budget(0)*86_400_000//WINDOW
    for bits, threshold in product((67, 70), (100_000, 650_000)):
        options = []
        for z, u in common.items():
            gap = WINDOW*u-threshold
            if gap <= 0:
                continue
            for part in (Q(1, 8), Q(1, 4), Q(1, 2)):
                fixed = overhead+lower_risk(u, WINDOW*u-part*gap)
                scale = 4*WINDOW*(2**bits//z)/((1-part)*gap)
                options.append((fixed+scale/2**z, scale, z, part))
        for endpoints in (1, 2):
            first_pass = None
            for width in range(1, 253):
                risk, z, part = min((base+endpoints*scale/2**width, z, part)
                                    for base, scale, z, part in options)
                year = draws*(risk+Q(13, 10*threshold))
                if year < Q(1, 2) and first_pass is None:
                    first_pass = width
                if width in (80, 84, 96, 252) and endpoints == 1:
                    print("Bits, threshold, hidden, cutoff, common share, one-draw risk, yearly ceiling",
                          bits, threshold, width, z, str(part), float(risk), float(min(1, year)))
            print("Budget, threshold, endpoints, first passing width", bits, threshold, endpoints, first_pass)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 144
    start = process_time()
    price()
    split_product(polynomial_controls())
    seed_controls()
    conditional_budget()
    print("CPU excluding imports", process_time()-start)
