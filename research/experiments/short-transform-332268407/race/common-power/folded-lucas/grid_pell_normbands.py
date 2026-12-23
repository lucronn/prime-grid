"""Invert a high-amplitude real norm in the candidate parameter."""
from fractions import Fraction
from functools import cache
from hashlib import sha256
from math import ceil, comb, exp, expm1, factorial, fsum, gcd, lcm, log, log1p, sqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpq_mpoly_ctx, fmpq_poly, fmpz, fmpz_poly

from grid_pell_normlift import EXPECTED, LEVEL
from grid_pell_six import FIRST, WIDTH, forms, prime_pixels, scan, six_roots, value

B = 7_382_062
S = (13*B+2)//2
M = 2*S-1
CTX = fmpq_mpoly_ctx.get(("x", "L"))
x, L = CTX.gens()
ORDER = 9
BOUND = 1 << 22
WHEEL = 1 << 18
SMOOTH = 7000
EXPECTED_WHEEL = "c7ccf911bef6d25b6ecfb8033fe13d4fbe85a2cd0cc125ed51ebd242708e5b98"
ENDPOINTS = sorted(Fraction(i, q) for q in range(1, ORDER+1)
                   for i in range(q+1) if gcd(i, q) == 1)


@cache
def shifted_moment(n, slope, ceiling):
    """One frequency of (T_j/U)^n, with j=3x and its ceiling held fixed."""
    result = CTX.constant(0)
    for a in range(n+1):
        t = ceiling+(n+a-ceiling) % 3
        linear = t*L-(n+a)-3*slope*x
        weight = (-1)**((a+t) % 2)*comb(n, a)
        for r in range(n):
            ways = sum(comb(n, z) for z in range(n-r))
            product = CTX.constant((-1)**r*weight*ways)
            for k in range(1, n):
                product *= linear+3*r*L+3*k
            result += product
    return result/(2**n * 3**(n-1) * factorial(n-1))


def moments(angle):
    rows = []
    for n in range(1, ORDER+1):
        moment = CTX.constant(0)
        for k in range(n+1):
            slope = n-2*k
            ceiling = (slope*angle)//1+1
            moment += comb(n, k)*shifted_moment(n, slope, ceiling)
        assert moment.total_degree() <= n-1
        rows.append(moment)
    assert rows[0] == -2
    assert rows[1] == ((8*L+4)/3-4*x if angle < Fraction(1, 2) else (10*L+2)/3-8*x)
    return rows


def coefficients(rows):
    """Newton identities for coefficients of the norm minus the label."""
    elementary = [CTX.constant(1)]
    result = []
    for n in range(1, len(rows)+1):
        total = CTX.constant(0)
        for k in range(1, n+1):
            total += (-1)**(k-1)*rows[k-1]*elementary[n-k]
        over_r = total/(4*n)
        elementary.append(2*L*over_r)
        if n == 1:
            assert 16*over_r == -8
            continue
        term = 16**n*over_r/128
        if n == 3:
            term -= 4*L**2
        assert term.total_degree() <= n-1
        result.append(term)
    scale = 1 if result[0] == x-(L+2)/6 else 2
    if scale == 2:
        assert result[0] == 2*x-(2*L+1)/6
    return [term/scale for term in result]


def invert(terms):
    """Use x as the formal amplitude variable after substitution."""
    series = x-terms[0]
    for order in range(1, len(terms)):
        correction = CTX.constant(0)
        for k in range(1, order+1):
            expansion = terms[k].compose(series, L)
            for (i, j), coeff in expansion.to_dict().items():
                if i == order-k:
                    correction += coeff*L**j
        series -= correction*x**order
    for (i, j) in series.to_dict():
        assert j <= i+1
    return series


def substitute(series):
    """R=2(Y-c)^13, h=11Y^2. Return the coefficients at Y^0,...,Y^15."""
    coefficients = [fmpq_poly() for _ in range(16)]
    neg_c = fmpq_poly([0, -1])
    for (i, j), a in series.to_dict().items():
        for k in range(min(13*j, 15-2*i)+1):
            coefficients[k+2*i] += a*11**i*comb(13*j, k)*neg_c**(13*j-k)
    return coefficients


def direct_moments(rows, j):
    """Independent constant terms by multiplication modulo z^4096+1."""
    size = 4096
    u_inv = fmpz_poly([(-1, 1, 0)[i % 3] for i in range(size)])
    term = u_inv.left_shift(j)-u_inv.left_shift(size-j)
    term = term.truncate(size)-term.right_shift(size)
    power = fmpz_poly([1])
    for expected in rows:
        product = power*term
        power = product.truncate(size)-product.right_shift(size)
        assert power[0] == expected(j//3, size)


def check_inversions():
    denominator = 1
    height = 0
    assert len(ENDPOINTS) == 29
    for lo, hi in zip(ENDPOINTS, ENDPOINTS[1:]):
        angle = (lo+hi)/2
        rows = moments(angle)
        direct_moments(rows, 3*round(4096*angle/3))
        terms = coefficients(rows)
        series = invert(terms)
        check = sum(term.compose(series, L)*x**k for k, term in enumerate(terms))
        assert all(i >= 8 for i, j in check.to_dict())
        out = substitute(series)
        assert (out[14].degree(), out[15].degree()) == (104, 103)
        assert out[14].gcd(out[15]) == 1
        for poly in out:
            assert poly.degree() <= 104
            for a in poly.coeffs():
                denominator = lcm(denominator, int(a.denominator))
                height = max(height, abs(int(a.numerator)).bit_length())
        for poly in terms:
            for a in poly.coeffs():
                assert (210**20) % int(a.denominator) == 0
    assert (denominator, height) == (4_592_700, 91)
    assert (210**20) % denominator == 0
    print("Intervals, moments, common denominator, numerator bits", 28, 252,
          denominator, height)


def wheel(primes, points):
    """Avoid all small trial primes and prescribe the smooth part of (N-1)/8R."""
    base = 0
    step = 1
    moduli = 0
    fixed = {2: 1, 3: 22, 5: 1, 11: 2}
    for p in primes:
        if p > WHEEL:
            break
        if p > SMOOTH and p not in points:
            continue
        modulus = 81 if p == 3 else p
        shift = pow(2, S, p)
        scale = 44*pow(2, M, p)
        if p in fixed:
            target = fixed[p]
        else:
            target = next(t for t in range(1, p)
                          if value(shift*t) % p and ((scale*t*t)**2-1) % p)
        assert value(shift*target) % p
        c = target-pow(2, B, modulus)
        base += step*((c-base)*pow(step, -1, modulus) % modulus)
        step *= modulus
        moduli += 1
    assert 27 <= base < step
    last = base+(WIDTH-1)*step
    assert (moduli, step.bit_length(), last.bit_length()) == (4561, 70_827, 70_852)
    coeff_bound = 23+91+104*last.bit_length()+7
    assert coeff_bound+5 < B
    assert (12*B+58) < M
    assert (1+last.bit_length())*13+10 < B
    assert S % 4 == 0 and 2*S-1 == M and B % 8 == 6
    # X < Y < X(1+2^-100) and the discarded fraction is smaller than 2^-100.
    digits = ((45*B+10)*arb(2).log()+3*arb(11).log())/arb(10).log()
    assert digits-arb(2)**-90 > 100_000_000 and digits+arb(2)**-90 < 100_000_001
    print("Step bits, max offset bits, coefficient bound, log10", step.bit_length(),
          last.bit_length(), coeff_bound, digits)
    return base, step


def targets(primes, points, base, step):
    flags = bytearray(b"\1")*WIDTH
    for p in primes:
        if p not in points:
            continue
        scale = pow(2, S, p)
        start = (pow(2, B, p)+base) % p
        delta = step % p
        if p <= WHEEL:
            assert not delta and value(start*scale) % p
            continue
        inverse = pow(scale*delta, -1, p)
        for root in six_roots(p, points[p]):
            hit = ((root-start*scale)*inverse) % p
            assert value((start+hit*delta)*scale % p) % p == 0
            flags[hit::p] = bytes(1+(WIDTH-1-hit)//p)
    # Check the smooth restrictions independently from the CRT choices.
    for p in primes:
        if p > SMOOTH:
            break
        modulus = {3: 81, 11: 121}.get(p, p)
        y = (pow(2, B, modulus)+base) % modulus
        h = 11*y*y
        kappa = h*((4*pow(2, M, modulus)*h)**2-1)
        assert step % p == 0 and value(pow(2, S, p)*y) % p
        if p == 3:
            assert step % 81 == 0 and kappa % 81 == 18
        elif p == 11:
            assert y % 11 == 2 and kappa % 121 == 77
        else:
            assert kappa % p != 0
    count = flags.count(1)
    digest = sha256(flags).hexdigest()
    assert count == 27_462_784 and digest == EXPECTED_WHEEL
    print("New screen total, eliminated, unresolved, hash", WIDTH, WIDTH-count, count,
          digest)
    log_fraction = fsum(log1p(-6/p) for p in primes if p in points)
    odds = exp(log_fraction)*100_000_001*log(10)/6.76700135
    trials = ceil(log(0.5)/log1p(-1/odds))
    print("Model inverse odds, pool probability, median tests, seconds/test for one year",
          odds, -expm1(count*log1p(-1/odds)), trials, 365*86400/trials)


def old_screen(primes, points):
    flags = scan(primes, points, (LEVEL+1)//2, FIRST, WIDTH, BOUND)
    assert flags.count(1) == 8_357_520 and sha256(flags).hexdigest() == EXPECTED
    # Both tests are periodic in u with period lcm(16,9,11).
    residues = np.arange(16*9*11)
    for d, modulus, expected in ((3, 9, 928_674), (11, 11, 759_532)):
        h = 11*residues**2
        k = h*((4*pow(2, LEVEL, d*d)*h % (d*d))**2-1)
        eligible = ((k+d) % (d*d) == 0)
        assert np.array_equal(eligible, np.isin(residues % modulus, (1, modulus-1)))
        valid = eligible & (h % 16 == d)
        values = np.frombuffer(flags, dtype=np.uint8)
        n = len(valid)
        whole = WIDTH//n*n
        population = values[:whole].reshape((-1, n)).sum(axis=0)
        population[:WIDTH-whole] += values[whole:]
        choose = valid[(FIRST+10*residues) % n]
        count = int(population[choose].sum())
        assert count == expected
        print("Original d and labels passing necessary conditions", d, count)


def reduced_check(primes, points):
    """Test a restricted norm filter on labels with an exact Euler criterion."""
    s = 148
    m = 2*s-1
    width = 1 << 16
    assert m % 12 == LEVEL % 12 and s % 4 == 0
    assert 12*(88*(1+10*(width-1))**2)**6 < 1 << m
    flags = scan(primes, points, s, 1, width, width)
    assert flags[83] and flags[201]
    counts = [[0, 0], [0, 0]]
    for i, live in enumerate(flags):
        if not live:
            continue
        u = 1+10*i
        h = 11*u*u
        d = h % 16
        kappa = h*((4*(1 << m)*h)**2-1)
        eligible = (kappa+d) % (d*d) == 0
        modulus = 9 if d == 3 else 11
        assert eligible == (u % modulus in (1, modulus-1))
        n = value(u << s)
        assert n == 1+(kappa << (m+3))
        prime = pow(fmpz(5), (n-1)//2, fmpz(n)) == n-1
        counts[eligible][prime] += 1
        if u in (831, 2011):
            assert prime and pow(5, (n-1)//2, n) == n-1
            assert all((kappa+a) % (a*a) for a in (3, 11))
    assert counts == [[17_389, 491], [4_408, 132]]
    total = flags.count(1)
    selected = sum(counts[1])
    rate = (counts[0][1]+counts[1][1])/total
    sd = sqrt(rate*(1-rate)*selected*(total-selected)/(total-1))
    print("Reduced screened, selected, primes, selected primes, reference, deviation in SD",
          total, selected, counts[0][1]+counts[1][1], counts[1][1],
          rate*selected, (counts[1][1]-rate*selected)/sd)


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    start = process_time()
    check_inversions()
    print("Symbolic checks CPU s", process_time()-start)
    primes = prime_pixels(BOUND)
    points = forms(BOUND)
    assert len(primes) == 295_947
    base, step = wheel(primes, points)
    start = process_time()
    targets(primes, points, base, step)
    print("New screen CPU s", process_time()-start)
    old_screen(primes, points)
    reduced_check(primes, points)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 144
    main()
