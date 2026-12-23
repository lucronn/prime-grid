"""Test differentiation and descent in Z[i][X]/(X^K-i), and price raw signs."""

from collections import Counter
from decimal import Decimal, localcontext
from math import gcd, isqrt
from random import Random
from time import process_time_ns

from flint import fmpz, fmpz_poly
from gmpy2 import jacobi, mpz


def euler(poly, k):
    # A term at a+K represents i*X^a, so differentiate only its X power.
    return fmpz_poly([(i % k)*v for i, v in enumerate(poly.coeffs())])


def support(poly, k):
    return [i for i in range(k) if poly[i] or poly[i+k]]


def check_square(k, w, twist, modulus, x, counts):
    # Use the rational basis of Z[zeta_(4K)], i=X^K.
    square = w*w
    f = square % modulus
    if twist:
        f = (-x**(2*k-1)*f) % modulus
    indices = support(w, k)
    d = max(support(f, k))
    h = sum(int(c)**2 for c in w.coeffs())
    assert len(indices) <= h
    residual = (2*f*euler(w, k)-(euler(f, k)+twist*f)*w) % modulus
    assert all(c % k == 0 for c in residual.coeffs())
    counts["derivative"] += 1
    counts["nonzero multiple"] += bool(residual)
    counts["twists"] += twist
    counts["wraps"] += square.degree() >= k
    if d == 0 or f[0]**2 + f[k]**2 != 1:
        return
    counts["unit starts"] += 1
    gaps = [i-indices[pos-1]+(k if pos == 0 else 0) for pos, i in enumerate(indices)]
    starts = [i for i, gap in zip(indices, gaps, strict=True) if gap > d]
    for i in starts:
        denominator = k//gcd(k, 2*i-twist)
        assert w[i] % denominator == 0 and w[i+k] % denominator == 0
        assert denominator**2 <= h
        counts["cluster starts"] += 1
    if k*k <= 16*d*d*h**3:
        return
    counts["lift"] += 1
    assert starts and twist == 0
    g = 1 << (isqrt(h).bit_length()-1)
    relative = k//(2*g)
    assert all(i % relative == 0 for i in starts)
    width = max(i % relative for i in indices)
    assert width <= d*(h-1) and max(d, 2*width) < relative
    # Compare independent polynomials over Z[t]/(t^(2K/relative)+1),
    # t=X^relative, without reducing the remaining relative exponent.
    phi = x**(2*k//relative)+1
    coeffs = [fmpz_poly([int(w[i]) for i in range(r, 2*k, relative)])
              for r in range(width+1)]
    assert 2*width == d
    for r in range(d+1):
        value = sum((a*coeffs[r-i] for i, a in enumerate(coeffs)
                     if 0 <= r-i <= width), fmpz_poly())
        assert value % phi == f[r]+x**(k//relative)*f[r+k]


def lifts():
    counts = Counter()
    random = Random(2026122121)
    x = fmpz_poly([0, 1])
    for k in (4, 8, 16, 32, 64, 128):
        phi = x**(2*k)+1
        for shift in (0, k//2):
            for sign in (-1, 1):
                for imag in (0, k):
                    for a in range(1, min(k//2, 7)):
                        w = x**shift*(1+sign*x**(a+imag)) % phi
                        check_square(k, w, 0, phi, x, counts)
                        v = (w+x**(shift+2*a)) % phi
                        check_square(k, v, 0, phi, x, counts)
        for terms in (2, 3, 5, k, 2*k):
            for _ in range(12):
                raw = [0]*(2*k)
                for i in random.sample(range(2*k), terms):
                    raw[i] = random.choice((-2, -1, 1, 2))
                for twist in (0, 1):
                    check_square(k, fmpz_poly(raw), twist, phi, x, counts)
        # K>D alone fails even when F(0)=1 and the root has two terms.
        w = 1+x**(k//2+1)
        f = w*w % phi
        assert f == 1+x**(k+2)+2*x**(k//2+1)
        assert max(support(f, k)) == k//2+1 < k
        assert max(support(f, k)) % 2 == 1
        check_square(k, w, 0, phi, x, counts)
        counts["degree-only failures"] += 1
    print("Gaussian lifts", dict(counts))


def price():
    from contextlib import redirect_stdout

    import gfn_phase_transfer as study
    with localcontext() as ctx:
        ctx.prec = 50
        log3 = Decimal(3).ln()/Decimal(2).ln()
        hadamard = int((1 << 24)*log3-24)
        ceiling = int((1 << 22)*(1+2*log3)-24)
        for k in (1000, 1_000_000, 8_388_584, ceiling, hadamard):
            for copies in (1, 2):
                slope = Decimal("1.5")*copies*log3

                def limit(m):
                    return slope*m + Decimal(16*m).ln()/Decimal(2).ln()

                low, high = 1, k
                while low+1 < high:
                    mid = (low+high)//2
                    if limit(mid) < k:
                        low = mid
                    else:
                        high = mid
                assert limit(high-1) < k <= limit(high)
                milliseconds = k*study.ADVERSE*1000/high
                print("k copies minimum break-even-ms", k, copies, high, round(milliseconds, 6))
        with redirect_stdout(None):
            fees = study.budget.carry.prices()
            plan = study.build(4, Decimal(1), fees)
        reference = plan.bill(study.ADVERSE, study.P)
        for cap in (hadamard, ceiling):
            initial = (cap+23)*plan.n
            retry = Decimal("1.05")*plan.retries*min(study.SPAN, cap+23)
            gross = (initial+retry)*study.ADVERSE/study.YEAR
            print("Cap, gross checkpoint seconds, reference years, free ceiling years, %",
                  cap, cap*study.ADVERSE, round(reference, 3), round(gross, 3),
                  round(gross*100/reference, 6))


def measure():
    random = Random(2026122133)
    for bits in (131072, 262144, 524288, 1048576, 2097152):
        gmp, flint = [], []
        for _ in range(3 if bits <= 524288 else 1):
            n = mpz(random.getrandbits(bits) | (1 << (bits-1)) | 1)
            y, u, v = (mpz(random.randrange(1, n)) for _ in range(3))
            a = (1+u*y+v*y*y) % n
            af, nf = fmpz(int(a)), fmpz(int(n))
            before = process_time_ns()
            sign = jacobi(a, n)
            gmp.append((process_time_ns()-before)/1e6)
            before = process_time_ns()
            other = af.jacobi(nf)
            flint.append((process_time_ns()-before)/1e6)
            assert sign == other
        print("bits GMP FLINT ms", bits, [round(t, 4) for t in gmp],
              [round(t, 4) for t in flint])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable descent checks")
    lifts()
    price()
    measure()
