"""Check the ternary theta projection and the two-trit rejection bound."""
from math import comb, factorial, isqrt
from statistics import median
from time import process_time_ns

import numpy as np
from flint import arb, ctx, fmpz, nmod_mat, nmod_poly

from grid_parallel_sqjointgoldeta import chi, coefficient, theta_series
from grid_parallel_sqjointgoldhold import OFFSET, POWER, ROWS
from grid_parallel_sqjointgoldsanity import primes_through


def poly(coeffs):
    return nmod_poly(list(coeffs), 3)


def section(f, residue=1):
    return poly(f.coeffs()[residue::3])


def inverse(f, n):
    assert f[0] != 0
    return f.inverse_series_trunc(n)


def projection(n):
    """Compute t(q) = q (psi/theta)^8, its inverse, U(t) and W(t)."""
    assert n >= 3
    t = poly([0, 1])
    theta = [0]*n
    psi = [0]*n
    theta[0] = 1
    for i in range(1, isqrt(n-1)+1):
        theta[i*i] = 2
    for i in range((isqrt(8*n-7)-1)//2+1):
        psi[i*(i+1)//2] = 1
    ratio = poly(psi).mul_low(inverse(poly(theta), n), n)
    forward = (t*ratio.pow_trunc(8, n)).truncate(n)

    # Newton inversion. In characteristic three the derivative of the
    # forward map at q is (forward/q)(1-forward)/(1+forward).
    q = t
    precision = 2
    while precision < n:
        precision = min(2*precision-1, n)
        modulus = poly([0]*precision+[1])
        value = forward.truncate(precision).compose_mod(q, modulus)
        assert value[0] == 0 and value[1] == 1
        unit = poly(value.coeffs()[1:])
        correction = (unit-1).mul_low(1+value, precision)
        correction = correction.mul_low(inverse(unit*(1-value), precision), precision)
        q = q.mul_low(1-correction, precision)

    u = ratio.compose_mod(q, modulus)
    # (1+t)^(-1/2) mod t^n, since (1+t)^(3^k) = 1+t^(3^k).
    exponent = 1
    while exponent < n:
        exponent *= 3
    root = (1+t).pow_trunc((exponent-1)//2, n)
    w = u.mul_low(root, n).mul_low(inverse(1-t, n), n)
    return q, u, w


def first_steps(n):
    t = poly([0, 1])
    q, u, w = projection(n)
    assert q.mul_low(u.pow_trunc(8, n), n) == t
    assert section(w, 0) == section(w, 1) and not section(w, 2)
    v = section(u, 0)
    assert section(u, 1) == -v and not section(u, 2)
    length = n//3
    d = (t*v.derivative()).mul_low(inverse(v, length), length)
    a = d.mul_low(1-t, length).mul_low(inverse(1+t, length), length)
    assert (a.pow_trunc(3, length)-a).mul_low((1+t)**4, length) == t*(1-t)
    g = theta_series(n, 3)
    for depth in range(1, 5):
        width = 3**depth
        rows = n//width
        def section_rank(f):
            return nmod_mat([[int(f[i*width+j]) for j in range(width)]
                             for i in range(rows)], 3).rank()
        rank_w, rank_g = section_rank(w), section_rank(g)
        print("depth, rows, width, W rank, G rank", depth, rows, width, rank_w, rank_g)
        assert rank_g == width
        assert rank_w == width//3


def read_trits(a, count):
    power = 3**a
    length = power*(count-1)+(power+1)//2
    _, u, w = projection(length)
    for _ in range(a):
        w = section(w)
    return [int(w.mul_low(u.pow_trunc(8*h+4, h+1), h+1)[h]) for h in range(count)]


def timed(f, repeats):
    elapsed = []
    for _ in range(repeats):
        start = process_time_ns()
        result = f()
        elapsed.append(process_time_ns()-start)
    return result, median(elapsed)/1e6


def controls():
    for a in range(2, 6):
        power = 3**a
        labels = [1+4*power*u for u in range(1, power//4+1, 2) if 1+4*power*u < power**2]
        trits, time_jump = timed(lambda: read_trits(a, len(labels)), 3)
        primes, time_direct = timed(lambda: [bool(fmpz(m).is_prime()) for m in labels], 51)
        series = theta_series(1+labels[-1]//8, 3)
        for m, trit, prime in zip(labels, trits, primes):
            value = coefficient([(int(p), e) for p, e in fmpz(m).factor()])
            assert trit == int(series[m//8]) == value%3
            assert not prime or trit == 0
        print("a, labels, primes, rejected, projection ms, FLINT ms",
              a, len(labels), sum(primes), len(labels)-trits.count(0), time_jump, time_direct)


def known_composites():
    """Certify two zero trits on a subset already rejected by ordinary sieving."""
    width = 1 << 22
    exact = np.zeros(width, dtype=np.uint8)
    for p in primes_through(1000):
        if chi(p) != -1:
            continue
        modulus = p*p
        base = 4*pow(3, POWER, modulus)
        start = 1 + base*(3*pow(2, OFFSET, modulus)+1)
        root = -start*pow(2*base, -1, modulus) % modulus
        assert (start+2*base*root) % modulus == 0
        exact[root%p::p] += 1
        exact[root::modulus] -= 1
    print("Already excluded, two or more exact negative factors through 1000",
          int(np.count_nonzero(exact >= 2)))


def bound():
    """Upper bound on the fraction rejected under uniform full-range sampling."""
    ctx.prec = 120
    width = 1 << 22
    primes = primes_through(width)
    # atanh(1/p) <= 1/p + 1/(3p(p^2-1)), rounded up to 12 decimal places.
    total = 0
    for p in primes:
        if chi(p) == -1:
            den = 3*p*(p*p-1)
            total += (10**12*(3*p*p-2)+den-1)//den
    assert total < 126*10**10
    log_bound = 22*len(primes)
    k = 6_400_000
    assert log_bound + 25*k + 12 < ROWS-1_000_000
    c = arb(3)/2
    scale = k*arb(2).log()
    s = 1+c/scale
    assert s < arb("1.001")
    assert 1+1/arb(3)-arb(5)**(-s)-arb(7)**(-s)+1/arb(9)+1/arb(11) < arb("1.2")
    assert arb("1.25506")*s/(1-arb(width)**-2) < arb("1.256")
    integral = (-c-5).exp()/(c+5)
    for j in range(10):
        z = c+arb(j)/2
        integral += ((-z).exp()-(-z-arb(1)/2).exp())/z
    mass = (scale/(2*c*arb("1.2"))).log()/2-arb("1.26")-arb("1.256")*integral
    mass -= arb(width)**-2
    assert mass > arb("5.6")
    # Check the upper/lower Bonferroni polynomials on small integer counts.
    for y in range(150):
        low = sum((-1)**j*(1-j)*comb(y,j) for j in range(27))
        high = low+25*comb(y,26)
        assert low <= int(y <= 1) <= high
    mean = arb("5.6")
    end = mean+1/arb(width)
    independent = (-mean).exp()*(1+end/(1-1/arb(width)))
    remainder = 25*end**26/factorial(26)
    error = arb(2)**-500
    rejected = (independent+remainder+1/arb(width)+error)/(1-error)
    assert rejected < arb("0.02441")
    print("small Euler sum upper", total/10**12, "log2 primorial upper", log_bound)
    print("negative-prime mass lower", mass)
    print("rejection upper", rejected, "maximum test-count ratio", 1/(1-rejected))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    first_steps(8190)
    controls()
    known_composites()
    bound()
