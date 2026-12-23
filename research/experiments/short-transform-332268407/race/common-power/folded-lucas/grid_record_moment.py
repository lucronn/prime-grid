"""Exact odd-square moments via a weight-8 level-2 cusp coefficient."""
from itertools import combinations
from math import isqrt, prod
from flint import ctx, fmpz, fmpz_poly

from grid_record_linear import RECORD, S


def at_two(q):
    """Kronecker symbol (2/q) for a positive odd integer."""
    return 1 if q % 8 in (1, 7) else -1


def eta_form(limit):
    """Expand η(z)^8 η(2z)^8 via the pentagonal theorem, through degree limit."""
    def euler(scale):
        coeff = [0]*(limit+1)
        for j in range(-isqrt(limit), isqrt(limit)+1):
            n = scale*j*(3*j-1)//2
            if n <= limit:
                coeff[n] = -1 if j % 2 else 1
        return fmpz_poly(coeff)

    form = (euler(1)*euler(2)).truncate(limit)
    for _ in range(3):
        form = (form*form).truncate(limit)
    return form.left_shift(1)


def prime_products(q, power, tau):
    """Return local terms at q^power in the two odd square-label products."""
    eisenstein = 1 + q**3
    cusp = int(tau[q])
    prev_e, prev_c = 1, 1
    cur_e = eisenstein - at_two(q)*q
    cur_c = cusp - at_two(q)*q**3
    for _ in range(1, power):
        prev_e, cur_e = cur_e, eisenstein*cur_e - q**3*prev_e
        prev_c, cur_c = cur_c, cusp*cur_c - q**7*prev_c
    return cur_e, cur_c


def recurrence(s, b, tau):
    """Positive odd x, input M=2^s b^2 with b odd (absorb twos in s)."""
    assert s >= 3 and s % 2 == b % 2 == 1
    k = (s-3)//2
    local = [prime_products(int(q), power, tau) for q, power in fmpz(b).factor()]
    f0 = 8*8**k*prod(u for u, _ in local)
    harmonic = -24*(-8)**k*prod(v for _, v in local)
    f2, rem = divmod((b*b << s)*f0 + harmonic, 5)
    assert rem == 0
    return f0, f2


def direct(m):
    f0 = f2 = 0
    for x in range(1, isqrt(m-1)+1, 2):
        sigma = int(fmpz(m-x*x).divisor_sigma(1))
        f0 += sigma
        f2 += x*x*sigma
    return f0, f2


def lift_check(tau, limit):
    """Compute coefficients of θA and the bracket by literal lattice summation."""
    cutoff = 2*limit**2
    odd = [0]*(cutoff+1)
    for d in range(1, cutoff+1, 2):
        for n in range(d, cutoff+1, 2*d):
            odd[n] += d

    def coefficients(n):
        f = h = 0
        for w in range(-isqrt(n), isqrt(n)+1):
            value = odd[n-w*w]
            f += value
            h += value*(n-5*w*w)
        return f, h

    harmonic = [0]
    for b in range(1, limit+1):
        n = 2*b*b
        f, h = coefficients(n)
        harmonic.append(h)
        f0, f2 = direct(4*n)
        assert f0 == 4*f and 5*f2-4*n*f0 == 4*h
        lifted = sum(at_two(d)*d**3*harmonic[b//d]
                     for d in range(1, b+1, 2) if b % d == 0)
        assert lifted == -6*int(tau[b])
    print("Consecutive Shimura coefficients checked", limit)


def replay():
    tau = eta_form(131071)
    assert [int(tau[q]) for q in (1, 2, 3, 5, 7)] == [1, -8, 12, -210, 1016]
    lift_check(tau, 96)
    primes = (3, 5, 7, 11, 13, 17, 31)
    labels = [1, *primes, 9, 25, 27, 45, 49, 75, 105]
    labels.extend(a*p for a, p in combinations(primes, 2))
    for s in (3, 5, 7, 9):
        for b in labels:
            assert recurrence(s, b, tau) == direct(b*b << s)
    print("Odd-label moment pairs verified", 4*len(labels))
    for p in (7, 11, 13, 31, 127):
        for s in (3, 5, 7):
            k = (s-3)//2
            base = p*p << s
            e = 1+p**3-at_two(p)*p
            x = direct(9*base)[1]
            y = direct(25*base)[1]
            assert 85*x + 39*y == 242304*8**k*base*e
            assert 5*x % p == -24*(-8)**k*39*int(tau[p]) % p
    print("Two-label eliminations verified", 15)
    print("Mersenne P, cusp coefficient modulo P",
          [(p, int(tau[p]) % p) for p in (7, 31, 127, 8191, 131071)])
    assert RECORD == 136279841 and S == 59633129
    assert 3*2**(28*4) < 1 << 114 and 114 < RECORD-1
    assert 2*RECORD+S-2 >= 332192809
    print("Record dyadic exponent k", (S-3)//2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    replay()
