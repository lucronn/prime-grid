"""Odd trace powers, exceptional order terms and two equal folded grids."""
from math import factorial, gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz

from grid_sphere_lucas import candidate, powers, term
from grid_sphere_traceodd import folded, recurrence, transfer
from grid_strip_holdout import LAST
from grid_translate_family import B, E, J, R


def lucas_pair(t, q, exponent, modulus):
    """Return U_exponent and V_exponent by binary powering modulo modulus."""
    current, following = 0, 1
    for digit in bin(exponent)[2:]:
        even = current*(2*following-t*current) % modulus
        odd = (following*following-q*current*current) % modulus
        if digit == "0":
            current, following = even, odd
        else:
            current, following = odd, (t*odd-q*even) % modulus
    return current, (2*following-t*current) % modulus


def direct_pair(t, q, exponent):
    """Literal recurrence at small degrees, including the sign normalization."""
    u, v = 0, 2
    next_u, next_v = 1, t
    for _ in range(exponent):
        u, next_u = next_u, t*next_u-q*u
        v, next_v = next_v, t*next_v-q*v
    return u, v if v % 4 == 1 else -v


def valuation(n, p):
    assert n
    value = 0
    while n % p == 0:
        n //= p
        value += 1
    return value


def kernel_prime(n):
    odd = [int(p) for p, exponent in fmpz(n).factor() if exponent % 2]
    return odd[0] if len(odd) == 1 else None


def mark(n):
    return int(fmpz(n).divisor_sigma(0))//2 % 2


def signed(degree):
    upper = 1 << (degree+2)
    bound = isqrt(upper)
    for t in range(-bound+(bound+1) % 4, bound+1, 4):
        if t % 3:
            yield t, upper-t*t


def check_powers():
    cases = toggles = high = 0
    for degree in range(1, 12, 2):
        q = 1 << degree
        for t, n in signed(degree):
            p = kernel_prime(n)
            for k in (1, 3, 5, 7, 9, 21, 31, 49, 77, 217, 343):
                u, v = direct_pair(t, q, k)
                lifted = (4 << (degree*k))-v*v
                assert lifted == n*u*u and u % 2 and v % 3
                a, b = lucas_pair(t, q, k, 1009)
                assert a == u % 1009
                assert b == (-v if degree == 1 and k > 1 else v) % 1009
                if p:
                    assert valuation(u, p) == valuation(k, p)
                    high += valuation(k, p) >= 2
                if lifted.bit_length() <= 80:
                    expected = valuation(k, p) % 2 if p else 0
                    assert mark(lifted) ^ mark(n) == expected
                    toggles += expected
                cases += 1
    assert toggles and high
    print("Literal lifts, direct mark changes up to 80 bits, high valuations",
          cases, toggles, high)


def check_orders():
    traces = {}
    first = {}
    defects = []
    count = pure = 0
    for degree in range(1, 24, 2):
        marked = set()
        predicted = set()
        seen = set()
        for t, n in signed(degree):
            count += 1
            p = kernel_prime(n)
            if mark(n):
                assert p
                marked.add(t)
            if not p:
                continue
            pure += 1
            assert p not in seen
            seen.add(p)
            base = first.setdefault(p, degree)
            assert base < p and degree % base == 0
            ratio = degree//base
            if ratio == 1 and t in marked:
                predicted.add(t)
            if ratio > 1 and ratio == p**valuation(ratio, p):
                defects.append((degree, p, t))
                predicted.add(t)
        traces[degree] = marked

        # Ordinary Möbius XOR, computed before imposing any kernel restrictions.
        total = set()
        for base, source in traces.items():
            if degree % base:
                continue
            k = degree//base
            if any(v > 1 for _, v in fmpz(k).factor()):
                continue
            images = {direct_pair(t, 1 << base, k)[1] for t in source}
            assert len(images) == len(source)
            total ^= images
        assert total == predicted
    assert defects == [(7, 7, 13)]
    for base, p, k in ((1, 7, 49), (3, 31, 31), (1, 7, 21)):
        changes = 0
        for divisor in range(1, k+1):
            if k % divisor or any(v > 1 for _, v in fmpz(divisor).factor()):
                continue
            u, _ = direct_pair(1, 1 << base, k//divisor)
            changes ^= 1 ^ (valuation(u, p) % 2)
        assert changes == int(k != 21)
    print("Signed traces, prime kernels, Möbius exceptions through degree 23",
          count, pure, defects)


def screened(r, b):
    bound = isqrt(2 << (2*b))
    sieve = factorial(2*bound)
    labels = {}
    for j in range(-bound, bound+1):
        if j % 2 and (1+(j << r)) % 3:
            n = candidate(r, b, j)
            if gcd(n, sieve) == 1:
                labels[j] = n
    return labels, sieve


def check_factorial():
    for r, b in ((4, 1), (5, 1), (6, 2)):
        labels, _ = screened(r, b)
        cutoff = 1 << (2*r-1)
        base = factorial(cutoff)
        product = prod(labels.values())
        exponent = prod(n-1 for n in labels.values())
        modulus = product**2
        w = pow(base, exponent, modulus)-1
        lift = (product+2*w*w) % modulus
        for n in labels.values():
            assert n > cutoff
            if fmpz(n).is_prime():
                assert valuation(lift, n) == 1
            else:
                assert all(lift % p for p, _ in fmpz(n).factor() if p <= cutoff)
        for period in range(2, cutoff+1):
            assert (pow(base, exponent, period)-1)**2 % period == 1


def prime_lift(r, b, labels, sieve):
    """A compact representative of the seed-four lift in the reduced test."""
    product = prod(labels.values())
    x, y = powers(product, r)
    residue = 1
    for j in sorted(set(map(abs, labels))):
        residue = residue*term(x, y, product, b, j) % product
    shift = (-1-residue)*pow(product, -1, sieve) % sieve
    w = residue+product*shift
    assert w % sieve == sieve-1 and w % product == residue
    return product+2*w*w, product+2


def image_changes(labels, r, degree, k):
    result = []
    for j, n in labels.items():
        p = kernel_prime(n)
        if p:
            u, _ = lucas_pair(1+(j << r), 1 << degree, k, p*p)
            assert u and valuation(u, p) == valuation(k, p)
            if u % p == 0:
                result.append(j)
    return result


def check_alias():
    r, b = 14, 5
    degree = 2*r+2*b-1
    labels, sieve = screened(r, b)
    assert len(labels) == 13
    assert labels[-5] == 127**2*33_668_863
    for stop in (46, 15):
        source = {j: n for j, n in labels.items() if j < stop}
        k, other = prime_lift(r, b, source, sieve)
        assert (k-other) % (2*sieve) == 0
        primes = [j for j, n in source.items() if fmpz(n).is_prime()]
        marked = [j for j, n in source.items() if mark(n)]
        assert sorted(primes+[-5]) == marked
        assert image_changes(source, r, degree, prod(source.values())) == marked
        assert image_changes(source, r, degree, k) == primes
        assert image_changes(source, r, degree, other) == []
        if stop == 15:
            assert len(primes) % 2 == 1
        print("Selection, lift bits, prime labels, false mark",
              len(source), k.bit_length(), primes, -5)

        tables = positions = 0
        for period in range(3, 24, 2):
            states, rows = transfer(period)
            relation, values = recurrence(rows)
            bins = [folded(period, degree*index//2, states, relation, values)
                    for index in (k, other)]
            assert bins[0] == bins[1]
            tables += 1
        for modulus in [*range(3, 24, 2), 1 << degree, 1 << 89]:
            for j in source:
                t = 1+(j << r)
                assert (lucas_pair(t, 1 << degree, k, modulus)[1] ==
                        lucas_pair(t, 1 << degree, other, modulus)[1])
                positions += 1
        print("Identical raw tables and powered trace residues", tables, positions)


def dimension(r, b):
    return r*(2*(r-3)//(2*b+3)+1)-1


def check_periods():
    cases = 0
    for b in range(1, 7):
        bound = isqrt(2 << (2*b))
        for r in range(2*b+2, 2*b+8):
            for j in range(-bound, bound+1):
                if j % 2 == 0 or (1+(j << r)) % 3 == 0:
                    continue
                n = candidate(r, b, j)
                assert n > 1 << (2*r-1)
                power = 1
                for _ in range(dimension(r, b)):
                    power = 2*power % n
                    assert power != 1
                cases += 1
    print("Reduced labels excluding every short period", cases)


def target():
    lower = (2 << (2*B))-J*J
    assert E-2 == 332_192_839 and LAST > 2*J
    assert (2 << (2*B)) < 80_000_000*(LAST+1)
    assert lower == 94_338_007 and lower-1 > 80_000_000
    assert dimension(R, B) == 968_000_477_005_991
    print("Trial bound, minimum leading coefficient, transfer dimension",
          LAST, lower, dimension(R, B))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    check_powers()
    check_orders()
    check_factorial()
    check_alias()
    check_periods()
    target()
    print("CPU seconds", round(process_time()-started, 4))
