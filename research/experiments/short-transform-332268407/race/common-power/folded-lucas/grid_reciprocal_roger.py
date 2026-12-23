"""Level-five divisor-pair parity via four denominator-free Rogers products."""
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz, nmod_poly

from grid_reciprocal_binary import ORDER, multiply, power
from grid_reciprocal_flat import N, T
from grid_reciprocal_series import exponents


# n = 20m + a, with b(n) the coefficient of psi(Q^w) T_{5,r}(Q).
FORMS = {3: (1, 2), 7: (1, 1), 13: (5, 2), 17: (5, 1)}


def signed_theta(p, r, limit):
    coefficients = [0]*limit
    for j in range(-isqrt(2*limit//p)-2, isqrt(2*limit//p)+3):
        e = p*j*(j-1)//2+r*j
        if e < limit:
            coefficients[e] = -1 if j % 2 else 1
    return nmod_poly(coefficients, 4)


def log_derivative(series, limit):
    derivative = series.derivative() * nmod_poly([0, 1], 4)
    return derivative.mul_low(series.inverse_series_trunc(limit), limit)


def quotient_check():
    limit = 4096
    euler = signed_theta(3, 1, limit)
    euler5 = signed_theta(15, 5, limit)
    one = signed_theta(5, 1, limit)
    two = signed_theta(5, 2, limit)
    derivative = log_derivative(one, limit)-log_derivative(two, limit)
    eta = euler.pow_trunc(5, limit).mul_low(euler5.inverse_series_trunc(limit), limit)
    assert 1+5*derivative == eta
    ordinary = log_derivative(euler, limit)
    checked = 0
    for n in range(1, limit, 2):
        if n % 20 not in FORMS:
            continue
        bit = int(fmpz(n).divisor_sigma(0))//2 % 2
        assert int(derivative[n]) == (2*bit if n % 4 == 3 else 0)
        assert int(ordinary[n]) == (2*bit if n % 4 == 1 else 0)
        checked += 1
    print("Eta identity through degree, quotient checks", limit-1, checked)


def product_check():
    size = 10_000
    counts = {}
    for a, (w, r) in FORMS.items():
        theta = sum(1 << e for e in exponents(5, r, size-1))
        result = 0
        for j in range(isqrt(2*size//w)+1):
            result ^= theta << (w*j*(j+1)//2)
        mask = (1 << size)-1
        result &= mask
        expected = sum((int(fmpz(20*m+a).divisor_sigma(0))//2 % 2) << m for m in range(size))
        assert result == expected
        counts[a] = result.bit_count()
    assert counts == {3: 2916, 7: 2905, 13: 2872, 17: 2862}
    print("Checks per residue, marks", size, counts)


def sparse_read(n):
    """Keep only the allowed k residues and test the other triangular index."""
    m, a = divmod(n, 20)
    w, r = FORMS[a]
    bound = isqrt(2*m//5)+2
    hits = tests = 0
    possible = (0, 1, 3) if w == 1 else (0,)
    for residue in possible:
        k0 = (m-residue)*pow(r, -1, 5) % 5
        first = -bound+(k0+bound) % 5
        for k in range(first, bound+1, 5):
            value = m-(5*k*(k-1)//2+r*k)
            if value >= 0:
                radicand = 8*(value//w)+1
                tests += 1
                root = isqrt(radicand)
                hits += root*root == radicand
    return hits, tests


def sparse_checks():
    for a in FORMS:
        for m in range(250):
            n = 20*m+a
            hits, _ = sparse_read(n)
            assert hits % 2 == int(fmpz(n).divisor_sigma(0))//2 % 2
    labels = [20*(2**34+143)+a for a in FORMS]
    start = process_time()
    reads = [sparse_read(n) for n in labels]
    elapsed = process_time()-start
    start = process_time()
    prime = [bool(fmpz(n).is_prime()) for n in labels]
    direct = process_time()-start
    for n, (hits, tests), flag in zip(labels, reads, prime, strict=True):
        assert hits % 2 == int(fmpz(n).divisor_sigma(0))//2 % 2
        print("n, matches, triangular checks, prime", n, hits, tests, flag)
    print("CPU ms, sparse and FLINT", elapsed*1000, direct*1000)


def field_rank(rows):
    """Ordinary elimination over the same binary field as the strip decoder."""
    pivots = {}
    for row in rows:
        for i in range(len(row)):
            entry = row[i]
            if not entry:
                continue
            if i not in pivots:
                inverse = power(entry, ORDER-1)
                pivots[i] = [multiply(x, inverse) for x in row]
                break
            row = [x ^ multiply(entry, y) for x, y in zip(row, pivots[i], strict=True)]
    return len(pivots)


def rank_checks():
    assert T == 5000 and gcd(6, ORDER) == 1 and T//2 < ORDER
    # The even k branch and the triangular coordinate give two permutations.
    count = 0
    for size in (8, 16, 32):
        for w, r in FORMS.values():
            first = [(10*u*u+(2*r-5)*u) % size for u in range(size)]
            second = [(w*j*(j+1)//2) % size for j in range(size)]
            assert sorted(first) == sorted(second) == list(range(size))
            for a in (0, 1, 3):
                masks = [0]*size
                weight = 1
                ratio = power(2, 2*a)
                for t in range(T//2):
                    masks[(7+21*t) % size] ^= weight
                    weight = multiply(weight, ratio)
                matrix = [[masks[(x+y) % size] for y in second] for x in first]
                assert field_rank(matrix) == (size if a else size-3)
                count += 1
    assert N//2-4 == 166_096_401 and 20*25 < 2*256
    print("Weighted and unweighted rank checks", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    ctx.threads = 1
    quotient_check()
    product_check()
    sparse_checks()
    rank_checks()
