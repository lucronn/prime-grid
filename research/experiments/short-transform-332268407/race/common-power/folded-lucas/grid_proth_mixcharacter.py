"""Small exact tests of a single divisor sum on coprime mixed batches."""
from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz

from grid_proth_mix import bands, independent, labels
from grid_proth_mixcollision import parameters

ONE = (1, 0)
ZERO = (0, 0)


def multiply(left, right, prime):
    """Arithmetic with w² = −2 over a Mersenne prime."""
    a, b = left
    c, d = right
    return ((a*c-2*b*d) % prime, (a*d+b*c) % prime)


def character(p, s):
    """Walk the powers of 5 up to sign for these small controls only."""
    prime = (1 << p)-1
    assert fmpz(prime).is_prime() and prime % 24 == 7 and 2 <= s <= p+1
    order = 1 << (s-1)
    modulus = 4*order
    third = pow(3, -1, prime)
    root = (-third % prime, 2*third % prime)
    for _ in range(p+1-s):
        root = multiply(root, root, prime)
    rho = [None]*modulus
    r, value = 1, ONE
    for j in range(order):
        assert rho[r] is None and rho[-r] is None
        if j == order//2:
            assert value == (prime-1, 0)
        rho[r] = rho[-r] = value
        value = multiply(value, root, prime)
        r = 5*r % modulus
    assert r == 1 and value == ONE

    def psi(d):
        assert d % 12 in (1, 5, 7, 11)
        a, b = rho[d % modulus]
        if d % 12 in (5, 7):
            return (-a % prime, -b % prime)
        return a, b

    return prime, psi


def divisors(n):
    data = []
    for d in range(1, isqrt(n)+1, 2):
        if n % d == 0:
            data.append(d)
            if d*d != n:
                data.append(n//d)
    return data


def direct(values, prime, psi):
    real = imag = 0
    for d in values:
        a, b = psi(d)
        real += a
        imag += b
    return real % prime, imag % prime


def local(n, prime, psi):
    answer, largest = ONE, 0
    for q, e in fmpz(n).factor():
        q, e = int(q), int(e)
        power = ONE
        a, b = ONE
        for _ in range(e):
            power = multiply(power, psi(q), prime)
            a += power[0]
            b += power[1]
        answer = multiply(answer, (a, b), prime)
        largest = max(largest, e)
    return answer, largest


def check_subsets(samples, prime, psi):
    hits = Counter()
    for size in range(1, len(samples)+1):
        for batch in combinations(samples, size):
            values = product(*(ds for ds, _, _ in batch))
            actual = direct((prod(factors) for factors in values), prime, psi)
            expected = ONE
            for _, answer, _ in batch:
                expected = multiply(expected, answer, prime)
            present = any(flag for _, _, flag in batch)
            assert actual == expected and (actual == ZERO) == present
            assert actual[size % 2] != 0 or present
            assert actual[1-size % 2] == 0
            hits["subsets"] += 1
            hits["with prime"] += present
    return hits


def control(p, m):
    s = p+1
    assert m >= s+1
    prime, psi = character(p, s)
    totals = Counter()
    batch, used = [], 1
    for rows in bands(6):
        need = Counter({True: 1, False: 2})
        for n, d, sign in labels(m, rows):
            ds = divisors(n)
            if any(x % (1 << s) in (1, (1 << s)-1) for x in ds if x not in (1, n)):
                totals["outside guard"] += 1
                continue
            actual = direct(ds, prime, psi)
            expected, largest = local(n, prime, psi)
            flag = bool(fmpz(n).is_prime())
            assert flag == independent(m, n, d, sign)
            assert actual == expected and actual[0] == 0 and (actual == ZERO) == flag
            totals["checked"] += 1
            totals["primes"] += flag
            totals["repeated"] += largest > 1
            if need[flag] and gcd(n, used) == 1:
                need[flag] -= 1
                batch.append((ds, actual, flag))
                used *= n
        assert not any(need.values())
    totals += check_subsets(batch, prime, psi)
    print("p, m, counts", p, m, dict(totals))
    return totals


def failures():
    factors = (65, 545, 415)
    prime, psi = character(5, 3)
    for n in factors:
        assert n % 24 in (7, 17) and n % 32 in (1, 31)
        assert all(x % 8 not in (1, 7) for x in divisors(n) if x not in (1, n))
        assert not fmpz(n).is_prime()
        assert direct(divisors(n), prime, psi) != ZERO
    # A shared 5 occurs cubed, creating a false zero in the product.
    assert direct(divisors(prod(factors)), prime, psi) == ZERO
    # Reducing the power of two by one makes even 65 alone pass.
    prime, shallow = character(5, 2)
    assert shallow(13) == (prime-1, 0)
    assert direct(divisors(65), prime, shallow) == ZERO
    print("Both false positives reproduced")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for verification")
    ctx.threads = 1
    start = process_time()
    parameters()
    failures()
    total = Counter()
    for p, m in ((5, 13), (7, 13), (13, 15), (17, 19)):
        total += control(p, m)
    print("Total", dict(total), "CPU seconds", round(process_time()-start, 3))
