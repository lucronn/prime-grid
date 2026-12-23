"""Recover the CM theta coefficient on two semiprimes by sparse square relations."""

from math import gcd, isqrt, lcm, prod
from time import process_time

from flint import ctx, fmpz


FIRST = 3073
MAX_S = FIRST+6*((1 << 26)-1)
U = 166_096_403


def relation(S, height=256, bound=4096):
    """One extra cofactor per row. Strip the small support before elimination."""
    n = 1+58*S*S
    primes = [p for p in range(2, bound+1) if fmpz(p).is_prime()]
    wheel = prod(primes)
    basis = {}
    extra = {}
    rows = []
    probes = dependencies = 0
    for b in range(1, height+1):
        for a in range(-height, height+1):
            if gcd(a, b) > 1 or (a and a % 29 == 0):
                continue
            probes += 1
            t = a*a-58*b*b+116*S*a*b
            leftover = abs(t)
            while (common := gcd(leftover, wheel)) > 1:
                leftover //= common
            if leftover > bound*bound:
                continue
            mask = int(t < 0)
            if leftover > 1:
                column = extra.setdefault(leftover, len(primes)+1+len(extra))
                mask |= 1 << column
            small = abs(t)//leftover
            for j, p in enumerate(primes, 1):
                if small == 1:
                    break
                while small % p == 0:
                    mask ^= 1 << j
                    small //= p
            assert small == 1
            support = 1 << len(rows)
            rows.append((a, b, t))
            while mask:
                pivot = mask.bit_length()
                if pivot not in basis:
                    basis[pivot] = mask, support
                    break
                other, tag = basis[pivot]
                mask ^= other
                support ^= tag
            if mask:
                continue
            dependencies += 1
            chosen = [row for j, row in enumerate(rows) if support >> j & 1]
            product = prod(t for _, _, t in chosen)
            z = isqrt(product)
            x = prod(a+58*S*b for a, b, _ in chosen) % n
            assert z*z == product and (x*x-product) % n == 0
            d = gcd(x-z, n)
            if 1 < d < n:
                print("Probes, retained, dependencies, winning length, factor",
                      probes, len(rows), dependencies, len(chosen), d)
                return d
    raise ValueError("The bounded relation search exhausted its rows.")


def semiprime(i):
    """Compute the other point from the mixed root by Euclidean descent."""
    S = (FIRST+6*i) << 12
    n = 1+58*S*S
    d = relation(S)
    q = n//d
    assert d*q == n and d != q and fmpz(d).is_prime() and fmpz(q).is_prime()
    r = (58*S-116*S*d*pow(d, -1, q)) % n
    assert (r-58*S) % d == 0 and (r+58*S) % q == 0
    assert (r*r+58) % n == 0
    x, t, y, v = n, r, 0, 1
    while t*t > n:
        k, rem = divmod(x, t)
        x, t, y, v = t, rem, v, y-k*v
    y = abs(v)
    x = t
    assert x*x+58*y*y == n and (x, y) != (1, S) and y % 2 == 0
    signed = x if x % 58 == 1 else -x
    a, rem = divmod(signed-1, 58)
    assert not rem and a and a*(29*a+1)//2+(y//2)**2 == (S//2)**2
    level = ((a & -a).bit_length()-1)//2
    answer = pow(5, level, 125)
    print("Index, n, other prime, point, signed a, R3", i, n, q, (x, y), a, answer)
    return answer


def shortest(modulus, multiplier, limit):
    """Minimum absolute centered residue of multiplier*j for 1 <= j <= limit."""
    a, b = modulus, multiplier % modulus
    x, y = 0, 1
    while y <= limit and b:
        quotient, remainder = divmod(a, b)
        a, b = b, remainder
        x, y = y, x+quotient*y
    return b if y <= limit else a


def target(h, bound):
    """One exact dyadic computation per odd prime for the entire parameter box."""
    start = process_time()
    bits = 4*h+68
    limit = MAX_S << (2*h)
    count = maximum = 0
    minimum = bits
    for p in range(3, bound+1, 2):
        if not fmpz(p).is_prime():
            continue
        count += 1
        q = p**(bits//(p.bit_length()-1))
        while q.bit_length() > bits:
            q //= p
        q *= p
        assert q.bit_length() > bits >= (q//p).bit_length()
        rem = shortest(q, 116*pow(2, U, q), limit)
        assert rem > 58 << (2*h)
        minimum = min(minimum, rem.bit_length())
        maximum += (q//p).bit_length()
    lower = U+17-maximum
    assert 2*h+6 < U and 116*FIRST-1 > 1 << 18
    print("Height bits, cutoff, odd primes, shortest bits, support bits, residual exponent",
          h, bound, count, minimum, maximum, lower)
    print("Minimum rows with external matching, CPU", 2+lower//(4*h+7),
          round(process_time()-start, 6))


def rank_bound():
    """Use the leading coefficients of all nonproportional rows simultaneously."""
    H = 451
    h = (H-1).bit_length()
    denominator = lcm(*range(1, H+1))
    bits = denominator.bit_length()
    rows = 0
    for a in range(1, H+1):
        if a % 29 == 0:
            continue
        for b in range(1, H+1):
            if gcd(a, b) == 1:
                assert denominator % (a*b) == 0
                rows += 2
    floor = 1+rows*(3*h+11+bits)
    assert floor <= U
    dimensions = 1+sum(fmpz(p).is_prime() for p in range(2, H+1))
    print("Height, lcm bits, rows, required u, rank lower", H, bits, rows,
          floor, rows-dimensions)
    for h in (128, 1024):
        length = 2
        while 1+length*(3*h+11+2*length*h) <= U:
            length += 2
        print("Height bits, maximum checked even length", h, length-2)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    for q in range(2, 36):
        for x in range(q):
            for length in (1, 2, q//2, q, 2*q):
                expected = min((sign*x*j) % q for j in range(1, length+1) for sign in (-1, 1))
                assert shortest(q, x, length) == expected
    begin = process_time()
    assert semiprime(1203) == 1
    assert semiprime(1369) == 0
    print("Reduced CPU", round(process_time()-begin, 6))
    target(128, 65_536)
    target(1024, 4096)
    rank_bound()
    print("Internal CPU", round(process_time()-start, 6))
