"""Multiplicative sections of the completed triangular-square parity product."""

from itertools import product
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz, nmod_poly

from proth_diffusion_fareypool import U
from proth_diffusion_fareyternary import bit_by_factors, support


L = 3**3 * 5**2 * 7**2 * 11 * 17
P, Q = 2731, 5171
PRIMES = (3, 5, 7, 11, 17)


def factors(n):
    return [int(p) for p, _ in fmpz(n).factor()]


def pell(index, modulus, m=233):
    """Coordinates of (sqrt(m)+sqrt(m-1))^index for odd index."""
    def multiply(left, right):
        a, b = left
        x, y = right
        return (a*x+m*(m-1)*b*y) % modulus, (a*y+b*x) % modulus

    a, b = 1, 0
    for bit in bin(index//2)[2:]:
        a, b = multiply((a, b), (a, b))
        if bit == "1":
            a, b = multiply((a, b), (2*m-1, 2))
    return (a+(m-1)*b) % modulus, (a+m*b) % modulus


def residue_blocks():
    """Factor b_L modulo the two squared primes and six, by divisibility."""
    modulus = 6*(P*Q)**2
    divisors = sorted(prod(p**e for p, e in zip(PRIMES, powers))
                      for powers in product(range(4), range(3), range(3), range(2), range(2)))
    blocks = {}
    for d in divisors:
        a, b = pell(d, modulus)
        assert (233*a*a-232*b*b) % modulus == 1
        assert gcd(b, modulus) == 1
        previous = prod(v for e, v in blocks.items() if d % e == 0)
        blocks[d] = b*pow(previous, -1, modulus) % modulus
    assert prod(blocks.values()) % modulus == b and divisors[-1] == L
    assert b % 6 == 1 and L % 233
    for prime, index in ((P, 7), (Q, 55)):
        assert fmpz(prime).is_prime() and prime % 4 == 3
        assert pell(index, prime)[0] == a % prime == 0
    return {d: v for d, v in blocks.items() if 5 % d != 0 and v % 6 == 1}


def reachable(prime, blocks):
    """Subset products modulo prime², up to sign, by cyclic bit shifts."""
    modulus = prime**2
    order = prime*(prime-1)//2

    def fold(x):
        return min(x, modulus-x)

    divisors = factors(order)
    generator = next(g for g in range(2, prime)
                     if all(fold(pow(g, order//p, modulus)) != 1 for p in divisors))
    stride = isqrt(order)+1
    baby = {fold(pow(generator, i, modulus)): i for i in range(stride)}
    back = pow(generator, -stride, modulus)
    mask = (1 << order)-1
    reached = 1
    used = 0
    for block in blocks:
        x = block % modulus
        for j in range(stride):
            if fold(x) in baby:
                index = (j*stride+baby[fold(x)]) % order
                break
            x = x*back % modulus
        else:
            raise AssertionError("No discrete logarithm")
        assert fold(pow(generator, index, modulus)) == fold(block % modulus)
        reached |= ((reached << index) & mask) | (reached >> (order-index))
        used += 1
        if reached == mask:
            break
    print("Pell block prime, available, used, reached, group",
          prime, len(blocks), used, reached.bit_count(), order)
    assert reached == mask


def genuine_squares():
    blocks = residue_blocks()
    first = [v for d, v in blocks.items() if d % 49]
    second = [v for d, v in blocks.items() if d % 49 == 0]
    assert all(v % P**2 in (1, P**2-1) for v in second)
    reachable(P, first)
    reachable(Q, second)
    assert 20*L+5 < 2*(U-1)
    print("True square rank, degree exponent", P*Q, 20*L+5)


def split_count():
    """Count odd primes splitting 233 with an odd-index Eratosthenes sieve."""
    stop = 1 << 24
    table = bytearray([1])*(stop//2)
    table[0] = 0
    for p in range(3, isqrt(stop)+1, 2):
        if table[p//2]:
            start = p*p//2
            table[start::p] = bytes((len(table)-1-start)//p+1)
    for p in (3, 5, 29, 233):
        table[p//2] = 0
    classes = {(x*x-1)*pow(2, -1, 233) % 233 for x in range(1, 233)}
    count = sum(table[j::233].count(1) for j in classes)
    required = 1 << 19
    assert count >= required
    limit = 23*24*required+70
    assert limit < 2*(U-1)
    print("Split primes, rank exponent, degree exponent", count, (required-2)//2, limit)


def crt_checks():
    """Build a finite Hecke minor, including indices requiring fifth powers."""
    checks = 0
    lifted = next(p for p in range(26, 3000, 25)
                  if fmpz(p).is_prime() and fmpz(233).jacobi(p) == 1 and (p-1) % 125)
    for prime, power in ((31, 1), (lifted, 5)):
        rows = (1, prime**power)
        height = 1
        while 5**(2*height) <= 5*prime:
            height += 1
        for row in rows:
            value = 1+232*row**2
            residues = [(1, 233), (0, 5**height)]
            for p, exponent in ((2, 6), (3, 1), (29, 2), (prime, 2*power+1)):
                if p == prime and row == 1:
                    residues.append((0, prime))
                    continue
                roots = [0]
                mod = 1
                for _ in range(exponent):
                    roots = [x for b in roots for x in range(b, p*mod, mod)
                             if (233*x*x-value) % (p*mod) == 0]
                    mod *= p
                residues.append((roots[0], mod))
            a, mod = 0, 1
            for target, local in residues:
                a += mod*((target-a)*pow(mod, -1, local) % local)
                mod *= local
            t, rem = divmod(233*a*a-1, 232*row*row)
            assert not rem and t % (24*29) == 1 and gcd(t, prime) == 1
            for other in rows:
                n = 1+232*other**2*t
                assert gcd(29*other**2, t) == 1
                if row == other:
                    assert n == 233*a*a and a % 233 == 1
                else:
                    assert n % 5 == 0
                    count = 0
                    while n % 5 == 0:
                        n //= 5
                        count += 1
                    assert count == (1 if power == 1 else 3)
                if prime == 31:
                    assert bit_by_factors(1+232*other**2*t) == int(row == other)
                checks += 1
    print("CRT checks, prime for the fifth power", checks, lifted)


def fixed_depth():
    """Lift a Pell seed to distinguish two 29-power rows, using modular checks."""
    checks = 0
    for u in (1, 2, 4, 12):
        scale = 58*4**u
        seed = next(s for s in range(3073, 5000, 6) if fmpz(1+scale*s*s).is_prime())
        m = 1+scale*seed*seed
        prime = next(p for p in range(11, 10000, 8) if fmpz(p).is_prime()
                     and seed % p and fmpz(29).jacobi(p) == 1 and fmpz(m).jacobi(p) == -1)
        length = (prime-1)//2
        assert pell(length, prime, m)[0] == 0
        for i in (0, 1, 7):
            for repeat in (1, 3, prime, prime**2):
                d = (prime-1)*repeat
                valuation = 1
                while pow(29, 4*d, prime**(valuation+1)) == 1:
                    valuation += 1
                if valuation % 2 == 0:
                    d *= prime
                    valuation += 1
                index = length*29**(2*i)*prime**valuation
                index *= pow(index, -1, 8)
                modulus = prime**(valuation+1)
                a, b = pell(index, modulus*6*m*29**(2*i), m)
                assert a % m and a % prime**valuation == 0
                assert b % 29**(2*i) == 0 and b % 6 == 1
                other = (1+pow(29, 4*d, modulus)*(m*a*a-1)) % modulus
                assert other and other % prime**valuation == 0
                checks += 1
    print("Pell nonrepetition controls", checks)


def controls():
    limit = 100_000
    triangles, squares, _, _ = support(limit)

    def polynomial(terms):
        data = [0]*(limit+1)
        for i in terms:
            data[i] = 1
        return nmod_poly(data, 2)

    result = polynomial(triangles)*polynomial(squares)
    checks = intersections = 0
    for r in (1, 5, 7, 11, 13, 29):
        m = 29*r*r
        for t in range(1, limit//m+1, 3):
            g = gcd(m, t)
            degrees = [m*t//(d*d) for d in range(1, g+1) if g % d == 0]
            value = sum(int(result[k]) for k in degrees) % 2
            assert value == sum(bit_by_factors(8*k+1) for k in degrees) % 2
            intersections += g != 1
            checks += 1
    print("Product and Hecke controls, nontrivial gcd", checks, intersections)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    split_count()
    crt_checks()
    fixed_depth()
    genuine_squares()
    print("CPU seconds", round(process_time()-start, 4))
