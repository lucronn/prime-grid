"""Small controls for the diluted unit prefix, comparison inputs and streaming rank."""

from collections import Counter
from math import gcd, isqrt, prod

from flint import fmpz

from structure import primes_through


def divisor_terms(n, primes):
    """Only for controls whose distinct prime support is already known."""
    terms = [n]
    for q in primes:
        terms += [value // q for value in terms]
    return terms


def parity(terms, denominator, numerator=1):
    return sum(numerator * value // denominator for value in terms) % 2


def small_inputs():
    # Bound the complete toy trial list by sqrt(32^8+1).
    primes = primes_through(32**4)
    for exponent, stride, limit in [(2, 8, 256), (8, 2, 32)]:
        j = 2 * exponent
        counts = Counter()
        for base in range(stride, limit + 1, stride):
            if base % 3 == 0:
                continue
            n = base**exponent + 1
            trial = [q for q in primes if q <= isqrt(n) and n % q == 0]
            prime = fmpz(n).is_prime()
            assert prime == (not trial)
            remainder = n
            for q in trial:
                while remainder % q == 0:
                    remainder //= q
            if remainder > 1:
                assert fmpz(remainder).is_prime()
                trial.append(remainder)
            assert all(q % j == 1 for q in trial)
            terms = divisor_terms(n, trial)
            assert parity(terms, 3*j) == prime
            half = parity(terms, 6*j)
            if half:
                assert prod(trial) != n
                counts["half_odd"] += 1
                print("Repeated-factor half-prefix exception", base, n, trial)
            counts["inputs"] += 1
            counts["primes"] += int(prime)
            counts["repeated"] += int(prod(trial) != n)
            if exponent == 2 or base <= 10:
                length = n // (3*j)
                direct = sum(gcd(x, n) == 1 for x in range(1, length + 1))
                assert direct % 2 == prime
                counts["direct"] += 1
                counts["positions"] += length
            if n % (2*j*j) == 1 and not prime:
                counts["short_grid_composites"] += 1
                if all(parity(terms, 3*j*j, c) == (c*4//3) % 2 for c in range(1, j)):
                    counts["short_grid_collisions"] += 1
                    print("Literal short-grid collision", exponent, base, n, trial)
        print("GFN exponent", exponent, dict(counts))
    # N=5 has 2J not dividing N−1 at J=4, so the untreated bit fails.
    assert fmpz(5).is_prime() and parity([5, 1], 12) == 0


def supplement():
    j = 16
    primes = [q for q in primes_through(16384) if q % j == 1]
    counts = Counter()
    for base in range(36, 513, 4):
        if base % 3 == 0:
            continue
        n = base**8 + 1
        small = [q for q in primes if n % q == 0]
        remainder = n
        for q in small:
            while remainder % q == 0:
                remainder //= q
        if remainder != 1:
            if not fmpz(remainder).is_prime():
                counts["unresolved"] += 1
                continue
            small.append(remainder)
        terms = divisor_terms(n, small)
        prime = fmpz(n).is_prime()
        assert parity(terms, 3*j) == prime
        if prime:
            counts["primes"] += 1
            continue
        counts["composites"] += 1
        if all(parity(terms, 3*j*j, c) == (c*4//3) % 2 for c in range(1, j)):
            counts["collisions"] += 1
            if counts["collisions"] == 1:
                print("First supplemental collision", base, n, small)
    print("Supplement", dict(counts))


def prime_in_class(a, modulus, minimum):
    value = minimum + (a-minimum) % modulus
    while not fmpz(value).is_prime():
        value += modulus
    return value


def short_grid(j):
    modulus = 6*j*j
    minimum = 1 << (79 if j == 1 << 24 else 8)
    factors = [prime_in_class(a, modulus, minimum)
               for a in (1+j+2*j*j, 1-j+4*j*j, 1+j*j)]
    n = prod(factors)
    assert len(set(factors)) == 3
    assert n % modulus == 1+4*j*j
    reference = prime_in_class(n, modulus, 1 << (n.bit_length()-1))
    terms = divisor_terms(n, factors)
    numerators = set(range(1, min(j, 1025)))
    numerators.update(j-i for i in range(1, min(j, 1025)))
    numerators.update(1 << k for k in range(j.bit_length()-1))
    for c in numerators:
        assert parity(terms, 3*j*j, c) == parity([reference, 1], 3*j*j, c)
    assert parity(terms, 3*j) == 0 and parity([reference, 1], 3*j) == 1
    print("Short grid", j, len(numerators), "matches, exact bit differs")
    if j == 1 << 24:
        print("Comparison factors and prime", factors, reference)


def deep_prefixes(j, depth):
    def equation(u):
        return 3*u + 1 + j//4 * (6*u+3) * (6*u+1)

    u = 0
    for i in range(depth-1):
        if equation(u) % (2 << i):
            u += 1 << i
        assert equation(u) % (2 << i) == 0
    modulus = (3*j) << (depth+1)
    primes = [prime_in_class(1+j*(6*u+offset), modulus, 1 << 79) for offset in (3, 1)]
    n = prod(primes)
    assert n % (modulus//3) == 1 and n % 3 == 2
    reference = prime_in_class(n, modulus, 1 << (n.bit_length()-1))
    terms = divisor_terms(n, primes)
    for k in range(depth+1):
        matched = parity(terms, (3*j) << k) == parity([reference, 1], (3*j) << k)
        assert matched == (k != 0)
    print("Dyadic matches", depth, primes, reference)


def binary_rank(rows):
    pivots = {}
    for x in rows:
        while x:
            i = x.bit_length()
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return len(pivots)


def rank_checks():
    assert 2**3321 < 10**1000 and 3321*99999 > 332_000_000
    assert 332_000_000 * (3*2048-2*79) > (6_100_000+27)*2*79*2048
    assert 332_000_000//2 > 6_100_000+27+78*2048
    cases = rows_checked = 0
    for b in range(4, 9):
        r = 1 << (b-2)
        primes = [q for q in primes_through(2048) if q > 1 << b and q % 4 == 1][:10]
        n = prod(primes)
        p = primes[0]
        for j in range(b-2, b+1):
            width = 1 << j
            top = (n//12 - (r-1)) // width
            rows = []
            for a in range(r):
                first = 1 + (-a*pow(width, -1, p)-1) % p
                count = (top-first)//p + 1
                main = count*prod(q-r+1 for q in primes[1:])
                assert main > r**(len(primes)-1)*prod(primes[1:])
                for index in range(first, top+1, p):
                    word = sum((gcd(index*width+c, n) == 1) << c for c in range(r))
                    if word == (1 << r)-1-(1 << a):
                        rows.append(word)
                        break
            assert len(rows) == binary_rank(rows) == r
            cases += 1
            rows_checked += r
    print("Rank controls, independent rows", cases, rows_checked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable prefix assertions")
    small_inputs()
    supplement()
    for power in (2, 4, 6, 8, 10, 24):
        short_grid(1 << power)
    deep_prefixes(1 << 24, 64)
    rank_checks()
