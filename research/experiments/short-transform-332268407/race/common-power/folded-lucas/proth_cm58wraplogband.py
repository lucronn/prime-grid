"""Finite dyadic coefficients and a prime-exponent projection on exact divisor bands."""

from math import comb, factorial, gcd, isqrt
from statistics import median
from time import process_time

from flint import ctx, fmpz, nmod_poly

from proth_eta import EXPONENT, LIMIT

ELL = 25*(1 << 20)+1
RING = ELL**2
SURVIVORS = 23_300_718
CASES = ((5, 4), (7, 8), (9, 16), (11, 32), (13, 64), (15, 128), (17, 256), (19, 512))


def survivors(m, width):
    small = factorial(width)
    return {i: n for i in range(width) if gcd(n := 1+((2+3*i) << m), small) == 1}


def divisor_band(m, width, live):
    """Stream possible small divisors. At most one surviving endpoint is eligible per divisor."""
    groups = {i: {1, n} for i, n in live.items()}
    parity = dict.fromkeys(live, 1)
    largest = isqrt(max(live.values()))
    for d in range(width+1, largest+1, 2):
        if d % 3 == 0:
            continue
        q = pow(2, m, d*d)
        i = (-pow(q, -1, d)-2)*pow(3, -1, d) % d
        if i not in live or live[i] < d*d:
            continue
        n = live[i]
        assert n % d == 0 and n != d*d
        groups[i].update((d, n//d))
        quotient = (1+(2+3*i)*q) % (d*d) // d
        if gcd(d, quotient) == 1:
            parity[i] ^= 1
    return groups, parity


def table(groups):
    """List exactly the factor pairs needed by ordinary Dirichlet convolution on this band."""
    pairs = {1: [(1, 1)]}
    for group in groups.values():
        for n in group:
            if n > 1:
                assert n not in pairs
                pairs[n] = [(a, n//a) for a in group if n % a == 0]
    return pairs


def multiply(pairs, a, b):
    return {n: sum(a[d]*b[e] for d, e in terms) % RING for n, terms in pairs.items()}


def power(pairs, omit=None):
    """The 27-product chain builds 25, doubles twenty times and adds one."""
    base = {n: int(n != omit) for n in pairs}
    two = multiply(pairs, base, base)
    four = multiply(pairs, two, two)
    five = multiply(pairs, four, base)
    ten = multiply(pairs, five, five)
    twenty = multiply(pairs, ten, ten)
    values = multiply(pairs, twenty, five)
    for _ in range(20):
        values = multiply(pairs, values, values)
    return multiply(pairs, values, base)


def dyadic(pairs, depth):
    """Exact signed squarings on the same divisor table, keeping 73 low bits."""
    values = dict.fromkeys(pairs, 1)
    for t in range(1, depth):
        v = 1 << t
        values = {
            n: sum((-1 if a & v else 1)*values[a]*values[b] for a, b in terms) % (1 << 73)
            if n % (2*v) == 1 else 0
            for n, terms in pairs.items()
        }
    return values


def moments(values, ns):
    """Project first, then divide the common factor ELL exactly."""
    sums = []
    for order in range(13):
        residue = sum(pow(i, order, ELL)*values[n] for i, n in enumerate(ns, 1)) % RING
        quotient, remainder = divmod(residue, ELL)
        assert remainder == 0
        sums.append(quotient)
    return sums


def ranks(sums):
    """Newton identities recover up to twelve roots as distinct one-based survivor ranks."""
    count = sums[0]
    assert count <= 12
    coefficients = [1]
    for j in range(1, count+1):
        value = -sum(coefficients[j-i]*sums[i] for i in range(1, j+1))
        coefficients.append(value*pow(j, -1, ELL) % ELL)
    poly = nmod_poly(coefficients[::-1], ELL)
    roots = sorted(int(r) for r, _ in poly.roots())
    assert len(roots) == count
    return roots


def euler_coefficient(depth, factors):
    h = 1 << (depth-1)
    value = 1
    for p, e in factors:
        d = 1
        while d <= e and pow(p, d, 2*h) != 1:
            d *= 2
        if e % d:
            return 0
        value *= comb(h//d+e//d-1, e//d)
    return value


def controls():
    # Literal cutoff before projecting, including a repeated-prime example.
    m, width = 5, 9
    ns = [1+((2+3*i) << m) for i in range(width)]
    full = {n: [(d, n//d) for d in range(1, n+1) if n % d == 0]
            for n in range(1, max(ns)+1) if gcd(n, 6) == 1}
    f2 = dyadic(full, 2)
    f3 = dyadic(full, 3)
    pooled = power(full)
    assert f2[833] == f2[257] == 2
    assert f3[257]+f3[353] == f3[65]+f3[833] == 8
    assert [f3[n] for n in (257, 353, 65, 833)] == [4, 4, 0, 8]
    for n in ns:
        assert pooled[n] == ELL*fmpz(n).is_prime()
    print("Full cutoff, F3 coefficients, projected prime count", max(ns), [f3[n] for n in ns],
          sum(pooled[n] for n in ns)//ELL)
    # The coefficient at 65 is zero, but removing either nontrivial proper divisor spoofs a prime.
    assert pooled[65] == 0 and power(full, 5)[65] == power(full, 13)[65] == ELL


def high_depth():
    # Build tiny exact divisor lists independently by factoring only these reduced inputs.
    live = survivors(49, 16)
    groups = {}
    for i, n in live.items():
        group = {1}
        for p, e in fmpz(n).factor():
            group = {a*int(p)**j for a in group for j in range(e+1)}
        groups[i] = group
    pairs = table(groups)
    for t in (25, 49):
        coefficients = dyadic(pairs, t)
        modulus = 1 << (t-24)
        for n in live.values():
            assert coefficients[n] % (1 << (t-1)) == 0
            assert (coefficients[n] >> (t-1)) % modulus == fmpz(n).is_prime()
    print("Dyadic depths 25 and 49, endpoints, primes", len(live), sum(fmpz(n).is_prime() for n in live.values()))


def benchmark():
    trials = []
    for trial in range(3):
        timings = [0.0, 0.0, 0.0]
        for m, width in CASES:
            live = survivors(m, width)
            start = process_time()
            groups, parity = divisor_band(m, width, live)
            pairs = table(groups)
            indexed = process_time()
            f3 = dyadic(pairs, 3)
            pooled = power(pairs)
            projected = process_time()
            truth = {i: int(fmpz(n).is_prime()) for i, n in live.items()}
            finish = process_time()
            timings[0] += indexed-start
            timings[1] += projected-indexed
            timings[2] += finish-projected
            if trial == 0:
                assert truth == parity
                ns = list(live.values())
                assert moments(pooled, ns)[0] == sum(truth.values())
                for n in ns:
                    factors = [(int(p), e) for p, e in fmpz(n).factor()]
                    assert f3[n] == euler_coefficient(3, factors)
                    assert (f3[n] == 4) == bool(fmpz(n).is_prime())
                    assert pooled[n] == ELL*fmpz(n).is_prime()
                for j in range(0, len(ns), 12):
                    block = ns[j:j+12]
                    assert ranks(moments(pooled, block)) == [
                        i for i, n in enumerate(block, 1) if fmpz(n).is_prime()]
                print("m, width, survivors, records, primes", m, width, len(live), len(pairs), sum(truth.values()))
        trials.append(timings)
    print("Median CPU ms for indexing, F3 and prime power, FLINT",
          *(round(1000*median(t), 5) for t in zip(*trials)))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    cap = (EXPONENT+30)//28
    assert fmpz(ELL).is_prime() and ELL > SURVIVORS > (1 << 24) > cap
    assert LIMIT == 1 << 28 and LIMIT % ELL != 0
    print("Multiplicity cap, exponent, modulus bits, uniform-fold residue", cap, ELL, RING.bit_length(), LIMIT % ELL)
    controls()
    high_depth()
    benchmark()
    print("CPU seconds", round(process_time()-start, 5))
