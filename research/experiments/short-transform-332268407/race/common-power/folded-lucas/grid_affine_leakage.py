"""One scalar per affine line with a residue class for the number of prime factors."""
from math import factorial, gcd, isqrt, prod
from random import Random

from flint import arb, ctx, fmpz

from grid_affine_depth import D_BITS, FACTORS, SHRINK
from grid_affine_two_buckets import sieve_constants
from grid_affine_weighted import (
    BITS, CHAR_ERROR, FAILURE, HEIGHT, LARGE, LEAVES, MEDIUM, N, RISK, TWO, WHEEL,
    WINDOW_ERROR, conductor_bounds, fixed_modulus, repeated_large_prime,
)


INDEX = 23
SCREEN = 22
LEVEL = D_BITS // 2 - 1024
CASES = (
    # Order, width, number of lines, prime field, minimum success.
    (8, 128, 262_144, 3037, "0.551898"),
    (16, 16_384, 2048, 378_949, "0.532842"),
    (32, 131_072, 256, 3_015_209, "0.534472"),
    (32, 131_072, 320, 3_015_209, "0.612554"),
)


def harmonic(order, height):
    """Bound the sum of 1/(p-1) on eligible primes through 2^height."""
    log_two = TWO.log()
    degree = order // 2
    low = 33 * log_two
    bits = order.bit_length() - 1
    head = 2 * (1 / ((SCREEN-bits)*log_two) + (arb(33-bits)/(SCREEN-bits)).log())
    assert head < arb("1.2") and 2**33 > 8_000_000_000
    return ((arb("1.2") + (arb(height)/33).log()) / degree
            + (1/low + 2/low**2)/840 + arb(1)/(2**SCREEN-1))


def tilted(order, weight, height):
    """Use tilt 3/(height log 2) for the two smooth cofactors."""
    delta = 3 / (height*TWO.log())
    assert 1 / (1-TWO**(-SCREEN*(1-delta))) < 1+TWO**-20
    series = sum(arb(3)**k/(k*factorial(k)) for k in range(1, 61))
    series += arb(3)**60/(60*factorial(60))
    return weight*(1+TWO**-20)*(
        harmonic(order, height) + series/(order//2) + 40*delta*arb(3).exp())


def weighted(order, weight):
    """Upper bound on total c^(omega-1) weight relative to prime count."""
    degree = order//2
    low = 33*TWO.log()
    log_error = low*(1+arb("1.2"))/degree + ((arb(HEIGHT)/33).log()+2/low)/840
    assert log_error < 20 < 30*TWO.log()
    mass = harmonic(order, HEIGHT)
    assert 2 * 11**2 * (weight**2 * mass).exp() < TWO**135
    factor = weight * (1+TWO**-18)
    first = factor * (arb(LARGE)/degree + 30)
    second = factor * (arb(LARGE)**2/(2*degree) + 60*LARGE)
    correction = 1 + first/N + (first**2+second)/(N*(LARGE-2))
    principal = (1+6*WINDOW_ERROR) * (weight*mass).exp() * correction * HEIGHT/N
    high = tilted(order, weight, LARGE)
    low = tilted(order, weight, MEDIUM)
    tiny = 3*WHEEL*HEIGHT*TWO.log()/weight * (
        high+low-3*arb(N-2*LARGE)/MEDIUM).exp()
    smooth = (1+6*TWO**-20)*HEIGHT/MEDIUM * (2*high-3*arb(N-LARGE)/LARGE).exp()
    discrepancy = CHAR_ERROR * WHEEL * HEIGHT * TWO.log()
    assert tiny < TWO**-960
    return (principal + tiny + smooth + repeated_large_prime(SCREEN, weight)
            + 2*discrepancy)/(1-WINDOW_ERROR)


def probabilities():
    """Charge every line with two marks or a repeated-factor signal as a failure."""
    conductor_bounds()
    assert fixed_modulus(LARGE) < WINDOW_ERROR and fixed_modulus(MEDIUM) < TWO**-20
    assert WHEEL == 128*prod(FACTORS) == 1_241_560_320
    assert 3*(BITS-1)*LEAVES > HEIGHT
    assert LEAVES/(TWO**(BITS-1)-1) < TWO**-492
    density = prod(arb(p)/(p-1) for p in FACTORS)
    rate = density/(N*TWO.log())
    _, _, gap = sieve_constants()
    kbits = N - BITS*LEAVES - WHEEL.bit_length()
    assert 2*LEVEL-D_BITS <= -2048 and rate > TWO**-30
    assert FAILURE + 3*2*2*TWO**-177/CHAR_ERROR < RISK
    print("Order, width, lines, R1, R2, multiple-hit cost / mean, repeat cost / mean, success")
    for order, width, rows, _, minimum in CASES:
        assert width < 2**SCREEN
        assert kbits - (SHRINK*width).bit_length() > D_BITS
        assert order in (8, 16, 32) and 256 % order == 0
        assert kbits == 221_243_915 and 2*TWO**-kbits + (1+TWO**-kbits)/SHRINK < 1
        mu = width*rate
        one = weighted(order, 1)
        two = weighted(order, 2)
        sieve = (1+TWO**-492) * harmonic(order, LEVEL).exp() * N/LEVEL
        pairs = gap * sieve * mu**2 * one * (1+TWO**-58) + width**2*TWO**-2047
        # Write n = g^2 v with v squarefree. Sieve v up to g=2^60, drop
        # its restrictions for larger g. The error units are positions per line.
        repeats = mu*sieve/(2**SCREEN-1) + width*(
            TWO**(60+2*LEVEL-kbits) + TWO**-60 + TWO**(HEIGHT//2-kbits))
        many = mu*(1+TWO**-58)*two*TWO**-INDEX
        good = mu*(1-TWO**-26) - pairs - repeats
        bad = pairs/2 + repeats + many
        assert 0 < good < good+bad < 1
        success = good/(good+bad)*(1-(1-good-bad)**rows) - RISK - LEAVES*TWO**(1-BITS)
        assert success > arb(minimum)
        print(order, width, rows, one.str(10), two.str(10), (pairs/mu).str(9),
              (repeats/mu).str(9), success.str(12))


def generator(prime):
    assert fmpz(prime).is_prime()
    factors = [int(p) for p, _ in fmpz(prime-1).factor()]
    return next(g for g in range(2, prime)
                if all(pow(g, (prime-1)//p, prime) != 1 for p in factors))


def addresses(order, width, prime, g):
    """A subset of the subgroup of index 23, with a unique inverse table."""
    assert (prime-1) % INDEX == 0 and (prime-1)//INDEX >= width
    assert (prime-1) % (order//4) == 0
    degree = order//2
    assert pow(degree, (prime-1)//INDEX, prime) != 1
    step = pow(g, INDEX, prime)
    table = [1]
    for _ in range(1, width):
        table.append(table[-1]*step % prime)
    inverse = {address: i for i, address in enumerate(table)}
    assert len(inverse) == width
    for exponent in range(1, INDEX):
        assert pow(degree, exponent*(prime-1)//INDEX, prime) != 1
    return table, inverse


def sweep(first, step, length, order, prime, g):
    """Accumulate ordinary paired divisor sums, using no factorization."""
    root = pow(g, (prime-1)//(order//4), prime)
    half = (prime+1)//2
    coefficients = {}
    for sign in (1, -1):
        for k in range(order//4):
            values = [sign] + [pow(root, k*power, prime)
                               for power in (1, 2, 4) if power < order//4]
            residue = sign*pow(5, k, order) % order
            coefficients[residue] = [
                (v+pow(v, -1, prime))*half % prime for v in values]
    assert len(coefficients) == order//2
    sums = [[0]*length for _ in coefficients[1]]
    last = first + (length-1)*step
    assert first % 3 == 2 and first % order == 1 and step % (3*order) == 0
    for d in range(1, isqrt(last)+1, 2):
        common = gcd(step, d)
        if first % common:
            continue
        period = d//common
        start = -(first//common)*pow(step//common, -1, period) % period
        lower = max(0, (d*d-first)//step+1)
        start += max(0, (lower-start+period-1)//period)*period
        for column, value in zip(sums, coefficients[d % order], strict=True):
            for i in range(start, length, period):
                column[i] += value
    return [prod(values) % prime for values in zip(*sums, strict=True)]


def common_factor_check(order, prime, g):
    """Compare a non-reduced stride with explicit local geometric sums."""
    first = 257
    step = 768*first
    values = sweep(first, step, 256, order, prime, g)
    root = pow(g, (prime-1)//(order//4), prime)
    for i, value in enumerate(values):
        expected = pow(order//2, -1, prime)
        for p, exponent in fmpz(first+step*i).factor():
            residue = int(p) % order
            sign = 1 if residue % 4 == 1 else -1
            k = next(k for k in range(order//4) if sign*pow(5, k, order) % order == residue)
            local = [sign] + [pow(root, k*(1 << j), prime)
                              for j in range(order.bit_length()-3)]
            for character in local:
                expected *= sum(pow(character, j, prime) for j in range(exponent+1))
                expected %= prime
        assert value == expected


def reduced():
    """Compare the sieve-free signal to FLINT factorizations and test its addresses."""
    first, step, length = 257, 768, 16_384
    factors = [fmpz(first+step*i).factor() for i in range(length)]
    permutation = list(range(length))
    Random(2310).shuffle(permutation)
    for order, width, _, prime, _ in CASES[:3]:
        g = generator(prime)
        table, inverse = addresses(order, width, prime, g)
        common_factor_check(order, prime, g)
        values = sweep(first, step, length, order, prime, g)
        marked = repeats = rejected = 0
        for value, factorization in zip(values, factors, strict=True):
            if all(e == 1 for _, e in factorization):
                eligible = all(p % order == 1 for p, _ in factorization)
                expected = pow(order//2, len(factorization)-1, prime) if eligible else 0
                assert value == expected
                if value and len(factorization) > 1:
                    assert value not in inverse
                    rejected += 1
            elif value:
                assert all(e % 2 == 0 or p % order == 1 for p, e in factorization)
                repeats += 1
            marked += bool(value)
        clean = 0
        for i in range(0, length, 5):
            indices = permutation[i:i+5]
            result = sum(values[j]*table[k] for k, j in enumerate(indices)) % prime
            hits = [k for k, j in enumerate(indices) if values[j]]
            if len(hits) == 1:
                index = hits[0]
                decomposition = factors[indices[index]]
                if sum(e for _, e in decomposition) == 1:
                    assert inverse[result] == index
                    clean += 1
                elif all(e == 1 for _, e in decomposition):
                    assert result not in inverse
        assert min(clean, repeats, rejected) > 0
        print("Order, field, generator, marked, repeated, rejected single products, prime blocks",
              order, prime, g, marked, repeats, rejected, clean)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    probabilities()
    reduced()
