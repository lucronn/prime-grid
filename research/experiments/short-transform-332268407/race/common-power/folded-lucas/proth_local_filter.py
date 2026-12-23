"""Power sums, finite differences and Archimedean readout on small Proth lists."""

import json
from math import gcd, lcm, prod
from pathlib import Path

from flint import ctx, fmpq, fmpz

from proth_wilson_signal import BITS, code, decode, read


def dyadic_width(exponent):
    return 1 << (((exponent-1).bit_length()+1)//2)


def target():
    design = json.loads((Path(__file__).resolve().parent.parent/"pool.json").read_bytes())["design"]
    m, a = design["m"], design["a"]
    assert (m, a, design["count"]) == (332_192_752, 5**24, 2**27)
    common_bits = design["H_bits"]+m
    largest_bits = (a*(6*design["count"]-5)).bit_length()+m
    assert common_bits == design["E_bits"]+1 == 333_705_335
    assert largest_bits == 332_192_838
    widths = [(b+1)//2 for b in (common_bits, largest_bits)]
    assert widths == [166_852_668, 166_096_419]
    assert BITS == 123 and max(widths) < m and BITS+23+2 < m
    print("Target log2 widths and difference", *widths, widths[0]-widths[1])


def global_sum(P, E):
    # Both exponents are even. Pair j with P-j.
    result = 0
    for j in range(1, P//2+1):
        y = pow(j, E//2, P)
        result += y-y*y
    return 2*result % P


def difference(t, sample):
    coefficient = 1
    result = 0
    for j in range(t+1):
        result += coefficient*sample(j)
        coefficient = -coefficient*(t-j)//(j+1)
    assert coefficient == 0
    return result


def orbit(B, rows, P, bits):
    """A single power j^B feeds the polynomial in the selected multipliers."""
    width = dyadic_width(B*max(v for v, _, _ in rows))
    modulus = P << bits
    coefficients = [(v, c*(P//n)) for v, n, c in rows]

    def sample(j):
        y = pow(j, B, modulus)
        return sum(c*pow(y, v, modulus) for v, c in coefficients) % modulus

    return width, difference(width, sample) % modulus


def lifted_readout(A, numbers):
    """Use the full 123-bit code on toy inputs by lifting the two residues."""
    P = prod(numbers)
    scale = 1 << BITS
    exponent = 128
    denominator = P**exponent
    modulus = scale*denominator
    y = A % P
    if y % 2:
        y += P
    for _ in range(7):
        y = -y*y*(3+2*y) % modulus
    assert y % scale == 0
    total = 0
    for label, n in enumerate(numbers, 1):
        d = n**exponent
        weight = code(label)*d % scale
        total += weight*(denominator//d)
    return decode(read(fmpq(y*total, modulus), BITS))


def unweighted(m, degree):
    values = (1, 7, 13)
    numbers = [1+(v << m) for v in values]
    P = prod(numbers)
    E = lcm(*values) << m
    t = dyadic_width(E)
    assert (degree+1)*m < t < min(numbers)
    modulus = P << ((degree+1)*m)
    A = difference(t, lambda j: pow(j, E, modulus)) % modulus
    numerator = A*sum(P//n for n in numbers)
    moments = []
    for j in range(degree+1):
        bits = sum(v**j for v in values).bit_length()
        assert bits <= m and (j == degree or bits <= m-2)
        window = read(fmpq(numerator, P << (j*m+bits)), bits)
        moments.append((-1)**j*window % (1 << bits))
    primes = [v for v, n in zip(values, numbers) if fmpz(n).is_prime()]
    assert moments == [sum(v**j for v in primes) for j in range(degree+1)]
    print("Unweighted m, primes, moments", m, primes, moments)


def batch(m, values, complete=False):
    B = 1 << m
    numbers = [1+B*v for v in values]
    assert all(v % 6 == 1 and v < B for v in values)
    P = prod(numbers)
    assert all(gcd(n, P//n) == 1 for n in numbers)
    E = B*lcm(*values)
    t = dyadic_width(E)
    assert t < min(numbers) and E % (t//2) == 0
    bits = len(numbers)
    assert bits <= min(m, t-1) and 4*(1 << bits) < min(numbers)
    rows = [(v, n, 1 << j) for j, (v, n) in enumerate(zip(values, numbers))]
    if complete:
        whole = global_sum(P, E)
        A = difference(t, lambda j: j**E)
        assert A % (1 << t) == 1 << (t-1)
    else:
        modulus = P << bits
        A = difference(t, lambda j: pow(j, E, modulus)) % modulus
    Z = sum(c*(P//n) for _, n, c in rows)
    initial = read(fmpq(A*Z, P << bits), bits)
    orbit_width, orbit_sum = orbit(B, rows, P, bits)
    second = read(fmpq(orbit_sum, P << bits), bits)
    full_code = lifted_readout(A, numbers)

    # Independent checks only after the three decoders have finished.
    primes = [i for i, n in enumerate(numbers, 1) if fmpz(n).is_prime()]
    assert all((pow(3, (n-1)//2, n) == n-1) == (i in primes)
               for i, n in enumerate(numbers, 1))
    assert all(A % n == (n-1 if i in primes else 0) for i, n in enumerate(numbers, 1))
    if complete:
        assert whole == sum(P//numbers[i-1] for i in primes) % P
        assert whole == -A*sum(P//n for n in numbers) % P
    assert initial == second == sum(1 << (i-1) for i in primes)
    assert full_code == (len(primes), primes)
    print("m, values, widths, decoded labels", m, values, t, orbit_width, primes)


def prime_power_sums():
    checks = 0
    for p in (3, 5, 7, 11):
        for power in (1, 2, 3):
            modulus = p**power
            for degree in range(1, 33):
                direct = sum(pow(j, degree, modulus) for j in range(modulus))
                prediction = -(modulus//p) if degree % (p-1) == 0 else 0
                assert (direct-prediction) % modulus == 0
                checks += 1
    print("Direct prime-power sums", checks)


def stirling_controls():
    row = [1]+[0]*64
    count = 0
    for n in range(1, 129):
        row = [0]+[row[k-1]+k*row[k] for k in range(1, 65)]
        factorial = 1
        for t in range(1, min(n, 64)+1):
            factorial *= t
            if t > 1 and t & (t-1) == 0:
                assert factorial*row[t] == difference(t, lambda j: j**n)
                assert row[t] % 2 == (n % (t//2) == 0)
                count += 1
    print("Stirling recurrence checks", count)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    ctx.threads = 1
    target()
    prime_power_sums()
    stirling_controls()
    for m, values in ((4, (1, 7)), (4, (1, 13)), (6, (1, 7)), (6, (1, 13)), (6, (7, 13))):
        batch(m, values, complete=True)
    batch(8, (1, 7, 13, 91))
    batch(12, (1, 7, 13, 19))
    batch(14, (1, 7, 169, 637, 1183))
    unweighted(8, 2)
    unweighted(20, 4)
