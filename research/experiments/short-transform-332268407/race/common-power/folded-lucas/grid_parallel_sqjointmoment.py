"""Recover a marked prime from one product of oriented directions."""
from collections import Counter
from itertools import product
from math import isqrt, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_sqjointaux import walk
from grid_parallel_sqjointmarks import J, primitives
from grid_parallel_sqjointodd import batches
from grid_strip_holdout import small_primes


def orientation(x, y):
    """Multiplicative on Gaussian integers with odd x and even y."""
    half_slope = (y//2*x) % 4
    bit = ((x*x-1)//8 + half_slope//2) % 2
    return 1 if bit == 0 else -1


def multiply(u, v, modulus):
    x, y = u
    a, b = v
    return (x*a-y*b) % modulus, (x*b+y*a) % modulus


def power(u, exponent, modulus):
    value = (1, 0)
    while exponent:
        if exponent & 1:
            value = multiply(value, u, modulus)
        u = multiply(u, u, modulus)
        exponent //= 2
    return value


def slope(z, modulus):
    x, y = z
    return y*pow(x, -1, modulus) % modulus


def norm_of_shortest(residue, modulus):
    """Gauss reduction in the lattice y = residue*x mod modulus."""
    x, y = 1, residue
    a, b = 0, modulus
    while True:
        if x*x+y*y > a*a+b*b:
            x, y, a, b = a, b, x, y
        norm = x*x+y*y
        dot = x*a+y*b
        if 2*abs(dot) <= norm:
            return norm
        factor = (2*dot+norm)//(2*norm)
        a, b = a-factor*x, b-factor*y


def possible_norms(value, count, modulus):
    """One possible prime norm per odd divisor of the representation count."""
    assert count % 2 == 1
    for divisor in range(1, isqrt(count)+1, 2):
        if count % divisor:
            continue
        for h in sorted({divisor, count//divisor}):
            if h == 1:
                root = value
            else:
                root = power(value, pow(h, -1, modulus//2), modulus)
            yield h, norm_of_shortest(slope(root, modulus), modulus)


def decode(n, value, count, modulus):
    """The true p is the least returned norm with square quotient."""
    valid = []
    for _, norm in possible_norms(value, count, modulus):
        quotient, remainder = divmod(n, norm)
        if not remainder and isqrt(quotient)**2 == quotient:
            valid.append(norm)
    return min(valid)


def accumulate(rows, modulus):
    table = {}
    for t, x, y in rows:
        count, value = table.get(t, (0, (1, 0)))
        point = x, orientation(x, y)*y
        table[t] = count+1, multiply(value, point, modulus)
    return table


def labels(total):
    for u in range(1, isqrt(total)+1, 2):
        if u % 3:
            yield u if u % 3 == 1 else -u


def check_character():
    residues = list(product(range(1, 8, 2), range(0, 8, 2)))
    for x, y in residues:
        sign = orientation(x, y)
        assert orientation(-x, -y) == sign
        assert orientation(x, -y) == sign * (-1)**(y//2)
        for a, b in residues:
            z = multiply((x, y), (a, b), 8)
            assert orientation(*z) == sign * orientation(a, b)


def control(e):
    total = 2*3**e
    modulus = 1 << total.bit_length()
    start = process_time()
    table = accumulate(walk(e//2), modulus)
    times = [process_time()]
    decoded = {}
    for t, (count, value) in table.items():
        if count % 2:
            decoded[t] = decode(total-t*t, value, count, modulus)
    times.append(process_time())
    true_primes = {t for t in labels(total) if fmpz(total-t*t).is_prime()}
    times.append(process_time())
    assert true_primes == {t for t, p in decoded.items() if total-t*t == p}

    exponents = Counter()
    for t in labels(total):
        n = total-t*t
        factors = [(int(p), v) for p, v in fmpz(n).factor()]
        assert (t in decoded) == (prod(v+1 for _, v in factors) % 4 == 2)
        if t not in decoded:
            continue
        p, = (p for p, v in factors if v % 2)
        assert decoded[t] == p
        h = (dict(factors)[p]+1)//2*prod(v+1 for q, v in factors if q % 8 == 1)
        exponents[h] += 1
        count, value = table[t]
        assert count % h == 0
        root = power(value, pow(h, -1, modulus//2), modulus)
        assert norm_of_shortest(slope(root, modulus), modulus) == p
    if e in (15, 19, 23):
        print("Exponent, labels, marked, primes, h counts", e,
              sum(1 for _ in labels(total)), len(decoded), len(true_primes), dict(exponents))
        print("CPU ms for walk and products, decoding, separate FLINT primality",
              *(round((b-a)*1000, 3) for a, b in zip([start]+times, times)))
    return len(decoded), len(true_primes)


def scaled_example():
    """Construct a known composite with both types of split multiplier."""
    exponent = 59_164_728
    small = 2957*(29*73)**2
    log_n = (arb(small).log()+2*exponent*arb(7).log())/arb(10).log()
    assert 100_000_001 < log_n < 100_000_002
    modulus = 4096
    assert all(fmpz(p).is_prime() for p in (7, 29, 73, 2957))
    entries = []
    for x, y in ((5, 2), (3, 8)):
        entries.append([(x*x+y*y, 0), (x*x-y*y, 2*x*y), (x*x-y*y, -2*x*y)])
    rows = []
    scale = pow(7, exponent, modulus)
    for a, b in product(*entries):
        z = multiply((29, 46), multiply(a, b, modulus), modulus)
        rows.append((0, scale*z[0] % modulus, scale*z[1] % modulus))
    count, value = accumulate(rows, modulus)[0]
    norms = dict(possible_norms(value, count, modulus))
    assert count == 9 and norms[3] == 2957
    assert [n for n in norms.values() if n % 24 == 5] == [2957]
    print("Constructed composite log10, slope mod 4096, candidate norms by h",
          float(log_n), slope(value, modulus), norms)


def exponent_choices():
    """Count the possible h values using the sum of costs of their prime factors."""
    for budget in (5, 84):
        ways = [1]+[0]*budget
        for q in small_primes(2*budget+1):
            if q == 2:
                continue
            cost = q//2
            for j in range(cost, budget+1):
                ways[j] += ways[j-cost]
        print("Budget, h choices", budget, sum(ways))
        assert sum(ways) == {5: 17, 84: 11_294_763}[budget]
    assert 4_000_000**6 > 2**128 and 4_000_000**85 > 10**555


def giant_cells():
    """Lift full binary triple counts on the signed t = 1 mod 9 row."""
    primitives(2)
    bits, precision = 23, 5
    assert pow(3, J, 3 << (bits+precision)) == 27
    modulus = 1 << precision
    keys = (1, -3185, 91)
    rows = []
    for layer in batches():
        rows.extend(layer[np.isin(layer[:, 0], keys)].tolist())
    assert 2*isqrt(2*3**27) < 1 << bits
    table = accumulate(rows, modulus)
    for key in keys:
        count, value = table[key]
        assert key % 9 == 1 and count == 1
        n = 2*3**27-key**2
        assert fmpz(n).is_prime()
        angle = slope(value, modulus)
        short = norm_of_shortest(angle, modulus)
        print("Source t, prime, count mod 16, slope mod 32, shortest norm",
              key, n, count % 16, angle, short)
        if key != 1:
            assert short == {-3185: 5, 91: 29}[key]

    # At exponent E/3 even the full small-sphere norm fits in the angular
    # precision for the t=-179 group. Its core still cannot occur at this row.
    bits = precision = 14
    modulus = 1 << precision
    assert pow(3, J-1, 3 << (bits+precision)) == 9
    assert 2*isqrt(2*3**9) < 1 << bits and -179 % 9 == 1
    count, value = accumulate(walk(4), modulus)[-179]
    n = 2*3**9-179**2
    assert (count, slope(value, modulus), n) == (3, 8674, 7325)
    assert decode(n, value, count, modulus) == 293
    assert fmpz(293).is_prime()
    x = (4*arb(10)**192_114_378/3).sqrt()
    assert x*(1+x.log()) < 2*arb(3)**(J-1)
    print("Second exponent, count mod 8192, slope mod 16384, small prime",
          "E/3", count, slope(value, modulus), 293)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    ctx.threads = 1
    check_character()
    totals = [control(e) for e in range(1, 24, 2)]
    print("Total marks, primes", *(sum(column) for column in zip(*totals)))
    scaled_example()
    exponent_choices()
    giant_cells()
