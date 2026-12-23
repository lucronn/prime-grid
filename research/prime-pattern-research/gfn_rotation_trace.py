"""Tiny checks of the rotation trace certificate, including literal binary inverses."""

from collections import Counter
from itertools import combinations
from math import gcd, prod

from flint import fmpz


def factor(n):
    factors = {int(q): int(e) for q, e in fmpz(n).factor()}
    assert all(fmpz(q).is_prime() for q in factors)
    assert prod(q**e for q, e in factors.items()) == n
    return factors


def divisors(primes):
    values = [1]
    for p in primes:
        values += [p * v for v in values]
    return values


SAFE = [t for t in range(7, 480, 4) if fmpz(t).is_prime() and fmpz(t // 2).is_prime()]


def choose(primes):
    return next(t for t in SAFE if all(r % t not in (0, 1, t - 1) for r in primes))


def extension_bound():
    # For each union of forbidden safe primes keep a least product achieving it.
    assert prod(SAFE) > 2**108
    primes = [r for r in range(5, 2018) if fmpz(r).is_prime()]
    least = {0: 1}
    for r in primes:
        bad = sum(1 << i for i, t in enumerate(SAFE) if (r**3 - r) % t == 0)
        for mask, old in list(least.items()):
            value = old * r
            if value < min(2**36, least.get(mask | bad, 2**36)):
                least[mask | bad] = value
    index, witness = max((((mask + 1) & ~mask).bit_length() - 1, -value)
                         for mask, value in least.items())
    witness = -witness
    assert choose([2, *factor(witness)]) == SAFE[index]
    assert all((witness * prod(r*r - 1 for r in factor(witness))) % t == 0
               for t in SAFE[:index])
    print("Safe-prime bound", len(primes), len(least), SAFE[index], witness, factor(witness))
    for t in SAFE:
        pairs = {min(pow(2, j, t), t - pow(2, j, t)) for j in range(t // 2)}
        assert pairs == set(range(1, t // 2 + 1))
        values = [reciprocal(j, t) ^ reciprocal(2*j, t) for j in pairs]
        assert len(set(values)) == len(pairs) and 0 not in values
    cost = {0: 1}
    for r in primes:
        for degree, old in list(cost.items()):
            target = degree + weight(r)
            if old*r < min(2**36, cost.get(target, 2**36)):
                cost[target] = old*r
    top = max(cost)
    print("Maximum positive local degree", top-2, cost[top], factor(cost[top]))


def weight(r):
    signed = r if r % 4 == 1 else -r
    return (signed - 1) & (1 - signed)


def inverse_series(m, precision):
    """Truncate T / (1+(1+T)^m) over F2. Only odd m are used."""
    mask = (1 << precision) - 1
    denominator = 1
    while m:
        shift = m & -m
        if shift > precision:
            break
        denominator ^= (denominator << shift) & ((mask << 1) | 1)
        m -= shift
    denominator >>= 1
    assert denominator & 1
    result = 0
    remainder = 1
    while remainder:
        bit = remainder & -remainder
        result |= bit
        remainder ^= (denominator * bit) & mask
    return result


def local_terms():
    checks = 0
    for size in range(1, 5):
        for primes in combinations((5, 7, 11, 13, 17, 31, 41, 97, 127, 257), size):
            predicted = sum(map(weight, primes)) - 2
            for unit in (1, 3, 5, 17):
                series = 0
                for e in divisors(primes):
                    series ^= inverse_series(unit*e, predicted + 2)
                # The possible constant in G cancels in G+G².
                assert series & 1 == 0 and series >> 2 == 1 << (predicted - 1)
                checks += 1
    print("Local leading terms", checks)


def diagonal_tables():
    # Coefficient i of T/(1+(1+T)^m) is Laurent coefficient i-1.
    # Doubling m squares the series for the reciprocal.
    degrees = range(2, 895, 4)
    tables = {k: bytearray(2048) for k in degrees}
    for length in range(1, 2049):
        two = length & -length
        if two > 2:
            continue
        inverse = inverse_series(length // two, 896)
        for k in degrees:
            tables[k][length % 2048] = (inverse >> (k//two + 1)) & 1
    for k, table in tables.items():
        period = 1 << (k+2).bit_length()
        assert table[period:] == table[:-period]
        assert table[period//2:] != table[:-period//2]
    print("Diagonal periods", Counter(1 << (k+2).bit_length() for k in tables))
    return tables


def direct_bit(mapping, cycles, powers, table):
    value = 0
    for block in cycles:
        if sum(mapping[x][1] for x in block) % 2 == 0:
            continue
        for exponent in powers:
            length = len(block) // gcd(len(block), exponent)
            value ^= table[length % 1024]
    return value


def split_cycles(mapping, cycles, powers, table):
    """Same indices and phase labels, shorter cycles, same small diagonal data."""
    split = []
    for block in cycles:
        quarter = len(block)//4
        assert 4*quarter == len(block)
        split.extend([block[:quarter], block[quarter:2*quarter], block[2*quarter:]])
    assert len(split) % 2 == len(cycles) % 2
    assert direct_bit(mapping, split, powers, table) == 0
    unit = len(cycles[0]) // powers[0]
    for k in powers:
        for block in split:
            length = len(block)
            assert (length // gcd(length, k)) % unit == 0


def binary_gcd(left, right):
    while right:
        if left.bit_length() < right.bit_length():
            left, right = right, left
        left ^= right << (left.bit_length() - right.bit_length())
        left, right = right, left
    return left


def split_rank(period, unit, radical):
    # Take one column for each potentially active low word in one period.
    stride = 1 << (period-1).bit_length()
    two = unit & -unit
    odd = period // (2*two)
    pivots = {}
    for low in range(two, period, 2*two):
        row = 0
        for high in range(odd):
            n = low + stride * high
            if n % unit == 0 and gcd(n // unit, radical) == 1:
                row |= 1 << high
        while row:
            pivot = row.bit_length()
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
    return len(pivots)


def rank_checks():
    cases = 0
    for core in divisors([5, 7, 11, 13, 17]):
        phi = prod(r-1 for r in factor(core))
        radical = 2*core
        for unit in range(1, min(64, 1024 // radical)+1):
            period = radical * unit
            numerator = sum(1 << (unit*i) for i in range(radical) if gcd(i, radical) == 1)
            common = binary_gcd(numerator, (1 << period) | 1)
            assert period + 1 - common.bit_length() == 2*unit*phi
            assert split_rank(period, unit, radical) == unit // (unit & -unit) * phi
            cases += 1
    print("Rank cases", cases)


def full_two_power(base, length):
    two = base & -base
    odd = base // two
    for j in range(int(odd > 1), length // 2 + 1):
        odd_piece = odd**j
        power = two**length * odd_piece
        if power**2 * odd_piece >= 2*base**length:
            return power
    raise AssertionError("no admissible odd cutoff")


def physical_bounds():
    length = 1 << 23
    j = (length+2)//3
    assert 2*j <= length < 3*j
    print("Rank log2 floors", 39*(length-j)-333, 29*(length-j)-333)
    for shift in range(4, 11):
        denominator = 3*(40-shift)
        exponent = (length*(40-2*shift) + denominator-1)//denominator + 1
        assert 2*exponent <= length and 3*exponent < length
        assert shift*length - (length-3*exponent)*(40-shift) >= 1
        upper_bits = shift*length + exponent*(40-shift)
        print("Full two-part", shift, exponent, upper_bits)


def reciprocal(a, t):
    """1/(1+Z^a) in the binary quotient by 1+Z+...+Z^(t-1)."""
    assert a % t
    bits = sum(1 << (j*a % t) for j in range(1, t, 2))
    if bits >> (t - 1):
        bits ^= (1 << t) - 1
    return bits


def filtered(length, powers, t):
    if length % t == 0:
        return None
    value = 0
    for k in powers:
        value ^= reciprocal(length // gcd(length, k), t)
    return value


def actual_order(q, j):
    modulus = q**j
    order = (q-1) * q**(j-1)
    for r in factor(order):
        while order % r == 0 and pow(3, order // r, modulus) == 1:
            order //= r
    assert pow(3, order, modulus) == 1
    return order


def local_data(factors, base, period, powers, t):
    phase = value = dropped = 0
    singular = False
    prime_order = None
    for q, exponent in factors.items():
        phase_element = pow(3, (q - 1) // period, q)
        index = next(i for i in range(period) if pow(base, i, q) == phase_element)
        assert index % 2 == (q % 3 == 2)
        phase += exponent * index
        for j in range(1, exponent + 1):
            order = actual_order(q, j)
            prime_order = order
            singular |= order % t == 0
            if index % 2 and order % t:
                assert order % period == 0
                length = order // period
                value ^= filtered(length, powers, t)
                dropped ^= filtered(length, powers[:-1], t)
    if singular:
        return phase % period, None, None, prime_order
    return phase % period, value, dropped, prime_order


def rotation_map(base, period, n):
    labels = [None] * n
    representatives = []
    for x in range(1, n):
        if labels[x] is not None:
            continue
        index = len(representatives)
        representatives.append(x)
        y = x
        for shift in range(period):
            assert labels[y] is None
            labels[y] = (index, shift)
            y = y * base % n
        assert y == x
    return [labels[3*x % n] for x in representatives]


def cycle_list(mapping):
    seen = bytearray(len(mapping))
    cycles = []
    for x in range(len(mapping)):
        if seen[x]:
            continue
        block = []
        y = x
        while not seen[y]:
            seen[y] = 1
            block.append(y)
            y = mapping[y][0]
        assert y == x
        cycles.append(block)
    return cycles


def direct_inverse(mapping, cycles, k, t):
    # Expand every vector over the polynomial basis. Invert by binary elimination.
    width = t - 1
    size = len(mapping) * width
    rows = [(1 << i) | (1 << (size + i)) for i in range(size)]
    for block in cycles:
        for pos, x in enumerate(block):
            y = block[(pos + k) % len(block)]
            for j in range(width):
                rows[width*y + j] ^= 1 << (width*x + width - 1)
                if j:
                    rows[width*y + j] ^= 1 << (width*x + j - 1)
    for j in range(size):
        pivot = next((i for i in range(j, size) if (rows[i] >> j) & 1), None)
        if pivot is None:
            return None
        rows[pivot], rows[j] = rows[j], rows[pivot]
        for i in range(size):
            if j != i and (rows[i] >> j) & 1:
                rows[i] ^= rows[j]
    value = 0
    for x, (_, phase) in enumerate(mapping):
        if phase % 2:
            for j in range(width):
                value ^= ((rows[width*x+j] >> (size+width*x)) & 1) << j
    return value


def literal(mapping, cycles, period, powers, t, phase, expected, tally):
    tally["residues"] += period * len(mapping)
    tally["orbits"] += len(mapping)
    tally["cycles"] += len(cycles)
    assert sum(h for _, h in mapping) % period == phase
    value = unweighted = 0
    for block in cycles:
        weighted = sum(mapping[x][1] for x in block)
        moved = sum((mapping[x][1] + x*x - mapping[x][0]**2) % period for x in block)
        assert (moved - weighted) % period == 0
        term = filtered(len(block), powers, t)
        if term is None:
            value = None
        if value is None:
            continue
        if weighted % 2:
            value ^= term
        if len(block) % 2:
            unweighted ^= term
    assert value == expected
    if value:
        assert unweighted == 0
        tally["wrong_weight"] += 1
    if len(mapping) * (t - 1) <= 512:
        total = 0
        for k in powers:
            piece = direct_inverse(mapping, cycles, k, t)
            tally["inversions"] += 1
            if piece is None:
                total = None
                break
            total ^= piece
        assert total == value


def combined_row(unit, radical, t):
    """Expand all geometric inverses in the permutation of length unit*radical."""
    size = unit * radical
    row = [0] * size
    for e in divisors(factor(radical)):
        step = radical // e
        for j in range(unit * e):
            # The numerator of the j-th position is Z^j.
            bits = sum(1 << ((j + i*unit*e) % t) for i in range(1, t, 2))
            if bits >> (t - 1):
                bits ^= (1 << t) - 1
            row[j*step] ^= bits
    assert all(v for i, v in enumerate(row) if gcd(i, radical) == 1)
    return row[0]


def prefix_diagonal(n, period, powers, t, expected, prime, tally):
    j = period if period.bit_length() % 2 else period // 2
    assert j % 3 == 1
    stop = n // (3*j)
    exponents = [period*k for k in powers]
    seen = bytearray(n)
    answer = coefficients = dropped = 0
    for start in range(1, n):
        if seen[start]:
            continue
        x = start
        count = length = 0
        while not seen[x]:
            seen[x] = 1
            count += x <= stop
            length += 1
            x = 3*x % n
        assert x == start
        if length % t == 0:
            answer = None
        if count % 2 == 0:
            continue
        if answer is not None:
            answer ^= filtered(length, exponents, t)
        for index, k in enumerate(exponents):
            stride = length // gcd(k, length)
            for i in range(stride, 33, stride):
                coefficients ^= 1 << i
                if index < len(exponents)-1:
                    dropped ^= 1 << i
    assert answer == expected
    if not prime:
        assert coefficients == 0
        tally["truncated_nonzero"] += int(bool(dropped))
    bases = [pow(3, k, n) for k in exponents]
    for i in range(1, 33):
        counts = [gcd(pow(b, i, n) - 1, n) // (3*j) for b in bases]
        assert sum(counts) % 2 == (coefficients >> i) & 1
        assert sum(counts[:-1]) % 2 == (dropped >> i) & 1
        tally["fixed_points"] += 1
    tally["positions"] += stop


def panel(tables):
    overall = Counter()
    examples = {}
    for length, bound, literal_bound in ((2, 2000, 256), (4, 384, 20),
                                         (8, 32, 4), (16, 16, 2)):
        stats = Counter()
        period = 2 * length
        for base in range(2, bound + 1, 2):
            if base % 3 == 0:
                continue
            primes = factor(base)
            radical = prod(primes)
            power = base**((length+2)//3)
            if power % (period * radical):
                continue
            n = base**length + 1
            assert (n-1) % power**2 == 0 and power**3 > n-1
            prime = bool(fmpz(n).is_prime())
            factors = factor(n)
            assert prime == (factors == {n: 1})
            stats["prime" if prime else "composite"] += 1
            stats["repeated"] += int(any(e > 1 for e in factors.values()))
            t = choose(primes)
            powers = [power // (period * e) for e in divisors(primes)]
            phase, value, dropped, order = local_data(factors, base, period, powers, t)
            assert phase % 2
            alternative = full_two_power(base, length)
            assert alternative % (period*radical) == 0
            side = [alternative // (period * e) for e in divisors(primes)]
            _, result, _, _ = local_data(factors, base, period, side, t)
            assert bool(result) == (prime and order % alternative == 0)
            if result:
                assert order // alternative % 2
                stats["full_two"] += 1
            if value is None:
                assert not prime
                stats["singular"] += 1
                examples.setdefault("singular", (base, length, t))
            elif prime:
                assert bool(value) == (order % power == 0)
                if value:
                    stats["certified"] += 1
                    unit = order // power
                    assert value == filtered(unit*radical, divisors(primes), t)
                    if unit*radical <= 8192:
                        assert value == combined_row(unit, radical, t)
                        overall["rows"] += 1
                    if 7 not in primes and any(r % 7 in (1, 6) for r in primes):
                        assert filtered(order // period, powers, 7) == 0
                        stats["bad_modulus"] += 1
                        examples.setdefault("bad_modulus", (base, length))
                else:
                    stats["missed"] += 1
                    examples.setdefault("missed", (base, length))
            else:
                assert value == 0
                if dropped:
                    stats["false_truncated"] += 1
                    examples.setdefault("false_truncated", (base, length))
            if base <= literal_bound:
                mapping = rotation_map(base, period, n)
                cycles = cycle_list(mapping)
                literal(mapping, cycles, period, powers, t, phase, value, overall)
                prefix_diagonal(n, period, powers, t, value, prime, overall)
                degree = sum(weight(r) for r in primes if r != 2) - 2
                if degree > 0:
                    table = tables[degree]
                    assert direct_bit(mapping, cycles, side, table) == bool(result)
                    overall["direct_bits"] += 1
                    if result and side[0] % 4 == 0:
                        split_cycles(mapping, cycles, side, table)
                        overall["splits"] += 1
                overall["inputs"] += 1
        print("L", length, dict(stats))
    print("Literal checks", dict(overall), examples)
    assert overall["wrong_weight"] and overall["inversions"] and overall["rows"]
    assert "bad_modulus" in examples and "false_truncated" in examples


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    extension_bound()
    local_terms()
    rank_checks()
    physical_bounds()
    panel(diagonal_tables())
