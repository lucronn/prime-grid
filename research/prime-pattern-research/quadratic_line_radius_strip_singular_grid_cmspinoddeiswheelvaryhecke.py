"""Check Hecke images of isolated monomials by direct q series and a recurrence."""

from collections import Counter
from functools import cache
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull import indices, multiply, positive_pairs, trunc
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalslope import prime
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarymoment import spread


def euler(limit, step=1):
    value = 1
    for k in range(1, isqrt(limit//step)+1):
        for sign in (-1, 1):
            value |= 1 << (step*k*(3*k+sign)//2)
    return trunc(value, limit)


def q_power(exponent, limit):
    # Bits are q^(residue + 24*i). Build E^exponent by binary powers.
    value = 1 << (exponent//24)
    for b in indices(exponent):
        value = multiply(value, euler(limit, 1 << b), limit)
    return value


def square_shift(j, limit):
    # Independently build X^7 from Jacobi's cube and Euler's fourth power.
    triangle = sum(1 << (k*(k+1)//2) for k in range(isqrt(2*limit)+1))
    plain = multiply(triangle, euler(limit, 4), limit)
    result = 0
    for s in range(1, isqrt(limit)//j+1, 2):
        result ^= plain << (j*j*s*s)
    return trunc(result, limit).to_bytes(limit//8+1, "little")


def bit(source, exponent):
    assert exponent % 24 == 7
    i = exponent//24
    return (source[i//8] >> (i % 8)) & 1


@cache
def divisors(n):
    return tuple(d for d in range(1, n+1) if n % d == 0)


def image(source, scale, length, correct=True):
    word = 0
    for i in range(length):
        n = 7+24*i
        value = bit(source, scale*n)
        if correct:
            for d in divisors(gcd(scale, n))[1:]:
                value ^= bit(source, scale*n//(d*d))
        word |= value << i
    return word


def prime_image(word, p, residue, last):
    out = 0
    for i, n in enumerate(range(residue, last+1, 24)):
        value = (word >> (p*n//24)) & 1
        if n % p == 0:
            value ^= (word >> ((n//p)//24)) & 1
        out |= value << i
    return out


def combine(mask, columns):
    value = 0
    for i in indices(mask):
        value ^= columns[i]
    return value


def seven_table(last):
    rows = [0, 1, 0, 4, 2, 16, 8, 64]
    for i in range(8, last+1):
        rows.append((rows[i-8] << 8) ^ (rows[i-6] << 2) ^ (rows[i-7] << 1))
    return rows


def check_recurrence(rows):
    for i in range(258):
        exponent = 1+6*i
        last = exponent+96
        residue = 7*exponent % 24
        source = q_power(exponent, 7*last//24)
        actual = prime_image(source, 7, residue, last)
        expected = 0
        for k in indices(rows[i]):
            assert (1+6*k) % 24 == residue
            expected ^= q_power(1+6*k, (last-residue)//24)
        assert actual == expected, (i, actual, expected)
    for exponent, want in ((1, 0), (25, 7)):
        actual = prime_image(q_power(exponent, 31*511//24), 31, 7, 511)
        assert actual == (q_power(want, 511//24) if want else 0)
    print("Direct T7 rows 258, T31 rows 2")


def chains():
    rows = seven_table(1+4*spread(64))
    check_recurrence(rows)
    penultimate = Counter()
    for j in (*range(1, 33), 64):
        word = 1 << (1+4*spread(j))
        for _ in range(2*j-1):
            word = combine(word, rows)
        penultimate[tuple(indices(word))] += 1
        if j & (j-1) == 0:
            assert word in (16, 17)
        assert combine(word, rows) == 2
    print("Penultimate", dict(penultimate))


def direct_scaling():
    stats = Counter()
    for j in (1, 2):
        large = 7**(2*j)
        single = 31*7**(2*j-1)
        source = square_shift(j, single*367//24)
        for n in range(7, 368, 24):
            truth = len(tuple(positive_pairs(n, 1, 6))) % 2
            if n % 7:
                high = bit(source, large*n)
                low = bit(source, large*n//49)
                assert high ^ low == truth
                stats["powers"] += 1
                stats["dropped"] += low
                if n % 31:
                    assert bit(source, single*n) == truth
                    stats["composite"] += 1
    print("Direct scales", dict(stats))


def diagnostic_rows(degree):
    end = 7+24*degree
    limit = 13*end//24
    basis = []
    checks = []
    row = q_power(7, limit)
    step = sum(1 << (i*i) for i in range(1, isqrt(limit)+1, 2))
    for _ in range(degree+1):
        basis.append(trunc(row, degree))
        checks.append(prime_image(row, 13, 19, end))
        row = multiply(row, step, limit)
    return basis, checks


def diagnostic(word, basis, checks):
    result = 0
    while word:
        i = (word & -word).bit_length()-1
        word ^= basis[i]
        result ^= checks[i]
    return result


def odd_pairs(p, weight):
    return sum(isqrt(p-weight*z*z)**2 == p-weight*z*z
               for z in range(1, isqrt(p//weight)+1, 2))


def prime_test(j, bound):
    degree = j*j
    basis, checks = diagnostic_rows(degree)
    scale = (73, 97, 409, 1657)[j.bit_length()-1]
    source = square_shift(j, bound*(7+24*degree)//24)
    results = Counter()
    first = {}
    for p in range(25, bound+1, 24):
        if not prime(p):
            continue
        ((r, z),) = [(isqrt(p-6*z*z), z) for z in range(2, isqrt(p//6)+1, 2)
                     if isqrt(p-6*z*z)**2+6*z*z == p]
        angular = gcd(z, 4*j)
        output = image(source, p, degree+1)
        if j == 2:
            u, v, w = (odd_pairs(p, weight) % 2 for weight in (24, 96, 48))
            assert output == (u*basis[1]) ^ ((u ^ v ^ w)*basis[0]), (p, u, v, w)
        if not output:
            label = "zero"
        elif output == basis[0]:
            label = "ordinary"
        elif diagnostic(output, basis, checks) == 0:
            label = "angular"
        else:
            label = "other"
        results[angular, label] += 1
        first.setdefault((angular, label), (p, r, z))
        if p == scale:
            print("Wheel", j, p, label, "T13 prefix", diagnostic(output, basis, checks))
    print("Prime images", j, dict(sorted(results.items())))
    print("First exact", [(a, v) for (a, label), v in first.items() if label == "ordinary"])


def separating_form(rows, target):
    value = target
    for pivot in sorted(rows, reverse=True):
        if value >> pivot & 1:
            value ^= rows[pivot][0]
    assert value
    dual = value & -value
    for pivot in sorted(rows):
        if (dual & rows[pivot][0]).bit_count() % 2:
            dual ^= 1 << pivot
    assert (dual & target).bit_count() % 2
    return [7+24*i for i in indices(dual)]


def dual_prefix(source, functional, first):
    nonzero = []
    for scale in range(1, first+1, 24):
        value = 0
        for n in functional:
            for d in divisors(n):
                if scale % d == 0:
                    value ^= bit(source, (n//d)*(scale//d))
        if value:
            nonzero.append(scale)
    assert nonzero == [first]


def scan(j, cap, extra=80):
    length = j*j+1
    long_length = length+extra
    source = square_shift(j, cap*(7+24*(long_length-1))//24)
    wanted = q_power(7, long_length-1)
    target = trunc(wanted, length-1)
    rows = {}
    first = single = None
    witness = []
    for k, scale in enumerate(range(1, cap+1, 24)):
        word = image(source, scale, length)
        if first is None:
            dual = separating_form(rows, target)
        if word == target and single is None:
            single = scale
        mask = 1 << k
        while word:
            pivot = word.bit_length()-1
            if pivot not in rows:
                rows[pivot] = word, mask
                break
            value, previous = rows[pivot]
            word ^= value
            mask ^= previous
        if first is not None:
            continue
        value, relation = target, 0
        while value and value.bit_length()-1 in rows:
            row, used = rows[value.bit_length()-1]
            value ^= row
            relation ^= used
        if not value:
            first = scale
            witness = [1+24*i for i in indices(relation)]
            dual_prefix(source, dual, first)
            print("Dual", j, dual)
    full = raw = 0
    for scale in witness:
        full ^= image(source, scale, long_length)
        raw ^= image(source, scale, long_length, False)
    if witness:
        assert full == wanted
    print("Span", j, "cap", cap, "rank", len(rows), "first", first, "single", single,
          "witness", witness, "omitted errors", (raw ^ wanted).bit_count() if witness else None)


def supply():
    start = 1 << 23
    stop = start+(1 << 19)
    flags = bytearray([1])*(stop-start)
    for divisor in range(2, isqrt(stop-1)+1):
        offset = -start % divisor
        flags[offset::divisor] = bytes(len(range(offset, stop-start, divisor)))
    for residue in (7, 13, 1):
        primes = [p for p in range(start+(residue-start) % 24, stop, 24) if flags[p-start]]
        if residue == 1:
            primes = [p for p in primes if odd_pairs(p, 24) % 2 == 0 and odd_pairs(p, 48) % 2]
        need = 512 if residue == 1 else 1025
        print("Supply", residue, len(primes), "first", primes[0], "needed last", primes[need-1])
        assert len(primes) >= need


if __name__ == "__main__":
    supply()
    chains()
    direct_scaling()
    for j in (1, 2, 4, 8):
        prime_test(j, 24001 if j < 8 else 1657)
        scan(j, 1+96*j*j)
    scan(16, 2113)
