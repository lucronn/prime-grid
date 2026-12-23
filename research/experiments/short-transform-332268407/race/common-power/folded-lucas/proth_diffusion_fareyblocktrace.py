"""One reciprocal square-index trace for an arbitrary batch of Proth labels."""

from math import gcd
from random import Random
from time import process_time

from flint import ctx, fmpz


def polynomial_mod(x, y):
    while x.bit_length() >= y.bit_length():
        x ^= y << (x.bit_length()-y.bit_length())
    return x


def polynomial_gcd(x, y):
    while y:
        x, y = y, polynomial_mod(x, y)
    return x


def polynomial_quotient(x, y):
    quotient = 0
    while x.bit_length() >= y.bit_length():
        bit = x.bit_length()-y.bit_length()
        quotient |= 1 << bit
        x ^= y << bit
    assert not x
    return quotient


def multiply(x, y):
    answer = 0
    while y:
        low = y & -y
        answer ^= x << (low.bit_length()-1)
        y ^= low
    return answer


def product_selector(labels):
    answer = 1
    for n in labels:
        # Divide by 1+X over F2 with a doubling prefix scan.
        answer ^= answer << n
        shift = 1
        limit = (1 << (answer.bit_length()-1))-1
        while shift < limit.bit_length():
            answer ^= answer << shift
            answer &= limit
            shift *= 2
    return answer


def minimum_selector(labels):
    answer = 1
    for n in labels:
        term = (1 << n)-1
        answer = multiply(answer, polynomial_quotient(term, polynomial_gcd(answer, term)))
    return answer


def weights(poly):
    radius = poly.bit_length()//2
    high = poly >> (radius+1)
    while high:
        low = high & -high
        yield low.bit_length()
        high ^= low


def local_comb(n):
    """Compute the coefficient vector by the local prime-power description."""
    result = 0
    for p, e in fmpz(n).factor():
        if fmpz(3).jacobi(p) == 1:
            continue
        p = int(p)
        for k in range(e, 0, -2):
            step = n//p**k
            for a in range(1, p**k):
                if a % p:
                    result |= 1 << (step*a)
    return result


def small_batches():
    rng = Random(2026121806)
    # These small Proth moduli include shared divisors and repeated prime factors.
    pool = [1+(h << m) for m in (4, 6) for h in range(1, min(16, 2**m), 6)]
    pool += [425, 17*17*41, 5**3]
    batches = [pool[:6], pool[-3:], [65, 425, 17, 41], [5**3]]
    batches.extend(rng.sample(pool[:7], rng.randint(1, 6)) for _ in range(36))
    checks = compressions = special = positive = 0
    for labels in batches:
        wide = product_selector(labels)
        narrow = minimum_selector(labels)
        assert wide.bit_length() == 1+sum(n-1 for n in labels)
        diff = wide.bit_length()-narrow.bit_length()
        assert 0 <= diff <= sum(gcd(n, m)-1 for i, n in enumerate(labels) for m in labels[:i])
        compressions += int(diff > 0)
        radius = wide.bit_length()//2
        shift = rng.randint(1, radius)
        changed = wide ^ (wide << shift) ^ (wide << (2*shift))
        for poly in (wide, narrow, changed):
            binary = bin(poly)[2:]
            assert binary == binary[::-1] and poly.bit_count() % 2
            support = list(weights(poly))
            aggregate = 0
            for n in labels:
                classes = squares = paired = 0
                for j in support:
                    classes ^= 1 << (j % n)
                    classes ^= 1 << ((-j) % n)
                    squares ^= 1 << (j*j % n)
                    paired ^= 1 << (3*j*j % n)
                assert classes == (1 << n)-2
                paired ^= squares
                assert local_comb(n) == paired
                predicted = (paired >> 1) & 1
                expected = bool(fmpz(n).is_prime()) or n == 125
                assert predicted == ((squares >> 1) & 1) == expected
                special += int(n == 125)
                positive += predicted
                aggregate ^= predicted
                checks += 1
            # Contract the two sparse coefficient arrays directly.
            direct = sum((c*j*j-1) % n == 0
                         for j in support for c in (1, 3) for n in labels) % 2
            assert aggregate == direct
    print("Batches, lcm savings, folds, positives, nonprime powers",
          len(batches), compressions, checks, positive, special)


def spectral_checks():
    queries = 0
    for bits, modulus in ((8, 0x11d), (12, 0x1053)):
        q = 1 << bits
        values = [1]
        for _ in range(q-2):
            x = values[-1] << 1
            values.append(x ^ modulus if x >= q else x)
        assert len(set(values)) == q-1 and values[-1] << 1 == modulus-1
        labels = [n for n in range(5, q) if (q-1) % n == 0 and n % 3]
        support = list(weights(product_selector(labels)))
        for n in labels:
            trace = 0
            for a in range(n):
                f = a*((q-1)//n)
                order = n//gcd(a, n)
                z = 0
                for j in support:
                    z ^= values[(f*j*j) % (q-1)] ^ values[(3*f*j*j) % (q-1)]
                assert z == int(order % 12 in (5, 7))
                if z:
                    trace ^= values[-f]
                queries += 1
            assert trace == (local_comb(n) >> 1) & 1
    print("Direct finite-field evaluations", queries)


def square_minor(m, t):
    labels = [1+((47+6*i) << m) for i in range(t)]
    poly = product_selector(labels)
    radius = sum(n-1 for n in labels)//2
    chosen = set(weights(poly))
    step = 1 << (m+2)
    cut = step*t*t
    assert radius % t == 0
    rows, columns = set(), set()
    for i in range(step):
        j = radius-i*t
        assert j in chosen
        y = (j//t) % step
        if y % 2 and y < step//4:
            column, row = divmod(3*j*j, cut)
            rows.add(row)
            columns.add(column)
    assert len(rows) == len(columns) == 1 << (m-1)
    # Count all entries in the chosen columns, including possible other squares.
    assert sum((c*j*j)//cut in columns for j in chosen for c in (1, 3)) == len(rows)
    return len(rows)


def target():
    M = 332_192_807
    t = 2**26
    first, last = 3073, 3073+6*(t-1)
    assert 2**28 < 29*first**2 <= 29*last**2 < 2**63
    assert t*(t-1)//2 * 2**63 < 2**114
    assert 29*first**2-8 > 4*t
    assert 10*8 < 29*first**2
    assert 2*28+3 < M+25
    print("Guaranteed rank exponents for G, J, product J", M-34, M-35, M-1)
    # A full block's radius uses a 2-adic shift times a short integer.
    total = t*first**2+6*first*t*(t-1)+6*t*(t-1)*(2*t-1)
    print("Full L = coefficient times 2^(M-1), radius bits", 29*total,
          (29*total).bit_length()+M-1)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    small_batches()
    spectral_checks()
    widths = [square_minor(m, t) for m in (5, 6, 7, 8) for t in (1, 2, 4, 8)]
    print("Exact identity minors, widest", len(widths), max(widths))
    target()
    print("CPU", process_time()-start)
