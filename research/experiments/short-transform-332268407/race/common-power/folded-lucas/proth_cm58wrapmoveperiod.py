"""Centered half-product rows and their unique prime-order components."""

from collections import Counter
from hashlib import sha256
from math import prod
from time import process_time


def inverse_binomial(word, step, mask):
    while step < mask.bit_length():
        word ^= (word << step) & mask
        step *= 2
    return word


def centered_controls():
    """Check the sum with the geometric factor still present, including reversed ranges."""
    counts = Counter()
    for n in range(17, 162, 48):
        k = (n-1)//16
        last = 2*k-2
        limit = (last+1)*8*k
        mask = (1 << (limit+1))-1
        base = 1
        for r in range(1, 129):
            base = inverse_binomial(base, r, mask)
            reciprocal = inverse_binomial(base, 2*r-1, mask)
            stride = 8*k+r
            literal = inverse_binomial(reciprocal, stride, mask)
            degree = r*(r+1)//2+2*r-1
            start = (r+1)//4

            def periodic(t):
                if t < 0:
                    t = -degree-t
                if t < 0:
                    return 0
                assert t <= limit
                return (reciprocal >> t) & 1

            for h in range(1, 4*k, 2):
                lower = (10*k+1-h)//2-(2*r-1)*k-r*(r+1)//2
                upper = lower+h
                expected = 0
                actual = 0
                for shift in (lower, upper):
                    index = last*stride+shift
                    if index >= 0:
                        expected ^= (literal >> index) & 1
                    for m in range(min(start, last+1), max(start, last+1)):
                        actual ^= periodic(m*stride+shift)
                if r % 4 == 3:
                    actual ^= periodic((start-1)*stride+upper)
                    counts["centers"] += 1
                assert expected == actual
                counts["rows"] += 1
                counts["inverted"] += start > last+1
                if r % 2:
                    first = (r-3)//2-last
                    merged = 0
                    for m in range(min(first, last+1), max(first, last+1)):
                        merged ^= periodic(m*stride+upper)
                    assert merged == expected
                    counts["merged"] += 1
    print("Geometric controls", dict(counts))


def floor_sum(length, modulus, stride, offset):
    """Sum floor((stride*j+offset)/modulus) over 0 <= j < length."""
    total = 0
    while True:
        quotient, stride = divmod(stride, modulus)
        total += length*(length-1)//2*quotient
        quotient, offset = divmod(offset, modulus)
        total += length*quotient
        length, offset = divmod(stride*length+offset, modulus)
        if not length:
            return total
        modulus, stride = stride, modulus


def centered_bit(x, p):
    return ((x+p//2) % p-p//2) & 1


def unique_order(n, p):
    """Contribution of order p to row r=(p+1)/2 at h=(n+1)/6."""
    r = (p+1)//2
    alpha = (4-(r+1) % 4)*pow(4, -1, p) % p
    length = ((n-4)*pow(8, -1, p)-alpha) % p
    h = (n+1)*pow(6, -1, p) % p
    value = centered_bit(h, p) if r % 4 == 3 else 0
    for sign in (1, -1):
        value ^= floor_sum(length, p, n, alpha*n+sign*h+p//2) & 1
    return value


def order_controls(primes):
    """Check the inverse polynomial and literal progressions on small representatives."""
    count = 0
    for p in primes:
        if p > 89:
            break
        if p < 5:
            continue
        r = (p+1)//2
        mask = (1 << p)-1
        word = sum(centered_bit(2*t+3*pow(8, -1, p), p) << t for t in range(p))
        assert word.bit_count() % 2 == 0
        check = word
        for j in range(1, r+1):
            check ^= ((check << j) & mask) | (check >> (p-j))
        assert check == mask ^ 1
        for n in range(17, 17+48*p, 48):
            k = (n-1)//16
            h = (n+1)//6
            upper = (10*k+1+h)//2-(2*r-1)*k-r*(r+1)//2
            value = 0
            first = (r+1)//4
            end = 2*k-1
            for m in range(min(first, end), max(first, end)):
                t = m*(8*k+r)+upper
                value ^= (word >> (t % p)) & 1
                value ^= (word >> ((t-h) % p)) & 1
            if r % 4 == 3:
                t = (first-1)*(8*k+r)+upper
                value ^= (word >> (t % p)) & 1
            assert value == unique_order(n, p)
            count += 1
        zero_length = 4+2*(4-(r+1) % 4)
        skip = {5: -2, 41: 2}.get(p, -3 if p % 8 == 1 else -1)
        assert unique_order(zero_length, p) != unique_order(zero_length+8*skip, p)
    print("Small prime-order controls", count)


def totients(limit):
    values = list(range(limit))
    primes = []
    for p in range(2, limit):
        if values[p] == p:
            primes.append(p)
            for j in range(p, limit, p):
                values[j] -= values[j]//p
    return values, primes


def order_of_two(p, primes):
    order = p-1
    rest = p-1
    for q in primes:
        if q*q > rest:
            break
        if rest % q:
            continue
        while rest % q == 0:
            rest //= q
        while order % q == 0 and pow(2, order//q, p) == 1:
            order //= q
    if rest > 1 and pow(2, order//rest, p) == 1:
        order //= rest
    assert pow(2, order, p) == 1
    return order


def actual(limit, phi, primes):
    digest = sha256()
    witnesses = Counter()
    required = [p for p in primes if limit < p < 2*limit]
    for p in required:
        scale = 29*pow(2, 332192807, p) % p
        initial = unique_order((1+scale*3073**2) % p, p)
        for i in range(1, p):
            if initial != unique_order((1+scale*(3073+6*i)**2) % p, p):
                witnesses[i] += 1
                digest.update(p.to_bytes(4, "little"))
                digest.update(bytes([initial]))
                digest.update(i.to_bytes(4, "little"))
                break
        else:
            raise AssertionError(p)
    degree = sum(phi[1:2*limit:2])
    excess = 2**26-degree+1
    print("R, prime count, product bit length, sum", limit, len(required),
          prod(required).bit_length(), sum(required))
    print("Degree, 2^26-degree+1", degree, excess)
    print("Sum of orders of two", sum(order_of_two(p, primes) for p in required))
    print("First differences", dict(sorted(witnesses.items())))
    print("Digest", digest.hexdigest())


if __name__ == "__main__":
    start_time = process_time()
    centered_controls()
    phi, primes = totients(2*8192)
    order_controls(primes)
    actual(8192, phi, primes)
    print("CPU seconds", process_time()-start_time)
