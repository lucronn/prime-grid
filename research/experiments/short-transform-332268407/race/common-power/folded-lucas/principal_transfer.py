"""Test a weighted trace count on the full unsieved geometric exponent window."""
from math import gcd, prod
from random import Random
from time import process_time

import numpy as np
from flint import fmpz

from principal_window import FIRST, direct, endpoints


RADIX = 3**18
RING = RADIX**2
STEP = (1+RADIX)*pow(4, -1, RING) % RING


def decode(a, raw, radix=RADIX):
    modulus = radix**2
    code = raw*pow(5*pow(2, a, modulus), -1, modulus) % modulus
    total, count = divmod(code, radix)
    return count, total


def row(radix, width):
    """Construct a circular row from local ternary digits and one carry wire."""
    size = 3**width
    matrix = np.zeros((size, size), dtype=np.int64)
    for word in range(size):
        for start in range(radix):
            value, carry, out, place = word, start, 0, 1
            for _ in range(width):
                value, digit = divmod(value, 3)
                carry, next_digit = divmod(radix*digit+carry, 3)
                out += next_digit*place
                place *= 3
            if carry == start:
                matrix[word, out] += 1
    return matrix


def power_sum(base, length, modulus):
    """Geometric sum. The base can be a matrix over any commutative ring."""
    identity = np.eye(base.shape[0], dtype=object)
    series = identity*0
    # Keep the current power B^h and sum of terms 0 through h-1.
    power = identity
    for bit in bin(length)[2:]:
        series = (series+power@series) % modulus
        power = (power@power) % modulus
        if bit == "1":
            series = (series+power) % modulus
            power = (power@base) % modulus
    return series


def row_checks():
    checks = weighted = 0
    for width in range(1, 6):
        two, five = row(2, width), row(5, width)
        assert np.array_equal(two@five, five@two)
        assert np.array_equal(two@five, row(10, width))
        limit = 3**width-1
        state = five[::-1].copy()
        for m in range(1, 20):
            state = state@two
            assert int(np.trace(state)) == gcd((5 << m)+1, limit)-1
            checks += 1
        if width <= 3:
            two = two.astype(object)
            for a in (3, 5, 7):
                base = (two@two)*STEP % RING
                start = five[::-1]@np.linalg.matrix_power(two, a)
                for length in (1, 2, a, 11):
                    packed = np.trace(start@power_sum(base, length, RING)) % RING
                    direct_sum = sum(pow(STEP, j, RING)*(gcd(1+(5 << (a+2*j)), limit)-1)
                                     for j in range(length))
                    assert packed == direct_sum % RING
                    weighted += 1
    print("row traces, weighted sums", checks, weighted)


def column(m, front):
    """Pass each ternary input through the stack with a complement at the seam."""
    bases = [5]+[2]*m if front else [2]*m+[5]
    size = 5 << m
    successor = np.full(size, -1, dtype=np.int64)
    for index in range(size):
        for incoming in range(3):
            # A later row multiplies each earlier carry by its radix.
            x, digit, target, place = index, incoming, 0, size
            for b in bases:
                place //= b
                carry, x = divmod(x, place)
                new_carry, digit = divmod(b*digit+carry, 3)
                target += new_carry*place
            if digit+incoming == 2:
                assert successor[index] == -1
                successor[index] = target
    assert np.array_equal(np.sort(successor), np.arange(size))
    return successor


def column_checks():
    traces = {}
    for m in range(3, 14, 2):
        step = column(m, True)
        assert np.array_equal(step, column(m, False))
        identity = np.arange(len(step))
        assert np.array_equal(3*(step+1) % (len(step)+1), identity+1)
        fifth = step[step[step[step[step]]]]
        for j in range(14):
            traces[m, j] = int((fifth == identity).sum())
            fifth = fifth[fifth]
    for a in (3, 5, 7):
        for t in range(a, min(13, 3*a-2)+1, 2):
            raw = sum(pow(STEP, i, RING)*(traces[m, t]-traces[m, a-1])
                      for i, m in enumerate(range(a, t+1, 2)))
            hits = direct(range(a, t+1, 2))
            assert decode(a, raw) == (len(hits), sum((m-a)//2 for m in hits))
    print("column powers in both orientations", len(traces))


def trace_pair(a, t, radix=RADIX):
    """Contract the columns arithmetically, without allocating any ternary words."""
    modulus = radix**2
    step = (1+radix)*pow(4, -1, modulus) % modulus
    raw = 0
    weight = 1
    for m in range(a, t+1, 2):
        n = (fmpz(5) << m)+1
        lower = pow(fmpz(3), 5 << (a-1), n)
        upper = pow(lower, 1 << (t-a+1), n)
        value = (upper-1).gcd(n)-(lower-1).gcd(n)
        raw = (raw+weight*int(value % modulus)) % modulus
        weight = weight*step % modulus
    return decode(a, raw, radix)


def locate(length, query):
    """Return a hit using interval counts and sums of global indices."""
    left, right = 0, length
    count, total = query(left, right)
    calls = 1
    if not count:
        return None, calls
    while count > 1:
        split = total//count+1
        assert left < split < right
        prefix, subtotal = query(left, split)
        calls += 1
        assert 0 < prefix < count
        if 2*prefix <= count:
            right, count, total = split, prefix, subtotal
        else:
            left, count, total = split, count-prefix, total-subtotal
    assert left <= total < right
    return total, calls


def locate_checks():
    # Use the complete 115-bit packet with actual endpoint arithmetic.
    cases = maximum = 0
    for a in range(3, 50, 2):
        t = 3*a-2
        primes = direct(range(a, t+1, 2))

        def query(left, right):
            first = a+2*left
            count, subtotal = trace_pair(first, a+2*(right-1), RING)
            return count, subtotal+left*count

        index, calls = locate(a, query)
        assert (index is None) == (not primes)
        if primes:
            assert a+2*index in primes
        assert calls <= max(1, len(primes).bit_length())
        cases += 1
        maximum = max(maximum, calls)
    print("actual location tests and maximum calls", cases, maximum)
    assert RING**2 > RING > FIRST*(FIRST-1)//2 and (RING**2).bit_length() == 115
    random = Random(57491)
    maximum = 0
    for size in (0, 1, 2, 3, 4, 5, 8, 15, 64, 127, 512):
        for _ in range(5):
            indices = random.sample(range(FIRST), size)

            def synthetic(left, right):
                z = 1+RING
                modulus = RING**2
                code = sum(pow(z, i, modulus) for i in indices if left <= i < right) % modulus
                return code % RING, code//RING

            index, calls = locate(FIRST, synthetic)
            assert index in indices if indices else index is None
            assert calls <= max(1, size.bit_length())
            maximum = max(maximum, calls)
    print("synthetic sparse location tests and maximum calls", 55, maximum)

    def dense(left, right):
        return right-left, (right-left)*(right+left-1)//2

    index, calls = locate(FIRST, dense)
    assert 0 <= index < FIRST and calls <= FIRST.bit_length()
    print("synthetic all-positions calls", calls)


def scaled():
    cases = labels = primes = 0
    for a in range(3, 100, 2):
        for t in (2*a-1, 3*a-2):
            exponents = range(a, t+1, 2)
            hits = direct(exponents)
            assert hits == [m for m in exponents if fmpz(1+(5 << m)).is_prime()]
            assert trace_pair(a, t) == (len(hits), sum((m-a)//2 for m in hits))
            cases += 1
            labels += len(exponents)
            primes += len(hits)
    print("batches, labels, prime occurrences", cases, labels, primes)
    print("A, trace count and index sum, ms trace, direct, product")
    for a in (31, 63, 127, 191):
        t = 3*a-2
        exponents = range(a, t+1, 2)
        start = process_time()
        count, total = trace_pair(a, t)
        middle = process_time()
        hits = direct(exponents)
        last = process_time()
        g, _ = endpoints(a, exponents)
        end = process_time()
        assert (count, total) == (len(hits), sum((m-a)//2 for m in hits))
        assert g == prod(1+(5 << m) for m in hits)
        print(a, count, total, *(round(1000*d, 4) for d in
                                 (middle-start, last-middle, end-last)))


def packet_checks():
    # Model sparse and dense sets without knowing which prize labels are prime.
    assert FIRST < RADIX and RING.bit_length() == 58
    for first, length in ((0, 0), (FIRST-1, 1), (0, FIRST), (4121, FIRST-4121)):
        # Sum the geometric series in a two-by-two matrix.
        z = 4*STEP % RING
        h = np.array([[z, 1], [0, 1]], dtype=object)
        p = np.eye(2, dtype=object)
        for bit in bin(length)[2:]:
            p = p@p % RING
            if bit == "1":
                p = p@h % RING
        packed = p[0, 1]*pow(z, first, RING)*5*pow(2, FIRST, RING)
        assert decode(FIRST, packed) == (length, (length*(2*first+length-1)//2) % RADIX)
    print("radix, ring, weight step", RADIX, RING, STEP)


if __name__ == "__main__":
    row_checks()
    column_checks()
    scaled()
    packet_checks()
    locate_checks()
