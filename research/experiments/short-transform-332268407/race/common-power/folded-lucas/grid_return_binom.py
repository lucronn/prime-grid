"""Control the common ternary translation on the 360-step Proth grid."""

from math import gcd
from time import process_time

from flint import arb, ctx, fmpz

from proth_interval_fastcarry import top
from proth_interval_kummer import binomial


def scale(n, threshold):
    return 1 << (threshold // n).bit_length()


def direct_digit(b, denominator, shift, period, index):
    """Use the actual rational tops modulo 3^(index+1) on small examples."""
    power = 3**index
    modulus = 3 * power
    beta = b * pow(denominator, -1, modulus) % modulus
    gamma = -shift * pow(period, -1, modulus) % modulus
    return (((beta + gamma) % modulus) // power - beta // power) % 3


def small(m, k, labels):
    h = 2**k - 1
    numbers = [(d << m) + 1 for d in labels]
    j = 1
    while 3**j <= max(numbers):
        j += 1
    c = 1 << j.bit_length()
    shift, period = 3**(c-j), 3**c - 1
    t = max(c.bit_length() - 1, (m + max(labels).bit_length() - 1) // 3,
            scale(min(numbers), 3**j).bit_length()-3)
    if 2 * (t + 1) > m:
        t = max(t, (max(numbers).bit_length() - 1) // 2)
    assert 2 * (t + 1) <= m or all(n < (2**(t+1) + 1)**2 for n in numbers)
    stride = h << t
    assert stride >= 2*c and stride % c == 0
    length = 2**(m-t)
    count = primes = 0
    combined = [0] * (2*length)
    for d, n in zip(labels, numbers, strict=True):
        assert h % d == 0 and d < 2**m and n % 24 == 17
        b = 2*n - 1
        factor = scale(n, 3**j)
        denominator = factor * n
        assert 3**j < denominator < 2 * 3**j
        assert b % factor == pow(3, stride, factor)
        prime = bool(fmpz(n).is_prime())
        primes += prime
        for position in range(2*length):
            index = stride * position
            answer = direct_digit(b, denominator, shift, period, index)
            assert answer == (pow(3, index, n) == n-1)
            assert answer == (prime and position % length == length // 2)
            combined[position] += answer
            count += 1
    assert all(value == primes * (i % length == length // 2)
               for i, value in enumerate(combined))
    print("m, k, labels, primes, period, sampled trits", m, k, labels, primes, length, count)
    return count


def count_control():
    """Read both reduced tops separately at the full 17-trit precision."""
    m, h, t = 110, 2**36-1, 70
    labels = (1, 7, 13, 37, 73)
    j, c, r = 108, 128, 17
    denominator, z = 3**c-1, 3**(c-j)
    length = 2**(m-t)
    for position in (1, length//2-1, length//2, length//2+1, length, 3*length//2):
        exponent = (h << t) * position
        count = 0
        for d in labels:
            assert h % d == 0
            n = 1 + (d << m)
            b = 2*n-1
            factor = scale(n, 3**j)
            size = factor*n
            assert 4*3**(2*r-2) < factor <= 2**(t+2)
            assert 3**j < size < 2*3**j
            before = top(b, size, exponent, r)
            after = top(b*denominator-z*size, size*denominator, exponent, r)
            index = 3**(r-1)
            bit = (binomial(after, index, r) - binomial(before, index, r)) % (3**r)
            assert bit == (bool(fmpz(n).is_prime()) and position % length == length//2)
            count += bit
        assert count == 2 * (position % length == length//2)
        print("Position and 17-trit count", position, count)


def full_size():
    ctx.prec = 160
    m, k, c, j = 332_192_810, 360, 2**28, 209_590_585
    h = 2**k - 1
    t = (m + 353 - 1) // 3
    assert 2*(t+1) <= m and (h // 135).bit_length() == 353
    assert (h << 28) % c == 0 and t >= 28 and t + 2 >= 408
    assert m - t == 221_461_756
    log_limit = j * arb(3).log()
    log_base = m * arb(2).log()
    assert log_base + arb(h // 135 + 1).log() + 34*arb(3).log() < log_limit
    assert log_limit < log_base + 408 * arb(2).log()
    assert 3**17 > 50_331_648
    d = 1_934_255_625_131_953_123
    assert h % d == 0 and d % 3 == 1
    assert log_base + arb(d + 1).log() + 346 * arb(2).log() < log_limit
    assert log_limit < log_base + arb(d).log() + 347 * arb(2).log()
    assert log_base + arb(d).log() > 100_000_018 * arb(10).log()
    assert log_base + arb(d+1).log() < 100_000_019 * arb(10).log()
    q, r = 1_331_864_399, 665_932_199
    assert (pow(2, m, q)*d + 1) % q == 0
    assert r % 2 == 1 and pow(3, r, q) == 1 and gcd(2, q) == 1
    print("Shared correction trit, known composite scale exponent", c-j, 347)
    print("First possible hit at index j = 2^", m-t-1)


if __name__ == "__main__":
    start = process_time()
    cases = ((6, 3, (1, 7)), (8, 3, (1, 7)), (10, 3, (1, 7)),
             (8, 2, (1,)), (9, 4, (5,)), (8, 6, (1, 7)))
    checked = sum(small(*case) for case in cases)
    print("Direct trits checked", checked)
    count_control()
    full_size()
    print("CPU seconds", process_time() - start)
