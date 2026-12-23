"""Check one-bit and one-byte filters on translated Proth diagonals."""
from bisect import bisect_right
from math import isqrt
from random import Random

from flint import arb, ctx, fmpz


def bounds():
    """Check the digit and batch bounds without expanding the prize-size inputs."""
    m, bits = 221_461_601, 110_731_207
    size, limit = 1 << 26, 1 << 34
    assert m % 2 and bits+3 < m and size.bit_length() < bits
    log2 = arb(2).log()
    lower = ((m+bits)*log2+arb(3).log()) / arb(10).log()
    upper = (m+bits+3)*log2 / arb(10).log()
    assert arb("100000000.02896699") < lower < upper < arb("100000000.45493573")
    print("Bounds on log10(n)", lower, upper)

    split = bits-160
    rounding = split-bits
    tail = m+5-2*split
    assert split == 110_731_047 and tail == -488
    uncertainty = arb(2)**rounding + arb(2)**tail
    elementary = arb(1)/limit
    prime_bound = (2*arb("1.25506")-1)/(limit*arb(limit).log())
    for multiplicity, target in ((1, "0.000250304"), (4, "1.304e-38")):
        simple = size*(elementary**multiplicity/(1-elementary)+uncertainty)
        refined = size*(prime_bound**multiplicity/(1-prime_bound)+uncertainty)
        assert refined < simple and refined < arb(target)
        if multiplicity == 4:
            assert simple < arb(2)**-109 and refined < arb(2)**-125
        print("Minimum multiplicity, elementary and prime-tail bounds",
              multiplicity, simple, refined)


def is_square(value):
    return isqrt(value)**2 == value


def norm_counts(n, largest_top):
    """Directly enumerate the three norms, independently of the sparse sweep."""
    assert n % 24 == 17 and n <= largest_top < 8*n
    gaussian = sum(is_square(n-y*y) for y in range(4, isqrt(n)+1, 4))
    second = sum(is_square(n-2*y*y) for y in range(2, isqrt(n//2)+1, 2))
    real = [2*y*y for y in range(2, isqrt(largest_top//2)+1, 2)
            if is_square(n+2*y*y)]
    return gaussian, second, real


def check_wrap():
    """Exercise actual reduction modulo 256 on an auxiliary composite."""
    n = 17**2 * 41 * 73 * 89 * 97 * 113
    gaussian, second, real = norm_counts(n, n)
    assert gaussian == second == len(real) == 48
    score = 2*gaussian+3*second+2*len(real)
    assert score == 336 and score % 256 == 80
    print("Auxiliary composite, score, low byte", n, score, score % 256)


def check_label(n, largest_top, sieve):
    gaussian, second, real = norm_counts(n, largest_top)
    orbits = bisect_right(real, n)
    prime = pow(3, n//2, n) == n-1
    assert prime == bool(fmpz(n).is_prime())
    factors = fmpz(n).factor()
    odd = [(int(p), e) for p, e in factors if e % 2]
    bit = bool(gaussian % 2)
    assert bit == bool(second % 2) == bool(orbits % 2)
    assert bit == (len(odd) == 1 and odd[0][1] % 4 == 1)
    if bit:
        p, _ = odd[0]
        h = isqrt(n//p)
        assert p % 8 == 1 and p*h*h == n
        multiplicity = sum(e//2 for _, e in factors)
        assert max(gaussian, second, orbits) <= 3**multiplicity
        assert prime == (h == 1)
    survives = all(n % q for q in sieve)
    assert not prime or survives
    return gaussian, second, real, prime, survives


def replay(m, bits, size, offsets):
    assert m % 2 and bits+3 < m and 2*size <= 1 << bits
    sieve = (5, 7, 11, 13)

    def label(index):
        multiplier = 2+3*index
        assert multiplier < 1 << m
        return 1+(multiplier << m)

    largest_top = label(max(offsets)+size-1)
    rows = {}
    prime_count = bit_extra = screened_extra = byte_extra = 0
    maximum = nine = 0
    for offset in offsets:
        assert 1 << bits <= offset < 2 << bits
        top = label(offset+size-1)
        for index in range(offset, offset+size):
            n = label(index)
            if index not in rows:
                rows[index] = check_label(n, largest_top, sieve)
            gaussian, second, real, prime, survives = rows[index]
            score = 2*gaussian+3*second+2*bisect_right(real, top)
            bit = bool(gaussian % 2)
            byte = score % 256 in (7, 9)
            assert prime == (score in (7, 9))
            assert not prime or (bit and byte)
            maximum = max(score, maximum)
            nine += score == 9
            prime_count += prime
            bit_extra += bit and not prime
            screened_extra += bit and survives and not prime
            byte_extra += byte and not prime
    print("m, offset bits, width, offsets, visits, distinct labels, prime visits,",
          "score nine, extra bit hits, extra bit hits after sieve, extra byte hits, max score")
    print(m, bits, size, len(offsets), len(offsets)*size, len(rows), prime_count,
          nine, bit_extra, screened_extra, byte_extra, maximum)
    assert not byte_extra and prime_count > 0
    return nine


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 128
    ctx.threads = 1
    bounds()
    check_wrap()
    nine = replay(11, 7, 16, range(128, 256))
    nine += replay(13, 9, 32, range(512, 1024))
    random = Random(2310)
    nine += replay(15, 11, 16, [random.randrange(2048, 4096) for _ in range(32)])
    assert nine > 0
