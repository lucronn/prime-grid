"""Compare equal-block partitions with the Wilson count and Proth controls."""

from math import gcd
from statistics import median
from time import process_time

from flint import fmpz

from principal_factorial_bases import M, T, W
from principal_factorial_batch import COUNT, code, decode, direct

LIMIT = 1 << 24
FIRST_UNSIEVED = 2_097_169


def partitions(n, a):
    """Count partitions of a*n objects into a unlabeled n-element blocks."""
    divisor = fmpz.fac_ui(n)**a*fmpz.fac_ui(a)
    answer, leftover = divmod(fmpz.fac_ui(n*a), divisor)
    assert not leftover
    return answer


def projection(n, a, modulus):
    """Expose the block containing a chosen object, then recurse."""
    value = 1
    for k in range(2, a+1):
        value = value*(fmpz.bin_uiui(k*n-1, n-1) % modulus) % modulus
        if not value:
            break
    return int(value)


def digit_sum(n, q):
    total = 0
    while n:
        n, digit = divmod(n, q)
        total += digit
    return total


def valuation(n, a, q):
    total = a*(digit_sum(n, q)-1)+digit_sum(a, q)-digit_sum(n*a, q)
    multiple, remainder = divmod(total, q-1)
    assert not remainder and multiple >= 0
    return multiple


def factors(n):
    return [(int(q), int(e)) for q, e in fmpz(n).factor()]


def root_blocks(n, exponent=3):
    return int(fmpz(n-1).root(exponent))+1


def lower_indices(n, a):
    """The first division is by a. Subsequent divisions use a-1, or two for a=2."""
    if a**3 >= n:
        return
    denominator = a
    while True:
        yield n//denominator
        if a*a*denominator**3 >= n:
            return
        denominator *= max(2, a-1)


def digit_test(n, a, primes):
    # Kummer's criterion evaluated independently of full binomial arithmetic.
    indices = list(lower_indices(n, a))
    for q, _ in primes:
        if valuation(n, a, q):
            return True
        for k in indices:
            top = n-1
            while k:
                if k % q > top % q:
                    return True
                k //= q
                top //= q
    return False


def literal_test(n, a):
    product = projection(n, a, n)
    for k in lower_indices(n, a):
        product = product*fmpz.bin_uiui(n-1, k) % n
    return gcd(n, product) > 1


def small():
    checks = short = repeated = powers = 0
    for n in range(3, 202, 2):
        primes = factors(n)
        for a in sorted({2, 3, 7, root_blocks(n), n}):
            exact = partitions(n, a)
            assert projection(n, a, n*LIMIT) == exact % (n*LIMIT)
            for q, _ in primes+[(2, 1)]:
                assert exact % (q**valuation(n, a, q)) == 0
                assert exact % (q**(valuation(n, a, q)+1)) != 0
            if len(primes) == 1:
                q, e = primes[0]
                assert exact % q == 1
                powers += int(e > 1)
            elif a == n:
                assert exact % n == 0
                repeated += int(any(e > 1 for _, e in primes))
            if a == root_blocks(n):
                assert (gcd(n, exact) == 1) == (len(primes) == 1)
                short += 1
            checks += 1
    print("exact, cube root, repeated composite, prime power checks", checks, short,
          repeated, powers)


def sweep():
    # Cases include odd prime powers to test the required exclusion separately.
    totals = [0, 0, 0]
    gaps = []
    rescued = []
    full = 0
    for n in range(3, 100_000, 2):
        primes = factors(n)
        a = root_blocks(n)
        caught = any(valuation(n, a, q) for q, _ in primes)
        assert caught == (len(primes) > 1)
        fifth = root_blocks(n, 5)
        for blocks in {2, 3, fifth, 7}:
            assert digit_test(n, blocks, primes) == caught
            if n < 1000:
                assert literal_test(n, blocks) == caught
                full += 1
        if caught and not any(valuation(n, fifth, q) for q, _ in primes):
            rescued.append(n)
        if caught:
            totals[2] += 1
            if not any(valuation(n, 2, q) for q, _ in primes):
                gaps.append(n)
        else:
            totals[int(primes[0][1] > 1)] += 1
    mersenne = 2**29-1
    assert factors(mersenne) == [(233, 1), (1103, 1), (2089, 1)]
    assert all(not valuation(mersenne, 2, q) for q, _ in factors(mersenne))
    assert valuation(mersenne, 3, 233)
    assert projection(2049, 64, 2049) % 683 != 0
    assert projection(2049, 228, 2049) == 0
    print("primes, higher powers, other composites, missed by two blocks", *totals, len(gaps))
    print("first missed by two blocks", gaps[:8])
    print("full gcd comparisons, rescued by fifth-root binomial", full, len(rescued),
          rescued[:8])


def batches():
    count = entries = prime_hits = 0
    for b, w in [(256, 6), (512, 4), (1024, 2)]:
        labels = [h for h in range(1, w+1) if not w % h]
        a = 256
        table = {}
        for h in labels:
            n = 1+b*h
            exact = partitions(n, a)
            result = projection(n, a, LIMIT*n)
            assert result == exact % (LIMIT*n)
            assert result % n == int(fmpz(n).is_prime())
            assert not result % LIMIT
            # The reduced moduli need this n factor. At target size n = 1 mod LIMIT.
            table[h] = n*(result//n)
            assert -table[h] % LIMIT == int(fmpz(n).is_prime())
        for mask in range(1, 1 << len(labels)):
            weights = {h: 1 for i, h in enumerate(labels) if mask >> i & 1}
            hits = direct(b, weights)
            assert -sum(table[h] for h in weights) % LIMIT == len(hits)
            # The unweighted quotient alone is valid through the shared low bits.
            assert -sum(table[h]//(1+b*h) for h in weights) % b == len(hits)
            count += 1
            entries += len(weights)
            prime_hits += len(hits)
    print("24-bit subsets, entries, prime hits", count, entries, prime_hits)

    # Synthetic 128-bit quotient checks use the target congruence of n.
    n = 1 << 128
    for label in (1, 31, COUNT):
        for hit in (0, 1):
            quotient = (-hit*pow(1+n*label, -1, n)) % n
            packed = -code(label)*quotient % n
            assert decode(packed) == (hit, [label] if hit else [])


def timing():
    def measure(function, loops):
        samples = []
        for _ in range(3):
            start = process_time()
            for _ in range(loops):
                function()
            samples.append(1e6*(process_time()-start)/loops)
        return round(median(samples), 3)

    for n in (257, 769, 3329):
        assert fmpz(n).is_prime()
        a = root_blocks(n)
        b = root_blocks(n, 5)
        def cube():
            return gcd(n, projection(n, a, n)) == 1
        def fifth():
            return not literal_test(n, b)
        def test():
            return fmpz(n).is_prime()
        def count():
            return -n*(projection(n, 64, LIMIT*n)//n) % LIMIT
        def wilson():
            return fmpz.fac_ui(n-1) % n == n-1
        assert cube() == fifth() == test() == count() == wilson() == 1
        print("n, cube, fifth, 64 blocks, Wilson, FLINT (us)", n, measure(cube, 10),
              measure(fifth, 10), measure(count, 1), measure(wilson, 20), measure(test, 1000))


def threshold():
    # For n = l*q and q > l^2, q first divides the partition count at ceil(q/l).
    verified = literal = 0
    for l in (3, 5, 7, 11, 17, 31, 127, 257, FIRST_UNSIEVED):
        q = l**3+2
        while not fmpz(q).is_prime():
            q += 2
        n = l*q
        a = (n+l*l-1)//(l*l)
        assert q > l**3 and l <= a < q
        assert valuation(n, a-1, q) == 0 and valuation(n, a, q) >= 1
        assert valuation(n, a, l) >= 1
        if n*a < 150_000:
            assert partitions(n, a-1) % q and not partitions(n, a) % n
            literal += 1
        verified += 1
    assert partitions(35, 2) % 5 != 0
    print("sharp boundary, including direct counts", verified, literal)


def target():
    assert fmpz(FIRST_UNSIEVED).is_prime()
    assert not any(fmpz(x).is_prime() for x in range(2*T+1, FIRST_UNSIEVED, 2))
    odd = fmpz.primorial_ui(T)//2
    assert (odd*W).bit_length()+2 < M
    square = FIRST_UNSIEVED**2
    # Enclose ceil((2^M*odd*h+1)/square) using only a small prefix.
    for h in (1, W):
        b = (odd*h).bit_length()+M
        quotient = odd*h//square
        width = quotient.bit_length()+M
        assert (quotient+1).bit_length() == quotient.bit_length()
        assert b > 150 and 2**150 > FIRST_UNSIEVED**6
        assert odd*h < 2**(b-M) - 1
        print("h, n bits, full block count bits, cube root bits, fifth root bits",
              h, b, width, (b+2)//3, (b+4)//5)
    # Each factor in the product has index at least n-1. The first alone
    # is at least 2^(2n-1)/(2n+1) by averaging the binomial row at 2n.
    assert (odd*W).bit_length()+M == 332_192_907


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    small()
    sweep()
    batches()
    timing()
    threshold()
    target()
