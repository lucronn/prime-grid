"""Test the dense interval and the common Proth power against independent primes."""
from collections import defaultdict
from math import isqrt, lcm, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_strip_holdout import small_primes


def interval(center, size):
    """Only on tiny rows. Mark composites at offsets in T+1 through T+B."""
    stop = isqrt(center+1)
    assert stop < center//size+1
    live = bytearray([1])*size
    for p in small_primes(size):
        power = p
        while power*p <= size:
            power *= p
        u = -(center//power) % p
        if 0 < u*power <= size:
            live[u*power-1] = 0
    for step in range(size+1, stop+1):
        index = -center % step
        if 1 <= index <= size:
            live[index-1] = 0
    return [d for d in range(1, size+1) if live[d-1]]


def interval_check():
    for size in (8, 12, 16):
        multiple = lcm(*range(1, size+1))
        center = multiple << (multiple.bit_length()+1)
        begin = process_time()
        found = interval(center, size)
        swept = process_time()
        expected = [d for d in range(1, size+1) if fmpz(1+center//d).is_prime()]
        end = process_time()
        assert found == expected
        print("Interval, slots checked above B, prime indices, sweep and FLINT ms",
              size, isqrt(center+1)-size, found, 1000*(swept-begin), 1000*(end-swept))


def rows(depth, count):
    """Independent construction using ordinary lcm and Jacobi on complete labels."""
    size = 1 << depth
    multiple = lcm(*range(1, size+1))
    trial = [p for p in small_primes(size+512) if p > size]
    screen = fmpz.primorial_ui(2*size)
    for shift in range(multiple.bit_length()+1, multiple.bit_length()+1+count):
        center = fmpz(multiple) << shift
        assert center+1 < fmpz(1) << (2*shift)
        groups = defaultdict(list)
        for d in range(1, size+1):
            n = 1 + center//d
            assert n > 2*size
            if n.gcd(screen) > 1:
                assert not n.is_prime()
                continue
            for p in trial:
                assert p < n
                sign = fmpz(p).jacobi(n)
                if sign == -1:
                    groups[fmpz(p)].append(n)
                    break
                if sign == 0:
                    assert not n.is_prime()
                    break
            else:
                raise AssertionError("No base found")
        yield center//(2*size), groups


def separate(_exponent, groups):
    return prod((n for base, labels in groups.items() for n in labels
                 if pow(base, (n-1)//2, n) == n-1), start=fmpz(1))


def shared(exponent, groups, size):
    """For each base, recover the product of the prime labels in its group."""
    hit_product = fmpz(1)
    for base, labels in groups.items():
        modulus = prod(labels, start=fmpz(1))
        x = pow(base, exponent, modulus)
        top = pow(x, 2*size, modulus) - 1
        # An odd factor already dividing x-1 cancels from the quotient.
        hit_product *= top.gcd(modulus) // (x-1).gcd(modulus)
    return hit_product


def timing(function, data, truth, *args):
    times = []
    for _ in range(5):
        start = process_time()
        result = [function(exp, groups, *args) for exp, groups in data]
        times.append(process_time()-start)
        assert result == truth
    return 1000*median(times)


def power_check(depth, count):
    size = 1 << depth
    data = list(rows(depth, count))
    truth = []
    total = primes = calls = 0
    for _, groups in data:
        labels = [n for bucket in groups.values() for n in bucket]
        previous = fmpz(1)
        for n in labels:
            assert previous.gcd(n) == 1
            previous *= n
        winners = [n for n in labels if n.is_prime()]
        truth.append(prod(winners, start=fmpz(1)))
        total += len(labels)
        calls += len(groups)
        primes += len(winners)
    direct = timing(separate, data, truth)
    combined = timing(shared, data, truth, size)
    print("B, rows, survivors, primes, base groups, separate ms, shared ms, ratio",
          size, count, total, primes, calls, direct, combined, combined/direct)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for verification")
    ctx.threads = 1
    interval_check()
    for depth, count in ((3, 64), (4, 64), (5, 32), (6, 16), (7, 4)):
        power_check(depth, count)
