"""Can two retained bands of a pooled Proth state decide an odd-power suffix?"""

from itertools import combinations
from math import gcd, lcm, prod

from flint import arb, ctx, fmpz
from gmpy2 import jacobi, mpz, powmod

from grid_parallel_pelldiskmiddenseskipseed import binary_index


def labels(ds, k):
    degree = 1 << k
    return {d: (64 * d) ** degree + 1 for d in ds}


def solve_band(x, modulus, high, low, targets, ns):
    """Complete a normalized leading interval and an ordinary low word by CRT."""
    bucket = (x << high) // modulus
    left = (bucket * modulus + (1 << high) - 1) >> high
    right = ((bucket + 1) * modulus + (1 << high) - 1) >> high
    period = 1 << low
    residue = x % period
    for n, target in targets.items():
        step = ((target - residue) * pow(period, -1, n)) % n
        residue += step * period
        period *= n
    assert right - left >= period
    first = left + (residue - left) % period
    for attempt in range(1024):
        y = first + attempt * period
        if y >= right:
            break
        if all(jacobi(y, n) == 1 for n in ns):
            break
    assert all(jacobi(y, n) == 1 for n in ns)
    assert left <= y < right and 0 <= y < modulus
    assert (x - y) % (1 << low) == 0 and (y << high) // modulus == bucket
    return y


def control(ds, k, high, low, subsets):
    degree = 1 << k
    ns = labels(ds, k)
    modulus = lcm(*ns.values())
    x = int(powmod(3, mpz(1) << (6 * degree - k - 1), modulus))
    power = lcm(*ds) ** degree
    assert power % (2 * degree) == 1
    targets = {d: pow(64 * d, binary_index(64 * d, degree), n) for d, n in ns.items()}
    true_end = int(powmod(x, power, modulus))
    primes = []
    for d, n in ns.items():
        good = true_end % n == targets[d]
        assert good == bool(fmpz(n).is_prime())
        assert good == (powmod(x, d**degree, n) == targets[d])
        if good:
            primes.append(d)
    assert all(jacobi(x, n) == 1 for n in ns.values())
    cases = reversals = 0
    for selected in subsets:
        assert lcm(*(ns[d] for d in selected)) == prod(ns[d] for d in selected)
        for mask in range(1 << len(selected)):
            requested = {
                ns[d]: targets[d] if mask & (1 << bit) else -targets[d]
                for bit, d in enumerate(selected)
            }
            y = solve_band(x, modulus, high, low, requested, ns.values())
            end = int(powmod(y, power, modulus))
            for bit, d in enumerate(selected):
                n = ns[d]
                assert end % n == requested[n] % n
                assert powmod(y, d**degree, n) == requested[n] % n
                assert pow(y, degree, n) == n - 1
                assert pow(y, 2 * degree, n) == 1
                assert (end % n == targets[d]) == bool(mask & (1 << bit))
                assert (end % n) % 2 != (-end % n) % 2
                reversals += (end % n == targets[d]) != (d in primes)
            cases += 1
    return cases, reversals, primes


def prize():
    degree = 1 << 25
    j = binary_index(1088, degree)
    band = 6 * j
    assert j < degree and band == 136_553_106
    assert gcd(25, 35) == 5 and 64**2 > 7 * 2**9
    assert 9 * degree - 2 * band == 28_883_676
    assert 6 * degree - 26 == 201_326_566
    for h in (17, lcm(17, 25, 35)):
        width = 1 + int((degree * arb(h).log() / arb(2).log()).floor().unique_fmpz())
        print("Odd multiplier, suffix exponent bits", h, width)
    print(
        "Retained bits per end, guaranteed log2 completions",
        band,
        9 * degree - 2 * band,
    )


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    group = tuple(range(17, 54, 6))
    print(
        "Seven labels, completions, reversals, prime d",
        control(group, 2, 64, 64, combinations(group, 3)),
    )
    for k in range(2, 8):
        degree = 1 << k
        band = 6 * (binary_index(1088, degree) % degree)
        print(
            "Triple k, band, results",
            k,
            band,
            control((17, 25, 35), k, band, band, [(17,)]),
        )
    prize()
