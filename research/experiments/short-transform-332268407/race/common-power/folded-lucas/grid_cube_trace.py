"""Check the cubic trace power and both square-complement families."""
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from grid_cube_pole import mul, power, project
from grid_igusa_witt import BITS, LIMIT, artin_hasse, times, transfer
from grid_run_theta import odd_pairs
from proth_diffusion_orbit_trace import negative_log_quarter, unit_root


def family_exponents(d):
    """Enumerate half-size integer traces and retain odd divisor-pair counts."""
    q = 1 << d
    group = [[], []]
    counts = [0, 0]
    for side, scale in enumerate((1, 3)):
        for x in range(1, isqrt(4*q//scale)+1, 2):
            if not side and x % 3 == 0:
                continue
            n = 4*q-scale*x*x
            if not odd_pairs(n):
                continue
            z = 2*q-n if not side else n-2*q
            assert z % 4 == 1
            root = unit_root(z, q*q, BITS)
            ell = negative_log_quarter(root, BITS)
            assert ell % 2 == side
            if not side:
                original = x if d > 1 and x % 4 == 1 else -x
                half_root = unit_root(original, q, BITS)
                assert half_root % 4 == 1
                assert root == pow(half_root, 2, 4*LIMIT)
            group[side].append(ell)
            counts[side] += int(fmpz(n).is_prime())
    return group, counts


def controls():
    series = artin_hasse()
    left, right = transfer(series)
    base = times(left, right)
    square = times(base, base)
    step = base
    tau = sum(1 << (1 << i) for i in range(BITS))
    powers = [power(series, i, LIMIT) for i in range(LIMIT)]
    total = [0, 0]
    primes = [0, 0]
    for d in range(1, 20, 2):
        trace = 0
        for i, row in enumerate(step):
            trace ^= row[i]
        groups, counts = family_exponents(d)
        parts = [0, 0]
        for side, entries in enumerate(groups):
            for ell in entries:
                parts[side] ^= powers[ell]
            total[side] += len(entries)
            primes[side] += counts[side]
        assert trace == parts[0] ^ parts[1]
        selected = project(trace, LIMIT, tau)
        assert mul(selected, selected, LIMIT) == parts[0]
        zero = (mul(trace, tau, LIMIT+1) >> LIMIT) & 1
        assert zero == groups[0].count(0) % 2
        print("Degree, square hits, triple-square hits, zero exponent parity",
              d, *map(len, groups), zero)
        if d < 19:
            step = times(step, square)
    print("Hits and primes in each family", total, primes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    controls()
    print("CPU seconds", round(process_time()-start, 3))
