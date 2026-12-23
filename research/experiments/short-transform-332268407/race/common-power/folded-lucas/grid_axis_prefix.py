"""Charge a shared binary powering tree with freely chosen rational states."""

from collections import Counter
from itertools import groupby
from math import gcd, lcm, prod
from time import process_time

from flint import ctx, fmpz
from gmpy2 import mpz, popcount

from grid_axis_mark import K, jump_exponent
from grid_axis_packed import CUTOFF, DEPTH, OFF, choices, multiplier, wheel
from grid_axis_reciprocal import LABEL_LOG_FLOOR, loss
from grid_axis_shortproof import quarter_target
from grid_axis_window import records
from grid_parallel_regroup import shortest
from grid_strip_holdout import small_primes

BUDGET = 8*320_000_000_000*365*86_400


def repeated_windows(word, limit):
    """Counts of constant windows of length z+1 for z from one to limit."""
    width = word.bit_length()
    assert width > limit
    changes = word ^ (word >> 1)
    seen = mpz(0)
    counts = []
    for z in range(limit):
        seen |= changes >> z
        counts.append(width-int(popcount(seen)))
    return counts


def split_options(size):
    """Enumerate every unordered nonempty bipartition of each group."""
    options = [[] for _ in range(size)]
    for mask in range(1, size):
        subset = (mask-1) & mask
        while subset:
            if subset > (mask ^ subset):
                options[mask].append((subset, mask ^ subset))
            subset = (subset-1) & mask
    return options


def partition_cost(costs, options):
    best = costs[:]
    for mask, splits in enumerate(options):
        for left, right in splits:
            best[mask] = min(best[mask], best[left]+best[right])
    return best


def tree(labels, exponent):
    """Optimize single, fixed and splitting plans over the same power ladder."""
    size = 1 << len(labels)
    options = split_options(size)
    moduli = [lcm(*(n for j, n in enumerate(labels) if mask >> j & 1))
              for mask in range(size)]
    full = moduli[-1]
    value = 1
    all_costs = []
    for bit in bin(exponent)[2:]:
        value = value*value % full
        if bit == "1":
            value = 3*value % full
        costs = [0]
        for modulus in moduli[1:]:
            num, den = shortest(value % modulus, modulus)
            assert gcd(den, modulus) == 1 and (num-den*value) % modulus == 0
            costs.append(max(abs(num), den).bit_length())
        all_costs.append(costs)
    assert value == pow(3, exponent, full)
    totals = [sum(column) for column in zip(*all_costs, strict=True)]
    fixed = partition_cost(totals, options)[-1]
    best = [0]*size
    for row in reversed(all_costs):
        keep = [u+v for u, v in zip(row, best, strict=True)]
        best = partition_cost(keep, options)
    separate = sum(totals[1 << i] for i in range(len(labels)))
    assert best[-1] <= fixed <= min(separate, totals[-1])
    return value, full, separate, totals[-1], fixed, best[-1]


def reduced(depth, off, k, cutoff):
    f = prod(p for p in small_primes(cutoff) if p % 4 == 1)
    weights = choices(depth, off)
    tags = [int(multiplier(i, off, weights)) for i in range(1 << depth)]
    axis = [f*t << (k//2) for t in tags]
    labels = [1+y*y for y in axis]
    for n in labels:
        h = (n-1) >> k
        assert h % (1 << k) > (h >> k)+1 or n < 1 << (2*k)
    exponent = int(jump_exponent(f, k, off, weights))//2
    odd = exponent >> (k-2)
    counts = [len(list(run)) for _, run in groupby(bin(odd)[2:])]
    limit = min(10, odd.bit_length()-1)
    assert repeated_windows(mpz(odd), limit) == [
        sum(max(0, n-z) for n in counts) for z in range(1, limit+1)]
    value, full, *costs = tree(labels, exponent)
    primes = 0
    for y, n in zip(axis, labels, strict=True):
        hit = (value-quarter_target(y)) % n == 0
        assert hit == bool(fmpz(n).is_prime())
        individual = (n-1)//4
        start = individual >> (k-2)
        assert start % 3 == 1
        power = pow(3, start//3, n)
        for i in range(k-2):
            bit = i % 2
            power = 3**bit*power**2 % n
        assert power == pow(3, individual//3, n)
        restored = 3**(individual % 3)*power**3 % n
        assert hit == (restored == quarter_target(y) % n)
        primes += hit
    print("k, labels, primes, exponent bits, product/lcm, separate / one / fixed / split",
          k, len(labels), primes, exponent.bit_length(), prod(labels)//full, *costs)


def report(width, z, bad, floor, count):
    """Charge each path and use either the proved LCM floor or coprimality."""
    charge = (width-bad)//(55+z)-18-(6*width+LABEL_LOG_FLOOR-1)//LABEL_LOG_FLOOR
    per_label = charge*LABEL_LOG_FLOOR
    print(z, charge, f"{charge*floor/BUDGET:.6f}",
          f"{count*per_label/BUDGET:.6f}", BUDGET//per_label+1)


def full_size():
    excluded = set(records()[:, 1].tolist())
    count = (1 << DEPTH)-len(excluded)
    missing = Counter(j >> 18 for j in excluded)
    block = (1 << 18)-min(missing[i] for i in range(32))
    floor = block*LABEL_LOG_FLOOR-loss(18)
    upper = count*340_581_418
    assert floor == 59_193_386_495_965 and upper < 1 << 52
    assert 1 << 24 > upper//LABEL_LOG_FLOOR
    weights = choices(DEPTH, OFF, 48)
    f = wheel(CUTOFF)
    odd = jump_exponent(f, 1, OFF, weights)
    width = odd.bit_length()
    assert width == 226_217_600 and odd % 2 == 1
    assert (3**100_000).bit_length() == 158_497
    for i in range(26, 53):
        prefix = int(odd >> (width-i))
        low = prefix*158_496//100_000
        high = prefix*158_497//100_000 + 1
        if i in (27, 28, 29, 50, 51, 52):
            print("Prefix bits, exponent, power log lower and upper", i, prefix, low, high)
    counts = repeated_windows(odd, 12)
    print("Odd part bits, constant windows for z=1..12", width, counts)
    # Use an integral bound of 17 for ln(W_start/W_end) and 6 per state
    # for small errors in the height estimates. Drop the unfinished edge.
    print("z, charge floor, write years for full / coprime, coprime threshold")
    for z, bad in enumerate(counts, 1):
        report(width, z, bad, floor, count)
    print("Alternating suffix of individually divided powers")
    report(K-2, 1, 0, floor, count)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    for bits in (36, 42, 48, 54):
        reduced(3, 1, bits, 1)
    reduced(2, 5, 160, 211)
    print("Reduced CPU seconds after imports", round(process_time()-start, 3))
    full_size()
    print("Single-thread CPU seconds after imports", round(process_time()-start, 3))
