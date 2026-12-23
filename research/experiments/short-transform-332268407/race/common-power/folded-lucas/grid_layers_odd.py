"""Measure how much odd-exponent work one seed can skip across the 32 layers."""

from math import lcm, log2
from time import process_time

from flint import arb, ctx, fmpz

from grid_proth_smooth import STEPS, prime_bins
from proth_binary_interval import LIMIT, POWER


def seed_bounds():
    """Bound the fraction admitting any short exponent, for every prime label."""
    log_two = arb(2).log()
    # bit_length(L**2) from proth_interval_nodes.interval().
    lower = POWER + 145_228_640 - LIMIT.bit_length()
    upper = POWER + 62 + 145_228_641
    assert (lower, upper) == (332_192_815, 332_192_904)
    delta = arb(2)**(upper//2 - 166_098_000) * (1 + upper*log_two)
    assert delta < arb(2)**-1519

    small, bins = prime_bins()
    assert small[:2] == [2, 3]
    alpha = arb(3)/10
    mean = 145_228_641 * delta
    cost = arb(0)
    for p in small[2:]:
        mean += arb(p).log()/log_two/(p-1)
        cost -= (-arb(p)**(alpha-1)).log1p()
    for j, first, weight in bins:
        mean += weight/STEPS
        ceiling = arb(2)**(alpha*j/STEPS)
        assert ceiling < first
        cost -= weight/j * first * (-ceiling/first).log1p()
    log_product = cost/log_two
    tail = arb(2)**(log_product - alpha*1024) + 2**1050*delta
    assert mean < arb("23.004") and log_product < arb("73.292")
    assert tail < arb(2)**-233
    print("Mean bits, log2 product, log2 tail upper bounds",
          mean.str(10), log_product.str(10), (tail.log()/log_two).str(10))

    for bits in (256, 512, 1024, 2048):
        k = lower//bits
        bounds = []
        for savings in (72_500_000, 145_228_614):
            log_rate = arb(2*bits*k).log()/log_two + arb(upper-savings)/k - bits
            bounds.append(int(log_rate.ceil().unique_fmpz()))
        print("Prime input bits, k, log2 bounds for fixed exponents", bits, k, bounds)
        if bits == 2048:
            assert bounds == [-417, -866]


def saving(n, h, m, base=3):
    """Find the minimum odd d on a known prime, then check minimality directly."""
    d = h
    factors = fmpz(h).factor()
    for q, power in factors:
        q = int(q)
        for _ in range(power):
            if pow(base, (d//q) << (m-1), n) != n-1:
                break
            d //= q
    assert pow(base, d << (m-1), n) == n-1
    assert all(pow(base, (d//int(q)) << m, n) != 1 for q, _ in factors if d % int(q) == 0)
    return h//d


def check_inputs():
    """Enumerate all seed inputs on three small primes and compare exact tails."""
    for n in (353, 929, 1601):
        m = ((n-1) & (1-n)).bit_length()-1
        h = (n-1) >> m
        assert fmpz(n).is_prime() and n % 24 == 17
        ratios = [saving(n, h, m, 3*q*q) for q in range(1, n)]
        for e in range(1, h+1):
            if h % e == 0:
                assert sum(r % e == 0 for r in ratios) == (n-1)//e


def controls(samples):
    ratios = []
    for h, m in samples:
        n = (h << m) + 1
        assert n % 24 == 17 and h < 1 << m
        prime = fmpz(n).is_prime()
        assert prime == (pow(3, (n-1)//2, n) == n-1)
        if prime:
            r = saving(n, h, m)
            assert r < h
            ratios.append(r)
    print("Primes, needed full h, maximum ratio, mean bits saved",
          len(ratios), ratios.count(1), max(ratios), sum(map(log2, ratios))/len(ratios))
    return len(ratios), ratios.count(1), max(ratios)


def grid(start):
    for k in range(start, start+16_384):
        shift = (k & -k).bit_length()-1
        h = k >> shift
        if shift % 2 == 0 and h % 6 == 5:
            yield h, 15+shift


def layers():
    for limit in (11, 17, 23, 29, 47):
        common = lcm(*(i for i in range(1, limit+1, 2) if i % 3))**2
        m = common.bit_length() | 1
        for t in range(32):
            for a in range(5, limit+1, 6):
                yield common//a, m + 2*t


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    seed_bounds()
    check_inputs()
    assert controls(grid(1)) == (558, 494, 535)
    assert controls(grid(16_385)) == (525, 477, 319)
    assert controls(layers()) == (42, 18, 5239)
    print("CPU seconds", process_time() - start)
