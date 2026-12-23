"""Dense shared-power cost for the 25-factor Bernoulli grid."""
from itertools import chain, combinations
from math import comb, gcd, lcm, prod

from flint import arb, ctx

from grid_subset_round import BITS, COUNT, LIMIT, M, Q, small_primes, wheel


def trial_count():
    ctx.prec = 128
    inverse_density = prod(arb(p)/(p-1) for p in small_primes(LIMIT))
    rate = inverse_density/((M+4*(COUNT*BITS+1))*arb(2).log())
    target = (arb(1)/2).log()/(1-rate).log()
    print("Heuristic probability per survivor and 50% count", rate, target)
    return int(target.ceil().unique_fmpz())


def common_bits():
    primes, owned = wheel()
    fixed = [p for p in primes if all(p not in entry for entry in owned)]
    assert (1+pow(2, M, Q)) % Q == 34968694
    assert all((1+pow(2, M, p)) % p for p in fixed)
    assert len(fixed) == 56
    common = Q*prod(fixed)
    assert common.bit_length() == 457
    return common.bit_length()-1


def loss(d, forced):
    """Log2 upper bound on duplicate factors in one d-dimensional subcube."""
    total = 0
    for a in range(d+1):
        for b in range(d+1-a):
            if a+b == 0:
                continue
            assignments = comb(d, a)*comb(d-a, b)
            total += assignments*((BITS+1)*max(a, b)-forced)
    assert total % 2 == 0
    return total//2


def dense_floor(n, forced):
    minimum = M+(3*COUNT+1)*BITS
    bounds = []
    for d in range(COUNT+1):
        partitions = 1 << (COUNT-d)
        guaranteed = (n+partitions-1)//partitions
        bits = guaranteed*minimum-loss(d, forced)
        bounds.append((bits, d, guaranteed))
    bits, d, guaranteed = max(bounds)
    byte_floor = bits//8+1
    print("Total, dimensions, guaranteed, bytes", n, d, guaranteed, byte_floor)
    print("One read and write per squaring at 320 GB/s in years",
          2*byte_floor*(M-1)/(320*10**9*365*86400))


def check_ratios():
    """Check the divisibility underlying the bound, even with repeated factors."""
    factors = (7, 13, 19, 31)
    labels = [prod(group) for k in range(5) for group in combinations(factors, k)]
    strip = 6
    ratios = prod((a-b)//strip for a in labels for b in labels if a > b and gcd(a, b) == 1)
    assert all((a-b) % strip == 0 for a in labels for b in labels)
    nontrivial = 0
    for power in range(2, 42, 2):
        inputs = [1+(v << power) for v in labels]
        assert gcd(prod(inputs), strip) == 1
        for selected in chain(combinations(inputs, 2), (inputs,)):
            repeated = prod(selected)//lcm(*selected)
            assert ratios % repeated == 0
            nontrivial += repeated > 1
    print("Nontrivial overlap checks", nontrivial)
    assert nontrivial


if __name__ == "__main__":
    ctx.threads = 1
    check_ratios()
    forced = common_bits()
    for count in (trial_count(), 22_300_222):
        dense_floor(count, forced)
