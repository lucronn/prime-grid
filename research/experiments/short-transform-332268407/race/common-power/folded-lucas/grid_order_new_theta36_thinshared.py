"""Full and degree-weighted cubic characters on the thin prime grid."""
from itertools import combinations
from math import gcd, isqrt, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_order_new_theta36_thinpair import steps, wheel
from grid_strip_holdout import small_primes


def depth():
    e = 104_318_760
    r = wheel(1 << 20)
    c = prod(steps(35))**2
    log_three = arb(3).log()
    high = (arb(12).log()+2*(e*log_three+arb(r).log()+arb(c).log())
            +arb(2)**-100)
    k = int((high/(3*log_three)).ceil().unique_fmpz())
    assert 2*k <= 2*e+1 and high < 3*k*log_three
    print("Full depth and log2 extension degree", k,
          ((k-1)*log_three/arb(2).log()).str(16))


def local(p, t, k):
    """Enumerate all conjugate symbols at this one small split prime."""
    assert p % 3 == 1 and (1+3*t*t) % p == 0
    root = (3*t-1)*pow(2, -1, p) % p
    assert (root*root+root+1) % p == 0
    units = [1, root, root*root % p]
    modulus = 3**k
    f, current = 1, p % modulus
    while current != 1:
        current = current*p % modulus
        f += 1
    count = (modulus//3)//f
    assert 3*count == gcd(p-1, modulus)
    exponent = (pow(p, f, modulus*(p-1))-1)//modulus
    common = pow(5, exponent, p)
    total = 1
    for j in range(count):
        total = total*pow(common, 1+3*j, p) % p
    symbol = units.index(total)
    assert total == pow(5, (p-1)//3, p)
    return symbol, symbol*f % 3, count


def generated_batches(e, k):
    q = 3**e
    multipliers = [1, 7, 11, 13, 17, 19, 23]
    labels = [1+12*(q*b)**2 for b in multipliers]
    assert max(labels) < 3**(4*e)
    assert max(labels) < 3**(2*k) or (2*k <= 2*e+1 and max(labels) < 3**(3*k))
    oriented = [2*q*b for b in multipliers]
    oriented = [t if t % 5 in (1, 3) else -t for t in oriented]
    # Trial sieve only these seven reduced labels, recording symbol contributions.
    residues = labels.copy()
    ordinary = [0]*len(labels)
    weighted = [0]*len(labels)
    terms = 0

    def add(i, p):
        nonlocal terms
        a, b, count = local(p, oriented[i], k)
        ordinary[i] = (ordinary[i]+a) % 3
        weighted[i] = (weighted[i]+b) % 3
        terms += count

    for p in small_primes(isqrt(max(labels))):
        if p % 3 != 1:
            continue
        for i in range(len(labels)):
            while residues[i] % p == 0:
                add(i, p)
                residues[i] //= p
    for i, p in enumerate(residues):
        if p > 1:
            add(i, p)
    truths = [int(fmpz(n).is_prime()) for n in labels]
    assert ordinary == [1]*len(labels) and weighted == truths
    exp = 4*q*q*lcm(*multipliers)**2
    for size in range(1, len(labels)+1):
        for chosen in combinations(range(len(labels)), size):
            modulus = prod(labels[i] for i in chosen)
            power = pow(5, exp, modulus)
            result = gcd(modulus, power*power+power+1)
            assert result == prod(labels[i] for i in chosen if truths[i])
            assert sum(weighted[i] for i in chosen) % 3 == sum(truths[i] for i in chosen) % 3
    print("e, k, norm symbols, unweighted, weighted, prime labels",
          e, k, terms, ordinary, weighted, [n for n, valid in zip(labels, truths) if valid])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    start = process_time()
    depth()
    for e in (4, 5, 6, 8):
        generated_batches(e, 8 if e == 8 else 2*e)
    print("CPU seconds", round(process_time()-start, 3))
