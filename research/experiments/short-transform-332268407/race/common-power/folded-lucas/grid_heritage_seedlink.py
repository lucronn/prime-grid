"""Center a common Proth seed on a row of odd quotients and check every small prime."""
from argparse import ArgumentParser
from hashlib import sha256
from math import gcd, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import invert, iroot, isqrt, jacobi, mpz, powmod, primorial

from grid_heritage_compact import COUNT, DIGITS
from grid_strip_holdout import small_primes


def odd_primorial(n):
    return primorial(n)//2


def wheel(last, first, bound):
    # Every p up to first has one more copy than the largest possible v_p(d).
    # From first to last the first power already occurs in the long primorial.
    assert first**2 > last and first <= last <= bound
    extra = odd_primorial(first)
    for exponent in range(2, last.bit_length()):
        extra *= odd_primorial(iroot(last, exponent)[0])
    return extra*odd_primorial(bound)


def seed_at(last, offset):
    p = odd_primorial(last)
    a = ((isqrt(4*p)+1) | 1)+2*offset
    return a*a-4*p


def largest_multiplier(base, seed, last, limit):
    # base can be supplied modulo seed.
    residue = -last*invert(2*base, seed) % seed
    if residue % 2 == 0:
        residue += seed
    return limit-(limit-residue) % (2*seed)


def product_tree(primes):
    leaves = [prod(primes[i:i+32], start=mpz(1)) for i in range(0, len(primes), 32)]
    levels = [leaves]
    while len(levels[-1]) > 1:
        prev = levels[-1]
        levels.append([a*b for a, b in zip(prev[::2], prev[1::2])] +
                      ([prev[-1]] if len(prev) % 2 else []))
    return levels


def exceptions(last, primes, tree, residue):
    """Every remaining bad d occurs as d=p*m with p^2 dividing C+p*m."""
    remainders = [residue]
    for level in reversed(tree[:-1]):
        remainders = [remainders[i//2] % (sub*sub) for i, sub in enumerate(level)]
    hits = []
    for i, p in enumerate(primes):
        value = remainders[i//32] % (p*p)
        other, r = divmod(-int(value), p)
        assert r == 0
        other %= p
        if other % 2 and p*other <= last:
            hits.append((p, other))
    return hits


def reduced():
    rows = primes_found = failed = 0
    for last, first, bound in ((15, 5, 31), (31, 7, 47), (63, 11, 79)):
        divisors = list(range(1, last+1, 2))
        wheel_value = wheel(last, first, bound)
        candidates = [p for p in small_primes(last) if p > first]
        tree = product_tree(candidates)
        modulus = prod(candidates)**2
        primorial_bound = int(primorial(bound))
        offset = next(i for i in range(1000) if gcd(seed_at(last, i), primorial_bound) == 1)
        seed = seed_at(last, offset)
        for h in range(192, 208):
            base = wheel_value << h
            u = largest_multiplier(base, seed, last, (1 << h)//wheel_value)
            while True:
                c = int(u*base)
                assert 0 < c < 1 << (2*h) and (2*c+last) % seed == 0
                labels = [1+c//d for d in divisors]
                bad = exceptions(last, candidates, tree, c % modulus)
                assert {p*m for p, m in bad} == {
                    d for d, n in zip(divisors, labels) if gcd(n, primorial_bound) > 1}
                if not bad:
                    break
                failed += 1
                u -= 2*seed
            assert all(jacobi(seed, n) == -1 for n in labels)
            prime = [n for n in labels if fmpz(n).is_prime()]
            product = prod(labels)
            assert product == lcm(*labels)
            result = gcd(powmod(seed, c//2, product)+1, product)
            assert result == prod(prime)
            rows += 1
            primes_found += len(prime)
    assert (rows, failed, primes_found) == (48, 17, 31)
    print("Reduced rows, labels, rejected rows, proved primes", rows, 16*(8+16+32),
          failed, primes_found)


def full():
    last, first, bound = 2*COUNT-1, 950_000, 109_000_000
    h = 166_096_417
    bits = 2*h-1
    seed = seed_at(last, 12)
    assert seed % 8 == 5 and seed.bit_length() == 7_383_161
    primes = [p for p in small_primes(last) if p > first]
    assert len(primes) == 604_554
    # Union bound for the first 2^32 successive multipliers.
    horizon = 1 << 32
    forbidden = sum(((last//p+1)//2)*((horizon+p-1)//p) for p in primes)
    assert 1000*forbidden < 347*horizon
    tree = product_tree(primes)
    modulus = tree[-1][0]**2
    print("Seed bits, large wheel primes, forbidden at most", seed.bit_length(), len(primes), forbidden)
    odd = wheel(last, first, bound)
    limit = ((mpz(1) << (bits-h))-1)//odd
    assert limit > 2**40*seed
    # One reduction suffices for the inverse and all p^2 tests.
    reduced_base = (odd << h) % (modulus*seed)
    u = largest_multiplier(reduced_base % seed, seed, last, limit)
    assert u % 2 == 1
    print("Wheel bits, multiplier bits", odd.bit_length(), u.bit_length())
    for attempt in range(horizon):
        hits = exceptions(last, primes, tree, reduced_base*u % modulus)
        if not hits:
            break
        print("Rejected row", attempt, hits[:5])
        u -= 2*seed
    else:
        raise AssertionError("no eligible row")
    c_odd = u*odd
    assert c_odd % 2 and c_odd.bit_length() == bits-h
    assert c_odd >> (bits-h-3) == 7
    assert (2*(reduced_base % seed)*(u % seed) + last) % seed == 0
    digest = sha256(c_odd.to_bytes((c_odd.bit_length()+7)//8, "little")).hexdigest()
    assert attempt == 0 and digest == "bb2848b9461d3e992581bcd927a31a352bba4e045a143e61d02bf9f03cb858ed"
    print("Row offset, odd part SHA-256", attempt, digest)
    lg = arb(2).log()
    target = DIGITS*arb(10).log() + arb(last).log()
    assert (bits-1)*lg < target < (bits-3)*lg + arb(7).log()
    assert bits*lg < (DIGITS+8)*arb(10).log()
    for length in [DIGITS*arb(10).log(), bits*lg]:
        probability = arb.const_euler().exp()*arb(bound).log()/length
        median = int((-lg/(1-probability).log()).ceil().unique_fmpz())
        print("Modeled median and chance", median, (1-(1-probability)**COUNT).str(15))
    writes = 4_842_023 * (bits-1) * (DIGITS*arb(10).log()/lg)
    print("Dense writes, 365-day years", (writes/(8*320*10**9*365*86400)).str(12))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 160
    ctx.threads = 1
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="also build and verify the 100M-digit row")
    args = parser.parse_args()
    start = process_time()
    reduced()
    if args.full:
        full()
    print("CPU seconds", process_time()-start)
