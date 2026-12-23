"""Repeated factors in the affine step and the final order certificate."""
from collections import Counter
from math import comb, gcd, prod
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from grid_circle_certified import FACTORS, N, discriminant_allows_prime
from grid_radial_crowd import LAST, SEED
from grid_radial_order_tree import (
    HEIGHT, child_sizes, choose_bits, complements, power_budget, powers, schedule,
)
from grid_radial_seed import LEVELS, LOW, generate, progressions, proves
from grid_strip_holdout import small_primes


TWO = arb(2)
EXTENSIONS = ((1408, 8192), (4096, 32768))
# Width, factors counting repetitions, independent draws, inclusion bits.
PLANS = ((512, 216697, 178500, 436),
         (1408, 78701, 59300, 1312),
         (4096, 27041, 19520, 3980))


def seed_masses():
    """Upper bounds before abort, using the full capped-chain recurrence."""
    roots = [p for p in small_primes(1023) if p >= 813 and SEED % (p-1) == 0]
    seeds = [p for _, _, row in progressions(roots, LOW, LAST)
             for p in row if fmpz(p).is_prime()]
    assert len(seeds) == len(set(seeds)) == 573
    assert all(p.bit_length() == 29 for p in seeds)
    mass = arb(1)/len(seeds)
    child_bits = 29
    masses = {}
    for bits, cap in LEVELS + EXTENSIONS:
        assert bits <= 3*(child_bits-1)
        length = 2**(bits-child_bits-2)-1
        log_low = (bits-1)*TWO.log()
        assert log_low > arb(8*10**9).log()
        assert 1-96/(840*log_low) > arb("0.99")
        pool = arb("0.99")*TWO**(bits-1)/(bits*TWO.log())
        assert 1/pool < 2*bits*TWO**(-bits)
        mass = 2*cap*mass/length + 2*bits*TWO**(-bits)
        masses[bits] = mass
        child_bits = bits
    return seeds, masses


def check_extensions(seeds):
    """Check two linked factors at known offsets without replaying the search."""
    rng = Random(7319)
    child = generate(seeds, rng, Counter())[-1][0]
    for (bits, cap), offset in zip(EXTENSIONS, (1121, 2457), strict=True):
        step = 2*child
        first = ((1 << (bits-1))-2)//step+1
        last = ((1 << bits)-2)//step
        start = rng.randrange(first, last+1)
        assert offset < min(cap, last-start+1)
        n = 1+step*(start+offset)
        assert n.bit_length() == bits and proves(n, child)
        assert pow(2, n-1, n) == 1 and gcd(pow(2, (n-1)//child, n)-1, n) == 1
        child = n
    print("Linked extension controls", 1408, 4096)


def check_distribution(bits, total, draws, inclusion, mass):
    """Weight each dyadic box by the minimum number of distinct draws it needs."""
    repeats = total-draws
    assert 0 <= repeats <= draws and 0 < inclusion < bits
    assert draws*mass < TWO**-inclusion
    duplicates = comb(draws, 2)*mass
    assert duplicates < TWO**-420
    assert 3*(bits-1)*total > HEIGHT == N+44
    assert 2*draws/(TWO**(bits-1)-1) < TWO**-492
    top = total*bits
    assert top < 2**27 and N-top-26 >= 221243920
    assert bits-1 > 60 and 2+(HEIGHT+2)*TWO.log() < TWO**28
    # The three positive conductor powers have slope >= 1 > inclusion/bits.
    # Their largest upper bound occurs at j=top. The constant uses one draw.
    scale = top+61
    cutoff = arb(399)/2000
    v = N-2000
    charge = inclusion*draws
    exponents = (arb("2.5")*scale-charge+(2*cutoff-1)*v,
                 -arb(inclusion),
                 scale-charge-cutoff*v/2,
                 2*scale-charge-arb(v)/2)
    boxes = 2**(27+6+1)
    mean = TWO**180*boxes*sum(TWO**e for e in exponents)
    mean += TWO**(top+60+28-v)
    assert mean < TWO**-221
    depth_loss = mean*TWO**160
    shifted_loss = 2001*mean*TWO**120
    witness = draws*TWO**(1-bits)
    assert depth_loss+shifted_loss+duplicates+witness < TWO**-60
    assert 6*TWO**(55-143)+2*TWO**(44+55-160) < TWO**-59
    assert 4*TWO**-120+12*TWO**-128 < TWO**-115
    print("Width, log2 inclusion and log2 mean", bits,
          ((draws*mass).log()/TWO.log()).str(12), (mean.log()/TWO.log()).str(12))
    print("Four weighted log2 bounds", *(x.str(14) for x in exponents))


def check_wheel():
    """BMOR at the smallest shifted argument and fixed-stride sieve remainder."""
    wheel = 4*prod(FACTORS)
    assert 10**5 < wheel < 2**26 and wheel*2**25 < 2**60
    log_x = (N-2000)*TWO.log()
    modulus = arb(wheel)
    r = arb("9.645908801")
    assert log_x > 500*arb(10).log() and log_x > 4*r*modulus.log()**2
    t = (log_x/r).sqrt()
    ordinary = arb("1.4579")*wheel*t*(-t).exp()
    powers_error = arb("1.001")*wheel*(-log_x/2).exp()
    exceptional = arb("1.012")*(-40*log_x/(modulus.sqrt()*modulus.log()**2)).exp()
    assert ordinary+powers_error+exceptional < TWO**-128
    zbits = 110_620_000
    assert (1+zbits*TWO.log())**2*TWO**(2*zbits-221243920) < TWO**-3800


def product_budget(bits, draws):
    """Sum the four-way schedule by node count at each level."""
    squares, multiplies = power_budget([HEIGHT-(bits-1)*draws], 6)
    last_squares, last_multiplies = power_budget([bits], 6)
    squares += last_squares
    multiplies += last_multiplies+draws-1
    nodes = Counter({draws: 1})
    while nodes:
        following = Counter()
        for size, count in nodes.items():
            sizes = child_sizes(size, 4)
            widths = [bits*(size-child) for child in sizes]
            sq, mul = power_budget(widths, choose_bits(widths, 6))
            squares += count*sq
            multiplies += count*mul
            for child in sizes:
                if child > 1:
                    following[child] += count
        nodes = following
    return squares, multiplies


def certificate(n, factors, repeats, base):
    """Check an exact prime certificate with the first repeats factors squared."""
    if not 1 <= base < n or not factors or not 0 <= repeats <= len(factors):
        return False
    if len(set(factors)) != len(factors):
        return False
    if not all(p >= 2 and fmpz(p).is_prime() for p in factors):
        return False
    radical = prod(factors)
    q = radical*prod(factors[:repeats])
    k, remainder = divmod(n-1, q)
    if remainder or n >= q**3 or not discriminant_allows_prime(k, q):
        return False
    start = powers(base, [(n-1)//radical], n, 6)[0]
    leaves = complements(start, factors, n, 4, 6)
    first = next(leaves)
    if powers(first, [factors[0]], n, 6)[0] != 1:
        return False
    combined = first-1
    for value in leaves:
        combined = combined*(value-1) % n
    return gcd(n, combined) == 1


def direct_order(n, factors, base):
    """Check every complementary exponent separately, without a tree."""
    return (pow(base, n-1, n) == 1 and
            all(gcd(pow(base, (n-1)//p, n)-1, n) == 1 for p in factors))


def small_checks():
    rng = Random(74612)
    counts = Counter()
    for primes, repeats in (((5, 7), 1), ((5, 7, 11), 2),
                            ((13, 17, 23, 31, 43), 2), ((13, 17, 23, 31, 43), 4)):
        radical = prod(primes)
        q = radical*prod(primes[:repeats])
        for _ in range(512):
            k = 2*rng.randrange(1, (q*q-1)//2)
            n = 1+k*q
            base = rng.randrange(1, n)
            leaves = complements(pow(base, (n-1)//radical, n), primes, n, 4, 6)
            assert list(leaves) == [pow(base, (n-1)//p, n) for p in primes]
            proof = certificate(n, primes, repeats, base)
            prime = bool(fmpz(n).is_prime())
            assert proof == (prime and direct_order(n, primes, base))
            counts["primes" if prime else "composites"] += 1
            counts["proofs"] += proof
    print("Reduced controls", dict(counts))

    # This composite has a valid order witness at both of its prime divisors.
    n, q, base = 701*3851, 175, 470387
    assert n < q**3 and direct_order(n, (5, 7), base)
    assert not discriminant_allows_prime((n-1)//q, q)
    assert not certificate(n, (5, 7), 1, base)
    assert certificate(6301, (5, 7), 1, 2)
    assert not certificate(6301, (5, 7), 1, 1)
    assert not certificate(6301, (5, 5, 7), 0, 2)
    assert not certificate(6301, (25, 7), 0, 2)
    assert not certificate(6301, (-5, 7), 1, 2)
    assert not certificate(6301, (5, 7), 2, 2)


def timing():
    """Compare two complete verifiers on one reduced repeated-step prime."""
    factors = (257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317)
    repeats = 4
    radical = prod(factors)
    q = radical*prod(factors[:repeats])
    k = 24*(q*q//72+506)+12
    n = 1+k*q
    assert n % 24 == 13 and radical**3 < n < q**3 and fmpz(n).is_prime()

    def direct():
        assert all(fmpz(p).is_prime() for p in factors)
        assert len(set(factors)) == len(factors)
        step = prod(factors)*prod(factors[:repeats])
        quotient, rem = divmod(n-1, step)
        return (not rem and n < step**3 and discriminant_allows_prime(quotient, step)
                and direct_order(n, factors, 2))

    methods = (direct, lambda: certificate(n, factors, repeats, 2))
    times = [[], []]
    for run in range(9):
        for index in (run % 2, 1-run % 2):
            start = process_time()
            assert methods[index]()
            times[index].append(1000*(process_time()-start))
    print("Timing bits and median CPU ms, direct and tree", n.bit_length(),
          *(round(median(group), 4) for group in times))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    start = process_time()
    seeds, masses = seed_masses()
    check_extensions(seeds)
    check_wheel()
    baseline = product_budget(512, 216697)
    assert baseline == schedule(4, 6)[:2] and sum(baseline) == 1510882765
    for bits, total, draws, inclusion in PLANS:
        check_distribution(bits, total, draws, inclusion, masses[bits])
        full = sum(product_budget(bits, total))
        squares, multiplies = product_budget(bits, draws)
        assert squares+multiplies < full
        print("Width, squarefree total, repeated squares, multiplies, total",
              bits, full, squares, multiplies, squares+multiplies)
    small_checks()
    timing()
    print("CPU seconds", round(process_time()-start, 3))
