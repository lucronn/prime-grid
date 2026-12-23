"""A capped scalar-prime chain and independent affine draws screened through 150M."""
from math import gcd, isqrt, prod
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_circle_certified import N, discriminant_allows_prime
from grid_order_new_theta36_certfamily import estimate, leaves, odd_powers
from grid_order_new_theta36_reuse import check_distribution
from grid_radial_smooth_pnt import estimates
from grid_strip_holdout import small_primes


TWO = arb(2)
Y = 150_000_000
WIDTHS = (4096, 12_284, 36_849, 110_544, 331_629, 989_000)
PLANS = ((WIDTHS, 79, 33, 580_747_378),
         (WIDTHS+(2_913_974,), 27, 11, 509_757_333))


def wheel_ratio(cutoff=Y):
    # The directed log expansion in grid_reciprocal_flat_bounds.prime_sums,
    # with no need to form the primorial.
    prime_counts = {1 << 24: 1_077_871, 1 << 26: 3_957_809, Y: 8_444_396}
    assert cutoff in prime_counts
    initial = 65_536
    primes = list(small_primes(initial))
    first = arb(prod(primes))/prod(p-1 for p in primes)
    inv = [(p, pow(2, -1, p)) for p in primes if 2 < p <= isqrt(cutoff)]
    block = 1 << 20
    scale = 1 << 63
    total = count = 0
    for start in range(initial+1, cutoff, block):
        stop = min(start+block, cutoff+1)
        flags = np.ones((stop-start+1)//2, dtype=np.bool_)
        for p, inverse in inv:
            flags[-start*inverse % p::p] = False
        values = start+2*np.flatnonzero(flags).astype(np.uint64)
        assert len(values)*(scale//start) < 2**64
        a = np.uint64(scale)//values
        b = a//values
        total += int(a.sum())+int((b//2).sum())+int((b//values//3).sum())
        count += len(values)
    assert count+len(primes) == prime_counts[cutoff]
    low = arb(total)/scale
    high = arb(total+3*count)/scale+arb(1)/(4*initial**3)
    theta = cutoff*(1+arb("0.05")/arb(cutoff).log()**2)
    assert theta < 216_442_000*TWO.log()
    return first*low.exp(), first*high.exp()


def generation(widths, count, repeats, target):
    small = list(small_primes(2048))
    wheel = prod(small)
    ratio = arb(wheel)/prod(p-1 for p in small)
    assert wheel.bit_length() < 3000 and 19*TWO.log() < arb("0.99")*ratio < 15
    child = 0
    loss = 0
    abort = arb(0)
    for b in widths:
        exponent = b-1
        # Relative error in counting the small-wheel progression.
        assert b-child-1 > 4000 and ratio*wheel*TWO**(child-exponent) < TWO**-100
        assert 1-96/(840*exponent*TWO.log()) > arb("0.999")
        if child:
            assert 3*(child-1) >= b and 100*child < 35*exponent
            assert 2*(child-1)*24 <= 19*exponent
            assert exponent <= 24*(child-1) <= 11*exponent
            ell = 2+(exponent+2)*TWO.log()
            error = (TWO**(loss+5+12+2-exponent//24)*ell**6
                     +32*TWO**(-arb("0.65")*exponent)*exponent*TWO.log())
            assert error < TWO**-300
            abort += error*TWO**100
        assert arb("0.998")*(1-TWO**(-4095))/(1+TWO**-100) > arb("0.99")
        abort += (-arb(38)).exp()
        # At most two possible children, 2b proposals, each mass < 2^(child+6-b).
        loss += b.bit_length()+8
        print("Seed width, cumulative point-mass loss", b, loss)
        child = b
    assert count*abort < TWO**-42
    assert loss < 200
    b = widths[-1]
    check_distribution(b, count+repeats, count, b-220, TWO**(loss-b))
    certificate = estimate(b, count)
    assert certificate == target
    assert (count+repeats)*b+216_442_000+1000 < N
    # Charge 2b products per candidate at linked levels, 2b attempts.
    bits = 4*count*sum(w**3 for w in widths[1:])
    print("Abort upper, base cap, linked cap, linked product-bit sum, final products",
          (count*abort).str(12), 2*count*widths[0], 2*count*sum(widths[1:]),
          bits, certificate)
    return bits


def thresholds():
    weighted = [generation(*plan) for plan in PLANS]
    estimates()
    lo, hi = wheel_ratio()
    assert (1-TWO**-100)*(1-TWO**-59)*N/(N+2) > 1-TWO**-26
    assert 3*TWO**-143+2*TWO**(44-160) < TWO**-60
    assert (1+TWO**-492)*(1+TWO**-60)/(1-TWO**-100) < 1+TWO**-58
    lower = lo*(1-TWO**-26)/(N*TWO.log())
    upper = hi*(1+TWO**-58)/(N*TWO.log())
    draws = int((-TWO.log()/(1-lower).log()).ceil().unique_fmpz())
    hit = 1-(1-lower)**draws-TWO**-41
    miss = 1-(1-upper)**(draws-1)+TWO**-41
    print("Wheel bounds, necessary and sufficient draws, before upper, after lower",
          lo.str(15), hi.str(15), draws, miss.str(18), hit.str(18))
    assert miss < arb("0.5") < hit
    assert draws < 2**23
    # The conditional fixed-base error proof from grid_sphere_liftorder.
    assert 256*(TWO**(arb(576)/128)-1) < 8000*TWO.log()
    k = N-max((count+repeats)*widths[-1] for widths, count, repeats, _ in PLANS)
    half = (N+44)//2
    harmonic = 1+half*TWO.log()
    shared = 79*(harmonic+TWO**(half-k))*TWO**(1-WIDTHS[-1])
    ordinary = harmonic*TWO**-512+TWO**(576+8000-(1 << 15))+TWO**(half-k)
    outside = TWO**(64+2*(1 << 22)-k)
    assert 35*draws*(shared+ordinary+outside) < TWO**-450
    print("Seed cap / top bit-products",
          *[(arb(v)/(draws*N**2)).str(12) for v in weighted])


def accepted(bits, child, wheel):
    return [n for n in range(1+child*(((1 << (bits-1))-2)//child+1), 1 << bits, child)
            if gcd(n, wheel) == 1]


def linked(n, child, base):
    x = pow(base, (n-1)//child, n)
    return (pow(x, child, n) == 1 and gcd(x-1, n) == 1
            and discriminant_allows_prime((n-1)//child, child))


def prove(n, primes, repeats, base):
    h = prod(primes)
    q = h*prod(primes[:repeats])
    assert (n-1)%q == 0 and n < q**3
    x = odd_powers(base, [(n-1)//h], n, 9)[0]
    terms = list(leaves(x, primes, n, max(p.bit_length() for p in primes)))
    assert terms == [pow(base, (n-1)//p, n) for p in primes]
    return (pow(terms[0], primes[0], n) == 1 and gcd(n, prod(t-1 for t in terms)) == 1
            and discriminant_allows_prime((n-1)//q, q))


def reduced():
    rng = Random(1_504_779)
    wheel = prod(small_primes(19))
    chains = [n for n in accepted(6, 1, wheel) if fmpz(n).is_prime()]
    links = 0
    factors = []
    for _ in range(16):
        child = rng.choice(chains)
        pool = accepted(15, child, wheel)
        for n in pool:
            assert n < child**3
            base = rng.randrange(1, n)
            direct = bool(fmpz(n).is_prime()) and pow(base, (n-1)//child, n) != 1
            assert linked(n, child, base) == direct
            links += 1
        for _ in range(30):
            n = rng.choice(pool)
            if linked(n, child, rng.randrange(1, n)):
                factors.append(n)
                break
    assert len(factors) == 16 and len(set(factors)) == 16
    live = candidates = proofs = 0
    for start in range(0, 16, 4):
        primes = factors[start:start+4]
        q = prod(primes)*prod(primes[:2])
        k = ((1 << 250)+q-1)//q
        for _ in range(1024):
            while True:
                n = 1+q*rng.randrange(k, 2*k)
                if gcd(n, wheel) == 1:
                    break
            candidates += 1
            hit = bool(fmpz(n).is_prime())
            euler = pow(2, (n-1)//2, n) == (-1 if n%8 in (3, 5) else 1) % n
            assert euler or not hit
            live += euler
            base = rng.randrange(1, n)
            passed = prove(n, primes, 2, base)
            assert passed == (hit and all(pow(base, (n-1)//p, n) != 1 for p in primes))
            proofs += passed
    print("Reduced links checked, screened candidates, Euler passes, proofs",
          links, candidates, live, proofs)


if __name__ == "__main__":
    ctx.prec = 192
    ctx.threads = 1
    start_time = process_time()
    thresholds()
    reduced()
    print("CPU seconds", process_time()-start_time)
