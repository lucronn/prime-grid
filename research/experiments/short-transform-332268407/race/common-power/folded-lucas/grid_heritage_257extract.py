"""Check a three-bit primality decision from two positive quadratic counts."""
from collections import Counter
from math import gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_heritage_257pool import A, D, SIZE, TRIAL
from grid_heritage_maskcheck import lift, prepare, solutions
from grid_strip_holdout import small_primes

WIDE = prod(small_primes(47))


def coordinates(n, forms):
    """Count the two sets of positive points without knowing the prime divisors."""
    for root in (1, D-1):
        for x in range(root, isqrt(n)+1, D):
            square = (n-x*x)//D
            y = isqrt(square)
            if y and y*y == square:
                yield x, y
    for solution in solutions(n, forms):
        yield lift(n, solution)


def allowed(g, half):
    """Check for powers in the gcd by direct enumeration on small controls."""
    base = 2
    while base**half <= g:
        if g % (base**half) == 0:
            return False
        base += 1
    return True


def check(s, forms):
    n = 1+D*s*s
    assert s % 2 == 0 and s % 3 != 0 and gcd(n, A) == 1
    points = list(coordinates(n, forms))
    assert len(points) == len(set(points))
    assert all(x*x+D*y*y in (n, A*n) for x, y in points)
    common = [gcd(x, y) for x, y in points]
    assert all(n % (d*d) == 0 for d in common)
    count = len(points)
    small = sum(allowed(g, 2) for g in common)
    grid = sum(allowed(g, 6) for g in common)
    wide = sum(allowed(g, 26) for g in common)
    prime = bool(fmpz(n).is_prime())
    assert (small % 6 == 1) == (grid % 2310 == 1) == (wide % WIDE == 1) == prime
    return count, small, grid, wide, prime


def controls():
    forms = prepare()
    inputs = [s for s in range(2, 1025, 2) if s % 3 and gcd(1+D*s*s, A) == 1]
    start = process_time()
    rows = [check(s, forms) for s in inputs]
    elapsed = process_time()-start
    print("Natural small cases, primes, CPU seconds", len(rows), sum(p for *_, p in rows), elapsed)
    for modulus in (2, 6, 2310, WIDE):
        print("Uncorrected modulus, false passes", modulus,
              sum(t % modulus == 1 and not prime for t, *_, prime in rows))
    print("Changed counts", sum(t != c for t, c, *_ in rows))
    assert check(306_280, forms) == (2, 2, 2, 2, False)
    n = 1+D*40_798**2
    assert n == 5**6*8_184_538_709 and fmpz(8_184_538_709).is_prime()
    assert check(40_798, forms) == (7, 4, 7, 7, False)
    print("Checked the principal semiprime and the sixth power example")


def divisor_sweep(limit=100_000):
    """Check the cap by counting Kth-power-free divisors, independently of forms."""
    totals = Counter()
    ordinary = [0]*(limit+1)
    small = [0]*(limit+1)
    grid = [0]*(limit+1)
    for d in range(1, limit+1):
        short = allowed(d, 4)
        long = allowed(d, 12)
        for n in range(d, limit+1, d):
            ordinary[n] += 1
            small[n] += short
            grid[n] += long
    for n in range(2, limit+1):
        prime = bool(fmpz(n).is_prime())
        assert (small[n] % 12 == 2) == (grid[n] % 4620 == 2) == prime
        totals["cases"] += 1
        totals["primes"] += prime
        totals["ordinary_mod_4_false"] += ordinary[n] % 4 == 2 and not prime
        totals["ordinary_mod_12_false"] += ordinary[n] % 12 == 2 and not prime
        totals["ordinary_mod_4620_false"] += ordinary[n] % 4620 == 2 and not prime
    print("Independent divisor sweep", dict(totals))
    assert totals["cases"] == 99_999 and totals["primes"] == 9592


def raw_counterexample():
    """Check a prize-size false positive symbolically using supplied primes."""
    p, q, e = 1_000_000_007, 2_147_483_647, 10_716_090
    assert fmpz(p).is_prime() and fmpz(q).is_prime() and p != q
    digits = (arb(p).log()+e*arb(q).log())/arb(10).log()
    assert 100_001_809 < digits < 100_001_810
    assert 2*(e+1) % 4620 == 2 and 2*min(e+1, 12) % 4620 != 2
    print("False raw pass p*q^e, digits", p, q, e, 100_001_810)


def flat_control():
    """A full reduced wheel, counting every pair a<=b with a*b in range."""
    wheel, step, length = 2310, 13, 12
    offsets = [c for c in range(wheel) if gcd(1+step*c, wheel) == 1]
    labels = np.array([1+step*(c+wheel*d) for c in offsets for d in range(1, length+1)])
    top = int(labels.max())
    start = process_time()
    tau = np.zeros(top+1, dtype=np.int32)
    for a in range(1, isqrt(top)+1):
        tau[a*a] += 1
        tau[a*(a+1)::a] += 2
    scores = tau[labels]
    elapsed = process_time()-start
    start = process_time()
    prime = np.fromiter((bool(fmpz(int(n)).is_prime()) for n in labels), dtype=bool)
    direct = process_time()-start
    assert len(labels) == 5760
    assert np.array_equal(scores % 12 == 2, prime)
    assert np.array_equal(scores % 4620 == 2, prime)
    print("Reduced flat positions, primes, CPU seconds for counts and FLINT",
          len(labels), int(prime.sum()), elapsed, direct)


def fresh_draw():
    """Charge even unused proposals on the independently studied primorial grid."""
    from grid_reciprocal_flat import HEIGHT, MIN_W, SMALL_Y, T, TRIALS, campaign

    prefix, _ = campaign()
    for k in (4, 12, 52):
        tail = 1/((k-1)*arb(SMALL_Y)**(k-1))
        rounding = arb(2)**((HEIGHT+k-1)//k-MIN_W)
        loss = TRIALS*T*(tail+rounding)
        assert prefix-loss > arb("0.5000346186")
        print("Cap, all-proposal loss upper, lower success",
              k, loss.upper().str(12), (prefix-loss).lower().str(14))


def ranges():
    for k, p in ((4, 3), (6, 5), (12, 11), (32, 31), (52, 47)):
        modulus = prod(small_primes(p))
        assert k >= 4 and k % 2 == 0
        # In the product before division, every local contribution >=3
        # is either a multiple of four or shares an odd prime with the modulus.
        assert all(t % 4 == 0 or gcd(t, modulus//2) > 1 for t in range(3, k+1))
        assert gcd(k, modulus) > 1
        # Worst allowed index for the Möbius correction. Round upward.
        bits = (332_192_870+k-1)//k
        rate = 2*arb(SIZE)*TRIAL/((TRIAL-1)*(k-1)*arb(TRIAL)**(k-1))
        print("Cap, modulus, storage bits, max index bits, modeled error bound",
              k, modulus, (modulus-1).bit_length(), bits, rate.upper().str(12))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    ranges()
    controls()
    divisor_sweep()
    raw_counterexample()
    flat_control()
    fresh_draw()
