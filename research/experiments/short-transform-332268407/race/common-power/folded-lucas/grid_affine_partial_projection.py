"""Degree-16 images of a primitive order-256 root and their local quotients."""
from bisect import bisect_right
from itertools import accumulate, combinations
from math import gcd, isqrt
from time import process_time

from flint import arb, ctx, fmpz

from grid_affine_depth import BITS, LEAVES, N, TWO
from grid_affine_projection_sum import sieve
from grid_affine_root_mass import DEGREE, DIVISOR_BITS, FAILURE, WHEEL, mass_bound
from grid_strip_holdout import small_primes


def kernel(generator, order):
    return frozenset(pow(generator, i, 256) for i in range(order))


KERNELS = {
    "power": kernel(5**8, 8),
    "difference": kernel(-5**8, 8),
    "sum": kernel(5**16, 4) | frozenset(-x % 256 for x in kernel(5**16, 4)),
}


def projections(x, n):
    z = pow(x, 4, n)
    inverse = pow(z, -1, n)
    return {"power": z*z % n, "difference": (z-inverse) % n, "sum": (z+inverse) % n}


def quotient_roots(n, name):
    if name == "power":
        return {t for t in range(n) if pow(t, 16, n) == n-1}
    roots = set()
    for t in range(n):
        v = (t*t + (2 if name == "difference" else -2)) % n
        for _ in range(3):
            v = (v*v-2) % n
        if not v:
            roots.add(t)
    return roots


def controls():
    possible = [x for x in range(3, 256, 2) if pow(x, 8, 256) == 1]
    groups = set()
    for others in combinations(possible, 7):
        group = frozenset((1, *others))
        if all(x*y % 256 in group for x in group for y in group):
            groups.add(group)
    assert groups == set(KERNELS.values())
    for name, group in KERNELS.items():
        print(name, sorted(group))

    checks = 0
    for p in small_primes(1541):
        if p == 2:
            continue
        for n in (p, p*p) if p in (31, 97, 127, 257) else (p,):
            original = [x for x in range(n) if pow(x, 128, n) == n-1]
            assert len(original) == 128*(p % 256 == 1)
            for name, group in KERNELS.items():
                roots = quotient_roots(n, name)
                image = {projections(x, n)[name] for x in original}
                assert len(roots) == 16*(p % 256 in group)
                assert image == (roots if original else set())
                checks += 1
    print("Prime and prime-power quotient checks", checks)


def bounds():
    # One distinct coordinate per pair gives a Galois-invariant discriminant.
    collision_bits = 16*15*(N+10)
    assert collision_bits < 2**37
    k_bits = N-BITS*LEAVES-WHEEL.bit_length()
    assert (1-TWO**-115)/((N+2)*TWO.log()) > TWO**-30
    assert collision_bits*TWO**(DIVISOR_BITS-k_bits+30) < TWO**-26
    assert DEGREE*LEAVES*BITS*TWO.log()*TWO**(1-BITS) < TWO**-470
    print("Trial bits, collision bound in bits, mass, chance in 14, draws needed")
    for trial in (22, 76):
        for exceptional in (0, collision_bits):
            if exceptional:
                bits = max(40, trial)
                low = bits*TWO.log()
                high = DIVISOR_BITS*TWO.log()
                theta = arb(DEGREE)/840*((high/low).log()+2/low)
                lost = 16*exceptional*TWO.log()*TWO**-bits
                correction = 16**2*(low+1)*TWO**-bits
                constant = low+theta+lost+correction+TWO**-470
                assert high > constant
                mass = (1-TWO**-25)*(high+constant)/(2*constant)
            else:
                mass = mass_bound(trial, DEGREE)
            miss = 1-1/mass
            count = int((TWO.log()/(-miss.log())).ceil().unique_fmpz())
            assert 1-miss**(count-1)+FAILURE < arb("0.5")
            assert 1-miss**count > arb("0.5")
            print(trial, exceptional, mass.str(13), (1-miss**14+FAILURE).str(10), count)


def coarse_sieve(first, step, count, group, primes):
    keep = bytearray([1])*count
    for p in primes:
        if p % 256 in group:
            continue
        if step % p == 0:
            if first % p == 0:
                return bytearray(count)
            continue
        index = -first*pow(step, -1, p) % p
        if index < count:
            keep[index::p] = bytes(1+(count-1-index)//p)
    return keep


def lift(first, step, coarse, group):
    """Count unordered unitary pairs and test the image on the same sweep."""
    count = len(coarse)
    top = first+step*(count-1)
    fine = coarse.copy()
    pairs = [0]*count
    for residue in group:
        for m in range(residue, isqrt(top)+1, 256):
            common = gcd(step, m)
            if first % common:
                continue
            period = m // common
            index = -(first // common) * pow(step // common, -1, period) % period
            for i in range(index, count, period):
                if not coarse[i]:
                    continue
                n = first+step*i
                if m*m > n:
                    continue
                if residue != 1:
                    fine[i] = 0
                if gcd(m, n//m) == 1:
                    pairs[i] += 1
    assert all(v and v & (v-1) == 0 for v, keep in zip(pairs, coarse) if keep)
    return fine, [v**4 for v in pairs]


def grid():
    # Common factors on a sampled line can strike every position.
    group = KERNELS["difference"]
    shared = 31
    other = 223
    first = shared * other
    step = 256 * shared
    primes = list(small_primes(isqrt(first)))
    coarse = coarse_sieve(first, step, 1, group, primes)
    assert coarse == bytearray([1])
    assert lift(first, step, coarse, group) == (bytearray([0]), [16])
    assert coarse_sieve(first, step, 1, KERNELS["power"], primes) == bytearray([0])

    q = 12_289
    x = 1 << 39
    step = 768*q
    count = (x+step-1)//step
    first = 1+256*q*pow(256*q, -1, 3)+step*count
    assert gcd(first, step) == 1 and first % 256 == 1
    primes = list(small_primes(isqrt(first+step*(count-1))))
    reference = sieve(first, step, count)
    prime = [bool(fmpz(first+i*step).is_prime()) for i in range(count)]
    assert (count, sum(reference), sum(prime)) == (58_250, 6404, 6330)
    print("Kernel, coarse labels, coarse mass, image labels, image mass, false example")
    for name, group in KERNELS.items():
        coarse = coarse_sieve(first, step, count, group, primes)
        fine, weights = lift(first, step, coarse, group)
        assert fine == reference
        masked = [w*keep for w, keep in zip(weights, fine)]
        prefix = list(accumulate(masked))
        assert prefix[-1] == 6330+16*74
        ranks = [bisect_right(prefix, i) for i in range(prefix[-1])]
        expected = [i for i in range(count) if reference[i]
                    for _ in range(1 if prime[i] else 16)]
        assert ranks == expected
        false = next(i for i in range(count) if coarse[i] and not fine[i])
        print(name, sum(coarse), sum(weights), sum(fine), prefix[-1], first+step*false)
    print("Exponent of divisor loop at prize size", N//2-5)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    controls()
    bounds()
    grid()
    print("CPU seconds", round(process_time()-start, 3))
