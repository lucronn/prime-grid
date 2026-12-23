"""Screening order-256 root pairs by congruences, orbit minima and short representatives."""
from functools import lru_cache
from math import factorial, isqrt
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

from grid_affine_depth import BITS, LEAVES, N, TWO
from grid_affine_root_mass import DEGREE, DIVISOR_BITS, FAILURE, WHEEL, mass_bound
from grid_strip_holdout import small_primes


def bounds():
    depth = 221_243_000
    k_bits = N-BITS*LEAVES-WHEEL.bit_length()
    assert k_bits == 221_243_915 and DIVISOR_BITS < (BITS-1)*LEAVES
    assert N-DIVISOR_BITS > 1 << 27
    assert (N+2)*(1+TWO**-115) < 2*(N-DIVISOR_BITS)*(1-TWO**-115)
    assert (1-TWO**-115)/((N+2)*TWO.log()) > TWO**-30
    lower = 33*TWO.log()
    harmonic = (arb(DIVISOR_BITS)/33).log()+arb(DEGREE)/840*(1/lower+2/lower**2)
    assert harmonic < 15
    tail = 2*arb(15)**100/factorial(100)/(1-arb(15)/101)
    assert tail < TWO**-132
    # For each prime dividing the norm, at most one d can occur.
    deviation = TWO**(depth+70-27+7*99+80-(k_bits-30))
    assert deviation == TWO**-69
    print("Reciprocal sum, log2 tail, log2 exception",
          harmonic.str(12), (tail.log()/TWO.log()).str(12), (deviation.log()/TWO.log()).str(6))
    for b, required in ((22, 726_813), (76, 333_221)):
        mass = mass_bound(b, DEGREE)-tail
        miss = 1-1/mass
        bound = 1-miss**(required-1)+FAILURE+deviation
        assert bound < arb("0.5")
        print("Screen bits, guesses, probability upper, 14 guesses upper",
              b, required-1, bound.str(14), (1-miss**14+FAILURE+deviation).str(12))


@lru_cache(maxsize=1024)
def prime_roots(p):
    """Use the prime group only to enumerate ground truth on the reduced grids."""
    assert p % 256 == 1 and fmpz(p).is_prime()
    base = 2
    while pow(base, (p-1)//2, p) != p-1:
        base += 1
    root = pow(base, (p-1)//256, p)
    step = root*root % p
    result = []
    for _ in range(128):
        result.append(root)
        root = root*step % p
    assert len(set(result)) == 128 and pow(root, 128, p) == p-1
    return tuple(result)


def family(bits, q):
    """Exhaust the smaller 256-order progression, including every mixed root."""
    scale = 768*q
    offset = 1+256*q*pow(256*q, -1, 3)
    x = 1 << bits
    k = (x+scale-1)//scale
    start = offset+scale*k
    last = start+scale*(k-1)
    assert fmpz(q).is_prime() and x < start < last < 3*x < q**3
    # Count all admissible n by eliminating forbidden congruences through sqrt.
    eligible = bytearray([1])*k
    components = {}
    for p in small_primes(isqrt(last)):
        if scale % p == 0:
            continue
        index = -start*pow(scale, -1, p) % p
        if p % 256 == 1:
            for pos in range(index, k, p):
                components.setdefault(pos, p)
        else:
            eligible[index::p] = bytes((k-1-index)//p+1)
    for pos, marked in enumerate(eligible):
        if not marked:
            continue
        n = start+pos*scale
        if pos not in components:
            yield n, True, [prime_roots(n)]
            continue
        # On these specific grids each eligible composite has two distinct primes.
        p = components[pos]
        other = n//p
        assert p != other and p*other == n and fmpz(other).is_prime()
        left = prime_roots(p)
        right = prime_roots(other)
        inverse = pow(p, -1, other)
        orbits = []
        for b in right:
            root = left[0]+p*((b-left[0])*inverse % other)
            square = root*root % n
            orbit = []
            for _ in range(128):
                orbit.append(root)
                root = root*square % n
            orbits.append(orbit)
        yield n, False, orbits


def inspect(bits, q, exclude=frozenset()):
    counts = {name: [0, 0] for name in ("labels", "pairs", "orbit minimum", 128, 4096, 65536)}
    labels = set()
    norm_checks = 0
    for n, prime, blocks in family(bits, q):
        if n in exclude:
            continue
        labels.add(n)
        slot = int(not prime)
        counts["labels"][slot] += 1
        roots = [r for block in blocks for r in block]
        assert len(set(roots)) == (128 if prime else 128**2)
        assert all(pow(r, 128, n) == n-1 for r in roots)
        counts["pairs"][slot] += len(roots)
        counts["orbit minimum"][slot] += len(roots)//128
        for limit in (128, 4096, 65536):
            counts[limit][slot] += sum(r*limit < n for r in roots)
        if bits == 24:
            # Reconstruct the orbits directly without using the CRT decomposition.
            remaining = set(roots)
            orbits = 0
            while remaining:
                r = min(remaining)
                orbit = {pow(r, j, n) for j in range(1, 256, 2)}
                assert len(orbit) == 128 and orbit <= remaining
                remaining -= orbit
                orbits += 1
            assert 128*orbits == len(roots)
            cyclotomic = fmpz_poly([1]+[0]*127+[1])
            for r in roots[::128]:
                # Each forced equality x-r=0 must make its norm divisible by n.
                norm = cyclotomic.resultant(fmpz_poly([-r, 1]))
                assert norm == r**128+1 and norm % n == 0
                norm_checks += 1
    print("Grid", bits, q, "FLINT norm checks", norm_checks)
    print("Rule, prime weight, composite weight, prime share")
    for name, (a, b) in counts.items():
        print(name, a, b, round(a/(a+b), 8) if a+b else "empty")
    return counts, labels


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 192
    started = process_time()
    bounds()
    small, _ = inspect(24, 541)
    assert small["pairs"] == [640, 32768]
    seen = set()
    totals = {rule: [0, 0] for rule in small}
    for q in (12289, 16381, 24593):
        counts, labels = inspect(39, q, seen)
        assert seen.isdisjoint(labels)
        seen.update(labels)
        for rule, (a, b) in counts.items():
            totals[rule][0] += a
            totals[rule][1] += b
    print("Three grids with duplicate integers removed", totals)
    assert len(seen) == 14_463
    assert totals["pairs"] == [128*totals["labels"][0], 128**2*totals["labels"][1]]
    print("CPU seconds", round(process_time()-started, 3))
