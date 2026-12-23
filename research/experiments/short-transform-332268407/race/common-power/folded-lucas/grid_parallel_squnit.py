"""Parity tests for Eisenstein norm rows, shallow aliases, and a certified shorter depth."""
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt, prod
from random import Random
from time import perf_counter, process_time

import numpy as np
from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx, fq_default_ctx, nmod_mat

from grid_parallel_sqaddress import BOUND, COUNTER, READ, parameters, value
from grid_parallel_sqdepend import HOLDOUT, row_survivors
from grid_strip_holdout import small_primes
from principal_factorial_screen import remainder_tree
from proth_diffusion_auxtrace import floor_sum


EXACT_LEVEL = 62_877_110
ROW_DIGEST = "6f789af13cbcc9c356153db23085cb26ecabe3bab1c9f9239b99b9d810095635"


def literal(n, level):
    """Visit each positive residue once. Only the parity per class is retained."""
    q = 3**level
    assert n > 1 and n % q == 1
    out = np.zeros(q, dtype=np.uint8)
    for start in range(1, n, 4096*q):
        indices = np.arange(start, min(n, start + 4096*q), dtype=np.int64)
        unit = (np.gcd(indices, n) == 1).reshape(-1, q)
        out ^= np.bitwise_xor.reduce(unit.astype(np.uint8), axis=0)
    return np.roll(out, 1)


def fold_divisors(n, level, primes):
    """Möbius expansion at known small examples. Even multiplicities still count once."""
    q = 3**level
    assert n % q == 1
    divisors = [1]
    for p in primes:
        divisors += [d*p for d in divisors]
    bits = np.zeros(q, dtype=np.uint8)
    for d in divisors:
        rounds, extra = divmod(n//d, q)
        if rounds % 2:
            bits ^= 1
        for j in range(extra):
            bits[j*d % q] ^= 1
    return bits


def level_of(p):
    x = p-1
    s = 0
    while x % 3 == 0:
        s += 1
        x //= 3
    return s


def field():
    x = fmpz_mod_poly_ctx(2).gen()
    poly = x**128+x**7+x**2+x+1
    assert poly.is_irreducible()
    return fq_default_ctx(modulus=poly)


def fingerprint(bits, h, block, ring, rng):
    """Substitute independent field elements for contiguous blocks of base-three digits."""
    inputs = []
    for _ in range((h+block-1)//block):
        word = rng.getrandbits(128)
        inputs.append(ring([(word >> i) & 1 for i in range(128)]))
    code = ring(0)
    for index in np.flatnonzero(bits):
        term = ring(1)
        n = int(index)
        for alpha in inputs:
            n, digit = divmod(n, 3**block)
            term *= alpha**digit
        assert n == 0
        code += term
    return code


def find_hit(batch, h, ring, rng):
    candidates = list(batch)
    count = 0
    while len(candidates)>1:
        mid = len(candidates)//2
        first = candidates[:mid]
        bits = literal(prod(first), h)
        code = fingerprint(bits, h, 1, ring, rng)
        candidates = first if code.is_zero() else candidates[mid:]
        count += 1
    n = candidates[0]
    z = pow(2,(n-1)//3,n)
    return (n if (z*z+z+1) % n == 0 else None), count


def rank_controls():
    for n in (7, 13, 49, 91, 133, 217, 343):
        factors = [int(p) for p,e in fmpz(n).factor()]
        period = prod(factors)
        target = prod(p-1 for p in factors)
        for r in (0, 1, 7):
            data = [[int(gcd(r+27*(i+j),n) == 1) for j in range(period)]
                    for i in range(period)]
            assert nmod_mat(data, 2).rank() == target
    print("Cyclic ranks checked", 21)


def depth_controls():
    """Check the shorter-depth exclusion against complete small factorizations."""
    certified = composite = checked = 0
    for a in (9, 13, 17, 21):
        for k in (1, 5, 7):
            y = k*3**a
            for u in range(1, 10, 2):
                for v in range(1, 10, 2):
                    n = value(y, u, v)
                    cap = isqrt(n+u*y-1)+1
                    divisors = [1]
                    for p, e in fmpz(n).factor():
                        divisors = [d*int(p)**i for d in divisors for i in range(e+1)]
                    for h in range(2*a//3+1, a):
                        q = 3**h
                        if q*q <= 4*cap or cap <= q:
                            continue
                        residual = ((n+u*y-1)//(q*q)) % q
                        if min(residual, q-residual)*q**4 <= 16*cap**3:
                            continue
                        certified += 1
                        composite += len(divisors) > 2
                        for d in divisors:
                            if 1 < d < n:
                                assert d % q != 1
                                checked += 1
    assert certified > composite > 0 and checked > 0
    print("Short-depth controls, composite cases, proper divisors", certified, composite, checked)


def reduced():
    # Small unit periods permit independent direct sums, including nonsquarefree inputs.
    labels = []
    tests = zeros = repeated = 0
    ring = field()
    rng = Random(531441)
    for n in range(10, 6001, 9):
        factors = [(int(p), int(k)) for p,k in fmpz(n).factor()]
        if any(p % 3 != 1 for p,k in factors):
            continue
        primes = [p for p,k in factors]
        for h in range(2, level_of(n)+1):
            bits = literal(n, h)
            assert np.array_equal(bits, fold_divisors(n, h, primes))
            assert (not bits.any()) == any(level_of(p) >= h for p in primes)
            assert fingerprint(bits,h,2,ring,rng).is_zero() == (not bits.any())
            tests += 1
            zeros += not bits.any()
            repeated += any(k > 1 for p,k in factors)
    print("Unit tables, zero tables, repeated-factor cases", tests, zeros, repeated)

    for a in range(2, 6):
        y = 3**a
        for u in range(1, 17, 2):
            for v in range(1, 17, 2):
                if (u*u + 3*v*v)//4 + u + 1 >= y or gcd(u*y-2, v) != 1:
                    continue
                n = value(y, u, v)
                if n <= 1_000_000:
                    labels.append((y,u,v,n,a))
    work = [([n],a) for _,_,_,n,a in labels]
    for first, second in combinations(labels, 2):
        x, y = first[3], second[3]
        if first[-1] == second[-1] and x*y <= 5_000_000 and x != y:
            work.append(([x,y], first[-1]))
    start = process_time()
    answer = [not literal(prod(batch), h).any() for batch,h in work]
    cost = process_time() - start
    start = process_time()
    regular = []
    for batch,h in work:
        powers = [(pow(2,(n-1)//3,n),n) for n in batch]
        regular.append(any((z*z+z+1) % n == 0 for z,n in powers))
    power_time = process_time() - start
    reference = [any(fmpz(n).is_prime() for n in batch) for batch,h in work]
    assert answer == reference == regular
    print("Single, pairs, hit sets, total positions, cycle seconds, scalar seconds",
          len(labels), len(work)-len(labels), sum(answer), sum(prod(b) for b,h in work),
          round(cost, 6), round(power_time, 6))
    for n in (703, 2107, 5077, 703*2107, 703*5077):
        print(n, [int(literal(n, h).sum()) for h in (2,3)])
    searches = queries = found = 0
    small = [n for _,_,_,n,a in labels if a == 3 and n < 11_000]
    for batch in combinations(small, 3):
        for seq in (batch, batch[::-1]):
            result, cost = find_hit(seq, 3, ring, rng)
            assert (result is not None) == any(fmpz(n).is_prime() for n in seq)
            if result is not None:
                assert result in seq and fmpz(result).is_prime()
                found += 1
            queries += cost
            searches += 1
    print("Binary searches, hits, total parity queries", searches, found, queries)


def sparse_primes(h, width):
    """Enumerate just primes congruent to one modulo 3^h in the indicated range."""
    stride = 2*3**h
    first = HOLDOUT//stride + 1
    end = stride*width+1
    flags = np.ones(width-first+1, dtype=np.uint8)
    for p in small_primes(isqrt(end)):
        if p <= 3:
            continue
        lo = max(first, (p*p-1+stride-1)//stride)
        start = lo+(-pow(stride,-1,p)-lo) % p
        flags[start-first::p] = 0
    return stride*(first + np.flatnonzero(flags)) + 1


def sparse_strikes(y, k, a, us, surviving, h=12, width=2**20):
    start = perf_counter()
    primes = sparse_primes(h, width)
    ys = remainder_tree(primes, y)
    masks = np.zeros((len(us), BOUND//6+1), dtype=bool)
    for mask, candidates in zip(masks, surviving):
        mask[candidates//6] = True
    uu = [remainder_tree(primes,fmpz(u)).tolist() for u in us]
    hits = [[] for u in us]
    for i,(p,r) in enumerate(zip(primes.tolist(), ys.tolist())):
        root = int(fmpz(p-3).sqrtmod(p))
        assert root*root % p == p-3
        inv = root*((p-1)//3) % p
        intercept = 2*pow(r,-1,p) % p
        for row, residues in enumerate(uu):
            v = (residues[i]-intercept)*inv % p
            if v % 2 == 0:
                v = p-v
            if v <= BOUND and v % 6 == 1 and masks[row,v//6]:
                hits[row].append((v,p))
    ps = sorted({p for row in hits for _,p in row})
    ratios = remainder_tree(ps,k)
    scaled = {p: int(r)*pow(3,a,p) % p for p,r in zip(ps,ratios)}
    for u,row in zip(us,hits):
        for v,p in row:
            assert fmpz(p).is_prime() and level_of(p) >= h
            assert value(scaled[p], u, v) % p == 0
    print("Level, upper, primes, hits per row, seconds", h, 2*3**h*width+1,
          len(primes), list(map(len,hits)), round(perf_counter()-start, 3))
    print("Expected incidences under uniform shifts", sum(map(len, surviving))*(2/primes).sum())
    for row in hits:
        print("Address, prime, depth", [(v,p,level_of(p)) for v,p in row])
    return hits


def filtered_rows(survivors, hits):
    """Keep the ascending viewer addresses that passed both screens."""
    return [row[~np.isin(row, [v for v, _ in bad])] for row, bad in zip(survivors, hits)]


def check_pixels(points, slope, offset):
    """Independently bound distances on the actual pixels by direct fixed-point products."""
    delta = 3*(points.astype(np.uint64)**2 - 1)//4
    # Intentional wrap modulo 2^64. Dropping low bits loses at most delta+1 units.
    top = delta*np.uint64(slope >> 64) + np.uint64(offset >> 64)
    near = (top <= 2**52) | (top >= 2**64 - 2**52)
    for step in delta[near].tolist():
        frac = (offset + step*slope) % 2**128
        assert min(frac, 2**128-frac) >= 2**65
    return int(near.sum())


def shorter_depth(k, a, us, points):
    """Prove the distance bound for all integer offsets, then replay the viewer pixels."""
    start = perf_counter()
    log3 = arb(3).log()/arb(2).log()
    qbits = EXACT_LEVEL*log3
    cap_bits = 166_096_410
    square = k*k
    max_a = (us[-1]**2 + 3*BOUND**2)//4
    assert (max_a*square).bit_length() + 2*a*log3 < 2*cap_bits
    assert cap_bits > qbits and 2*qbits > cap_bits + 2
    assert 4 + 3*cap_bits - 5*qbits < -70
    assert 2*a < 3*EXACT_LEVEL and EXACT_LEVEL < a
    den = fmpz(3)**(3*EXACT_LEVEL-2*a)
    num = square % den
    scale = 2**128
    slope = int((num << 128)//den)
    length = 1 + 3*(BOUND**2-1)//4
    assert length < 2**52
    print("Exact depth, offset count per row, slope", EXACT_LEVEL, length, slope)
    for u in us:
        base = (u*u+3)//4
        offset = int(((num*base % den) << 128)//den)
        counts = []
        for bits in (52, 63):
            radius = scale >> bits
            hi = floor_sum(length, scale, slope, offset+radius)
            lo = floor_sum(length, scale, slope, offset-radius)
            counts.append(hi-lo)
        assert counts[1] == 0
        near = check_pixels(points, slope, offset)
        print("Offset, wrap counts at 52 and 63, refined pixels", offset, counts, near)
    print("Depth check seconds", round(perf_counter()-start, 3))


def bounds(count, a):
    qbits = a*arb(3).log()/arb(2).log()
    radbits = count*arb(HOLDOUT).log()/arb(2).log()
    assert qbits < 111_276_680 and radbits > 58_200_000
    bits = (count//2)*332_192_814 - qbits - 2
    assert bits > 360_000_000_000_000
    assert 360_000_000_000_000*25//26-111_276_685 > 346_000_000_000_000
    for h in (a, EXACT_LEVEL):
        blocks = (h+22)//23
        degree = blocks*(3**23-1)
        assert 24*degree < 2**(128-65)
        print("Depth, fingerprint blocks, random bytes, 24-query error bound", h,
              blocks, blocks*16, 24*degree/2**128)
    print("Minimum labels, unit log bound, half radical log in long case",
          count, float(radbits), float(bits))


def full():
    start = perf_counter()
    y,k,a,m,us,points,size = parameters(BOUND, COUNTER, READ, 4, 166_096_405)
    assert a == 70_207_768 and value(y, us[0], int(points[0])).bit_length() >= 332_192_815
    survivors = row_survivors(y, us, points)
    assert sum(map(len,survivors)) == 8_847_351
    hits = sparse_strikes(y, k, a, us, survivors)
    remaining = filtered_rows(survivors, hits)
    counts = list(map(len, remaining))
    digest = sha256(np.concatenate(remaining).astype("<u4").tobytes()).hexdigest()
    assert counts == [2_211_762, 2_211_650, 2_211_885, 2_212_030] and digest == ROW_DIGEST
    print("Survivors per row, total and digest", counts, sum(counts), digest)
    shorter_depth(k, a, us, points)
    bounds(min(counts), a)
    print("Full seconds", round(perf_counter()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.threads = 1
    ctx.prec = 128
    rank_controls()
    depth_controls()
    reduced()
    full()
