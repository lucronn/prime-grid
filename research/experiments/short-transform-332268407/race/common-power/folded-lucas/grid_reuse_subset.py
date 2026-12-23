"""One checkpoint that certifies a subset of the primes in a divisor grid."""
from hashlib import sha256
from math import ceil, expm1, log, log1p, prod
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_radial_step import FILE, SIZE, check
from grid_radial_walk import PROOF_DIGEST
from grid_record_level7_predict import pixels
from grid_strip_holdout import small_primes

M = 332_179_680
S = M//4 + 1
K = 25
LIMIT = 16_381
STEP = 0.006689922395263672
YEAR = 365*86400


def saved_factors():
    """Use an intermediate prime from each selected seed chain."""
    data = FILE.read_bytes()
    assert sha256(data).hexdigest() == PROOF_DIGEST
    records = []
    factors = []
    for offset in range(0, len(data), SIZE):
        record = data[offset:offset+SIZE]
        p = int.from_bytes(record[13:35], "big")
        if p % 15015 != 1:
            continue
        factors.append(p)
        records.append(record)
        if len(records) == K:
            break
    seeds = {int.from_bytes(row[1:5], "big") for row in records}
    assert all(pixels(seeds).values()) and all(fmpz(p).is_prime() for p in seeds)
    assert len(set(factors)) == K and M % 60 == 0
    for p, record in zip(factors, records, strict=True):
        check(record, seeds)
        assert fmpz(p).is_prime() and p.bit_length() == 176
    print("Selected factors, distinct pixels and final record index", K, len(seeds), offset//SIZE)
    return factors


def divisors(factors):
    values = [1]
    for p in factors:
        values.extend([x*p for x in values])
    return values


def residues(factors, modulus, start=1):
    """Subset products in ascending bit-mask order."""
    values = np.empty(1 << len(factors), dtype=np.int64)
    values[0] = start
    length = 1
    for p in factors:
        values[length:2*length] = (values[:length]*(p % modulus)) % modulus
        length *= 2
    return values


def screen(factors):
    """Match 13-bit left products to 12-bit complementary targets for each prime."""
    r = prod(factors)
    low, high = factors[:13], factors[13:]
    width = 1 << len(low)
    mask = np.ones(1 << K, dtype=np.uint8)
    mask[0] = 0  # v=1 gives a sum of cubes
    primes = list(small_primes(LIMIT))
    rows = np.arange(1 << len(high), dtype=np.int64)
    counts = {}
    for p in primes:
        if p <= 13:
            assert (pow(2, M, p)*pow(r, 3, p)+1) % p == 2 % p or p == 2
            continue
        left = residues(low, p)
        base = -pow(pow(2, M, p)*pow(r, 3, p), -1, p) % p
        right = residues([pow(f, -1, p) for f in high], p, base)
        indices = left.argsort()
        lengths = np.bincount(left, minlength=p)
        ends = lengths.cumsum()[right]
        sizes = lengths[right]
        # Each right target matches one consecutive slice of the sorted left array.
        cum = sizes.cumsum()
        if cum[-1]:
            offsets = (ends-cum).repeat(sizes)
            hits = width*rows.repeat(sizes) + indices[np.arange(cum[-1])+offsets]
            mask[hits] = 0
        if p in (401, 4093, LIMIT):
            counts[p] = int(mask.sum())
    digest = sha256(mask).hexdigest()
    assert counts == {401: 15_961_672, 4093: 11_571_774, LIMIT: 9_932_675}
    assert digest == "e403dd93a5b3c2916b0e1136d3e031078f58c9623115394ade5dfd26d27acb26"
    print("Survivors", counts, "SHA256", digest)
    rate = prod(p/(p-1) for p in primes) / ((M+4*log(r, 2))*log(2))
    half = ceil(log(.5)/log1p(-rate))
    print("Modeled rate, chance and median", rate, -expm1(counts[LIMIT]*log1p(-rate)), half)
    return mask, half


def quarter_ok(factors, s):
    """Sufficient descent inequalities, including the j=1 and opposite signs cases."""
    r = prod(factors)
    h = s-4
    bound = h+r.bit_length()
    assert h > r.bit_length() and all(f % 2 for f in factors)
    assert (r << h).bit_length() == bound
    min_d_bits = (h-(bound.bit_length()-1)+2)//3
    assert min_d_bits >= 1 and 4*min_d_bits+3 > bound
    return min_d_bits


def extract(checkpoint, modulus, factors, s):
    """For every checkpoint, even one from an untrusted source, keep only proven hits."""
    r = prod(factors)
    x = pow(checkpoint, 1 << (s-1), modulus)
    proposed = (pow(x, r*r, modulus)+1).gcd(modulus)
    if proposed == 1:
        return proposed, proposed
    # Once we have the first gcd all further powers can use that smaller modulus.
    x %= proposed
    bad = fmpz(1)
    for f in factors:
        bad = bad*(pow(x, (r//f)**2, proposed)+1) % proposed
    return proposed, proposed//bad.gcd(proposed)


def combined(labels, factors, s, w=1):
    """The initial power is identical across all labels. Save it once for this batch."""
    r = prod(factors)
    modulus = prod(labels, start=fmpz(1))
    assert modulus.gcd(w) == 1
    checkpoint = pow(fmpz(3*w*w), (r*r) << (3*s-4), modulus)
    proposed, proven = extract(checkpoint, modulus, factors, s)
    return checkpoint, proposed, proven


def separate(labels):
    return prod((n for n in labels if pow(fmpz(3), n//2, n) == n-1), start=fmpz(1))


def search_only(labels, r, m):
    """Skip the checkpoint and the short certificate for a discovery-only comparison."""
    modulus = prod(labels, start=fmpz(1))
    return (pow(fmpz(3), r**4 << (m-1), modulus)+1).gcd(modulus)


def controls():
    """Every subset of a known pair, plus a deliberately repeated unwanted prime."""
    factors = [7, 13, 19, 67]
    s = 91
    quarter_ok(factors, s)
    coeff = prod(factors)**3 << (4*s-4)
    grid = {v: fmpz(1+coeff*v) for v in divisors(factors)[1:]}
    assert sorted(v for v, n in grid.items() if n.is_prime()) == [1273, 16549]
    a, b = grid[1273], grid[16549]
    for w, expected in [(1, b), (2, a*b), (8, a), (27, 1)]:
        checkpoint, proposed, proven = combined(grid.values(), factors, s, w)
        assert (proposed, proven) == (a*b, expected)
        if w == 2:
            good = checkpoint

    # Stress the cleanup in isolation. In a^3*b, force exactly a^2 into
    # the first gcd with the 7-part missing, while b keeps its full order.
    cube = a**3
    weak = pow(good, a*7**2, cube)
    supplied = weak + cube*((good-weak)*pow(cube, -1, b) % b)
    assert extract(supplied, cube*b, factors, s) == (a*a*b, b)
    print("Two-prime subsets verified", 4, "Repeated factor removed to full multiplicity")


def reduced():
    """Test correct, incomplete, and deliberately wrong certificates, with repeated factors."""
    rng = Random(2026121883)
    grids = labels_seen = primes = covered = checks = repeats = 0
    times = [0., 0., 0.]
    retried = 0
    for factors in ([7, 13], [7, 19], [13, 31], [7, 13, 19], [7, 13, 31, 37]):
        r = prod(factors)
        start = 3*r.bit_length()+30
        for s in range(start, start+48):
            quarter_ok(factors, s)
            m = 4*s-4
            coeff = (r**3) << m
            assert r**4 < 2**m
            labels = [fmpz(1 + coeff*v) for v in divisors(factors)[1:]]
            expected = [n for n in labels if n.is_prime()]
            truth = prod(expected, start=fmpz(1))
            first = process_time()
            assert separate(labels) == truth
            middle = process_time()
            assert search_only(labels, r, m) == truth
            certified_start = process_time()
            checkpoint, proposed, proven = combined(labels, factors, s)
            end = process_time()
            times[0] += middle-first
            times[1] += certified_start-middle
            times[2] += end-certified_start
            assert proposed == truth and truth % proven == 0
            modulus = prod(labels, start=fmpz(1))
            assert proven == prod((n for n in expected if all(
                pow(checkpoint, ((r//f)**2) << (s-1), n) != n-1 for f in factors)), start=fmpz(1))
            # Each prime in the output has a reusable checkpoint of its own.
            for n in expected:
                _, local = extract(checkpoint % n, n, factors, s)
                assert (local == n) == (proven % n == 0)
                if local == n:
                    _, broken = extract(pow(checkpoint, factors[0]**2, n), n, factors, s)
                    assert broken == 1
                else:
                    missing = [f for f in factors
                               if pow(checkpoint, ((r//f)**2) << (s-1), n) == n-1]
                    assert missing
                    for w in range(2, 16):
                        _, proposal, retry = combined([n], factors, s, w)
                        assert proposal == n
                        if retry == n:
                            print("Retry at s, v, missing order factors, unit seed",
                                  s, (n-1)//coeff, missing, w)
                            retried += 1
                            break
                covered += int(local == n)
            for supplied in (0, 1, -1, labels[0], rng.randrange(modulus), checkpoint+1):
                _, subset = extract(fmpz(supplied), modulus, factors, s)
                assert truth % subset == 0
                checks += 1
            left = fmpz(1)
            for n in labels:
                repeats += int(left.gcd(n) > 1)
                left *= n
            grids += 1
            labels_seen += len(labels)
            primes += len(expected)
    print("Grids, labels, primes, retained with w=1, unrelated states, overlaps",
          grids, labels_seen, primes, covered, checks, repeats)
    assert (grids, labels_seen, primes, covered, retried) == (240, 1488, 26, 24, 2)
    print("Separate Euler, shared search and shared search with certificate CPU seconds", *times)


def production(factors, mask, half):
    r = prod(factors)
    assert 4*S-4 == M and M % 60 == 0 and r**4 < 2**M
    low, high = M+(r**3).bit_length()-1, M+(r**4).bit_length()
    log10_2 = arb(2).log()/arb(10).log()
    print("Sizes R, R^2, R^4, lower and upper bit bounds, decimal digits",
          r.bit_length(), (r*r).bit_length(), (r**4).bit_length(), low, high,
          int((low*log10_2).floor().unique_fmpz())+1,
          int((high*log10_2).floor().unique_fmpz())+1)
    print("s and lower log2 d", S, quarter_ok(factors, S))
    # Direct arithmetic modulo the small primorial on both sides of the sieve.
    primorial = fmpz.primorial_ui(LIMIT)
    coeff = pow(fmpz(2), M, primorial)*pow(fmpz(r), 3, primorial) % primorial
    rng = Random(20261218)
    verified = [0, 0]
    for index in [1, 2**K-1] + rng.sample(range(1, 1 << K), 1024):
        v = prod(f for bit, f in enumerate(factors) if index >> bit & 1)
        assert bool(mask[index]) == ((1+coeff*v).gcd(primorial) == 1)
        verified[mask[index]] += 1
    print("Sampled direct gcds, struck and clear", verified)
    # Verify a retained full input and an excluded neighbor without expanding the grid.
    for keep in (1, 0):
        i = next(i for i in range(1, 1000) if mask[i] == keep)
        v = prod(f for b, f in enumerate(factors) if i >> b & 1)
        n = (fmpz(r**3*v) << M) + 1
        assert low < n.bit_length() <= high and n % 24 == 17
        d = n.gcd(primorial)
        assert (d == 1) == bool(keep)
        print("Expanded index, bits, gcd", i, n.bit_length(), d)
    count = int(mask.sum())
    traffic = low/8*2/(320*10**9*YEAR)
    print("One residue in TB, all survivors and model median", count*low/8e12, half*low/8e12)
    print("Traffic years, model median through full search and verification only",
          half*traffic*(M-1), half*traffic*(S-1))
    print("One pass and verification T4 days, full model median T4 years",
          (M-1)*STEP/86400, (S-1)*STEP/86400, half*(M-1)*STEP/YEAR)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 112
    started = process_time()
    controls()
    reduced()
    selected = saved_factors()
    mask, half = screen(selected)
    production(selected, mask, half)
    print("CPU seconds", process_time()-started)
