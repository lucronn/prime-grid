"""Read prime positions from Bernoulli windows for 1 + 127 * 2^j."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import exp, expm1, log, log2
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
import gmpy2 as g

from grid_census import YEAR, checked_ms
from grid_knownresidual import exponents
from grid_strip_holdout import small_primes
from proth_wilson_signal import bernoulli

P = 127
L = 332_192_803
WIDTH = 1 << 27
H = L+WIDTH
DIGEST = "05dcd92376c7941b45f930a53f2c875082217ea954c644ee526b16a46d420c12"
DEEP_DIGEST = "99cb260091e1b16d8aa53d610cac895fbfe7cda9c6361481b38f353081ca03b5"


def word(k):
    return g.mpz(1) << k


def ordinary_window(p, k):
    """Exact small input. Return only the low k bits of the ordinary floor."""
    n = p << k
    b = bernoulli(n)
    return int(b.floor() % (1 << k))


def correction(c, j, k):
    """1/(1+c*2^j) - 1 mod 2^k, using a linear term whenever it suffices."""
    x = g.mpz(c) << j
    if 2*j >= k:
        return -x
    return g.invert(x+1, word(k))-1


def decode(p, k, low, floor_bits, known, fermat_positions):
    """known lists all odd contributing primes with exponents below low.

    At later exponents the only possible coefficient is 1 at a Fermat
    position, or p elsewhere. Check that premise before calling.
    """
    modulus = word(k)
    z = g.mpz(floor_bits)+1
    for c, j in known:
        z -= 1+correction(c, j, k)
    count = int(z % word(low))
    assert count <= k-low+1 < 1 << low
    z = (z-count) % modulus
    found = []
    while z:
        j = int(g.bit_scan1(z))
        assert low <= j < k and len(found) < count
        c = 1 if j in fermat_positions else p
        z = (z-correction(c, j, k)) % modulus
        found.append((c, j))
    # An endpoint at j=k contributes one to the count and zero to z.
    if len(found)+1 == count:
        found.append((1 if k in fermat_positions else p, k))
    assert len(found) == count
    return found


def small_windows():
    elapsed = 0
    tests = hits = 0
    for p in (7, 13, 19, 31, 37, 43, 67, P):
        assert fmpz(p).is_prime() and p % 3 == 1
        for k in range(6, 15):
            if p << k > 120_000:
                break
            low = 4
            # Subtract all Fermat terms explicitly in these tiny controls.
            known = [(1, j) for j in range(1, k+1) if fmpz(1+(1 << j)).is_prime()]
            known += [(p, j) for j in range(1, low) if fmpz(1+(p << j)).is_prime()]
            start = process_time()
            floor_bits = ordinary_window(p, k)
            elapsed += process_time()-start
            found = decode(p, k, low, floor_bits, known, set())
            direct = [(p, j) for j in range(low, k+1) if fmpz(1+(p << j)).is_prime()]
            assert found == direct
            tests += 1
            hits += len(found)
    assert (tests, hits) == (51, 66)
    print("Exact floors, recovered prime occurrences, Bernoulli CPU s", tests, hits, elapsed)


def example(recompute):
    """Use the measured 13-bit floor, optionally producing it from scratch."""
    k = 13
    known = [(1, j) for j in (1, 2, 4, 8)]+[(P, 2)]
    bits = 6847
    if recompute:
        start = process_time()
        actual = ordinary_window(P, k)
        assert actual == bits
        print("Exact floor, low 13 bits, CPU s", actual, process_time()-start)
    found = decode(P, k, 4, bits, known, set())
    assert found == [(P, 12)]
    direct = [(P, j) for j in range(4, k+1) if fmpz(1+(P << j)).is_prime()]
    assert found == direct and pow(3, P << 11, 1+(P << 12)) == P << 12
    print("Prime recovered from the 13-bit window", 1+(P << 12))


def read_band(p, width, window):
    # Divide by the short coefficient without a full-width product.
    x = -window % word(width)
    adjustment = -int(x % p)*pow(pow(2, width, p), -1, p) % p
    return g.divexact(x+(g.mpz(adjustment) << width), p)


def three_windows():
    """Check the stable high-bit formula independently of the one-floor method."""
    tests = hits = 0
    for p in (7, 13, 19, 31, 37, 43, 67, P):
        for l, h in ((5, 7), (9, 11), (9, 13)):
            if p << h > 120_000:
                continue
            values = [bernoulli(p << j) for j in (h, l-1, l)]
            x = values[0]-2*values[1]+values[2]
            window = int(((x+(1 << (l-1)))/(1 << l)).floor())
            answer = read_band(p, h-l, window)
            direct = sum(1 << (j-l) for j in range(l, h) if fmpz(1+(p << j)).is_prime())
            assert answer == direct
            # Independent truncations from each term including four guard bits.
            mask = (1 << (h-l+4))-1
            parts = [int((v/(1 << (l-4))).floor()) & mask for v in values]
            approximate = (parts[0]-2*parts[1]+parts[2]+8)//16
            assert read_band(p, h-l, approximate) == direct
            tests += 1
            hits += int(answer.bit_count())
    assert (tests, hits) == (16, 8)
    print("Three-window comparisons including independent truncation, prime occurrences", tests, hits)


def stirling_prefix():
    """Evaluate the literal expansion through each cutoff in a small instance."""
    p, l, h = 7, 5, 7
    n = p << h
    row = [1]
    selected = {}
    # Store m! S(n,m), with m! incorporated in the transition.
    for d in range(1, n+1):
        row.append(0)
        for m in range(d, 0, -1):
            row[m] = m*(row[m]+row[m-1])
        row[0] = 0
        if d in (p << h, p << (l-1), p << l):
            selected[d] = row.copy()+[0]*(n-d)
    a, b, c = (selected[d] for d in (p << h, p << (l-1), p << l))
    x = Fraction(0)
    previous = 0
    changes = []
    for m in range(n+1):
        x += Fraction((-1)**m*(a[m]-2*b[m]+c[m]), m+1)
        if m < 2*h:
            continue
        window = (x+(1 << (l-1)))//(1 << l)
        recovered = int(read_band(p, h-l, window))
        expected = sum(1 << (j-l) for j in range(l, h)
                       if p << j <= m and fmpz(1+(p << j)).is_prime())
        assert recovered == expected
        if recovered != previous:
            changes.append(m)
            previous = recovered
    assert changes == [448]
    target = bernoulli(n)-2*bernoulli(p << (l-1))+bernoulli(p << l)
    assert x == Fraction(int(target.numerator), int(target.denominator))
    print("Exact Stirling cutoffs, changes", n-2*h+1, changes)


def preparation():
    assert 7 in exponents() and fmpz(P).is_prime() and P == 2**7-1
    assert L % 2 == H % 2 == 1 and (1 << 28) < L < H < 1 << 29
    assert H < 2*L-1
    for j, digits in ((L-1, 100_000_000), (L+1, 100_000_001), (H-1, 140_403_562)):
        size = (j*arb(2).log()+arb(P).log())/arb(10).log()
        assert digits-1 < size < digits-0.01
    # Every potential collision of a Fermat prime and a 127-Proth prime
    # above the calibration region has a small proper divisor on the latter side.
    fermat = {1 << i for i in range(5, 29)}
    primes = list(small_primes(24_071))[1:]
    witnesses = {}
    for j in sorted(fermat):
        q = next(q for q in primes if P*pow(2, j, q) % q == q-1)
        assert fmpz(q).is_prime() and q < 1 << 32
        assert (g.powmod(2, j+7, q)-g.powmod(2, j, q)+1) % q == 0
        witnesses[j] = q
    known = [(c, j) for c in (1, P) for j in range(1, 30) if fmpz(1+(c << j)).is_prime()]
    assert known == [(1, j) for j in (1, 2, 4, 8, 16)]+[(P, j) for j in (2, 12, 18, 24)]
    print("Covered collisions, distinct divisors", len(witnesses), sorted(set(witnesses.values())))
    return known, fermat


def sieve():
    """Each period p-1 repeats the trial-division outcomes, with only even j live."""
    start = process_time()
    live = np.ones(WIDTH//2, bool)
    qs = list(small_primes(4096))[2:]
    for p in qs:
        x = P*pow(2, L+1, p) % p
        period = (p-1)//2
        for k in range(period):
            if x == p-1:
                live[k::period] = False
            x = 4*x % p
    elapsed = process_time()-start
    assert sha256(np.packbits(live, bitorder="little")).hexdigest() == DIGEST
    assert live.sum() == 18_153_439
    # Rebuild scattered short intervals without period marking.
    for offset in (0, 1_234_567, len(live)//2, len(live)-512):
        j = L+1+2*offset
        direct = np.ones(512, bool)
        for q in qs:
            x = (pow(2, j+7, q)-pow(2, j, q)) % q
            for i in range(512):
                if x == q-1:
                    direct[i] = False
                x = (4*x) % q
        assert np.array_equal(direct, live[offset:offset+512])
    print("Even labels, survivors through 4096, CPU s", len(live), live.sum(), elapsed)
    return live


def extend(first):
    """Independently form complete residue tables by blocks of 16 shifts."""
    start = process_time()
    live = np.ones_like(first)
    shifts = np.arange(0, 32, 2, dtype=np.uint64)
    for q in small_primes(65_536):
        if q < 5:
            continue
        period = (q-1)//2
        blocks = np.empty((period+15)//16, dtype=np.uint64)
        x = (pow(2, L+8, q)-pow(2, L+1, q)) % q
        for i in range(len(blocks)):
            blocks[i] = x
            x = (x << 32) % q
        table = (blocks[:, None] << shifts) % q
        for i in np.flatnonzero(table.ravel()[:period] == q-1):
            live[i::period] = False
        if q == 4093:
            assert np.array_equal(live, first)
    assert live.sum() == 13_842_364
    digest = sha256(np.packbits(live, bitorder="little")).hexdigest()
    assert digest == DEEP_DIGEST
    print("Through 65536, survivors, CPU s, packed hash", live.sum(), process_time()-start, digest)
    return live


def model(live, depth, *, first=L+1):
    rate = checked_ms()["checked_ms"]/1000
    scale = depth*exp(float(arb.const_euler()))
    chunk = 1 << 19
    hazard = 0.0
    steps = picks = 0
    crossed = False
    for start in range(0, len(live), chunk):
        j = first+2*(np.flatnonzero(live[start:start+chunk])+start)
        delta = -np.log1p(-scale/(j+log2(P)))
        if not crossed and hazard+delta.sum() >= log(2):
            count = int(np.searchsorted(hazard+np.cumsum(delta), log(2)))+1
            # x -> c*x^2 from the leading bit of (N-1)/2, with c = 1 or 3.
            work = steps+int((j[:count]+5).sum())
            print("50% direct, tests, last j, steps, borrowed T4 years",
                  picks+count, j[count-1], work, work*rate/YEAR)
            crossed = True
        hazard += float(delta.sum())
        steps += int((j+5).sum())
        picks += len(j)
    assert crossed
    print("Model total hazard, chance, hazard multiplier to fall to half",
          hazard, -expm1(-hazard), log(2)/hazard)


def full_controls(known, fermat, live):
    """Exercise both readers at prize width with *synthetic* sparse inputs."""
    k = H
    positions = [L+1+2*i for i in (int(live.argmax()), len(live)-1-int(live[::-1].argmax()))]
    positions.insert(1, L+1+2*(len(live)//2+int(live[len(live)//2:].argmax())))
    marked = [(P, 34), (1, 1 << 28)]+[(P, j) for j in positions]
    # Generate synthetic input via exact division for small j and a
    # truncated geometric series for large j. Check every term separately.
    modulus = word(k)
    floor_bits = g.mpz(-1)
    for c, j in known+marked:
        if 2*j >= k:
            r = 1-(g.mpz(c) << j)
        else:
            p = 1+(c << j)
            a = -pow(pow(2, k, p), -1, p) % p
            r = g.divexact(1+(g.mpz(a) << k), p)
            assert r*p % modulus == 1
        floor_bits = (floor_bits+r) % modulus
    start = process_time()
    assert decode(P, k, 30, floor_bits, known, fermat) == marked
    print("Synthetic single-floor readout, CPU s", process_time()-start)
    del modulus, floor_bits
    observed = sum(word(j-L) for j in positions)
    window = (-P*observed) % word(WIDTH)
    start = process_time()
    assert read_band(P, WIDTH, window) == observed
    print("Synthetic three-window readout, CPU s", process_time()-start)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="also exercise synthetic large readouts")
    parser.add_argument("--example", action="store_true", help="also recompute the 1,040,384th Bernoulli number")
    args = parser.parse_args()
    ctx.threads = 1
    ctx.prec = 160
    known, fermat = preparation()
    example(args.example)
    small_windows()
    three_windows()
    stirling_prefix()
    live = sieve()
    model(live, 12)
    deep = extend(live)
    model(deep, 16)
    if args.full:
        full_controls(known, fermat, deep)
