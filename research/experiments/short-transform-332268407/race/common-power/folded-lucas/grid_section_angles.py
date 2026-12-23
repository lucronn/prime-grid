"""Which two-square points permit a move into the scaled grid coordinates?"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz, nmod_poly
import numpy as np

from grid_joint_diagonals import LENGTH, exclusion_bits, first_labels, tracks
from grid_joint_witness import BOUND
from grid_run_inverse import theta
from grid_run_theta import odd_pairs
from grid_scalar_double import (FIRST, FOLLOW, POWER, SIZE, SPAN, STAGES, STEP,
                                UNIT, WAVE_HASH, compile_native, index, masks)
from grid_strip_holdout import small_primes
from proth_eta import EXPONENT


R = (EXPONENT-1)//2
C = 65536
W_BITS = R+15+C
PRECISION = W_BITS+C+64
CLASSES = (17, 41, 65, 73, 89, 97, 113, 137, 145, 185, 193, 233, 241, 257, 265, 281)
WORDS = (24329617, 11514889, 30587739, 105313568, 76643202, 45595765,
         93697237, 35998475, 83542225, 37166308, 16474809)


def inverse_root(d, bits):
    """Return v with d*v*v = 1 modulo 2^bits and v = 1 modulo four."""
    if bits <= 4:
        return fmpz(5 if d % 16 == 9 else 1)
    half = (bits+3)//2
    v = inverse_root(d, half)
    error = (1-d*v*v) >> half
    correction = (error*v) & ((fmpz(1) << (bits-half))-1)
    return v + (correction << (half-1))


def certificate(d):
    """One rational inequality at R, plus root-bit checks valid from 64 through R."""
    modulus = fmpz(1) << PRECISION
    root = (d*inverse_root(d, PRECISION+1)) & (modulus-1)
    assert (root*root-d) % (2*modulus) == 0
    low = lift_root(d, 513)
    assert root % (1 << 512) == low

    scale = 1 << (2*C+64)
    top = int(root >> (W_BITS-C))
    approx = Fraction(top, scale).limit_denominator(1 << (C+32))
    p, q = approx.numerator, approx.denominator
    assert q >= 1 << C and gcd(p, q) == 1
    error = abs(root*fmpz(q) - (fmpz(p) << PRECISION))
    assert (error << C) + (fmpz(q) << W_BITS) < modulus

    # For shorter rows, the only nonsquare possible norms are squarefree.
    # A very short representative mod 2^(2r-9) requires a constant bit run.
    start = 64
    windows = 0
    while start <= R:
        stop = min(R, (3*start-48)//2)
        bit = stop+20
        width = min(40, 2*start-9-bit)
        assert start <= stop and 26 <= width and bit+width <= PRECISION
        sample = int((root >> bit) & ((1 << width)-1))
        assert 0 < sample < (1 << width)-1
        windows += 1
        start = stop+1
    return q.bit_length(), windows


def certificates():
    assert R == 166096403 and EXPONENT == 2*R+1
    assert 3*SIZE < 2**29 and 2*(R-C) > PRECISION
    classes = tuple(d for d in range(9, 290, 8)
                    if all(p % 4 == 1 and e == 1 for p, e in fmpz(d).factor()))
    assert classes == CLASSES
    possible = {a*a+b*b for a in range(0, 18, 4) for b in range(1, 18, 2)
                if a*a+b*b <= 289 and gcd(a, b) == 1}
    assert possible-{h for h in possible if isqrt(h)**2 == h} == set(CLASSES)
    start = process_time()
    checks = Counter(certificate(d) for d in classes)
    print("Rational denominator bits and exponent windows", sorted(checks.items()))
    print("Certificate CPU seconds", round(process_time()-start, 3))


def lift_root(d, bits):
    """The 2-adic square root congruent to one modulo four, through bits-1."""
    v = 1
    for j in range(3, bits):
        if ((v*v-d) >> j) & 1:
            v += 1 << (j-1)
    assert (v*v-d) % (1 << bits) == 0
    return v


def recover(length, start=0):
    """Generate the viewer points from the short directions, without a prime mask."""
    modulus = 128
    high = 1+(6*(start+LENGTH)-2)*modulus**2
    hits = set()
    directions = columns = probes = 0
    for a in range(-length, length+1):
        if a % 4:
            continue
        for b in range(1, length+1, 2):
            h = a*a+b*b
            if h > length**2 or gcd(a, b) > 1:
                continue
            # For each primitive direction only its largest allowed doubling matters.
            g = 0
            while h << (2*g+2) <= length**2:
                g += 1
            q = modulus >> g
            root = lift_root(h, 2*(7-g))
            period = q*q//2
            limit = isqrt(h*high)
            inverse = -b*pow(a*q, -1, h) % h
            step = 3*4**g
            classes = defaultdict(list)
            for v in range(step):
                classes[v*v % step].append(v)
            unscale = pow(h, -1, step)
            directions += 1
            for sign in (root, -root):
                for w in range((sign+limit) % period-limit, limit+1, period):
                    columns += 1
                    top = isqrt(h*high-w*w)//q
                    base = w*inverse % h
                    target = (h*4**g-(w*w-h)//(q*q)) % step
                    for v in classes[target]:
                        first = base+h*((v-base)*unscale % step)
                        stride = h*step
                        for t in range((first+top) % stride-top, top+1, stride):
                            probes += 1
                            x = (a*q*t+b*w)//h
                            y = (b*q*t-a*w)//h
                            if x <= 0 or y <= 0 or y % 4:
                                continue
                            k, rem = divmod(x*x+y*y-1, modulus**2)
                            assert rem == 0 and k % 3 == 1 and k < 6*(start+LENGTH)
                            if k >= 6*start:
                                hits.add((k//3-2*start, x, y))
    return hits, (directions, columns, probes)


def sieve_points(points, start=0):
    """Apply the two-square parity test and remove the prime-square progressions."""
    labels = np.fromiter((u for u, _, _ in points), dtype=np.int64)
    parity = np.bincount(labels, minlength=2*LENGTH) % 2
    limit = isqrt(1+((6*(start+LENGTH)-2) << 14))
    for p in small_primes(limit):
        if p > 3:
            first = (-(1+(1 << 14))*pow(3 << 14, -1, p*p)-2*start) % (p*p)
            parity[first::p*p] = 0
    return parity


def benchmark(circles):
    costs = []
    for slope in range(0, 128, 4):
        costs.append(min(a*a+b*b for a in range(-12, 13) for b in range(1, 13)
                         if (a+b*slope) % 128 == 0))
    assert max(costs) == 137
    for start in (0, LENGTH):
        numbers, truth = tracks(start, LENGTH)
        times = [[], []]
        for i in range(8):
            for method in ((0, 1) if i % 2 == 0 else (1, 0)):
                begin = process_time()
                if method == 0:
                    points, stats = recover(12, start)
                    result = sieve_points(points, start)
                else:
                    result = np.array([pow(3, (n-1)//2, n) == n-1
                                       for n in numbers.T.ravel().tolist()])
                times[method].append((process_time()-begin)*1000)
                assert np.array_equal(result, truth.T.ravel())
        if start == 0:
            assert points == set(circles)
        print("Start, directions, columns, trials, points, primes",
              start, *stats, len(points), int(truth.sum()))
        print("Median CPU ms, geometry and powers", *(round(median(t), 3) for t in times))


def viewer():
    """List the actual circle points by congruence and check every short row."""
    numbers, prime = tracks(0, LENGTH)
    modulus = 1 << 14
    limit = isqrt(int(numbers.max()))
    roots = defaultdict(list)
    for x in range(1, limit+1, 2):
        roots[(1-x*x) % modulus].append(x)
    circles = []
    for y in range(4, limit+1, 4):
        for x in roots[y*y % modulus]:
            k = (x*x+y*y-1)//modulus
            if k % 3 == 1 and k < 6*LENGTH:
                circles.append((k//3, x, y))
    u, x, y = np.asarray(circles).T
    parity = np.bincount(u, minlength=2*LENGTH) % 2
    assert all(odd_pairs(int(n)) == bit for n, bit in zip(numbers.T.flat, parity))
    assert np.all(prime.T.ravel() <= parity)
    assert (len(circles), int(parity.sum()), int(prime.sum())) == (11373, 1901, 1670)
    for length in (1, 5, 11, 12, 13, 17):
        hit = np.zeros(len(u), bool)
        exact = hit.copy()
        for a in range(-length, length+1):
            for b in range(1, length+1):
                norm = a*a+b*b
                if norm > length**2:
                    continue
                line = (a*x+b*y) % 128 == 0
                hit |= line
                exact |= line & ((b*x-a*y)**2 == norm)
        # Rows with b=0 have 128 | ax for odd x and cannot qualify.
        observed = np.bincount(u[exact], minlength=len(parity))
        predicted = np.zeros_like(observed)
        for s in range(1, isqrt(6*LENGTH)+1):
            if s % 3:
                predicted[(s*s-1)//3] = sum((1+modulus*s*s) % d == 0
                                             for d in range(1, length+1))
        assert np.array_equal(observed, predicted)
        print("Viewer height, points, prime points, exact norm, exact prime points",
              length, int(hit.sum()), int(prime.T.ravel()[u[hit]].sum()),
              int(exact.sum()), int(prime.T.ravel()[u[exact]].sum()))
    benchmark(circles)


def square_labels(labels):
    k = 3*labels+1
    return labels[np.array([isqrt(int(x))**2 == x for x in k])]


def multiplicities(labels):
    """Count divisors up to BOUND. Only the square-multiplier exception enters."""
    k = 3*labels+1
    divisors = [[1] for _ in labels]
    for p in small_primes(BOUND):
        if p % 4 != 1:
            continue
        hits = np.flatnonzero((1+pow(2, EXPONENT-1, p)*k) % p == 0)
        for i in hits.tolist():
            row = divisors[i]
            previous = row.copy()
            power = p
            while power <= BOUND and (1+int(k[i])*pow(2, EXPONENT-1, power)) % power == 0:
                row.extend(a*power for a in previous if a*power <= BOUND)
                power *= p
    return np.array([len(row) for row in divisors])


def first():
    labels, trial = first_labels()
    subset = square_labels(labels)
    counts = multiplicities(subset)
    assert len(labels)-len(subset) == 254559
    assert (len(subset), int(trial[subset].sum())) == (113, 101)
    assert Counter(counts.tolist()) == {1: 101, 3: 11, 5: 1}
    assert int(counts.sum()) == 139 and np.all(counts % 2)
    # Independently count each possible denominator on the twelve exceptions.
    for u in subset[~trial[subset]].tolist():
        k = 3*u+1
        actual = sum((1+k*pow(2, EXPONENT-1, d)) % d == 0 for d in range(1, BOUND+1, 4))
        assert actual == counts[subset.searchsorted(u)]
    print("First read, affected labels and points", len(subset), int(counts.sum()))
    return subset


def project(labels, wave):
    """Sum the requested impulse columns, then work on just 4,096 coefficients."""
    length = SIZE//STEP
    base = FIRST % STEP
    table = np.zeros(length, np.uint8)
    for u in labels.tolist():
        residue = (base-u) % STEP
        shift = (u+residue-base)//STEP
        source = wave[residue//8::STEP//8]
        table[shift:] ^= (source[:length-shift] >> (residue % 8)) & 1
    f = nmod_poly(table.tolist(), 2)
    s = theta(length).right_shift(1)
    words = []
    for stage in range(STAGES):
        word = 0
        for j in range(FOLLOW+1):
            n = index(stage)+j*STEP
            exponent = (-(5+9*stage)*(UNIT//STEP)*pow(3, -1, length)-j) % length
            assert n % STEP == base and (3*(POWER+STEP*exponent+n)+2) % SIZE == 0
            row = f.mul_low(s.pow_trunc(exponent, length), length)
            word |= int(row[n//STEP]) << j
        words.append(word)
    return tuple(words)


def direct(labels, wave):
    """Rebuild the mixed rows with integer shifts before inspecting any labels."""
    length = SIZE//STEP
    shifts = [a*a-1 for a in range(1, isqrt(length)+1) if a % 3]
    inverse = pow(3, -1, SIZE)
    result = []
    for stage in range(STAGES):
        word = 0
        for j in range(FOLLOW+1):
            n = index(stage)+j*STEP
            high = (-n-2*inverse-POWER) % SIZE
            power, rem = divmod(high, STEP)
            assert rem == 0
            # Expand S^power, squaring by exponent doubling in characteristic two.
            mixer = 1
            for bit in range(power.bit_length()):
                if power >> bit & 1:
                    updated = 0
                    for offset in shifts:
                        if (offset << bit) >= length:
                            break
                        updated ^= mixer << (offset << bit)
                    mixer = updated & ((1 << length)-1)
            distance = n-labels[labels <= n]
            # At each shift, read the eligible labels directly from the full wave.
            values = np.zeros(len(distance), np.uint8)
            while mixer:
                low = mixer & -mixer
                delta = (low.bit_length()-1)*STEP
                if delta > n:
                    break
                selected = distance[:labels.searchsorted(n-delta, side='right')]-delta
                values[:len(selected)] ^= (wave[selected >> 3] >> (selected & 7) & 1).astype(np.uint8)
                mixer ^= low
            word |= (int(values.sum()) % 2) << j
        result.append(word)
    return tuple(result)


def all_reads(possible, wave, subset):
    assert sha256(wave[:SPAN//8]).hexdigest() == WAVE_HASH
    assert sha256(wave).hexdigest() == "77942337755af57581644873eec9d04ec6381e1b7f1df7191dece4e5302e3434"
    flags = possible & ~exclusion_bits()
    assert int(np.bitwise_count(flags).sum()) == 10523161
    roots = np.arange(1, isqrt(3*SIZE)+1)
    u = (roots[roots % 3 != 0]**2-1)//3
    labels = u[(flags[u >> 3] >> (u & 7) & 1) != 0]
    counts = multiplicities(labels)
    assert Counter(counts.tolist()) == {1: 908, 2: 1, 3: 113, 5: 3, 9: 1}
    assert labels[counts == 2].tolist() == [43396033]
    prefix = labels[labels <= FIRST]
    dist = FIRST-prefix
    assert np.array_equal(prefix[(wave[dist >> 3] >> (dist & 7) & 1) != 0], subset)
    odd = labels[counts % 2 != 0]
    words = project(odd, wave)
    assert words == WORDS == direct(odd, wave)
    print("Square labels, points and odd columns", len(labels), int(counts.sum()), len(odd))
    print("Partial XORs, stage first, trigger in low bit", words)
    print("Partial ones", sum(w.bit_count() for w in words))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="Also rebuild all 297 partial answers")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    viewer()
    subset = first()
    certificates()
    if args.full:
        with TemporaryDirectory() as folder:
            _, possible = masks(folder)
            exe = compile_native(folder, "grid_scalar_wave")
            stream = run(["rtk", "proxy", exe, str(SIZE), str(POWER)],
                         check=True, capture_output=True).stdout
        all_reads(possible, np.frombuffer(stream, np.uint8), subset)


if __name__ == "__main__":
    main()
