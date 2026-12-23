"""Exact cyclic diffusion as a central coefficient and as a source of split divisors."""

from hashlib import sha256
from math import ceil, comb, gcd, isqrt, log, log1p
from statistics import median
from sys import argv
from time import process_time

from flint import ctx, fmpz, fmpz_poly

from proth_cm58lowpart import alternate
from proth_cm58wrapcolumn import LABEL, M, MASK_HASH as PRIOR_HASH, N as PRIOR_N, mask as prior
from proth_diffusion_fareyboxzeros import FIRST, SIZE, U, hits, primes


N = 12_824_678
MASK_HASH = "2c9f998ab0d2f857f56514a7411bc1a7a1f85ea4b68f749df2365293d945f29f"


def cyclic(time, width):
    """Double the number of steps by cyclic convolution over the integers."""
    assert time > 0 and time & (time-1) == 0
    row = fmpz_poly([1, 1])
    for _ in range(time.bit_length()-1):
        square = row*row
        row = square.truncate(width)+square.right_shift(width)
    return row[time//2 % width]


def central():
    for b in (10, 12, 14):
        time = 1 << b
        half = time//2
        band = list(map(int, primes(half, time)))
        exact = fmpz.bin_uiui(time, half)
        assert all(exact % p == 0 for p in band)
        for scale in (4, 8):
            # Push the nearest alias at the left edge as far right as possible.
            target = scale*isqrt(time)
            width = half//(half//target)+1
            offset = half % width
            start = process_time()
            folded = cyclic(time, width)
            cost = process_time()-start
            assert folded == sum(fmpz.bin_uiui(time, k) for k in range(offset, time+1, width))
            error = folded-exact
            assert error > 0
            bits = int(exact//error).bit_length()-1
            keep = [p for p in band if folded % p == 0]
            guaranteed = [p for p in band if time-p < offset]
            lost = [p for p in band if offset <= time-p < offset+width]
            assert all(p in keep for p in guaranteed)
            assert all(p not in keep for p in lost)
            for p in band:
                v = time-p
                residue = sum(fmpz.bin_uiui(v, k) for k in range(offset, v+1, width))
                assert (folded-2*residue) % p == 0
            print("Steps, width, offset, bits, kept, guaranteed, certain misses, total, CPU",
                  time, width, offset, bits, len(keep), len(guaranteed), len(lost), len(band), cost)


def walk_pairs():
    """Count adjacent endpoints after wrapping. Use only walks with at least two laps."""
    for w in range(3, 17):
        row = [1]+[0]*(w-1)
        for t in range(1, 33):
            row = [a+b for a, b in zip(row, row[-1:]+row[:-1], strict=True)]
            if t < 2*w:
                continue
            for j, a in enumerate(row):
                b = row[(j+1) % w]
                common = gcd(a, b)
                yield a//common, b//common, (t, w, j)


def diffusion():
    pairs = {}
    for a, b, walk in walk_pairs():
        pairs.setdefault((a, b), walk)
    result = {}
    for (a, b), walk in pairs.items():
        value = a*a+58*b*b
        for q, _ in fmpz(value).factor():
            p = int(q)
            if p > SIZE:
                result.setdefault(p, (a, b, walk))
    return result, len(pairs)


def direct(count):
    """Take the first equally many eligible primes above the completed sieve."""
    found = []
    start = SIZE
    while len(found) < count:
        stop = start+(1 << 15)
        for q in primes(start, stop):
            p = int(q)
            if fmpz(-58).jacobi(p) == 1:
                found.append(p)
                if len(found) == count:
                    break
        start = stop
    return found


def walk_hits(p, a, b):
    # a/b is a square root of -58. The label solves 58*2^U*s = +/- a/b.
    root = a*pow(58*b*pow(2, U, p), -1, p) % p
    inv = pow(6, -1, p)
    indices = [(s-FIRST)*inv % p for s in (root, -root)]
    return sorted(i for i in indices if i < SIZE)


def timed_comparison():
    start = process_time()
    generated, pairs = diffusion()
    walk = {p: walk_hits(p, a, b) for p, (a, b, _) in generated.items()}
    elapsed = process_time()-start
    start = process_time()
    base = {p: hits(p) for p in direct(len(walk))}
    baseline = process_time()-start
    return walk, base, generated, pairs, elapsed, baseline


def compare():
    walk, base, generated, pairs, elapsed, baseline = timed_comparison()
    times = [elapsed]
    direct_times = [baseline]
    for _ in range(8):
        w, d, g, count, elapsed, baseline = timed_comparison()
        assert (w, d, g, count) == (walk, base, generated, pairs)
        times.append(elapsed)
        direct_times.append(baseline)
    print("Pairs, walk primes, direct primes, shared primes, median CPU walk and direct",
          pairs, len(walk), len(base), len(walk.keys() & base.keys()), median(times), median(direct_times))

    # Compare the arithmetic structure with different split primes of nearly equal sizes.
    matched = {}
    for p in sorted(walk):
        q = p+2
        while q in walk or q in matched or fmpz(-58).jacobi(q) != 1 or not fmpz(q).is_prime():
            q += 2
        matched[q] = hits(q)
    print("Largest displacement in size control", max(q-p for p, q in zip(sorted(walk), matched, strict=True)))

    for p, (a, b, (t, w, j)) in generated.items():
        x, y = (sum(comb(t, k) for k in range(z, t+1, w)) for z in (j, (j+1) % w))
        assert a*y == b*x and gcd(a, b) == 1 and (a*a+58*b*b) % p == 0
        assert walk[p] == hits(p)
    for name, trial in (("Walk", walk), ("Matched", matched), ("Direct", base)):
        for p, indices in trial.items():
            assert fmpz(p).is_prime() and p > SIZE and indices == alternate(p)
            for i in indices:
                assert (1+29*(FIRST+6*i)**2*pow(2, M, p)) % p == 0
        # Uniform nonzero roots for s = FIRST + 6*i exclude the index giving s = 0.
        expected = sum(2*(SIZE-((-FIRST*pow(6, -1, p)) % p < SIZE))/(p-1) for p in trial)
        print(name, "range, raw hits, uniform-root expectation", min(trial), max(trial),
              sum(map(len, trial.values())), expected)
    return walk, matched, base, generated


def extend(live, walk, matched, base, generated):
    assert sha256(live).hexdigest() == PRIOR_HASH and not live[LABEL]
    removed = set()
    for name, source in (("Walk", walk), ("Matched", matched), ("Direct", base)):
        witnesses = {i: p for p, indices in source.items() for i in indices if live[i]}
        print(name, "fresh, overlap", len(witnesses), len(removed & witnesses.keys()))
        if name == "Walk" and witnesses:
            for i in sorted(witnesses)[:3]:
                p = witnesses[i]
                print("Walk example", i, p, generated[p])
        raw = "".join(f"{i} {p}\n" for i, p in sorted(witnesses.items()))
        print(name, "witness SHA-256", sha256(raw.encode()).hexdigest())
        removed.update(witnesses)
    for i in removed:
        live[i] = 0
    n = live.count(1)
    digest = sha256(live).hexdigest()
    assert n == PRIOR_N-len(removed) == N and digest == MASK_HASH
    tests = ceil(log(.5)/log1p(-1.78825/n))
    print("Total new, remaining, excluded, hash", len(removed), n, SIZE-n, digest)
    print("Tests, estimated T4-years", tests, ((tests+1)*2_300_000+1000)/31_536_000)
    return live


def mask():
    return extend(prior(), *compare())


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    central()
    data = compare()
    print("Through comparison CPU", process_time()-start, flush=True)
    if "--mask" in argv:
        extend(prior(), *data)
    print("Total CPU", process_time()-start)
