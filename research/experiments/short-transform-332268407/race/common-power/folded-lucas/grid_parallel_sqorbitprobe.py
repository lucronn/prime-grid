"""Factor-free small-step characters, full-grid zero checks and an unseen-height control."""
from array import array
from math import comb, sqrt
from time import process_time

import numpy as np
from flint import ctx, fmpz, fmpz_poly

from grid_parallel_sqbalance import exact, screened
from grid_parallel_sqgaps import TRIAL, remove_small, repeat_hits, strips, survivor_flags, v_at
from grid_parallel_sqgenerate import endpoint

POWERS = range(1, 13)
TWISTS = (1, 5, 7, 11)


def coefficients():
    rows = []
    for k in POWERS:
        a = 5**k
        m = a**4-a*a+1
        factors = []
        for j in TWISTS:
            z = pow(a, j, m)
            factors.append((z+pow(z, -1, m))*(z**3+1) % m)
        rows.append((m, factors))
    return rows


TABLE = coefficients()


def probes(r, v):
    """All 48 Jacobi values from moduli at most 112 bits long."""
    assert r > 0 and v > 0 and (r+v) % 2
    sign = 1 if pow(3, r, 5)*pow(2, v, 5) % 5 == 3 else -1
    dyadic = -1 if v == 1 else 1
    values = []
    for modulus, factors in TABLE:
        u = sign*(pow(3, r, modulus)*pow(2, v, modulus) % modulus)
        values.extend(dyadic*int(fmpz(1+u*w).jacobi(modulus)) for w in factors)
    return values


def verify_characters():
    assert (1+2*(57+pow(57, -1, 577))*(57**3+1)) % 577 == 0
    assert all(fmpz(1-57**j).jacobi(577) == -1 for j in TWISTS)
    tested = zeros = 0
    for r in range(1, 35):
        for v in range(1, 33):
            if (r+v) % 2 == 0:
                continue
            u = 3**r << v
            n = 1+36*u**4
            root = endpoint(u)//2 % n
            assert pow(root, 4, n)-pow(root, 2, n)+1 in (0, n)
            direct = [fmpz(5**k-pow(root, j, n)).jacobi(n)
                      for k in POWERS for j in TWISTS]
            assert probes(r, v) == direct
            tested += len(direct)
            zeros += direct.count(0)
    print("Direct vs reciprocal symbols, zeros", tested, zeros)


def cycle_sign(permutation):
    seen = bytearray(len(permutation))
    cycles = 0
    for i in range(len(permutation)):
        if not seen[i]:
            cycles += 1
            x = i
            while not seen[x]:
                seen[x] = 1
                x = permutation[x]
            assert x == i
    return (-1)**(len(permutation)-cycles)


def quotient(n, root, h):
    step = pow(root, 12//h, n)
    labels = array("I", [0])*n
    reps = []
    for x in range(1, n):
        if labels[x]:
            continue
        entry = h*len(reps)+1
        reps.append(x)
        y = x
        for j in range(h):
            labels[y] = entry+j
            y = y*step % n
        assert y == x
    assert len(reps)*h == n-1
    for multiplier, target in ((5, (-1, 1)), (root, (1, 0))):
        image = []
        rotation = 0
        for x in reps:
            i, j = divmod(labels[x*multiplier % n]-1, h)
            image.append(i)
            rotation += j
        assert (cycle_sign(image), rotation % h) == target


def sign_controls():
    for u in (12, 18):
        n = 1+36*u**4
        root = endpoint(u)//2 % n
        quotient(n, root, 12)
        parity = 0
        for start in (1, 3):
            for x in range(start*n//10+1, (start+1)*n//10+1):
                parity ^= fmpz(x).jacobi(n) & 1
        assert parity == int(fmpz(n).is_prime())
        print("N, quotient sign and shift of 5, unit sign", n, -1, 1, (-1)**parity)


def full():
    flags = survivor_flags()
    sample = np.flatnonzero(flags)[::7000]+1
    start = process_time()
    codes = np.array([probes(int(r), v_at(int(r))) for r in sample])
    print("Full-size sample, distinct signatures, CPU seconds", len(sample),
          len(np.unique(codes, axis=0)), round(process_time()-start, 4))

    # The order of 5^k at a zero divides 12. Strip the screened primes
    # from all six possible cyclotomic values in one primorial gcd.
    start = process_time()
    values = [(k, d, fmpz_poly.cyclotomic(d)(5**k))
              for k in POWERS for d in (1, 2, 3, 4, 6, 12)]
    grid = tuple(strips())
    previous = fmpz(1)
    fresh = []
    candidates = valid = incidences = 0
    for k, d, q in remove_small(values, TRIAL):
        while (common := q.gcd(previous)) > 1:
            q //= common
        if q == 1:
            continue
        previous *= q
        assert q.is_prime()
        candidates += 1
        p = int(q)
        if p % 12 != 1:
            continue
        valid += 1
        for r in repeat_hits(p, grid):
            incidences += 1
            if not flags[r-1]:
                continue
            v = v_at(r)
            u = pow(3, r, p)*pow(2, v, p) % p
            assert (1+36*u**4) % p == 0
            sign = 1 if pow(3, r, 5)*pow(2, v, 5) % 5 == 3 else -1
            i = 6*u*u
            root = (sign*3*u*(i-1)-i)*pow(2, -1, p) % p
            zeros = [(a, b) for a in POWERS for b in range(12)
                     if pow(5, a, p) == pow(root, b, p)]
            predicted = probes(r, v)
            assert [pair for pair, bit in zip(((a, b) for a in POWERS for b in TWISTS),
                                              predicted) if bit == 0] == [
                (a, b) for a, b in zeros if b in TWISTS]
            fresh.append((r, v, p, zeros))
    assert sorted(r for r, v, p, zeros in fresh) == [14642632, 28431502]
    print("New support primes, compatible, raw incidences, screened hits, CPU seconds",
          candidates, valid, incidences, sorted(fresh), round(process_time()-start, 4))


def held_out():
    wheel = fmpz.primorial_ui(1_000_000)
    weights = np.zeros(len(POWERS)*len(TWISTS))
    train = train_primes = 0
    for height in range(101, 300, 2):
        rows = screened(height, wheel)
        x = np.array([probes(r, v) for r, v, n in rows])
        labels = np.array([exact(*row) for row in rows])
        weights += (labels-labels.mean()) @ x
        train += len(rows)
        train_primes += labels.sum()
    print("Training labels, primes", train, train_primes)
    population = positive = picks = hits = 0
    mean = variance = 0.0
    distribution = np.array([1.0])
    for height in range(533, 652, 2):
        rows = screened(height, wheel)
        x = np.array([probes(r, v) for r, v, n in rows])
        n = len(rows)
        size = n//4
        choice = np.argsort(-(x @ weights), kind="stable")[:size]
        labels = np.array([exact(*row) for row in rows])
        primes = labels.sum()
        population += n
        positive += primes
        picks += size
        hits += labels[choice].sum()
        mean += size*primes/n
        variance += size*primes*(n-size)*(n-primes)/(n*n*(n-1))
        # Draw the same number of labels at each height without replacement.
        counts = [comb(primes, j)*comb(n-primes, size-j)/comb(n, size)
                  for j in range(min(primes, size)+1)]
        distribution = np.convolve(distribution, counts)
    print("Fresh heights, labels, primes, picks, hits, expected, SD, ratio, z",
          60, population, positive, picks, hits, round(mean, 4),
          round(sqrt(variance), 4), round(hits/mean, 4), round((hits-mean)/sqrt(variance), 4))
    assert np.isclose(distribution.sum(), 1)
    assert np.isclose(distribution @ np.arange(len(distribution)), mean)
    print("Probability of at least this many prime hits in matched random picks",
          distribution[hits:].sum())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    verify_characters()
    sign_controls()
    full()
    held_out()
    print("CPU seconds", round(process_time()-start, 3))
