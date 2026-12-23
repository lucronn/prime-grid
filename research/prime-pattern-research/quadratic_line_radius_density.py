"""Full-width finite censuses for the complete-radius Proth line."""

import argparse
from hashlib import sha256
from math import fsum, gcd, isqrt, log, pi, prod, sqrt
from statistics import median
from time import process_time

from flint import ctx, fmpz

from structure import primes_through


WIDTH = 8192
SIEVE = 1 << 15
FLOOR = 0.87 / 0.89969000
CHECK = (0, 1, 1023, 2047, 4095, 6143, 8190, 8191)
GROUPS = {
    "dry": ((89, 7),),
    "confirm": ((107, 23), (127, 41)),
    "composite": ((85, 5), (97, 17), (139, 47)),
}


def local_constant(split):
    ell = log(1 + sqrt(2)) / sqrt(2)
    return pi**2 / (4 * ell) * prod((q + 1) / (q - 1) for q in split)


def survival_weights(extra, merged=()):
    """Average over seeds, treating primes of the fixed coordinate separately."""
    base = prod(1 - 2/q for q in extra)
    base *= prod(1 - 1/q for q in merged)
    weights = [base] * WIDTH
    for q in extra:
        for j in range((q - 1)//2, WIDTH, q):
            weights[j] /= 1 - 2/q
    for q in merged:
        for j in range((q - 1)//2, WIDTH, q):
            weights[j] = 0.0
    return weights


def sieve_mask(u, roots):
    mask = bytearray([1]) * WIDTH
    for q, root in roots:
        if u % q == 0:
            continue
        t = root * pow(u, -1, q) % q
        for residue in (t, -t):
            start = (residue - 1) * ((q + 1)//2) % q
            if start < WIDTH:
                mask[start::q] = bytes(1 + (WIDTH - 1 - start)//q)
    return mask


def aggregate(rows):
    count, z, b, corrected = (fsum(column) for column in zip(*rows))
    return int(count), count/z, z/b, z/corrected, count/corrected


def report(rows):
    print("totals count, E_Z, E_B, E_*", *(fsum(c) for c in zip(*rows)))
    print("pooled count, R, T, E_Z/E_*, count/E_*", aggregate(rows))
    counts, exposures, raw, corrected = zip(*rows)
    ratios = [c/z for c, z in zip(counts, exposures) if z]
    series = {
        "count": counts,
        "R": ratios,
        "T": [z/b for z, b in zip(exposures, raw)],
        "E_Z/E_*": [z/s for z, s in zip(exposures, corrected)],
        "count/E_*": [c/s for c, s in zip(counts, corrected)],
    }
    for name, values in series.items():
        print("seed min, median, max", name, min(values), median(values), max(values))
    omitted = [aggregate(rows[:i] + rows[i+1:])[1] for i in range(len(rows))]
    print("R leave-one-out", min(omitted), max(omitted))
    print("R halves", aggregate(rows[:16])[1], aggregate(rows[16:])[1])
    print("R floor, defined seeds, below, population below", FLOOR,
          len(ratios), sum(ratio < FLOOR for ratio in ratios), aggregate(rows)[1] < FLOOR)


def census(a, cutoff, composite=False):
    started = process_time()
    primes = primes_through(SIEVE)
    primorial = prod(primes)
    split = [q for q in primes if q % 8 in (1, 7)]
    small = [q for q in split if q <= cutoff]
    extra = split[len(small):]
    wheel = prod(small)
    k = (a - 1)//2
    x = 1 << a
    m = x - 1
    assert m > SIEVE and gcd(m, wheel) == 1
    if a in primes:
        ll = 4
        for _ in range(a - 2):
            ll = (ll*ll - 2) % m
        assert (ll != 0) == composite
    else:
        assert composite and a == 85 and m % 31 == 0

    bits = k - wheel.bit_length() - 36
    assert bits == 5
    u0 = (isqrt(x // (2 * WIDTH * wheel)**2) + 1) | 1
    last = u0 + 2 * ((1 << bits) - 1)
    assert (last - u0) * WIDTH < u0
    print("a, B, wheel, u0, last", a, cutoff, wheel, u0, last)
    cb, cz = local_constant(small), local_constant(split)
    merged = [q for q in extra if m % q == 0]
    assert merged == {85: [31], 97: [11447]}.get(a, [])
    regular = [q for q in extra if q not in merged]
    weights = survival_weights(regular, merged)
    uncorrected = survival_weights(extra) if composite else []
    checks = sorted(set(CHECK) | {(q-1)//2 for q in merged if q < 2*WIDTH})
    roots = []
    for q in regular:
        denominator = pow(2, k, q) * wheel * int(fmpz(2).sqrtmod(q))
        root = m * pow(denominator, -1, q) % q
        assert root and (m*m - x * (wheel * root)**2) % q == 0
        roots.append((q, root))

    masks, labels = sha256(), sha256()
    survivors = checked_alive = checked_prime = 0
    merged_strikes = dead = 0
    wrong_exposure = []
    rows = []
    setup = process_time() - started
    generation = sieving = testing = checking = 0.0
    base = fmpz(2)
    for u in range(u0, last + 1, 2):
        begin = process_time()
        step = x * (wheel * u)**2
        assert step * (4 * WIDTH - 1)**2 < 4*m*m < step * (4 * WIDTH)**2
        candidates = [m*m - step * t*t for t in range(1, 2 * WIDTH, 2)]
        assert candidates[-1] > SIEVE
        inverse_logs = [1/log(value) for value in candidates]
        generated = process_time()
        alive = sieve_mask(u, roots)
        if merged:
            before = sum(alive)
            for q in merged:
                if u % q == 0:
                    alive = bytearray(WIDTH)
                    dead += 1
                    break
                for j in range((q - 1)//2, WIDTH, q):
                    alive[j] = 0
            merged_strikes += before - sum(alive)
        sieved = process_time()
        prime = bytearray(WIDTH)
        for j, kept in enumerate(alive):
            if kept:
                value = candidates[j]
                prime[j] = pow(base, (value - 1)//4, fmpz(value)) == value - 1
        tested = process_time()
        for j in checks:
            value = 1 + x * (x - 2 - (wheel * u * (2*j + 1))**2)
            assert value == candidates[j]
            assert (gcd(value, primorial) == 1) == alive[j]
            assert (pow(2, (value - 1)//4, value) == value - 1) == prime[j]
            assert bool(fmpz(value).is_prime()) == prime[j]
            checked_alive += alive[j]
            checked_prime += prime[j]
        checking += process_time() - tested
        generation += generated - begin
        sieving += sieved - generated
        testing += tested - sieved
        masks.update(alive)
        labels.update(prime)
        survivors += sum(alive)
        ez = cz * fsum(w for w, keep in zip(inverse_logs, alive) if keep)
        eb = cb * fsum(inverse_logs)
        corrected = cz * fsum(w * s for w, s in zip(inverse_logs, weights))
        rows.append((sum(prime), ez, eb, corrected))
        if composite:
            wrong_exposure.append(cz * fsum(w * s for w, s in zip(inverse_logs, uncorrected)))

    print("C_B, C_Z, survivors", cb, cz, survivors)
    print("checked, alive, prime", len(checks) * len(rows), checked_alive, checked_prime)
    if composite:
        assert bool(dead) == (a == 85)
        print("merged primes, dead seeds, extra strikes, wrong E_*",
              merged, dead, merged_strikes, fsum(wrong_exposure))
    print("sieve SHA256", masks.hexdigest())
    print("prime SHA256", labels.hexdigest())
    report(rows)
    print("CPU setup, generation, sieve, proof, checks, total",
          setup, generation, sieving, testing, checking, process_time() - started)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=GROUPS)
    args = parser.parse_args()
    ctx.threads = 1
    for exponent, bound in GROUPS[args.group]:
        census(exponent, bound, composite=args.group == "composite")
