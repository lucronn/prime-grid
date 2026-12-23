"""Quadratic representation spin on the screened reflected Prime Grid pairs."""
from collections import Counter
from csv import DictReader
from hashlib import sha256
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz

from grid_record_height import current_mask
from grid_record_overlay import EXAMPLE, MIRROR, OUTPUT
from grid_record_strip import A, P, S, V
from grid_strip_holdout import small_primes


def symbol(a, b):
    return int(fmpz(a).jacobi(b))


def spin_inputs(v, g, r, f):
    """Return the reduced numerator and positive denominator for v != 0."""
    denominator = fmpz((v**(4*g) << f)-1)
    numerator = pow(fmpz(2), r, denominator) + v**(2*g-1)
    return numerator, denominator


def record_spin(v):
    if v == 0:
        return -1
    shift = P+(S-1)//2
    z_mod_a = (1+pow(2, shift, A)*v) % A
    numerator, denominator = spin_inputs(v, 111, 248267, 1513)
    return -symbol(z_mod_a, A)*symbol(numerator, denominator)


def identity_controls():
    # Keep both Euclidean steps but scale the powers down for direct evaluation.
    checks = zeros = 0
    for g, r, f in ((1, 12, 9), (2, 7, 11), (3, 33, 3), (111, 13, 7), (111, 333, 1513)):
        e = 2*r+f
        t = g*e+r
        p = 2*t-e
        m = (1 << p)-1
        b = A*m << t
        for v in (0, 1, -1, -2, 3, -5, 11, 17, -148, 10035, -230001, V):
            z = 1+(v << (p+t))
            assert 2*b*b > z*z
            if v:
                numerator, denominator = spin_inputs(v, g, r, f)
                tail = symbol(numerator, denominator)
                assert gcd(numerator, denominator) == gcd(z, m)
            else:
                tail = 1
            assert tail == symbol(z, m)
            direct = symbol(b-z, 2*b-z)
            assert direct == -symbol(z, A)*tail
            assert (direct == 0) == (gcd(b, z) > 1)
            checks += 1
            zeros += direct == 0
    assert zeros > 0
    print("Identity controls, zero spins", checks, zeros)


def reflected():
    t = (S-1)//2
    e = 2*t-P
    assert e == 498047 and divmod(t, e) == (111, 248267)
    assert e-2*248267 == 1513
    assert V.bit_length() == 26
    mask = current_mask()
    started = process_time()
    signs = {}
    excluded = []
    with OUTPUT.open() as stream:
        for row in DictReader(stream):
            v, w = int(row["v"]), int(row["w"])
            assert v < w and v+w == MIRROR
            if mask[V+v] and mask[V+w]:
                signs[v] = (record_spin(v), record_spin(w))
            else:
                excluded.append((v, w))
    elapsed = process_time()-started
    assert excluded == [(-18051762, 17299394)]
    counts = Counter(signs.values())
    assert counts == {(1, -1): 636, (1, 1): 626, (-1, -1): 625, (-1, 1): 606}
    assert signs[EXAMPLE] == (1, -1) and signs[EXAMPLE+3] == (1, 1)
    digest = sha256()
    for v, (left, right) in sorted(signs.items()):
        digest.update(v.to_bytes(4, "little", signed=True))
        digest.update(bytes([left > 0, right > 0]))
    assert digest.hexdigest() == "4626307fcbbf1d030866feb3ab1d20f4cb0cd55f8aa38a05ef7b82be96eeb2cc"
    print("Current pairs, counts, CPU seconds", len(signs), counts, round(elapsed, 3))
    print("Spin table SHA-256", digest.hexdigest())


def scaled(p, s, start, trial):
    """Use the literal spin, independent of the compressed exponent identity."""
    b = A*((1 << p)-1) << ((s-1)//2)
    j = p+(s-1)//2
    counts = Counter()
    for v in range(start, start+50000):
        z = 1+(v << j)
        n = 2*b*b-z*z
        if gcd(n, trial) != 1 or gcd(z, b) != 1:
            continue
        spin = symbol(b-z, 2*b-z)
        assert spin in (-1, 1)
        counts[spin, bool(fmpz(n).is_prime())] += 1
    return counts


def sample(exponents, start, trial):
    totals = Counter()
    for p, s in exponents:
        row = scaled(p, s, start, trial)
        print("p, s, minus primes/total, plus primes/total", p, s,
              *(f"{row[key, True]}/{row[key, False]+row[key, True]}" for key in (-1, 1)))
        totals.update(row)
    return tuple(totals[key, prime] for key in (-1, 1) for prime in (False, True))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    identity_controls()
    reflected()
    trial = prod(small_primes(2048))
    initial = sample(((13, 15), (17, 21), (19, 23)), -25000, trial)
    holdout = sample(((11, 13), (15, 19), (23, 27)), 75000, trial)
    assert initial == (10936, 2689, 10911, 2561)
    assert holdout == (12089, 3001, 12091, 2959)
