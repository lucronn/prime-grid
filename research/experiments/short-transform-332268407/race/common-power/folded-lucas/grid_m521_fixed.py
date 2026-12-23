"""Signed exponent recurrences on the M521 prime-candidate grid."""

from collections import Counter
from hashlib import sha256
from math import ceil, gcd, log, log1p
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_reuse_construct import EXPONENT as E, FIRST, LIMIT, P, STOP, STRIDE

BOUND = 1 << 24
RADIUS = 64


def powers(base, exponent, moduli):
    value = np.ones_like(moduli)
    while exponent:
        if exponent % 2:
            value = value*base % moduli
        exponent //= 2
        base = base*base % moduli
    return value


def eligible():
    """All possibly striking primes up to the new cutoff."""
    primes = np.ones(BOUND, dtype=bool)
    primes[:2] = False
    for p in range(2, 4096):
        if primes[p]:
            primes[p*p::p] = False
    all_primes = np.flatnonzero(primes)
    assert len(all_primes) == 1_077_871
    for cutoff in (LIMIT, BOUND):
        p = all_primes[all_primes <= cutoff]
        rate = np.prod(p/(p-1))/(332_192_812*log(2))
        trials = ceil(log(0.5)/log1p(-rate))
        years = 335_380_940*trials*0.006689922/(365*86400)
        print("Model cutoff, rate, trials, years", cutoff, rate, trials, round(years))
    q = all_primes[all_primes % 4 == 1]
    assert len(q) == 538_763
    return q[STRIDE % q != 0].astype(np.uint64)


def relations(q):
    """Select P^(2e) = ±P^(2r), preferring the smallest absolute r."""
    p = powers(2, 521, q)-1
    p2 = p*p % q
    full = powers(p2, E, q)
    inverse_test = full.copy()
    small = np.ones_like(q)
    found = {}
    positive = set()
    for j in range(RADIUS+1):
        for r, sign, select in (
            (j, 1, full == small),
            (-j, 1, inverse_test == 1),
            (j, -1, full == q-small),
            (-j, -1, inverse_test == q-1),
        ):
            for prime in q[select]:
                prime = int(prime)
                found.setdefault(prime, (r, sign))
                if sign == 1:
                    positive.add(prime)
        inverse_test = inverse_test*p2 % q
        small = small*p2 % q
    print("Positive recurrences, signed union", len(positive), len(found))
    return found


def short_label(k, r, sign):
    if r >= 0:
        return 1 + sign*(k*P**r)**2
    return P**(-2*r) + sign*k*k


def strike(kept, q, recurrence=None):
    """Strike two classes, verifying the roots with the original exponent."""
    if recurrence is None:
        r, sign = E, 1
    else:
        r, sign = recurrence
        assert pow(P, 2*(E-r), q) == sign % q
    if sign == -1:
        root = 1
    else:
        z = 2
        while True:
            root = pow(z, (q-1)//4, q)
            if root not in (1, q-1):
                break
            z += 1
    step = STRIDE*pow(P, r, q) % q
    j = root*pow(step, -1, q) % q
    full_step = step if recurrence is None else STRIDE*pow(P, E, q) % q
    for offset in (j, q-j):
        start = (offset-FIRST) % q
        assert (1+(full_step*(FIRST+start))**2) % q == 0
        if recurrence is not None:
            assert short_label(STRIDE*(FIRST+start), r, sign) % q == 0
        kept[start::q] = bytes(len(range(start, len(kept), q)))


def controls():
    """Compare the ordinary and short gcds using exact, scaled powers."""
    checked = nontrivial = 0
    for e in (2, 3, 5):
        for k in (20, 740, 1300, 9840, 9860, 9880):
            n = 1+(k*P**e)**2
            for r in range(1-e, e):
                for sign in (-1, 1):
                    label = short_label(k, r, sign)
                    expected = gcd(n, label)
                    reduced = gcd(pow(P, 2*(e-r), abs(label))-sign, label)
                    assert expected == reduced < n
                    checked += 1
                    nontrivial += expected > 1
    print("Reduced gcd controls, nontrivial", checked, nontrivial)


def check_positions(kept, primes):
    """Recompute sample membership by substitution, without square roots or inverses."""
    p = powers(2, 521, primes)-1
    multiplier = STRIDE*powers(p, E, primes) % primes
    passed = 0
    for i in range(65):
        j = FIRST + i*(STOP-FIRST-1)//64
        value = multiplier*j % primes
        clear = not np.any((1+value*value) % primes == 0)
        assert bool(kept[j-FIRST]) == clear
        passed += clear
    print("Direct-substitution samples, survivors", 65, passed)


def replay():
    ctx.threads = 1
    controls()
    primes = eligible()
    kept = bytearray([1])*(STOP-FIRST)
    for q in primes[primes <= LIMIT]:
        strike(kept, int(q))
    assert kept.count(1) == 26_098_836
    assert sha256(kept).hexdigest() == "0dcf849c73faa968ce9b78dd975d52cb7590556c41886152935ef4d425087138"
    sample = 69_430_978
    assert kept[sample-FIRST]
    auxiliary = (sample*STRIDE)**2-1
    assert gcd(pow(P, 2*E, auxiliary)+1, auxiliary) == 6_071_113
    extra = primes[primes > LIMIT]
    recurrences = relations(extra)
    print("By chosen sign", Counter(sign for r, sign in recurrences.values()))
    print("r=0", sorted((q, s) for q, (r, s) in recurrences.items() if not r))
    for radius in (0, 1, 2, 4, 8, 16, 32, 64):
        for q, (r, sign) in recurrences.items():
            if (radius == 0 and r == 0) or radius//2 < abs(r) <= radius:
                assert fmpz(q).is_prime()
                strike(kept, q, (r, sign))
        print("Radius, cumulative primes, survivors", radius,
              sum(abs(r) <= radius for r, _ in recurrences.values()), kept.count(1))
    assert not kept[sample-FIRST] and kept.count(1) == 25_748_397
    print("Recurrence digest", sha256(kept).hexdigest())
    for prime in extra:
        q = int(prime)
        if q not in recurrences:
            strike(kept, q)
    assert len(extra) == 537_822 and kept.count(1) == 15_249_360
    digest = sha256(kept).hexdigest()
    assert digest == "7fc015fb5abd1ecc52a315c35c907748dd6a0f18a950dcf2d5cfbbdc107fac1e"
    print("All extra eligible primes, survivors, digest", len(extra), kept.count(1), digest)
    check_positions(kept, primes)


if __name__ == "__main__":
    start = process_time()
    replay()
    print("CPU seconds", round(process_time()-start, 3))
