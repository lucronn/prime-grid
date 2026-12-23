"""Measure root sampling bias without using factors to generate the samples."""

from array import array
from collections import Counter
from math import gcd, isqrt
from time import process_time

from flint import fmpz

from principal_quadratics import FORMS, SMALL, WHEEL, adjustments, panel


def candidates(m, h):
    shifts = {p: pow(2, m, p) for p in SMALL}
    switches = adjustments((1 << h)-1)
    return {k: tuple(panel(k, shifts, switches.get(k)))
            for k in range(2, 1 << h, 3)
            if isqrt(2*k)**2 != 2*k and gcd(1+(k << m), WHEEL) == 1}


def square_table(limit, bits):
    """Chain all positive z with a common value of z^2 modulo 2^bits."""
    size = 1 << bits
    head = array("i", [0]) * size
    previous = array("i", [0]) * (limit+1)
    for z in range(1, limit+1):
        index = z*z % size
        previous[z] = head[index]
        head[index] = z
    return head, previous


def roots_for_form(form, m, h, eligible, head, previous):
    a, b, c = form
    delta = 4*a*c-b*b
    top = 4*a*(1+(((1 << h)-1) << m))
    step = 1 << (m+2)
    for y in range(1, isqrt(top//delta)+1):
        offset = delta*y*y - 4*a
        z = head[-offset % step]
        while z:
            k, rem = divmod((z*z+offset)//step, a)
            if not rem and k in eligible:
                # Either sign of y gives the same root up to global sign.
                for sign in (1, -1):
                    x, r = divmod(z-sign*b*y, 2*a)
                    if r or gcd(x, y) != 1:
                        continue
                    n = 1+(k << m)
                    root = z*pow(y, -1, n) % n
                    assert (root*root+delta) % n == 0
                    yield k, min(root, n-root)
                    break
            z = previous[z]


def generate(m, h, labels):
    max_a = max(a for forms in FORMS.values() for a, b, c in forms)
    head, previous = square_table(isqrt(4*max_a*(1 << (m+h))), m+2)
    weight = Counter({k: 1 for k in labels})
    stages = []
    for j in range(8):
        before = weight
        weight = Counter()
        for d in sorted({labels[k][j] for k in before}):
            eligible = {k for k in before if labels[k][j] == d}
            seen = {}
            for form in FORMS[d]:
                for k, root in roots_for_form(form, m, h, eligible, head, previous):
                    seen.setdefault(k, set()).add(root)
            for k, roots in seen.items():
                weight[k] = before[k]*len(roots)
                if len(roots) > 1:
                    u, v = sorted(roots)[:2]
                    n = 1+(k << m)
                    assert 1 < gcd(u-v, n) < n
        stages.append(weight)
    return stages


def parity_stream(m, h, labels):
    """One bit per label, no root conversion or hashing of tuples."""
    head, previous = square_table(isqrt(1 << (m+h)), m)
    out = bytearray(1 << (h-3))
    count = 0
    distinct = set()
    for y in range(4, len(previous), 4):
        offset = y*y-1
        x = head[-offset % (1 << m)]
        while x:
            k = (x*x+offset) >> m
            if k in labels and gcd(x, y) == 1:
                out[k//8] ^= 1 << (k % 8)
                count += 1
                distinct.add(k)
            x = previous[x]
    hits = {k for k in labels if out[k//8] & (1 << (k % 8))}
    return hits, distinct, count


def replay(m, h):
    labels = candidates(m, h)
    start = process_time()
    stages = generate(m, h, labels)
    generation = process_time()-start

    start = process_time()
    hits, distinct, count = parity_stream(m, h, labels)
    parity = process_time()-start
    assert distinct == set(stages[0]) and count == sum(stages[0].values())

    start = process_time()
    primes = set()
    for k in labels:
        n = 1+(k << m)
        if pow(fmpz(3), (n-1)//2, n) == n-1:
            primes.add(k)
    direct = process_time()-start
    assert hits == primes

    for k, tests in labels.items():
        n = 1+(k << m)
        assert bool(fmpz(n).is_prime()) == (k in primes)
        divisors = [int(q) for q, _ in fmpz(n).factor()]
        split = True
        for j, (d, weights) in enumerate(zip(tests, stages, strict=True), 1):
            split &= all(pow(-d, (q-1)//2, q) == 1 for q in divisors)
            expected = (1 << (j*(len(divisors)-1))) if split else 0
            assert weights[k] == expected
            assert weights[k] % (1 << j) == int(k in primes)
    print("m,h,labels,primes,ms for all stages, parity, Proth", m, h, len(labels),
          len(primes), *(round(1000*t, 4) for t in (generation, parity, direct)))
    print("unique labels", [len(w) for w in stages])
    print("orbit counts", [sum(w.values()) for w in stages])
    print("maximum multiplicities", [max(w.values()) for w in stages])
    return [(len(w), sum(w.values()), len(primes)) for w in stages]


if __name__ == "__main__":
    trials = [replay(m, h) for m, h in [(15, 15), (17, 16), (19, 16)]]
    for j, stage in enumerate(zip(*trials, strict=True), 1):
        accepted, solutions, primes = map(sum, zip(*stage, strict=True))
        print("tests, accepted, solutions, primes, label and orbit prime fractions",
              j, accepted, solutions, primes, round(primes/accepted, 6),
              round(primes/solutions, 6))
