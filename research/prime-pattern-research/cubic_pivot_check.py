"""Slow factor-free cubic root control using a ternary correction in the torus."""

from collections import Counter
from math import isqrt

from binary_rank import timed
from cubic_pivot import conj, generator as prime_generator, polynomial, sample, symbol
from cubic_resolvent import product_eis, split_root
from dyadic import N_BITS, prove
from dyadic_check import replay
from eta import BOUND
from overlap_check import factor
from structure import primes_through


ONE = (1, 0)


def multiply(a, b, n):
    """Coordinates in 1, sqrt(-3), independent of the symbol implementation."""
    x, y = a
    u, v = b
    return (x*u-3*y*v) % n, (x*v+y*u) % n


def torus(a, n):
    x, y = 2*a[0]-a[1], a[1]
    scale = pow(x*x+3*y*y, -1, n)
    return (x*x-3*y*y)*scale % n, 2*x*y*scale % n


def power(value, exponent, n, counts):
    result = ONE
    for bit in bin(exponent)[2:]:
        result = multiply(result, result, n)
        counts["squares"] += 1
        if bit == "1":
            result = multiply(result, value, n)
            counts["products"] += 1
    return result


def root(a, n, m, period, generator, counts, correct):
    den, num = polynomial(a)
    z = torus(a, n)
    u = power(z, pow(3, -1, m), n, counts)
    if correct and period > 3:
        if generator is None:
            assert n < 2**18
            counts["fallback"] += 1
            return any((den*(x**3-3*x)-num) % n == 0 for x in range(n))
        error = multiply(power(u, 3, n, counts), (z[0], -z[1]), n)
        step = power(generator, period//3, n, counts)
        table = (ONE, step, multiply(step, step, n))
        place = 1
        while place < period:
            residue = power(error, period//(3*place), n, counts)
            if residue not in table:
                return False
            digit = table.index(residue)
            if digit and place == 1:
                return False
            if digit:
                correction = power(generator, period-digit*place//3, n, counts)
                u = multiply(u, correction, n)
                error = multiply(error, power(correction, 3, n, counts), n)
                counts["nonzero corrections"] += 1
            place *= 3
    y = 2*u[0] % n
    counts["substitutions"] += 1
    return (den*(y**3-3*y)-num) % n == 0


def screen(n, bank, counts, correct, exhaustive=False, fixed=None):
    m = n-1
    while m % 3 == 0:
        m //= 3
    period = (n-1)//m
    labels = [symbol(n, ell, w) for ell, w, _ in bank]
    counts["labels"] += len(labels)
    if None in labels:
        return False
    pivot = None
    generator = None
    if fixed:
        for ell, w, anchor in fixed:
            counts["pivot lookups"] += 1
            anchor_code = symbol(n, ell, w)
            if anchor_code:
                break
        else:
            raise AssertionError("uncovered control")
    else:
        pivot = next((i for i, code in enumerate(labels) if code), None)
        if pivot is not None:
            anchor_code = labels[pivot]
            anchor = bank[pivot][2]
    if fixed or pivot is not None:
        if correct and period > 3:
            generator = power(torus(anchor, n), m, n, counts)
    passed = True
    for i, (_, _, a) in enumerate(bank):
        if i == pivot:
            continue
        if labels[i]:
            adjustment = anchor if labels[i] != anchor_code else conj(anchor)
            a = product_eis(a, adjustment)
        counts["root requests"] += 1
        if not root(a, n, m, period, generator, counts, correct):
            counts["failures"] += 1
            passed = False
            if not exhaustive:
                break
    return passed


def control():
    costs = Counter()
    with timed(costs, "setup"):
        bank = sample()
    assert len({ell for ell, _, _ in bank}) == len(bank)
    assert all(ell > BOUND for ell, _, _ in bank)
    with timed(costs, "fixed setup"):
        fixed = []
        for p in primes_through(163):
            if p % 3 == 1:
                w = split_root(p)
                fixed.append((p, w, prime_generator(p, w)))
        assert len(fixed) == 18
        pairs = [polynomial(product_eis(a, b))
                 for _, _, a in bank[:20] for _, _, z in fixed for b in (z, conj(z))]
        assert max(abs(x).bit_length() for pair in pairs for x in pair) <= 203
    with timed(costs, "common"):
        candidates = {}
        for n in (7, 9, 11):
            for k in range(1, 65, 3):
                candidates.setdefault((k << n)-1, (n, k))
        base = primes_through(64)
        pool = [v for v in candidates if all(v % p for p in base)]
    with timed(costs, "labels"):
        base = primes_through(isqrt(max(pool)))
        positives = [x for x in pool if factor(x, base) == [(x, 1)]]
    kept = {"uniform": pool}
    with timed(costs, "TF997"):
        extra = [p for p in primes_through(997) if p > 64]
        kept["TF997"] = [x for x in pool if all(x == p or x % p for p in extra)]
    for name in ("corrected", "uncorrected", "fixed"):
        counts = Counter()
        presets = fixed if name == "fixed" else None
        draws = bank[:20] if presets else bank
        correction = name != "uncorrected"
        with timed(costs, name):
            kept[name] = [x for x in pool if screen(x, draws, counts, correction, fixed=presets)]
        print(name, dict(counts))
        with timed(costs, "diagnostic"):
            full = Counter()
            results = [screen(x, draws, full, correction, True, presets) for x in positives]
            if correction:
                assert all(results)
        print("all prime requests", name, dict(full))
    for name, selected in kept.items():
        with timed(costs, name):
            hits = [x for x in selected if prove(*candidates[x])]
            assert all(replay(*candidates[x]) for x in hits)
        assert hits == [x for x in selected if x in positives]
        recall = len(hits)/len(positives)
        print(name, len(selected), len(hits), recall,
              recall*len(pool)/len(selected) if selected else None,
              sorted(set(positives)-set(hits)), "ms before bank",
              1000*(costs["common"]+costs[name]))
    print("bank including 84 probes, fixed setup, labels, diagnostic ms",
          *[1000*costs[k] for k in ("setup", "fixed setup", "labels", "diagnostic")])


def height():
    # For max(|a|,|b|) <= 2^H the cleared cubic has magnitude < 2^(3H+390).
    for bits in (387, 203):
        h = (N_BITS-1-bits-3)//3
        assert 3*h+bits+3 <= N_BITS-1
        gap = (BOUND*(BOUND+1)*5*10**3*2**(384+bits)).bit_length()
        threshold = 10*3**9*(gap-1)
        assert threshold < N_BITS
        print("fraction height, gap, threshold", h, gap, threshold)


if __name__ == "__main__":
    height()
    control()
