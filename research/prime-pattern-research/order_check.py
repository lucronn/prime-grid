"""Exhaustive small controls for the rational and Lucas screens in order.md."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import gcd, lcm
from time import perf_counter

from binary_rank import (BASE, EXTRA, check_prime, composite_witness, lucas_trace,
                         prime_certificate, timed)
from digit_sieve import small_intervals
from structure import primes_through


L = lcm(*range(1, 12))
PRIMES = primes_through(4096)


def bases(x, scale):
    return [(False, 2, 1), (False, x + scale, x - 2*scale),
            (True, 3, 1), (True, x + 3*scale, x - 4*scale)]


def matrix_trace(a, b, e, n):
    """Trace of [[a,-b],[b,0]]^e, equal to b^e V_e(a/b)."""
    u, v, w, z = 1, 0, 0, 1
    for bit in bin(e)[2:]:
        u, v, w, z = ((u*u + v*w) % n, v*(u+z) % n,
                      w*(u+z) % n, (z*z + v*w) % n)
        if bit == "1":
            u, v, w, z = ((a*u-b*w) % n, (a*v-b*z) % n, b*u % n, b*v % n)
    return (u+z) % n


def stage(n, parameters, e, cleared=False):
    trace = []
    for lucas, a, b in parameters:
        if b != 1:
            divisor = gcd(b, n)
            trace.append(divisor)
            if divisor == n:
                continue
            if divisor > 1:
                break
        if cleared:
            power = matrix_trace(a, b, e, n) if lucas else pow(a, e, n)
            difference = power - (2 if lucas else 1) * pow(b, e, n)
        else:
            base = a * pow(b, -1, n) % n
            difference = lucas_trace(base, e, n) - 2 if lucas else pow(base, e, n) - 1
        hit = gcd(difference, n)
        trace.append(hit)
        if 1 < hit < n:
            break
    return tuple(trace)


def order(q, x, lucas, counts):
    def identity(i):
        return lucas_trace(x, i, q) == 2 if lucas else pow(x, i, q) == 1

    size = q - 1
    if lucas:
        symbol = pow(x*x - 4, (q-1)//2, q)
        if symbol == q - 1:
            counts["nonsplit"] += 1
            size = q + 1
        else:
            counts["split" if symbol else "repeated"] += 1
    else:
        counts["rational"] += 1
    assert identity(size)
    for p in PRIMES:
        if p > size:
            break
        while size % p == 0 and identity(size//p):
            size //= p
    return size


def order_controls(parameters, counts):
    bands = defaultdict(set)
    budget = 0
    for lucas, a, b in parameters:
        budget += 2 + max(abs(a), abs(b)).bit_length()
        for q in PRIMES[1:]:
            if b % q == 0 or (not lucas and a % q == 0):
                counts["nonunit"] += 1
                continue
            x = a * pow(b, -1, q) % q
            r = order(q, x, lucas, counts)
            assert (q-1) % r == 0 or (q+1) % r == 0
            bands[q.bit_length()-1, r].add(q)

            def value(i):
                return matrix_trace(x, 1, i, q) if lucas else pow(x, i, q)

            target = 2 if lucas else 1
            assert value(r) == target
            for e in (L, 13*L):
                observed = value(e)
                assert (observed == target) == (e % r == 0)
                assert (observed == q-target) == (2*e % r == 0 and e % r != 0)
                if lucas:
                    assert (observed == 0) == (4*e % r == 0 and 2*e % r != 0)
            assert (value(17) == value(9)) == (8 % r == 0 or (lucas and 26 % r == 0))
    for (t, r), hits in bands.items():
        mass = sum(Q(1, q) for q in hits)
        assert mass <= Q(r*budget, t*2**t)
        assert mass <= (2 + Q(1, 2**t))/r
    counts["bands"] += len(bands)


def order_screen(initial, m, sign, cost, controls):
    with timed(cost, "stage1"):
        first = {n: stage(n, bases(k, 1), L) for n, k in initial.items()}
        one = {n for n, trace in first.items() if trace[-1] in (1, n)}
    with timed(cost, "stage2"):
        second = {n: stage(n, bases(initial[n], 1), 13*L) for n in one}
        both = {n for n, trace in second.items() if trace[-1] in (1, n)}
    with timed(cost, "replay_gcd"):
        parameters = bases(-sign, 1 << m)
        for e, paths in ((L, first), (13*L, second)):
            for n, trace in paths.items():
                assert trace == stage(n, parameters, e, cleared=True)
                controls["gcds"] += len(trace)
                controls["full_zeros"] += trace.count(n)
    with timed(cost, "orders"):
        order_controls(parameters, controls)
    return one, both


def population(m, sign, cost, controls, screen=order_screen):
    """Use one trial-labeled population and proof replay for both screen studies."""
    with timed(cost, "generate"):
        raw = [(k, (k << m) + sign) for k in range(2**(m-1)+1, 2**m, 2)]
    with timed(cost, "sieve17"):
        initial = {n: k for k, n in raw if all(n % p for p in BASE if p <= 17)}
    with timed(cost, "to97"):
        deeper = {n for n in initial if all(n % p for p in BASE if p > 17)}
    with timed(cost, "to997"):
        deepest = {n for n in deeper if all(n % p for p in EXTRA)}
    one, both = screen(initial, m, sign, cost, controls)
    assert both <= one <= initial.keys()
    with timed(cost, "trial_labels"):
        labels = {n: bool(flag) for block in small_intervals(m, sign) for n, flag in block}
        primes = {n for n, prime in labels.items() if prime}
        assert len(labels) == len(raw) and primes <= both & deepest

    pools = {"base": initial, "97": deeper, "997": deepest, "first": one, "both": both}
    for n in initial:
        start = perf_counter()
        witness = composite_witness(n)
        if witness is None:
            a = prime_certificate(n, sign)
        duration = perf_counter() - start
        assert (witness is None) == labels[n]
        for key, pool in pools.items():
            if n in pool:
                cost["test_" + key] += duration
        if witness is None:
            with timed(cost, "proof_replay"):
                if sign == 1:
                    assert check_prime(n, sign, a, m)
                else:
                    # At k=2^m-1, the only possible small divisor 2^m-1 misses n.
                    assert initial[n] < 2**m and matrix_trace(a, 1, (n+1)//4, n) == 0
    sizes = Counter(raw=len(raw), primes=len(primes))
    sizes.update({name: len(pool) for name, pool in pools.items()})
    print(f"m={m} sign={sign:+d}", dict(sizes))
    return sizes


def report(totals, cost, counts):
    print("pools", dict(totals), "controls", dict(counts))
    common = cost["generate"] + cost["sieve17"] + cost["proof_replay"]
    for method, extra in (("base", 0), ("97", cost["to97"]), ("997", cost["to97"]+cost["to997"]),
                          ("first", cost["stage1"]), ("both", cost["stage1"]+cost["stage2"])):
        seconds = common + extra + cost["test_" + method]
        print(f"{method}: lift={totals['base']/totals[method]:.7f} seconds={seconds:.5f}")
    print("seconds", {name: round(seconds, 5) for name, seconds in cost.items()})


def main():
    counts, cost, totals = Counter(), Counter(), Counter()
    for a, e in product(range(-2, 3), range(1, 13)):
        trace = matrix_trace(a, 1, e, 101)
        assert trace in (0, 1, 2, 99, 100) and trace == lucas_trace(a, e+12, 101)
        counts["torsion"] += 1
    for m, sign in product((10, 12, 15), (1, -1)):
        totals.update(population(m, sign, cost, counts))
    report(totals, cost, counts)


if __name__ == "__main__":
    main()
