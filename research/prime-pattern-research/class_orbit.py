"""Order of the split prime above two in discriminants 1-2^n k."""

from collections import Counter
from math import gcd, isqrt, prod

from binary_rank import timed
from dyadic import N_BITS, prove
from dyadic_check import replay
from eta import SUPPLY
from eta_forms import reduced_forms
from overlap_check import factor
from structure import primes_through


def reduce_form(a, b, c):
    """Reduce a positive definite binary form, keeping b positive at ties."""
    while True:
        shift = (a - b) // (2*a)
        c += shift * (b + a*shift)
        b += 2*a*shift
        if a <= c:
            return a, abs(b) if a == c else b, c
        a, b, c = c, -b, a


def step(form):
    """Multiply by (2,alpha), using an index-two sublattice."""
    a, b, c = form
    if a % 2 == 0 and b % 4 == 3:
        return reduce_form(a // 2, b, 2*c)
    shift = (b % 4 == 3) if a % 2 else (c % 2)
    return reduce_form(2*a, b + 2*a*shift, (c + (a + b)*shift) // 2)


def orbit(q, limit=None):
    """Stop at the identity or at the first nonidentity self-inverse class."""
    form = (1, 1, q)
    steps = 0
    while limit is None or steps < limit:
        form = step(form)
        steps += 1
        a, b, c = form
        if a == 1:
            return steps, steps, None
        if a == b:
            return 2*steps, steps, a
        if a == c:
            return 2*steps, steps, 2*a - b
    return None, steps, None


def lifted_form(q, exponent):
    """Construct P^exponent in a single lattice via a Hensel-lifted root."""
    root = 0
    bits = 1
    while bits < exponent:
        bits = min(2*bits, exponent)
        modulus = 1 << bits
        error = root*root + root + q
        root = (root - error * pow(2*root+1, -1, modulus)) % modulus
    leading = 1 << exponent
    last, rem = divmod(root*root + root + q, leading)
    assert rem == 0
    return reduce_form(leading, 2*root+1, last)


def verify_order(n, k, primes, totals):
    q = k << (n - 2)
    value = 4*q - 1
    e = (q & -q).bit_length() - 1
    odd = q >> e
    order, steps, divisor = orbit(q)
    identity = (1, 1, q)
    assert lifted_form(q, order) == identity
    for p, _ in factor(order, primes):
        assert lifted_form(q, order // p) != identity
    assert lifted_form(q, e) == reduce_form(odd, -1, 1 << e)
    assert (order % 2 == 0) == (divisor is not None)
    if divisor is not None:
        assert 1 < divisor < value and value % divisor == 0
        totals["proper factors"] += 1
    parts = factor(value, primes)
    obstruction = any(p % 8 in (3, 5) for p, _ in parts)
    assert not obstruction or divisor is not None
    if odd == 1:
        assert order == e
        totals["pure powers"] += 1
    else:
        quotient, remainder = divmod(order, e)
        assert odd**quotient >= 2**remainder + 2**(e - remainder)*odd - 1
        totals["form bounds"] += 1
    odd_factors = factor(odd, primes)
    g = gcd(e, *(power for _, power in odd_factors))
    if g > 1:
        root = (1 << (e // g)) * prod(p**(power // g) for p, power in odd_factors)
        assert root**g == q
        for j in range(1, g+1):
            d = root**j
            assert (reduce_form(d, 1, q // d) == identity) == (j == g)
        totals["even torsion" if g % 2 == 0 else "odd torsion"] += 1
    if value < 2**15:
        classes = sum(1 for _ in reduced_forms(-value))
        assert classes % order == 0 and classes % 2 == (len(parts) == 1)
        totals["class counts"] += 1
    totals["nonfundamental"] += any(power > 1 for _, power in parts)
    totals["cases"] += 1
    totals["steps"] += steps


def census():
    primes = primes_through(1024)
    totals = Counter()
    for n in range(5, 14):
        for k in range(1, min(64, 2**n - 2) + 1):
            verify_order(n, k, primes, totals)
    assert orbit(2432) == (19, 19, None)
    assert 1273**2 + 9727*7**2 == 2**21
    print("form controls", dict(totals))


def target():
    e = N_BITS - 2
    bound = 2**28
    first = (e + 29) // 56 + 1
    assert 28*(2*first - 3) <= e + 1 < 28*(2*first - 1)
    checks = 0
    margins = []
    for q in range(first, first + 9):
        excess = 28*(2*q - 1) - e - 1
        last = (bound*excess - 1) // (2*q - 1)
        bits = 28*q - (e + 29) // 2
        assert 2*bits == excess and e - 28*q >= bits + 64
        modulus = 1 << (bits + 64)
        closest = modulus
        for gap in range(1, last + 1, 2):
            residue = pow(bound - gap, q, modulus)
            closest = min(closest, residue, modulus - residue)
            checks += 1
        assert closest >= 1 << bits
        margins.append(closest.bit_length() - 1 - bits)
    q = first + 9
    # The odd part is strictly smaller than 2^28 and q > 1.
    order = q*e + e - 28*(q-1) + 1
    half = (order + 1) // 2
    print("first quotient, checks, surplus bits", first, checks, margins)
    print("order, first possible ambiguous step, pooled steps", order, half, SUPPLY*half)
    print("minimum pooled steps per selection second", SUPPLY*half // 20_632_909)


def compare():
    times, tests, steps, hits, audit = (Counter() for _ in range(5))
    with timed(times, "shared"):
        base = primes_through(64)
    with timed(times, "TF997"):
        extra = [p for p in primes_through(997) if p > 64]
    primes = primes_through(isqrt(127 << 19))
    for n in range(9, 20, 2):
        with timed(times, "shared"):
            pool = []
            for k in range(7, 128, 6):
                audit["raw"] += 1
                if gcd(n, *(power for _, power in factor(k, base))) != 1:
                    audit["power"] += 1
                    continue
                if all(((k << n) - 1) % p for p in base):
                    pool.append(k)
        with timed(times, "TF997"):
            deeper = [k for k in pool if all(((k << n) - 1) % p for p in extra)]
        selections = {"uniform": pool, "TF997": deeper}
        for name, limit in (("64 steps", 64), ("complete", None)):
            with timed(times, name):
                chosen = []
                for k in pool:
                    order, length, divisor = orbit(k << (n - 2), limit)
                    steps[name] += length
                    if divisor is None:
                        chosen.append(k)
                    else:
                        assert 1 < divisor < (k << n)-1 and ((k << n)-1) % divisor == 0
                selections[name] = chosen
        for name, chosen in selections.items():
            with timed(times, name):
                positives = [k for k in chosen if prove(n, k)]
                assert all(replay(n, k) for k in positives)
            if name == "uniform":
                expected = positives
            assert positives == expected
            tests[name] += len(chosen)
            hits[name] += len(positives)
        for k in pool:
            value = (k << n) - 1
            parts = factor(value, primes)
            assert (k in expected) == (parts == [(value, 1)])
            if any(p % 8 in (3, 5) for p, _ in parts):
                assert k not in selections["complete"]
                audit["genus"] += 1
            elif k not in selections["complete"]:
                audit["beyond genus"] += 1
        print("n, uniform, TF997, capped, complete, primes", n,
              *(len(block) for block in selections.values()), len(expected))
    for name in tests:
        cost = times["shared"] + times[name]
        print(name, "tests, prime hits, lift, steps, seconds",
              tests[name], hits[name], tests["uniform"]/tests[name], steps[name], cost)
    print("audit", dict(audit))


if __name__ == "__main__":
    target()
    census()
    compare()
