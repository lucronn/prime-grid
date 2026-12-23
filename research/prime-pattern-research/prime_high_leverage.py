"""Fixed-menu support limits and affine-seed controls for large prime certificates."""

from collections import Counter
from math import ceil, isqrt, log, log1p, prod
from time import process_time_ns

from relations_lift import generate, power_tail, replay, trace_tail


OFFSETS = range(1, 33)
WHEEL = (3, 5, 7, 11, 13, 17)


def target():
    s = 166_096_404
    limit = 1 << 40
    overhead = 2*limit**2+(4*limit+8)*41
    assert overhead < 1 << 82
    assert limit+3 < 1 << 41 and 2*s-1 > 1 << 28
    assert 10**8 < 1 << 27
    support = 40+82-28
    loss = support+27+2
    assert support == 94 and loss == 123
    primary = 915
    bits = s-primary-loss
    print("Menu bits at 915 and conditional information lower limit", bits, bits/2-1)
    assert primary+(bits-1)+loss-s == -1
    rate = 1.781072417990198*26/(2*s)
    jobs = ceil(log(.5)/log1p(-rate))
    seconds = .0066899224
    assert jobs == 4_972_340
    trials = (jobs+1)*26.11/365.25
    optimistic = (jobs+1)*(s-loss)*seconds/31_557_600
    print("TF26 jobs, reference years, fixed schedule b=0 favorable years", jobs, trials, optimistic)


def survivors(s, sign):
    modulus = 1 << s
    for k in range(modulus//2+1, modulus, 2):
        n = modulus*k+sign
        if all(n % p for p in WHEEL):
            yield n, k


def conventional(s, sign):
    work = Counter()
    result = {}
    start = process_time_ns()
    for n, k in survivors(s, sign):
        proof = generate(n, k, s, sign, sign < 0, work)
        if proof:
            replay(n, k, s, sign < 0, proof)
        result[n] = proof is not None
    work["ns"] = process_time_ns()-start
    return result, work


def affine(s, sign):
    work = Counter()
    result = {}
    check = power_tail if sign == 1 else trace_tail
    start = process_time_ns()
    for n, k in survivors(s, sign):
        result[n] = None
        for a in OFFSETS:
            x = k+a
            work["parameters"] += 1
            work["tail products"] += s-1-int(sign < 0)
            if check(x, s, n):
                if sign == 1:
                    assert pow(x, 1 << (s-1), n) == n-1
                else:
                    left, right = 2, x
                    for _ in range(1 << (s-2)):
                        left, right = right, (x*right-left) % n
                    assert left == 0
                result[n] = a
                break
    work["ns"] = process_time_ns()-start
    return result, work


def eliminant(s, sign, a):
    """Eliminate k exactly from the characteristic-zero affine seed."""
    m = 1 << s
    numerator = a*m-sign
    if sign == 1:
        return numerator**(m//2)+m**(m//2)
    denominator = m
    for _ in range(s-2):
        denominator *= denominator
        numerator = numerator*numerator-2*denominator
    return numerator


def verify(s, sign, regular, proposed):
    m = 1 << s
    control = Counter()
    assert regular.keys() == proposed.keys()
    for n in regular:
        prime = all(n % d for d in range(3, isqrt(n)+1, 2))
        assert regular[n] == prime
        assert proposed[n] is None or prime
    # A linear branch hardwiring each previously certified multiplier covers every
    # prime. At a different candidate the defining equations require N | N0.
    hardwired = [n for n, prime in regular.items() if prime]
    assert {n for n in regular if any(saved % n == 0 for saved in hardwired)} == set(hardwired)
    control["prior prime branches"] = len(hardwired)
    check = power_tail if sign == 1 else trace_tail
    positions = set()
    first_choice = {}
    for a in OFFSETS:
        witness = abs(eliminant(s, sign, a))
        assert witness % 2 == 1 and witness > 1
        covered = []
        for n in regular:
            k = n >> s if sign == 1 else (n+1) >> s
            match = witness % n == 0
            assert match == check(k+a, s, n)
            control["comparisons"] += 1
            if match:
                assert regular[n]
                first_choice.setdefault(n, a)
                covered.append(n)
                positions.add((k-m//2-1)//2)
        assert witness % prod(covered) == 0
        assert (2*s-1)*len(covered) < witness.bit_length()
        control["prime incidences"] += len(covered)
    assert first_choice == {n: a for n, a in proposed.items() if a is not None}
    population = m//4
    for length in (1, 7, 19):
        size = min(length, population)
        starts = {(i-j) % population for i in positions for j in range(size)}
        direct = [any((i+j) % population in positions for j in range(size))
                  for i in range(population)]
        assert len(starts) == sum(direct) <= size*control["prime incidences"]
        control["translated blocks"] += population
    return control


def study(exponents, sign):
    chronological = Counter()
    affine_work = Counter()
    totals = Counter()
    for s in exponents:
        labels, conventional_work = conventional(s, sign)
        choices, menu_work = affine(s, sign)
        chronological.update(conventional_work)
        affine_work.update(menu_work)
        totals.update(verify(s, sign, labels, choices))
        totals["raw"] += 1 << (s-2)
        totals["survived"] += len(labels)
        totals["primes"] += sum(labels.values())
        totals["affine"] += sum(a is not None for a in choices.values())
    print(exponents, sign, dict(totals))
    print("Conventional", dict(chronological), "affine", dict(affine_work))
    if exponents.start == 9:
        assert 10*totals["affine"] < totals["primes"]
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the certificate comparisons")
    target()
    totals = Counter()
    for group in (range(5, 9), range(9, 13)):
        for family in (1, -1):
            totals.update(study(group, family))
    print("All", dict(totals))
