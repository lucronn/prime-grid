"""First visibility of new prime bases in complete quartic sieve histories."""

from fractions import Fraction
from itertools import compress
from math import exp, factorial, gcd, isqrt, log

from prime_norm_window_wheel_quarticcondition import NOMINAL, TOP, cap


START = 1 << 17
END = 1 << 22
DEPTHS = (18, 19, 20, 21, 22)
SCALE = cap.SCALE


def sieve(bound):
    prime = bytearray([1])*bound
    prime[0] = prime[1] = 0
    for q in range(2, isqrt(bound)+1):
        if prime[q]:
            prime[q*q::q] = bytes(len(range(q*q, bound, q)))
    return prime


def appearances(powers, limit):
    prime = sieve(limit)
    by_order, by_full = [], []
    for q in compress(range(limit//2+1), prime):
        missing = q**(powers[q]+1)
        step = missing if q == 2 else 2*missing
        found = False
        for p in range(step+1, limit, step):
            if not prime[p]:
                continue
            if not found:
                by_full.append((p, q))
                found = True
            # p-1 = missing*k. Removing one more q than occurs in k
            # tests whether the order exceeds the original q-adic cap.
            k = (p-1)//missing
            while k%q == 0:
                k //= q
            if pow(-2, k*(missing//q), p) != 1:
                by_order.append((p, q))
                break
    return sorted(by_order), sorted(by_full)


def union(loss):
    return 3*float(NOMINAL)*TOP/log(START)*exp(-2.2144+2.512*loss)


def check_side(lower, upper, passes):
    # Compare the displayed upper-estimate formula itself to one half.
    twice = 6*NOMINAL*TOP
    if passes:
        x = Fraction(22144, 10000)-Fraction(2512*upper, 1000*SCALE)
        assert x > 0 and 17*cap.LOG_TWO*cap.exp_lower(x) > twice*SCALE
    else:
        x = Fraction(22144, 10000)-Fraction(2512*lower, 1000*SCALE)
        assert 0 < x < 3
        upper_exp = cap.exp_lower(x)+x**65/factorial(65)/(1-x/66)
        assert 17*(cap.LOG_TWO+10**10)*upper_exp < twice*SCALE


def report(records, powers, tag):
    unhit_lo = unhit_hi = SCALE
    first = None
    i = 0
    bit_floor = 0
    print(tag, "bits, support, minimum new bits, union charge, three-slot bound")
    for depth in DEPTHS:
        while i < len(records) and records[i][0] < 1 << depth:
            p = records[i][0]
            before = SCALE-unhit_hi, SCALE-unhit_lo
            changed = []
            while i < len(records) and records[i][0] == p:
                q = records[i][1]
                changed.append(q)
                denominator = (q-1)*q**powers[q]
                unhit_lo = unhit_lo*(denominator-1)//denominator
                unhit_hi = (unhit_hi*(denominator-1)+denominator-1)//denominator
                bit_floor += q.bit_length()-1
                i += 1
            if first is None and union(1-unhit_lo/SCALE) >= .5:
                after = SCALE-unhit_hi, SCALE-unhit_lo
                check_side(*before, True)
                check_side(*after, False)
                first = (p, changed, i, before, after)
                print("crossing prime, bases, count, directed intervals", first)
                print("crossing scores", union(before[1]/SCALE), union(after[0]/SCALE))
        loss = (SCALE-unhit_lo)/SCALE
        print(depth, i, bit_floor, round(loss, 12), round(union(loss), 12))
        if tag == "order" and depth in (18, 19):
            assert i == {18: 1862, 19: 5272}[depth]
    return first


def check_primes(powers, cutoff, expected, loose):
    # Independent sieve of odd composites and first divisors. Traverse
    # the trial primes in increasing order and remove q from ord(4).
    from array import array

    factors = array("H", [0])*(cutoff+1)
    for q in range(3, isqrt(cutoff)+1, 2):
        if factors[q] == 0:
            for n in range(q*q, cutoff+1, 2*q):
                factors[n] = q
    exact_first = {}
    loose_first = {}
    for p in range(START+1, cutoff+1, 2):
        if factors[p]:
            continue
        n = p-1
        while n > 1:
            q = (factors[n] or n) if n%2 else 2
            e = 0
            while n%q == 0:
                n //= q
                e += 1
            if e <= powers[q] or q in exact_first:
                continue
            loose_first.setdefault(q, p)
            reduced = (p-1)//2
            while reduced%q == 0 and pow(4, reduced//q, p) == 1:
                reduced //= q
            if 2*reduced % q**(powers[q]+1) == 0:
                exact_first[q] = p
    assert exact_first == {q:p for p, q in expected if p <= cutoff}
    assert loose_first == {q:p for p, q in loose if p <= cutoff}
    print("checked through", cutoff, "exact and full", len(exact_first), len(loose_first))


def extra_info(records, powers):
    # Charge any touch on any recorded base. All other digits are
    # controlled by entropy on their own joint distribution.
    for depth in (18, 19, 20):
        unhit = SCALE
        squares = 8552425*SCALE//10**12
        for p, q in records:
            if p >= 1 << depth:
                break
            denominator = (q-1)*q**powers[q]
            unhit = unhit*(denominator-1)//denominator
            squares -= SCALE*q*q//(denominator**2*(q*q-1))
        assert squares > 0
        results = {}
        for k in (128, 256, 512, 1024, 2048, 4096, 8192, 16384, 32768):
            low = isqrt(k*cap.LOG_TWO*squares//2)
            high = isqrt(k*(cap.LOG_TWO+10**10)*squares//2)+1
            assert 0 <= low <= high < SCALE
            lower = SCALE-unhit+unhit*low//SCALE
            upper = SCALE-unhit+(unhit*high+SCALE-1)//SCALE
            value = union(upper/SCALE)
            check_side(lower, upper, value < .5)
            results[k] = value
        best = max(k for k, value in results.items() if value < .5)
        print("depth, remaining squares, last passing budget and score, next score",
              depth, squares/SCALE, best, results[best], results.get(2*best))


def small():
    from collections import Counter
    from math import lcm

    def powers_of(n):
        result = Counter()
        for q in range(2, n+1):
            while n%q == 0:
                result[q] += 1
                n //= q
            if n == 1:
                break
        return result

    limit = 257
    primes = [p for p in range(3, limit) if all(p%d for d in range(2, isqrt(p)+1))]
    for start in (5, 11, 23, 47, 97):
        initial = lcm(*(p-1 for p in primes if p < start))
        powers = powers_of(initial)
        actual, full = appearances(powers, limit)
        first, loose = {}, {}
        for p in primes:
            order = next(k for k in range(1, p) if pow(-2, k, p) == 1)
            for q in powers_of(order//gcd(order, initial)):
                first.setdefault(q, p)
            for q in powers_of((p-1)//gcd(p-1, initial)):
                loose.setdefault(q, p)
        assert first == {q:p for p, q in actual}
        assert loose == {q:p for p, q in full}

    # Conditioning on a single observed phase modulo T gives
    # projection distance 1-1/gcd(T,R). Larger cells are mixtures.
    tested = 0
    for length in (12, 18, 24, 36, 60):
        divisors = [a for a in range(1, length+1) if length%a == 0]
        for observed in divisors:
            for projection in divisors:
                for j in range(observed):
                    counts = Counter(x%projection for x in range(j, length, observed))
                    n = length//observed
                    distance = Fraction(sum(abs(projection*counts[i]-n) for i in range(projection)),
                                        2*projection*n)
                    assert distance == 1-Fraction(1, gcd(observed, projection))
                    tested += 1
    print("direct orbit wheels, single-phase TV comparisons", 5, tested)


if __name__ == "__main__":
    base = cap.census()
    exact, loose = appearances(base, END)
    boundary = report(exact, base, "order")
    report(loose, base, "full")
    print("changed first primes", sorted(set(loose)-set(exact)), sorted(set(exact)-set(loose)))
    check_primes(base, boundary[0], exact, loose)
    small()
    extra_info(exact, base)
