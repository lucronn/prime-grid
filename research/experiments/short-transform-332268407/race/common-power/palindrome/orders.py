"""Counts indexed by actual prime kernels, with small explicit recoveries."""
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from math import isqrt
from pathlib import Path
import sys

from project import projective_columns, relation, reduce_poly, signed_step
from verify import START, advance, index, require, walk

K = 104_795_184


def log_bounds(numerator, denominator, terms=20):
    # log(a/b) = 2 atanh((a-b)/(a+b)). Bound the remaining geometric tail.
    x = Fraction(numerator-denominator, numerator+denominator)
    low = 2*sum(x**(2*i+1)/(2*i+1) for i in range(terms))
    tail = 2*x**(2*terms+1) / ((2*terms+1)*(1-x*x))
    return low, low+tail


def size_certificate():
    ln2, high2 = log_bounds(2, 1)
    ln3, _ = log_bounds(3, 1)
    _, high5_4 = log_bounds(5, 4)
    high10 = high5_4 + 3*high2
    require(high10 < 3 and ln2 > 0, "log bounds")
    require(K*ln3 > 50_000_009*high10, "power of three too small")
    require(1+50_000_000*3 < 10**9, "class number coefficient")
    s = 27
    modulus = 1 << (s+1)
    b = -pow(3, 1-K, modulus) % modulus
    if b%3 == 0:
        b += modulus
    require(b%3 and (pow(3, K-1, modulus)*b+1)%modulus == 0, "bad low bits")
    return dict(k=K, decimal_exponent_floor=50_000_009,
                trace_classes=1 << s, multiplier=b)


def primes_up_to(limit):
    flags = bytearray([1])*(limit+1)
    for q in range(2, isqrt(limit)+1):
        if flags[q]:
            flags[q*q::q] = bytes((limit-q*q)//q+1)
    return [p for p in range(2, limit+1) if flags[p]]


def kernel(n, primes):
    # Full factorization. Return a prime precisely when the raw count is odd.
    candidate = None
    for q in primes:
        if q*q > n:
            break
        if n%q:
            continue
        exponent = 0
        while n%q == 0:
            n //= q
            exponent += 1
        if exponent%2:
            if candidate or exponent%4 != 1 or q%16 != 7:
                return None
            candidate = q
    if n > 1:
        return n if candidate is None and n%16 == 7 else None
    return candidate


def exact_order(p, d):
    # A primitive solution at a proper divisor gives a smaller order.
    for t in range(1, d, 2):
        if d%t:
            continue
        bound = 1 << (t+2)
        for v in range(1, isqrt(bound//p)+1, 2):
            square = bound-p*v*v
            if isqrt(square)**2 == square:
                return t
    return d


def lift(x, e):
    return x*x*x - 3*(1 << e)*x


def weighted_cells(traces, m):
    # Lucas' theorem also holds with the binary digits of negative indices.
    width = (m+1) & -(m+1)
    high = m//width
    cells = [0]*width
    for x in traces:
        quotient, residue = divmod((x-5)//8, width)
        cells[residue] ^= int(quotient & high == high)
    require(all(cells), "empty weighted cell")
    return width


def controls():
    primes = primes_up_to(1 << 15)
    known = {}
    statistics = Counter()
    rows = []
    for d in range(5, 28, 2):
        h = (d-1)//2
        counts = Counter(index(walk(word)) for word in product((-1, 1), repeat=h))
        bound = 1 << (d+2)
        limit = isqrt(bound)
        hits = {}
        for x in range(-limit+(5+limit)%8, limit+1, 8):
            n = bound-x*x
            p = kernel(n, primes)
            require(bool(counts[x]%2) == (p is not None), "count against factors")
            statistics["indices"] += 1
            if p:
                require(n%p == 0 and isqrt(n//p)**2*p == n, "bad kernel")
                hits[x] = p
        require(len(hits) == len(set(hits.values())), "duplicated prime kernel")
        known[d] = hits
        statistics["hits"] += len(hits)
        if d%3 or d < 15:
            continue
        e = d//3
        inherited = {lift(x, e): p for x, p in known[e].items()}
        smaller = {x: p for x, p in hits.items() if e%exact_order(p, d) == 0}
        require(inherited == smaller, "period subtraction")
        new = {x: p for x, p in hits.items() if x not in inherited}
        m = (e-1)//2
        for j in range(m+1):
            parity = sum(((x-5)//8 & j) == j for x in new)%2
            require(parity == int(j == m), "multiplicity")
        prime_cases = sum(p == bound-x*x for x, p in new.items())
        rows.append(dict(d=d, hits=len(hits), inherited=len(inherited),
                         distinct_new_primes=len(new), prime_values=prime_cases,
                         weighted_classes=weighted_cells(new, m),
                         first_trace_and_prime=list(min(new.items()))))
    return dict(statistics=statistics, rows=rows)


def period(values):
    seen = {}
    table = []
    for v in values:
        if v in seen:
            return table, seen[v], len(table)-seen[v]
        seen[v] = len(table)
        table.append(v)


def powers_mod_q(q):
    v = 1
    while True:
        yield v
        v = (v*2)%q


def reduced_powers(poly):
    value = 1
    while True:
        yield value
        value = reduce_poly(2*value, poly)


def signed_states(q):
    current = frozenset([START])
    while True:
        yield current
        current = signed_step(q, current)


def periodic_index(k, divisor, start, length):
    # floor((3^k-1)/divisor) is beyond the transient.
    require(3**min(k, 20) > divisor*(start+length+1), "short period index")
    congruence = (pow(3, k, divisor*length)-1) % (divisor*length)
    return start+(congruence//divisor-start)%length


def full(q):
    # Two independent evaluations of the trace projection at both levels.
    vectors, start, length = period(signed_states(q))
    states, columns = projective_columns(q)
    poly, basis = relation(columns)
    powers, onset, cycle = period(reduced_powers(poly))
    _, _, ord2 = period(powers_mod_q(q))

    def mask(k):
        signed = vectors[periodic_index(k, 1, start, length)]
        result = 0
        for a, *_ in signed:
            result ^= 1 << a

        coeffs = powers[periodic_index(k, 4, onset, cycle)]
        live = 0
        for j, vector in enumerate(basis):
            if coeffs >> j & 1:
                live ^= vector
        exponent = (pow(3, k, 4*ord2)-1) % (4*ord2)
        scale = pow(4, exponent//4, q)*pow(8, -1, q)%q
        check = 0
        while live:
            i = live.bit_length()-1
            v = states[i]
            # The half-word may end with an unpaired letter.
            ends = (advance(v, 1), advance(v, -1)) if exponent%4 == 2 else (v,)
            for a, b, c, d in ends:
                numerator = (a+b)**2 + 4*c*(a+b) - 4*c*c + 8*d*(a-b)
                check ^= 1 << (scale*numerator%q)
            live ^= 1 << i
        require(result == check, "signed versus palindrome counts")
        return result

    new = mask(K)
    previous = mask(K-1)
    norm = pow(2, pow(3, K-1, ord2), q)
    for x in range(q):
        if previous >> x & 1:
            new ^= 1 << ((x**3 - 3*norm*x)%q)
    return dict(modulus=q, start=start, period=length, degree=len(basis),
                old_residues=[i for i in range(q) if previous >> i & 1],
                new_residues=[i for i in range(q) if new >> i & 1])


def classes(row):
    require(row["modulus"] == 15, "character modulus")
    counts = Counter()
    for x in row["new_residues"]:
        # 2^(3^K+2) mod 15, ord_15(2)=4.
        n = (pow(2, pow(3, K, 4)+2, 15)-x*x)%15
        require(n%3 and n%5, "nonunit")
        mod48 = 7 if n%3 == 1 else 23
        character = 1 if n%5 in (1, 4) else -1
        counts[(mod48, character)] ^= 1
    require(len(counts) == 4 and all(counts.values()), "missing prime class")
    return [list(pair) for pair in sorted(counts)]


if __name__ == "__main__":
    projections = [full(q) for q in (5, 7, 9, 11, 13, 15)]
    data = dict(size=size_certificate(), controls=controls(), projections=projections,
                odd_prime_classes=classes(projections[-1]))
    record = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with record.open("x") as output:
            json.dump(data, output, indent=2)
            output.write("\n")
    require(json.loads(record.read_bytes()) == data, "results changed")
    print(data["controls"])
    print(data["size"], data["odd_prime_classes"])
