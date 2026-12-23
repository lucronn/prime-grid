"""Independent tests of path reversal, signed orientations and individual hit counts."""
from collections import Counter
from itertools import product
import json
from math import gcd, isqrt
from pathlib import Path
import sys

START = (1, 1, 1, 1)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def advance(v, sign):
    a, b, c, d = v
    return a+2*sign*d, a-2*sign*d, b, c


def walk(signs, initial=START):
    v = initial
    for sign in signs:
        v = advance(v, sign)
    return v


def index(v):
    a, b, c, d = v
    numerator = (a+b)**2 + 4*c*(a+b) - 4*c*c + 8*d*(a-b)
    require(numerator%8 == 0, "nonintegral index")
    return numerator//8


def primitive(v, n):
    # The two elements of Z[sqrt(2)] vanish at the same prime if the
    # quotient of their free rank-two module has nontrivial order.
    a, b, c, d = v
    u = (a-b)//2
    w = (a+b-2*c)//4
    first = u*u-2*d*d
    second = c*c-2*w*w
    cross = u*w-d*c
    mixed = u*c-2*d*w
    divisor = gcd(first, second, cross, mixed)
    require(n%divisor == 0, "unexpected ideal index")
    return divisor == 1


def factored_counts(n):
    factors = {}
    for q in range(3, isqrt(n)+1, 2):
        if q*q > n:
            break
        while n%q == 0:
            factors[q] = factors.get(q, 0)+1
            n //= q
    if n > 1:
        factors[n] = 1
    raw = 1
    for q, e in factors.items():
        require(q%8 in (1, 7), "forbidden prime")
        if q%16 in (1, 7):
            raw *= e+1
        elif e%2:
            raw = 0
    prim = 1 << (len(factors)-1) if all(q%16 in (1, 7) for q in factors) else 0
    return raw//2, prim, sum(factors.values()) == 1


def direct_norms(h):
    # Enumerate the positive coordinates without using the word maps.
    target = 1 << (2*h+3)
    values = Counter()
    for d in range(1, isqrt(target//4)+1, 2):
        remaining = target-4*d*d
        for c in range(1, isqrt(remaining//2)+1, 2):
            pair = remaining-2*c*c
            for b in range(1, isqrt(pair)+1, 2):
                a = isqrt(pair-b*b)
                if a%2 and a*a == pair-b*b:
                    values[a] += 1
    return values


def check():
    stats = Counter()
    for h in range(2, 13):
        target = 1 << (2*h+3)
        raw = Counter()
        clean = Counter()
        for signs in product((-1, 1), repeat=h):
            v = walk(signs)
            a, b, c, d = v
            require(a*a+b*b+2*c*c+4*d*d == (1 << (h+3)), "norm")
            s = (-1)**h
            require(all((x-y)%4 == 0 for x, y in zip(v, (s, s, -s, s))), "orientation")
            signed = index(v)
            require(signed%8 == 5 and signed == walk(reversed(signs), v)[0], "reflection")
            x = abs(signed)
            raw[x] += 1
            if primitive(v, target-x*x):
                clean[x] += 1
            stats["palindromes"] += 1
        for x in range(1, isqrt(target)+1, 2):
            if x%8 not in (3, 5):
                continue
            count, prim, prime = factored_counts(target-x*x)
            require((count, prim) == (raw[x], clean[x]), "factor counts")
            require(not prime or count == prim == 1, "prime omitted")
            stats["indices"] += 1
            stats["primes"] += prime
            stats["raw_nonprime_odd"] += not prime and count%2 == 1
            stats["primitive_nonprime_odd"] += not prime and prim%2 == 1
        if h <= 7:
            full = Counter()
            for signs in product((-1, 1), repeat=2*h):
                a = walk(signs)[0]
                require(a == walk(reversed(signs))[0], "reversal")
                full[abs(a)] += 1
            require(full == direct_norms(h), "positive norm counts")
            require(all((full[x]-raw[x])%2 == 0 for x in full.keys() | raw.keys()), "parity")
            stats["full_words"] += sum(full.values())
    return dict(stats)


if __name__ == "__main__":
    results = check()
    record = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with record.open("x") as out:
            json.dump(results, out, indent=2)
            out.write("\n")
    require(json.loads(record.read_bytes()) == results, "results changed")
    print(results)
