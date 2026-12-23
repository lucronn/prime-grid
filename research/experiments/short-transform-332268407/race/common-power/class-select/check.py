"""Individual parity by a ternary Hecke recurrence. Use --record only once."""
from collections import Counter
from functools import lru_cache
import json
from math import isqrt
from pathlib import Path
import sys


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def carry_steps(carry, bit):
    for a, b in ((0,0), (0,1), (1,0)):
        value = carry + 3*a + 4*b - bit
        if value%2 == 0:
            yield value//2, b


@lru_cache(maxsize=None)
def terms(n):
    # Enumerate T_3 Delta^n one bit at a time. Distinct b give distinct outputs.
    if n < 3:
        return ()
    m = n - 3
    states = [(0,0)]
    for i in range(m.bit_length()):
        bit = (m >> i) & 1
        states = [(target, b + (add << i)) for c,b in states
                  for target,add in carry_steps(c,bit)]
    return tuple((n+8*b)//3 for c,b in states if c == 0)


@lru_cache(maxsize=None)
def hecke(n, depth):
    # Coefficient of q^(5*3^depth) in Delta^n.
    if n > 5*3**depth:
        return 0
    if depth == 0:
        return int(n == 5)
    parity = hecke(n, depth-2) if depth >= 2 else 0
    for d in terms(n):
        parity ^= hecke(d, depth-1)
    return parity


def factor(n):
    out = Counter()
    q = 3
    while q*q <= n:
        while n%q == 0:
            out[q] += 1
            n //= q
        q += 2
    if n > 1:
        out[n] += 1
    return out


def direct():
    tested = []
    for u in range(1,6):
        top = 5*3**(2*u)
        for k in range(3, top.bit_length()):
            candidate = top - (1 << k)
            if candidate >= 8 << k:
                continue
            bit = hecke((1 << k) + 5, 2*u)
            count = 0
            for y in range(1, isqrt(candidate)//2+1, 2):
                r = candidate - 4*y*y
                count += isqrt(r)**2 == r
            require(bit == count%2, "theta coefficient mismatch")
            factors = factor(candidate)
            odd = [p for p,e in factors.items() if e%2]
            good = len(odd)==1 and odd[0]%8==5 and factors[odd[0]]%4==1
            require(bit == good, "factor criterion mismatch")
            tested.append(dict(u=u,k=k,candidate=candidate,bit=bit,
                               representations=count,prime=factors=={candidate:1}))
    return tested


def advance(row, bit):
    output = [0]*4
    for c, weight in enumerate(row):
        for target,_ in carry_steps(c, bit):
            output[target] += weight
    return output


def count(m):
    row = [1,0,0,0]
    for i in range(m.bit_length()):
        row = advance(row, (m >> i) & 1)
    return row[0]


def support():
    data = []
    for k in range(4,129):
        n = (1 << k) + 5
        first = (n + (8 if k%2 else 0))//3
        require(count(n-3)==1, "first support")
        require((n+8*(k%2)) == 3*first, "first term")
        second = count(first-3)
        if k <= 20:
            require(terms(n)==(first,), "first expansion")
            require(second == len(terms(first)), "second expansion")
        if k >= 12:
            require(second == 2*data[-2] + data[-4] - data[-8], "matrix recurrence")
        data.append(second)

    # Counts after a pair of bits 1,0, with no cancellation at fixed b.
    row = [1,2,2,3]
    require(all(x >= 2*y for x,y in zip(advance(advance(row,1),0),row)), "doubling")
    for prefix in ((0,0),(0,0,1)):
        start = [1,0,0,0]
        for bit in (*prefix,1,0):
            start = advance(start,bit)
        require(all(x >= y for x,y in zip(start,row)), "initial row")
    require(10**4004 > (1 << 13301), "decimal threshold")
    require(13301*100_000_000 > 4004*332_192_806, "binary threshold")
    for parity in (0,1):
        bits = 332_192_800 + parity
        require((bits-4-parity)//2 == 166_096_398, "retained path bound")
        require(24 < 1 << (332_192_806-bits), "size cutoff")
    return dict(first_steps=125,second_at_k_4_to_15=data[:12],
                second_at_k_128=data[-1], minimum_retained_log2=166096398)


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "use --record or no arguments")
    samples = direct()
    data = dict(candidates=samples, positive=sum(x["bit"] for x in samples),
                actual_primes=sum(x["prime"] for x in samples), support=support())
    path = Path(__file__).with_name("result.json")
    if sys.argv[1:]:
        with path.open("x") as output:
            json.dump(data,output,indent=2)
            output.write("\n")
    require(json.loads(path.read_bytes()) == data, "record changed")
    print(len(samples), data["positive"], data["actual_primes"], data["support"])
