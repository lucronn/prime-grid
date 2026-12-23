"""Finite endpoint generators on the shift-40 progression."""

from decimal import Decimal as D, localcontext
from itertools import product
from math import isqrt


RAW = 5498435
LIVE = 2**22
THREE_QUARTERS = 4123632  # span end plus one, from gfn_theta_line.cpp, depth 20
START = 2**14


def verify(prefix, r):
    marks = [a != b for a, b in zip(prefix, prefix[1:])]
    if not any(marks):
        return False
    assert any(marks[:r])
    if not any(marks[r:]):
        return True
    for start in range(len(marks)-r+1):
        assert any(marks[start:start+r])
    return False


def affine_checks():
    for q in (2, 3):
        total = binary = transient = 0
        for r in range(1, 5):
            for state in product(range(q), repeat=r):
                for params in product(range(q), repeat=r+1):
                    seq = list(state)
                    while len(seq) < 14:
                        value = params[-1]+sum(x*y for x, y in zip(params, seq[-r:]))
                        seq.append(value % q)
                    total += 1
                    binary += max(seq) <= 1
                    transient += verify(seq, r)
        assert total > transient > 0
        print("Affine field, tapes, binary, transient", q, total, binary, transient)
    # Repeating a single one every r differences saturates every full window.
    for r in range(1, 13):
        seq = [i//r % 2 for i in range(4*r+1)]
        assert not verify(seq, r)
        assert r == 1 or len(set(seq[:r])) == 1
    # Every autonomous binary-output machine with a fixed start, up to four states.
    total = transient = 0
    for r in range(1, 5):
        for successor in product(range(r), repeat=r):
            states = [0]
            for _ in range(13):
                states.append(successor[states[-1]])
            for labels in product(range(2), repeat=r):
                transient += verify([labels[s] for s in states], r)
                total += 1
    print("Autonomous total, transient", total, transient)


def feasible(word, order, affine=True):
    # The top bit is the RHS. Enable the intercept by setting the low bit.
    basis = {}
    for i in range(order, len(word)):
        row = int(affine) + sum(b << (1+j) for j, b in enumerate(word[i-order:i+1]))
        while row:
            pivot = row & -row
            if pivot == 1 << (order+1):
                return False
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return True


def phases():
    for period in (2, 3):
        bound = 2*period-1
        sharp = 0
        for schedule in product(range(16), repeat=period):
            state = 0
            word = []
            for i in range(2*bound+4):
                c = schedule[i % period]
                word.append(((c >> 2) & state) ^ (c >> 3))
                state = (c & state) ^ (c >> 1 & 1)
            marks = [a ^ b for a, b in zip(word, word[1:])]
            assert feasible(marks, bound, False)
            sharp += not feasible(marks, bound-1, False)
        assert sharp
        print("Phases, schedules, sharp", period, 16**period, sharp)


def cover():
    q = 167772161
    length = 2**22
    assert all(q % d for d in range(2, isqrt(q)+1))
    start = 1024
    hits = []
    mask = bytearray(2**15)
    for i in range(2**18):
        base = (631914000005+150*(i+start)) << 40
        if pow(base % q, length, q) != q-1:
            continue
        assert pow(base, length, q*q) != q*q-1
        hits.append(i)
        mask[i//8] |= 1 << (i % 8)
    bits = int.from_bytes(mask, 'little')
    for p in range(1, 1025):
        word = bits
        while word.bit_length() > p:
            half = ((word.bit_length()+p-1)//p+1)//2*p
            word = (word & ((1 << half)-1)) | (word >> half)
        if word.bit_count() < p:
            break
    print("Simple hits, first missed period, missing residues", len(hits), p, p-word.bit_count())
    assert 384 < p < 1024
    assert len({i % (p-1) for i in hits}) == p-1
    assert {i % p for i in hits} == {i for i in range(p) if word >> i & 1}
    print("Missing raw", sorted(set(range(p))-{(i+start) % p for i in hits}))


def powers():
    for exponent, size in ((2, 64), (4, 24), (8, 7)):
        prefix = [0]
        positive = prime = 0
        for i in range(size):
            base = 2+4*i
            x = base**(exponent//2)
            n = x*x+1
            circles = sum(isqrt(n-y*y)**2 == n-y*y for y in range(2, x+1, 2))
            divisors = sum(n % d == 0 for d in range(1, x+1, 2*exponent))
            assert (circles-divisors) % 2 == 0
            prime += divisors == 1
            positive += divisors % 2
            prefix.append(prefix[-1] ^ (divisors % 2))
        assert 0 < prime < size
        order = next(r for r in range(1, size+1) if feasible(prefix, r))
        verify(prefix, order)
        print("Exponent, size, primes, odd, prefix order", exponent, size, prime, positive, order)


def price():
    alpha = (1+D(22*(23*D(".34")-1)).sqrt())/23
    top = D("1.2")
    first = top*alpha
    rest = top-first
    delta = D(LIVE)/(2**23*(START-1))+2*top**2/(START-3)+D("1e-42")
    bound = first*((-rest).exp()+rest**2/4)+delta
    assert bound+D(".01") < D(".48")
    print("Max fraction, first mass, remaining, error", alpha, first, rest, delta)
    print("Full and omitted plus .01", bound, bound+D(".01"))
    for length in RAW, LIVE:
        print("Length, order, missing both endpoints", length, length//3, (length-1)//3-1)
    outer, middle = D(".48"), D(".24")/21
    assert (2*outer**2+21*middle**2)/top**2 < D(".34")
    counter = (1-(1-outer)**2)*(1-middle)**21-delta
    assert counter > D(".57")
    print("Implicit counterexample", counter)
    for rho in (D(1), D(".99")):
        p = rho*37*D("1.781072417990197")/333192839
        number = int((D(".5")+delta).ln()/(1-p).ln())+1
        before, after = (1-(1-p)**i+delta for i in (number-1, number))
        assert before < D(".5") <= after and number > 3*LIVE//4+2
        raw = number+THREE_QUARTERS-3*LIVE//4
        print("Density, live, raw, relaxed live/physical, adjacent ceilings",
              rho, number, raw, number-2, raw-2, before, after)


if __name__ == "__main__":
    affine_checks()
    powers()
    phases()
    cover()
    with localcontext() as ctx:
        ctx.prec = 60
        price()
