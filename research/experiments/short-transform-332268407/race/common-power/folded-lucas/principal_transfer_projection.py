"""Check an isolated additive response and multiplicative probes for the row trace."""
from math import gcd, isqrt
from time import process_time

from flint import fmpz, nmod_mat

from principal_transfer import RADIX, RING, STEP, decode, trace_pair
from principal_window import FIRST, direct


def odd_projection(a, t, value):
    """Compute the common odd modulus modulo value. No division by X-1."""
    x = pow(fmpz(3), 5 << (a-1), value)
    v = fmpz(1)
    for _ in range(t-a+1):
        v = v*(1+x) % value
        x = x*x % value
    return v*pow(fmpz(2), -(t-a+1), value) % value


def multiplicities(a, t):
    """The high-order factors suffice, without ever constructing their product."""
    _, code = probe(a, t, 1, 1)
    return decode(a, code)


def probe(a, t, u, v):
    """Return the unweighted integer and geometrically weighted trace at u,v."""
    total = code = 0
    weight = 1
    for m in range(a, t+1, 2):
        n = fmpz(u+(5*v << m))
        term = int(odd_projection(a, t, n).gcd(n))-1
        total += term
        code = (code+term*weight) % RING
        weight = weight*STEP % RING
    return total, code


def check_packet():
    cases = 0
    for a in range(3, 46, 2):
        for t in (2*a-1, 3*a-2):
            count, total = multiplicities(a, t)
            assert (count, total) == trace_pair(a, t)
            hits = direct(range(a, t+1, 2))
            assert (count, total) == (len(hits), sum((m-a)//2 for m in hits))
            cases += 1
    print("odd projections", cases)


def additive():
    checks = nonzero = 0
    for a in range(7, 16, 2):
        t = 2*a-1
        hits = direct(range(a, t+1, 2))
        peak = sum(5 << m for m in hits)
        limit = (1 << (a-4))-1
        values = {}
        for k in range(-limit, limit+1):
            total, code = probe(a, t, 1+2*k, 1)
            assert total == (peak if k == 0 else 0)
            if k == 0:
                assert decode(a, code) == (len(hits), sum((m-a)//2 for m in hits))
            else:
                assert code == 0
            values[k] = code
            nonzero += bool(total)
            checks += 1
        # Remove the common 3-power before reducing the integer lifts modulo three.
        unit = values[0] or 1
        divisor = 1
        while unit % 3 == 0:
            divisor *= 3
            unit //= 3
        size = min(limit+1, 256)
        rows = [[(values[i-j]//divisor) % 3 for j in range(size)] for i in range(size)]
        rank = nmod_mat(rows, 3).rank()
        assert rank == (size if hits else 0)
        print("A, radius, prime hits, rank", a, limit, hits, rank)
    print("shift probes, nonzero", checks, nonzero)


def multiplicative():
    checks = 0
    for a in (9, 11, 13, 15, 17):
        t = 2*a-1
        hits = direct(range(a, t+1, 2))
        cap = isqrt((1 << a)//10)
        inputs = [u for u in range(cap//2+1, cap+1) if gcd(u, 10) == 1]
        expected = sum(5 << m for m in hits)
        for u in inputs:
            for v in inputs:
                total, code = probe(a, t, u, v)
                if u == v:
                    assert total == expected
                else:
                    assert v % u and total == code == 0
                checks += 1
    print("rational probes", checks)


def benchmark():
    a, t = 127, 379
    start = process_time()
    pair = multiplicities(a, t)
    middle = process_time()
    assert pair == trace_pair(a, t)
    print("A, odd modulus ms, two endpoints ms", a, round(1000*(middle-start), 4),
          round(1000*(process_time()-middle), 4))
    assert FIRST < RADIX
    print("minimum additive rank given a hit, at least two to the", FIRST-4)


if __name__ == "__main__":
    check_packet()
    additive()
    multiplicative()
    benchmark()
