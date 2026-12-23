"""Check dyadic log phases, a prize-width rectangle witness and separated ranks."""

from math import gcd
from time import process_time

from proth_eta import EXPONENT
from proth_eta_moments import PRIME


BITS = 21
R = 1 << BITS
DEPTH = EXPONENT-BITS


def log_constant(depth, bits):
    """For s >= bits+1 the recurrence stops changing modulo 2^bits."""
    value = 1
    for s in range(2, min(depth, bits+1)):
        value = (value+(value*value << (s-1))) % (1 << bits)
    return value


def small_phases():
    p, xi, bits = 17, 3, 4
    r = 1 << bits
    cases = 0
    for m in (10, 11):
        w = 1 << m
        d = w//r
        e = d//4
        kappa = log_constant(m-bits, bits)
        assert pow(5, e, w) == 1+d*kappa
        logs = {}
        for j in range(w//4):
            a = pow(5, j, w)
            logs[a] = logs[w-a] = j
        assert len(logs) == w//2
        for a, log_a in logs.items():
            inverse = pow(a, -1, d)
            for b in range(inverse, w, d):
                h = (a*b-1)//d
                left = kappa*((log_a+e-1)//e)
                right = kappa*(logs[b]//e)
                assert (left+right-h) % r == 0
                for u in range(1, r//2, 2):
                    assert pow(xi, u*left, p)*pow(xi, u*right, p) % p == pow(xi, u*h, p)
                    cases += 1
    print("Separated phase comparisons", cases)


def witness():
    assert EXPONENT == 332_192_807 and PRIME-1 == 33*R
    assert log_constant(DEPTH, BITS) == 1_870_239
    xi = pow(5, 33, PRIME)
    assert pow(xi, R//2, PRIME) == PRIME-1
    a = 1_073_741_927
    assert (a >> 25) == 32 and gcd(a, 6*PRIME) == 1
    h0 = -pow(2, -DEPTH, a) % a
    assert h0 == 800_540_303 and DEPTH > 60
    # b is the positive representative of a^{-1} mod D plus kD.
    k = 61_543
    assert k+3*R//32 < 3*R//16
    h = h0+a*k
    other = h+3*a*R//32
    assert (h, other) == (66_082_099_953_664, 277_188_352_737_280)
    assert all((1+pow(2, DEPTH, 3)*t) % 3 == 2 for t in (h, other))
    products = [(1+pow(2, DEPTH, PRIME)*t) % PRIME for t in (h, other)]
    assert products == [39_378_576, 3_497_170]
    assert (h % (R//2), other % (R//2)) == (R//4, 851_968)
    values = [(pow(xi, t, PRIME)+pow(xi, -t, PRIME)) % PRIME for t in (h, other)]
    assert values == [0, 22_469_244]
    print("Products mod p", products, "phases at u=1", values)


def bounds():
    def count6(n):
        return n-n//2-n//3+n//6

    def eligible(n):
        return count6(n)-count6(n//PRIME)

    rank = eligible(2**45)-eligible(2**30)
    assert rank == 11_727_765_946_208
    assert 3*2**26*R == 12*2**45
    assert 12 < R//2 < PRIME and DEPTH > 45+30
    half = EXPONENT//2
    assert 2*(EXPONENT-half) >= EXPONENT
    assert half-4-BITS < half-7
    exponents = (EXPONENT-6-BITS, EXPONENT-4-BITS, half-4-BITS)
    assert exponents == (332_192_780, 332_192_782, 166_096_378)
    print("Disjoint rows", rank, "multiplicative, additive and local exponents", exponents)


if __name__ == "__main__":
    start = process_time()
    small_phases()
    witness()
    bounds()
    print("CPU seconds", round(process_time()-start, 3))
