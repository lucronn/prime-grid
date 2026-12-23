"""Weighted and ordinary gcd means for the quadratic interval."""

from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import ctx, fmpz

from suffix import schedule


M = 332_192_807
FIRST, SIZE = 3073, 1 << 26
LAST = FIRST + 6*(SIZE-1)
D = 1 << 57
MAX_PAIR = (D + 29*LAST**2)**2
U, V = (1 << 92)+1, 277*30269
R = 3*U*V
SPLIT, INERT = 43717618369, 3970299567472902879791777
N = SPLIT*INERT


def crt(a, u, b, v):
    a %= u
    return a + u*((b-a)*pow(u, -1, v) % v)


def weight(d, sign, empty, u=U, v=V):
    return crt(crt(d, u, sign*d, v), u*v, int(empty), 3)


def single(g, modulus):
    square, rem = divmod(D*g % modulus-D, 29)
    s = isqrt(square)
    assert rem == 0 and s*s == square
    return [s]


def pair(b):
    q, rem = divmod(b-D**2, 29)
    assert rem == 0
    root_square = (q-2*D)*pow(29, -1, 1 << 60) % (1 << 60)
    root = 1
    for bit in range(3, 60):
        if (root*root-root_square) & (1 << bit):
            root += 1 << (bit-1)
    assert (root*root-root_square) % (1 << 60) == 0
    st = min(root, (1 << 59)-root)
    both, rem = divmod(q-29*st*st, D)
    total, gap = isqrt(both+2*st), isqrt(both-2*st)
    s, t = (total-gap)//2, (total+gap)//2
    assert rem == 0 and s*t == st and s*s+t*t == both
    return [s, t]


def decode(mean, weighted):
    modulus = U*V if weighted else N
    if weighted:
        sign = 1 if mean % 3 == 1 else -1
        g = crt(pow(mean, -1, U), U, sign*pow(mean, -1, V), V)
        if sign < 0:
            return single(g, modulus)
    else:
        g = pow(mean, -1, N)
    if g == 1:
        return []
    b = crt(D*D*g, modulus, (D+29)**2, 696)
    if b > MAX_PAIR:
        assert not weighted
        return single(g, N)
    return pair(b)


def parameters():
    assert (M+57) % 368 == 0 and M % 3 == 2
    assert (29*LAST**2).bit_length() == 63 and LAST**2 < 1 << 58
    depth, steps = schedule(M, 63)
    assert (depth, steps) == (83_073_797, 812)
    factors = (3, 17, 277, 30269, 291280009243618888211558641)
    assert R == prod(factors) and R.bit_length() == 117 and N.bit_length() == 118
    for p in (*factors, INERT):
        assert fmpz(p).is_prime() and pow(-58, (p-1)//2, p) == p-1
    assert fmpz(SPLIT).is_prime()
    roots = (33_127_712_767, 10_589_905_602)
    assert sum(roots) == SPLIT
    assert all(LAST < s < SPLIT and (D+29*s*s) % SPLIT == 0 for s in roots)
    assert pow(2, 92, U) == U-1 and pow(2, 92, V) == 1 and pow(2, 184, N) == N-1
    assert (D+29)**2 % 696 == 265
    for modulus in (U*V, N):
        assert gcd(modulus, 696) == 1 and pow(2, M+57, modulus) == 1
        assert MAX_PAIR < 696*modulus and D+29*LAST**2 < modulus
        assert crt(D**2, modulus, 265, 696) == D**2 + 609*modulus > MAX_PAIR
    assert ((265-D*(D+29))*pow(N, -1, 696)) % 696 == 145
    assert 145*N > MAX_PAIR and D*(D+29*LAST**2) < 5*N
    first = depth-1
    weighted_t = first+(92-first) % 184
    plain_t = first+(184-first) % 368
    assert first <= weighted_t < plain_t < M
    print("Depth, steps, first sufficient t by construction", depth, steps, weighted_t, plain_t)
    print("R, N, maximum pair product", R, N, MAX_PAIR)
    return weighted_t, plain_t


def exhaustive():
    # Smaller congruences, 2^4 = -1 mod 17 and +1 mod 5.
    for a, hits in [(343, ()), (257, (257,)), (49*353, (353,)), (257*353, (257, 353))]:
        total = plain = 0
        for x in range(a):
            d = gcd(a, pow(x, 16, a)+1)
            total += weight(d, int(fmpz(3).jacobi(fmpz(d))), d == 1, 17, 5)
            plain += d
        g, sign = prod(hits), (-1)**len(hits)
        assert (total*g-a) % 17 == (plain*g-a) % 17 == 0
        assert (total*g-sign*a) % 5 == (total-sign*a) % 3 == 0
        print("Enumerated A, weighted sum mod 255, plain sum", a, total % 255, plain)


def witness(a, selected, t):
    """Realize one x per subset using a Proth root at each selected prime."""
    x = 0
    for p in selected:
        root = pow(3, (p-1) >> (t+1), p)
        cofactor = a//p
        x += cofactor*(root*pow(cofactor, -1, p) % p)
    value = pow(fmpz(x % a), 1 << t, fmpz(a))
    assert gcd(a, int(value)+1) == prod(selected)


def expanded_mean(labels, m, t, weighted, a=None):
    """Sum every subset contribution. At target size use supplied hit labels."""
    modulus = R if weighted else N
    power = pow(2, m, modulus) if a is None else 1 << m
    hits = [1+29*power*s*s for s in labels]
    g = prod(hits)
    other = 1 if a is None else a//g
    k = pow(2, t, modulus)
    total = 0
    for mask in range(1 << len(hits)):
        selected = [p for j, p in enumerate(hits) if mask >> j & 1]
        d = prod(selected)
        count = other*prod(k if mask >> j & 1 else p-k for j, p in enumerate(hits))
        sign = (-1)**len(selected)
        if a is not None:
            witness(a, selected, t)
            assert fmpz(3).jacobi(fmpz(d)) == sign
        value = weight(d, sign, not selected) if weighted else d
        total += count*value
    mean = total*pow(other*g, -1, modulus) % modulus
    if weighted:
        sign = (-1)**len(hits)
        assert mean*g % U == 1 and (mean*g-sign) % V == (mean-sign) % 3 == 0
    else:
        assert mean*g % N == 1
    assert decode(mean, weighted) == labels
    return mean


def controls():
    for weighted, m, start, end in [(True, 127, 0, 12), (True, 311, 0, 12),
                                     (False, 311, 0, 64), (False, 679, 0, 64),
                                     (False, 679, 69, 159)]:
        t = m-(35 if weighted else 127)
        multipliers = [FIRST+6*i for i in range(start, end)]
        values = [1+(29*s*s << m) for s in multipliers]
        assert max(values) < 1 << (2*(t+1)) and t < m
        hits = [s for s, n in zip(multipliers, values) if fmpz(n).is_prime()]
        mean = expanded_mean(hits, m, t, weighted, prod(values))
        print("Weighted, M, t, interval, multipliers, mean", weighted, m, t, (start, end), hits, mean)


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    weighted_t, plain_t = parameters()
    exhaustive()
    controls()
    rng = Random(9281)
    for i in range(4096):
        labels = [FIRST, LAST] if i == 0 else sorted(FIRST+6*j for j in rng.sample(range(SIZE), i % 3))
        expanded_mean(labels, M, weighted_t, True)
        expanded_mean(labels, M, plain_t, False)
    print("Planted sets per construction", 4096)
    print("CPU seconds", round(process_time()-start_time, 4))
